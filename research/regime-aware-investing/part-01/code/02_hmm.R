
library(Rcpp)

model_version <- "nystrup_adaptive_v1"
N_eff <- 250
lambda <- 1 - 1 / N_eff
A_tuning <- 1.25
score_window <- 2500L
n_starts <- 5L

parameter_names <- c("mu1", "mu2", "log_sigma1", "log_sigma2",
                     "logit_p11", "logit_p22")

dir.create("output/models", recursive = TRUE, showWarnings = FALSE)

unpack_parameters <- function(theta) {
  mu <- unname(theta[1:2])
  sigma <- exp(unname(theta[3:4]))
  p11 <- plogis(theta[5])
  p22 <- plogis(theta[6])
  P <- matrix(c(p11, 1 - p11, 1 - p22, p22), 2, byrow = TRUE)
  pi <- c(1 - p22, 1 - p11)
  list(mu = mu, sigma = sigma, variance = sigma^2, P = P,
       initial = unname(pi / sum(pi)))
}

# Forward recursion and analytical scores in log-odds form.
Rcpp::cppFunction('
Rcpp::List hmm_score_cpp(Rcpp::NumericVector r, Rcpp::NumericVector theta) {
  int n = r.size();
  double mu1 = theta[0], mu2 = theta[1];
  double s1 = std::exp(theta[2]), s2 = std::exp(theta[3]);

  auto logistic = [](double x) {
    if (x >= 0.0) return 1.0 / (1.0 + std::exp(-x));
    double e = std::exp(x);
    return e / (1.0 + e);
  };

  auto softplus = [](double x) {
    return std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x)));
  };

  double p11 = logistic(theta[4]), p12 = logistic(-theta[4]);
  double p22 = logistic(theta[5]), p21 = logistic(-theta[5]);
  double L = softplus(theta[4]) - softplus(theta[5]);
  double dL[6] = {0.0, 0.0, 0.0, 0.0, p11, -p22};

  Rcpp::NumericVector loglik(n);
  Rcpp::NumericMatrix score(n, 6), predicted(n, 2), filtered(n, 2);
  const double log2pi = 1.8378770664093453;

  for (int t = 0; t < n; t++) {
    double q1 = logistic(L), q2 = logistic(-L);
    predicted(t, 0) = q1;
    predicted(t, 1) = q2;

    double z1 = (r[t] - mu1) / s1, z2 = (r[t] - mu2) / s2;
    double f1 = -0.5 * log2pi - theta[2] - 0.5 * z1 * z1;
    double f2 = -0.5 * log2pi - theta[3] - 0.5 * z2 * z2;

    double g1[6] = {z1 / s1, 0.0, z1 * z1 - 1.0, 0.0, 0.0, 0.0};
    double g2[6] = {0.0, z2 / s2, 0.0, z2 * z2 - 1.0, 0.0, 0.0};

    double j1 = -softplus(-L) + f1, j2 = -softplus(L) + f2;
    double largest = std::max(j1, j2);
    loglik[t] = largest + std::log(std::exp(j1 - largest) +
                                  std::exp(j2 - largest));

    double Lpost = L + f1 - f2;
    double a1 = logistic(Lpost), a2 = logistic(-Lpost);
    filtered(t, 0) = a1;
    filtered(t, 1) = a2;

    double dpost[6];
    for (int k = 0; k < 6; k++) {
      score(t, k) = (a1 * q2 - a2 * q1) * dL[k] +
                    a1 * g1[k] + a2 * g2[k];
      dpost[k] = dL[k] + g1[k] - g2[k];
    }

    double next1 = a1 * p11 + a2 * p21;
    double next2 = a1 * p12 + a2 * p22;

    for (int k = 0; k < 6; k++) {
      double dq = (p11 - p21) * a1 * a2 * dpost[k];
      if (k == 4) dq += a1 * p11 * p12;
      if (k == 5) dq -= a2 * p22 * p21;
      dL[k] = dq / (next1 * next2);
    }

    L = std::log(next1) - std::log(next2);
  }

  return Rcpp::List::create(
    Rcpp::Named("loglik") = loglik,
    Rcpp::Named("score") = score,
    Rcpp::Named("predicted") = predicted,
    Rcpp::Named("filtered") = filtered,
    Rcpp::Named("next_predicted") =
      Rcpp::NumericVector::create(logistic(L), logistic(-L)));
}
')

observation_weights <- function(n) lambda^rev(seq_len(n) - 1L)

weighted_likelihood <- function(theta, r) {
  result <- hmm_score_cpp(r, theta)
  w <- observation_weights(length(r))
  list(loglik = sum(w * result$loglik),
       score = colSums(result$score * w))
}

negative_loglik <- function(theta, r) -weighted_likelihood(theta, r)$loglik
negative_gradient <- function(theta, r) -weighted_likelihood(theta, r)$score

check_derivatives <- function(r, theta, h = 1e-5) {
  analytical <- hmm_score_cpp(r, theta)$score
  numerical <- matrix(NA_real_, length(r), 6)
  
  for (k in seq_len(6)) {
    plus <- minus <- theta
    plus[k] <- plus[k] + h
    minus[k] <- minus[k] - h
    numerical[, k] <- (hmm_score_cpp(r, plus)$loglik -
                         hmm_score_cpp(r, minus)$loglik) / (2 * h)
  }
  
  error <- apply(abs(analytical - numerical) / (1 + abs(numerical)), 2, max)
  stopifnot(max(error) <= 1e-4)
  invisible(data.frame(Parameter = parameter_names, MaxRelativeError = error))
}

reference_filter <- function(r, theta) {
  model <- unpack_parameters(theta)
  prior <- model$initial
  ll <- numeric(length(r))
  
  for (t in seq_along(r)) {
    log_joint <- log(prior) + dnorm(r[t], model$mu, model$sigma, log = TRUE)
    m <- max(log_joint)
    ll[t] <- m + log(sum(exp(log_joint - m)))
    posterior <- exp(log_joint - ll[t])
    prior <- as.numeric(posterior %*% model$P)
  }
  
  list(loglik = ll, next_predicted = prior)
}

make_start <- function(r, i) {
  m <- mean(r)
  s <- sd(r)
  persistence <- c(0.90, 0.95, 0.97, 0.98, 0.99)[i]
  scales <- list(c(0.60, 1.40), c(0.70, 1.70), c(0.50, 1.80),
                 c(0.80, 1.30), c(0.60, 2.00))
  
  c(m + 0.05 * s, m - 0.05 * s, log(s * scales[[i]]),
    qlogis(persistence), qlogis(persistence))
}

fit_initial_hmm <- function(r) {
  stopifnot(length(r) > 100, all(is.finite(r)), sd(r) > 0)
  
  lower <- c(-Inf, -Inf, log(0.01), log(0.01), -12, -12)
  upper <- c( Inf,  Inf, log(20), log(20), 12, 12)
  
  fits <- lapply(seq_len(n_starts), function(i)
    optim(make_start(r, i), negative_loglik, negative_gradient, r = r,
          method = "L-BFGS-B", lower = lower, upper = upper,
          control = list(maxit = 1000, factr = 1e5, pgtol = 1e-7)))
  
  valid <- vapply(fits, function(x)
    x$convergence == 0 && is.finite(x$value), logical(1))
  
  stopifnot(any(valid))
  values <- vapply(fits, function(x) x$value, numeric(1))
  values[!valid] <- Inf
  best <- fits[[which.min(values)]]
  theta <- best$par
  
  # State 1 is the low-volatility regime.
  if (theta[3] > theta[4]) theta <- theta[c(2, 1, 4, 3, 6, 5)]
  names(theta) <- parameter_names
  
  result <- hmm_score_cpp(r, theta)
  model <- unpack_parameters(theta)
  stopifnot(abs(weighted_likelihood(theta, r)$loglik + best$value) < 1e-6)
  
  H <- optimHess(theta, negative_loglik, negative_gradient, r = r,
                 control = list(ndeps = rep(1e-4, 6)))
  H <- (H + t(H)) / 2
  
  information <- H / sum(observation_weights(length(r)))
  eig <- eigen(information, symmetric = TRUE, only.values = TRUE)$values
  
  bound_hits <- (is.finite(lower) & abs(theta - lower) < 1e-3) |
    (is.finite(upper) & abs(theta - upper) < 1e-3)
  
  list(theta = theta, model = model,
       weighted_loglik = -best$value,
       loglik = sum(result$loglik),
       information = information,
       information_OPG = crossprod(result$score) / length(r),
       information_eigenvalues = eig,
       information_condition = if (min(eig) > 0) max(eig) / min(eig) else Inf,
       positive_definite = all(eig > 0),
       bound_hits = bound_hits,
       occupancy = colMeans(result$filtered),
       filtered = result$filtered,
       predicted = result$predicted,
       last_filtered = result$filtered[length(r), ],
       next_predicted = result$next_predicted,
       gradient = weighted_likelihood(theta, r)$score,
       optimization = data.frame(
         Start = seq_len(n_starts),
         WeightedLogLik = vapply(fits, function(x) -x$value, numeric(1)),
         Convergence = vapply(fits, function(x) as.integer(x$convergence), integer(1))))
}

if (isTRUE(getOption("hmm.run_initial", TRUE))) {
  training <- readRDS("data/processed/training.rds")
  
  stopifnot(nrow(training) == 503L,
            min(training$Date) == as.Date("2005-01-03"),
            max(training$Date) == as.Date("2006-12-29"),
            all(diff(training$Date) > 0))
  
  r <- training$EquityLogReturnPct
  check_derivatives(r, make_start(r, 2))
  
  initial <- fit_initial_hmm(r)
  theta <- initial$theta
  check_derivatives(r, theta)
  
  compiled <- hmm_score_cpp(r, theta)
  reference <- reference_filter(r, theta)
  
  stopifnot(max(abs(compiled$loglik - reference$loglik)) < 1e-8,
            max(abs(compiled$next_predicted - reference$next_predicted)) < 1e-8,
            max(abs(rowSums(compiled$filtered) - 1)) < 1e-8,
            max(abs(rowSums(compiled$predicted) - 1)) < 1e-8)
  
  initial$version <- model_version
  initial$lambda <- lambda
  initial$N_eff <- N_eff
  initial$A_tuning <- A_tuning
  initial$score_window <- score_window
  initial$training_dates <- training$Date
  initial$training_returns <- r
  initial$training_end <- max(training$Date)
  
  initial$ready <- initial$positive_definite &&
    !any(initial$bound_hits) &&
    all(initial$occupancy > 0.02)
  
  saveRDS(initial, "output/models/initial_adaptive_hmm.rds")
  if (!initial$ready) warning("Inspect initial estimates before adaptive updating.")
}
