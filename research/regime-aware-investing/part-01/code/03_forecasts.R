
hmm <- new.env()
old_options <- options(hmm.run_initial = FALSE)

tryCatch(
  source("02_hmm.R", local = hmm),
  finally = options(old_options)
)

dir.create("output/forecasts", recursive = TRUE, showWarnings = FALSE)

training <- readRDS("data/processed/training.rds")
oos <- readRDS("data/processed/oos.rds")
initial <- readRDS("output/models/initial_adaptive_hmm.rds")

stopifnot(initial$ready,
          identical(initial$version, hmm$model_version),
          identical(initial$training_dates, training$Date),
          identical(initial$training_returns, training$EquityLogReturnPct),
          max(training$Date) < min(oos$Date),
          nrow(oos) == 5007L)

lambda <- initial$lambda
N_eff <- initial$N_eff
A_tuning <- initial$A_tuning
score_window <- initial$score_window

theta <- initial$theta
I <- initial$information
prob <- initial$next_predicted

n_train <- nrow(training)
n_oos <- nrow(oos)
r <- c(training$EquityLogReturnPct, oos$EquityLogReturnPct)

forecasts <- data.frame(
  SignalDate = oos$PreviousDate, Date = oos$Date,
  ProbLow = NA_real_, ProbHigh = NA_real_,
  MuLow = NA_real_, MuHigh = NA_real_,
  SigmaLow = NA_real_, SigmaHigh = NA_real_,
  P_LowLow = NA_real_, P_HighHigh = NA_real_,
  ExpectedLogReturn_pct = NA_real_,
  ExpectedVolatility_pct = NA_real_,
  PredictedRegime = NA_integer_, Confidence = NA_real_,
  PredictiveLogLik = NA_real_, PIT = NA_real_,
  EquityReturn = oos$EquityReturn,
  BondReturn = oos$BondReturn,
  RiskFreeReturn = oos$RiskFreeReturn
)

updates <- data.frame(
  Date = oos$Date,
  MuLow = NA_real_, MuHigh = NA_real_,
  SigmaLow = NA_real_, SigmaHigh = NA_real_,
  P_LowLow = NA_real_, P_HighHigh = NA_real_,
  FilteredHigh = NA_real_, PredictedHigh = NA_real_,
  ScoreNorm = NA_real_, StepNorm = NA_real_,
  InformationMinEigenvalue = NA_real_,
  InformationCondition = NA_real_,
  VolatilityRatio = NA_real_, LabelsReversed = NA,
  StepScale = NA_real_
)

validate_parameters <- function(theta) {
  stopifnot(all(is.finite(theta)))
  m <- hmm$unpack_parameters(theta)
  
  stopifnot(all(is.finite(m$mu)),
            all(is.finite(m$sigma)), all(m$sigma > 0),
            all(is.finite(m$variance)),
            all(is.finite(m$P)), all(m$P > 0), all(m$P < 1),
            all(is.finite(m$initial)), all(m$initial > 0),
            max(abs(rowSums(m$P) - 1)) < 1e-10)
  m
}

validate_probabilities <- function(p) {
  stopifnot(length(p) == 2, all(is.finite(p)),
            all(p >= 0), abs(sum(p) - 1) < 1e-8)
}

adaptive_update <- function(history, theta, I) {
  t <- length(history)
  old <- hmm$hmm_score_cpp(history, theta)
  
  stopifnot(all(is.finite(old$score)),
            all(is.finite(old$loglik)))
  
  # Weighted historical score (Nystrup et al., 2017).
  idx <- seq.int(max(1L, t - score_window + 1L), t)
  w <- lambda^(t - idx)
  g <- colSums(old$score[idx, , drop = FALSE] * w)
  s <- old$score[t, ]
  
  # Recursive information update.
  I_new <- I + (tcrossprod(s) - I) / t
  I_new <- (I_new + t(I_new)) / 2
  
  eig <- eigen(I_new, symmetric = TRUE, only.values = TRUE)$values
  stopifnot(all(is.finite(eig)), min(eig) > 0)
  
  condition <- max(eig) / min(eig)
  stopifnot(is.finite(condition), rcond(I_new) >= 1e-12)
  
  direction <- as.numeric(A_tuning / min(t, N_eff) * solve(I_new, g))
  validate_parameters(theta + direction)
  
  ll_old <- sum(w * old$loglik[idx])
  slope <- sum(g * direction)
  stopifnot(is.finite(slope), slope >= 0)
  
  # Armijo backtracking line search.
  for (j in 0:20) {
    alpha <- 0.5^j
    candidate <- theta + alpha * direction
    
    trial <- tryCatch({
      model <- validate_parameters(candidate)
      fit <- hmm$hmm_score_cpp(history, candidate)
      list(model = model, fit = fit, loglik = sum(w * fit$loglik[idx]))
    }, error = function(e) NULL)
    
    if (!is.null(trial) &&
        is.finite(trial$loglik) &&
        all(is.finite(trial$fit$filtered)) &&
        all(is.finite(trial$fit$score)) &&
        trial$loglik >= ll_old + 1e-4 * alpha * slope - 1e-10) {
      
      validate_probabilities(trial$fit$next_predicted)
      
      return(list(
        theta = candidate,
        information = I_new,
        model = trial$model,
        filtered = trial$fit$filtered[t, ],
        predicted = trial$fit$next_predicted,
        predictive_loglik = old$loglik[t],
        predictive_prob = old$predicted[t, ],
        score_norm = sqrt(sum(g^2)),
        step_norm = sqrt(sum((alpha * direction)^2)),
        step_scale = alpha,
        min_eigenvalue = min(eig),
        condition = condition
      ))
    }
  }
  
  stop("No acceptable adaptive parameter step.")
}

for (i in seq_len(n_oos)) {
  t <- n_train + i
  
  # Forecast before observing the current return.
  model <- validate_parameters(theta)
  validate_probabilities(prob)
  
  ord <- order(model$sigma)
  low <- ord[1]
  high <- ord[2]
  
  forecasts$ProbLow[i] <- prob[low]
  forecasts$ProbHigh[i] <- prob[high]
  forecasts$MuLow[i] <- model$mu[low]
  forecasts$MuHigh[i] <- model$mu[high]
  forecasts$SigmaLow[i] <- model$sigma[low]
  forecasts$SigmaHigh[i] <- model$sigma[high]
  forecasts$P_LowLow[i] <- model$P[low, low]
  forecasts$P_HighHigh[i] <- model$P[high, high]
  
  expected_mean <- sum(prob * model$mu)
  expected_variance <- sum(prob * (model$sigma^2 + model$mu^2)) -
    expected_mean^2
  
  forecasts$ExpectedLogReturn_pct[i] <- expected_mean
  forecasts$ExpectedVolatility_pct[i] <- sqrt(max(expected_variance, 0))
  forecasts$PredictedRegime[i] <- if (prob[high] > prob[low]) 2L else 1L
  forecasts$Confidence[i] <- max(prob)
  forecasts$PIT[i] <- sum(prob * pnorm(r[t], model$mu, model$sigma))
  
  # Update using observations through the current date only.
  result <- adaptive_update(r[seq_len(t)], theta, I)
  
  stopifnot(max(abs(result$predictive_prob - prob)) < 1e-8)
  forecasts$PredictiveLogLik[i] <- result$predictive_loglik
  
  theta <- result$theta
  I <- result$information
  prob <- result$predicted
  
  model <- result$model
  ord <- order(model$sigma)
  low <- ord[1]
  high <- ord[2]
  
  updates$MuLow[i] <- model$mu[low]
  updates$MuHigh[i] <- model$mu[high]
  updates$SigmaLow[i] <- model$sigma[low]
  updates$SigmaHigh[i] <- model$sigma[high]
  updates$P_LowLow[i] <- model$P[low, low]
  updates$P_HighHigh[i] <- model$P[high, high]
  updates$FilteredHigh[i] <- result$filtered[high]
  updates$PredictedHigh[i] <- result$predicted[high]
  updates$ScoreNorm[i] <- result$score_norm
  updates$StepNorm[i] <- result$step_norm
  updates$StepScale[i] <- result$step_scale
  updates$InformationMinEigenvalue[i] <- result$min_eigenvalue
  updates$InformationCondition[i] <- result$condition
  updates$VolatilityRatio[i] <- model$sigma[high] / model$sigma[low]
  updates$LabelsReversed[i] <- high == 1L
}

stopifnot(all(forecasts$SignalDate < forecasts$Date),
          identical(forecasts$Date, oos$Date),
          identical(forecasts$EquityReturn, oos$EquityReturn),
          identical(forecasts$BondReturn, oos$BondReturn),
          max(abs(forecasts$ProbLow + forecasts$ProbHigh - 1)) < 1e-8,
          all(forecasts$SigmaLow <= forecasts$SigmaHigh),
          all(forecasts$ExpectedVolatility_pct > 0),
          all(is.finite(forecasts$PredictiveLogLik)),
          !anyNA(forecasts), !anyNA(updates),
          max(abs(forecasts$ProbHigh[-1] -
                    updates$PredictedHigh[-n_oos])) < 1e-8)

saveRDS(forecasts, "output/forecasts/adaptive_forecasts.rds")
saveRDS(updates, "output/models/adaptive_parameters.rds")

saveRDS(
  list(theta = theta, information = I, next_predicted = prob,
       last_date = max(oos$Date), lambda = lambda,
       N_eff = N_eff, A_tuning = A_tuning),
  "output/models/final_adaptive_hmm.rds"
)
