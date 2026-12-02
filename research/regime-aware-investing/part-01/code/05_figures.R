
library(ggplot2)
library(scales)
library(patchwork)

hmm <- new.env()
old <- options(hmm.run_initial = FALSE)
tryCatch(source("02_hmm.R", local = hmm),
         finally = options(old))

market <- readRDS("data/processed/market_clean.rds")
f <- readRDS("output/forecasts/adaptive_forecasts.rds")
a <- readRDS("output/models/adaptive_parameters.rds")
results <- readRDS("output/backtest/portfolio_results.rds")

r <- market$EquityLogReturnPct
n <- length(r)

# Constant-parameter HMM
starts <- rbind(
  c(.10, -.10, log(.5), log(1.5), qlogis(.98), qlogis(.95)),
  c(.05, -.20, log(.6), log(2),   qlogis(.99), qlogis(.90)),
  c(.15, -.05, log(.4), log(1.2), qlogis(.95), qlogis(.95)),
  c(0,   -.10, log(.7), log(2.5), qlogis(.99), qlogis(.98)),
  c(.10, -.30, log(.8), log(3),   qlogis(.97), qlogis(.85))
)

objective <- function(theta)
  -sum(hmm$hmm_score_cpp(r, theta)$loglik)

fits <- lapply(1:5, function(i)
  optim(starts[i, ], objective, method = "L-BFGS-B",
        lower = c(-Inf, -Inf, log(.01), log(.01), -12, -12),
        upper = c( Inf,  Inf, log(20), log(20), 12, 12),
        control = list(maxit = 1000, factr = 1e6)))

valid <- Filter(function(x) x$convergence == 0 &&
                  is.finite(x$value), fits)
stopifnot(length(valid) > 0)

theta <- valid[[which.min(sapply(valid, function(x) x$value))]]$par

if (theta[3] > theta[4])
  theta <- theta[c(2, 1, 4, 3, 6, 5)]

m <- hmm$unpack_parameters(theta)
fit <- hmm$hmm_score_cpp(r, theta)

# Backward smoothing
smoothed <- fit$filtered

for (i in seq.int(n - 1L, 1L)) {
  smoothed[i, ] <- fit$filtered[i, ] *
    as.numeric(m$P %*% (smoothed[i + 1L, ] / fit$predicted[i + 1L, ]))
  smoothed[i, ] <- smoothed[i, ] / sum(smoothed[i, ])
}

print(data.frame(
  Mean = m$mu,
  Volatility = m$sigma * sqrt(252),
  Persistence = diag(m$P),
  Duration = 1 / (1 - diag(m$P))
))

saveRDS(list(mu = m$mu, sigma = m$sigma, P = m$P,
             loglik = sum(fit$loglik), smoothed = smoothed),
        "output/models/full_sample_hmm.rds")

# Shared figure settings
bg <- "#F5F2EB"
blue <- "#1769AA"
orange <- "#B77938"
state_colors <- c("Low volatility" = blue,
                  "High volatility" = orange)

theme_set(theme_minimal(base_size = 12) +
            theme(
              plot.background = element_rect(fill = bg, colour = NA),
              panel.background = element_rect(fill = bg, colour = NA),
              panel.grid.minor = element_blank(),
              panel.grid.major.x = element_blank(),
              panel.grid.major.y = element_line(colour = "#DDD9D0"),
              plot.title = element_text(face = "bold", colour = "#0F172A"),
              axis.text = element_text(colour = "#334155"),
              legend.position = "bottom",
              legend.title = element_blank()
            ))

dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, height = 6)
  ggsave(file.path("output/figures", name), p,
         width = 11, height = height, dpi = 300, bg = bg)

# Figure 1: Volatility clustering
market$Volatility <- c(rep(NA_real_, 20),
                       vapply(21:n, function(i) sd(r[(i - 20):i]) * sqrt(252), numeric(1)))

p1 <- ggplot(market, aes(Date, EquityLogReturnPct)) +
  geom_line(colour = blue, linewidth = .25) +
  labs(title = "Daily equity returns", x = NULL, y = "Log return (%)")

p2 <- ggplot(market, aes(Date, Volatility)) +
  geom_line(colour = blue, linewidth = .45, na.rm = TRUE) +
  labs(title = "21-day rolling volatility", x = NULL,
       y = "Annualized volatility (%)")

save_plot(p1 / p2, "volatility_clustering.png", 7)

# Figure 2: Emissions and transition probabilities
x <- seq(-6, 6, length.out = 500)

density <- data.frame(
  Return = rep(x, 2),
  Density = c(dnorm(x, m$mu[1], m$sigma[1]),
              dnorm(x, m$mu[2], m$sigma[2])),
  Regime = rep(names(state_colors), each = length(x))
)

p1 <- ggplot(density, aes(Return, Density, colour = Regime)) +
  geom_line(linewidth = .9) +
  scale_colour_manual(values = state_colors) +
  labs(title = "Conditional return distributions", x = "Daily log return (%)")

transitions <- expand.grid(From = names(state_colors),
                           To = names(state_colors))
transitions$Probability <- as.vector(m$P)

p2 <- ggplot(transitions, aes(To, From, fill = Probability)) +
  geom_tile(colour = bg) +
  geom_text(aes(label = percent(Probability, accuracy = .01))) +
  scale_fill_gradient(low = "#FFFFFF", high = "#8EABC7",
                      limits = c(0, 1), guide = "none") +
  labs(title = "Transition probabilities", x = "Next state",
       y = "Current state")

save_plot(p1 | p2, "hmm_structure.png", 5)

# Figure 3: Retrospective regime identification
market$ProbHigh <- smoothed[, 2]

runs <- rle(market$ProbHigh > .5)
ends <- cumsum(runs$lengths)
begins <- ends - runs$lengths + 1

bands <- data.frame(
  xmin = market$Date[begins[runs$values]],
  xmax = market$Date[pmin(ends[runs$values] + 1L, n)]
)

p1 <- ggplot(market, aes(Date, EquityClose)) +
  geom_rect(data = bands,
            aes(xmin = xmin, xmax = xmax,
                ymin = min(market$EquityClose),
                ymax = max(market$EquityClose)),
            inherit.aes = FALSE, fill = orange, alpha = .2) +
  geom_line(colour = "#334155", linewidth = .5) +
  scale_y_log10() +
  labs(title = "Identified high-volatility regimes",
       x = NULL, y = "MSCI ACWI (log scale)")

p2 <- ggplot(market, aes(Date, ProbHigh)) +
  geom_area(fill = orange, alpha = .7) +
  scale_y_continuous(labels = label_percent()) +
  labs(title = "Smoothed high-volatility probability",
       x = NULL, y = "Probability")

save_plot(p1 / p2, "hmm_identified_regimes.png", 7)

# Figure 4: Adaptive parameters
parameter_plot <- function(low, high, reference, title, ylab) {
  d <- data.frame(Date = rep(a$Date, 2),
                  Value = c(low, high),
                  Regime = rep(names(state_colors), each = nrow(a)))
  
  ref <- data.frame(Regime = names(state_colors), Value = reference)
  
  ggplot(d, aes(Date, Value, colour = Regime)) +
    geom_line(linewidth = .45) +
    geom_hline(data = ref, aes(yintercept = Value),
               linetype = "dashed", colour = "#64748B") +
    facet_wrap(~Regime, scales = "free_y") +
    scale_colour_manual(values = state_colors) +
    labs(title = title, x = NULL, y = ylab) +
    theme(legend.position = "none")
}

p1 <- parameter_plot(a$MuLow * 252, a$MuHigh * 252,
                     m$mu * 252, "Conditional mean", "Annualized log mean (%)")

p2 <- parameter_plot(a$SigmaLow * sqrt(252), a$SigmaHigh * sqrt(252),
                     m$sigma * sqrt(252), "Conditional volatility", "Annualized volatility (%)")

p3 <- parameter_plot(a$P_LowLow, a$P_HighHigh,
                     diag(m$P), "Regime persistence", "Probability")

save_plot(p1 / p2 / p3, "adaptive_parameters.png", 9)

# Figure 5: Forecast probabilities and subsequent volatility
f$Bin <- cut(f$ProbHigh, breaks = seq(0, 1, .2),
             include.lowest = TRUE,
             labels = c("0–20%", "20–40%", "40–60%",
                        "60–80%", "80–100%"))

bins <- aggregate(EquityReturn ~ Bin, f,
                  function(x) sd(x) * sqrt(252) * 100)

p1 <- ggplot(f, aes(Date, ProbHigh)) +
  geom_area(fill = orange, alpha = .7) +
  geom_hline(yintercept = c(.1, .9), linetype = "dashed") +
  scale_y_continuous(labels = label_percent()) +
  labs(title = "One-step-ahead regime forecasts", x = NULL,
       y = "High-volatility probability")

p2 <- ggplot(bins, aes(Bin, EquityReturn)) +
  geom_col(fill = blue, width = .65) +
  geom_text(aes(label = sprintf("%.1f%%", EquityReturn)),
            vjust = -.4) +
  scale_y_continuous(expand = expansion(mult = c(0, .15))) +
  labs(title = "Subsequent realized equity volatility",
       x = "Forecast high-volatility probability",
       y = "Annualized volatility (%)")

save_plot(p1 / p2, "regime_forecasts.png", 7)

# Figure 6: Investment performance
labels <- c("Adaptive HMM" = "Adaptive HMM",
            "Equity buy and hold" = "MSCI ACWI",
            "Exposure matched" = "Exposure matched",
            "Static 60/40" = "60/40 portfolio",
            "Bond buy and hold" = "FTSE WGBI")

colors <- setNames(c(blue, "#252525", "#C47A30",
                     "#438678", "#969696"), labels)

wealth <- do.call(rbind, lapply(names(labels), function(name) {
  d <- results[[name]]
  data.frame(Date = c(d$SignalDate[1], d$Date),
             Wealth = c(100, 100 * d$NetWealth),
             Strategy = labels[[name]])
}))

wealth$Strategy <- factor(wealth$Strategy, levels = labels)

p <- ggplot(wealth, aes(Date, Wealth, colour = Strategy)) +
  geom_line(aes(linewidth = Strategy)) +
  geom_text(data = subset(wealth, Date == max(Date)),
            aes(label = dollar(Wealth, accuracy = 1)),
            hjust = -.15, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = colors) +
  scale_linewidth_manual(values = c(.95, rep(.6, 4)), guide = "none") +
  scale_y_log10(labels = label_dollar(accuracy = 1),
                breaks = c(50, 100, 200, 300, 500, 750, 1000)) +
  scale_x_date(date_breaks = "3 years", date_labels = "%Y",
               expand = expansion(mult = c(.01, .09))) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(title = "Cumulative portfolio performance",
       x = NULL, y = "Portfolio value (USD, log scale)")

save_plot(p, "investment_performance.png")
