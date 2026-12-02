
confidence_threshold <- getOption("backtest.threshold", 0.90)
transaction_cost_bps <- getOption("backtest.cost_bps", 5)
annualization <- 252

forecasts <- readRDS("output/forecasts/adaptive_forecasts.rds")
oos <- readRDS("data/processed/oos.rds")

n <- nrow(forecasts)
dates <- forecasts$Date
r_equity <- forecasts$EquityReturn
r_bond <- forecasts$BondReturn
r_rf <- forecasts$RiskFreeReturn

years <- as.numeric(max(dates) - forecasts$SignalDate[1]) / 365.25

stopifnot(n == 5007L,
          identical(dates, oos$Date),
          identical(forecasts$SignalDate, oos$PreviousDate),
          identical(r_equity, oos$EquityReturn),
          identical(r_bond, oos$BondReturn),
          identical(r_rf, oos$RiskFreeReturn),
          all(forecasts$SignalDate < dates),
          all(diff(dates) > 0),
          max(abs(forecasts$ProbLow + forecasts$ProbHigh - 1)) < 1e-8,
          !anyNA(forecasts))

# Forecasts and subsequent returns are already aligned.
regime_weights <- function(threshold) {
  w <- numeric(n)
  position <- 1
  
  for (i in seq_len(n)) {
    if (forecasts$ProbHigh[i] > threshold) {
      position <- 0
    } else if (forecasts$ProbLow[i] > threshold) {
      position <- 1
    }
    w[i] <- position
  }
  w
}

hmm_weights <- regime_weights(confidence_threshold)
average_equity <- mean(hmm_weights)

weights <- list(
  "Adaptive HMM" = hmm_weights,
  "Equity buy and hold" = rep(1, n),
  "Bond buy and hold" = rep(0, n),
  "Static 60/40" = rep(0.60, n),
  "Exposure matched" = rep(average_equity, n)
)

simulate_portfolio <- function(w, cost_rate = 0) {
  gross <- w * r_equity + (1 - w) * r_bond
  end_weight <- w * (1 + r_equity) / (1 + gross)
  
  pretrade <- c(w[1], head(end_weight, -1))
  turnover <- abs(w - pretrade)
  cost <- cost_rate * turnover
  net <- (1 - cost) * (1 + gross) - 1
  
  stopifnot(all(gross > -1), all(net > -1),
            all(turnover >= 0), all(turnover <= 1 + 1e-10),
            all(end_weight >= -1e-10), all(end_weight <= 1 + 1e-10))
  
  data.frame(
    SignalDate = forecasts$SignalDate, Date = dates,
    EquityWeight = w, BondWeight = 1 - w,
    PretradeEquityWeight = pretrade, EndEquityWeight = end_weight,
    Turnover = turnover, TransactionCost = cost,
    GrossReturn = gross, NetReturn = net,
    GrossWealth = cumprod(1 + gross),
    NetWealth = cumprod(1 + net)
  )
}

results <- lapply(weights, simulate_portfolio,
                  cost_rate = transaction_cost_bps / 10000)

switch_idx <- which(diff(hmm_weights) != 0) + 1L
to_bonds <- switch_idx[hmm_weights[switch_idx] == 0]
to_equity <- switch_idx[hmm_weights[switch_idx] == 1]

stopifnot(all(forecasts$ProbHigh[to_bonds] > confidence_threshold),
          all(forecasts$ProbLow[to_equity] > confidence_threshold),
          sum(results[["Equity buy and hold"]]$Turnover) == 0,
          sum(results[["Bond buy and hold"]]$Turnover) == 0)

drawdown <- function(wealth) wealth / cummax(c(1, wealth))[-1] - 1

performance_metrics <- function(r) {
  wealth <- cumprod(1 + r)
  excess <- r - r_rf
  cagr <- tail(wealth, 1)^(1 / years) - 1
  max_dd <- min(drawdown(wealth))
  
  c(CAGR_pct = 100 * cagr,
    ArithmeticReturn_pct = 100 * mean(r) * annualization,
    Volatility_pct = 100 * sd(r) * sqrt(annualization),
    Sharpe = mean(excess) / sd(excess) * sqrt(annualization),
    Sortino = mean(excess) / sqrt(mean(pmin(excess, 0)^2)) * sqrt(annualization),
    MaxDrawdown_pct = 100 * max_dd,
    Calmar = if (max_dd < 0) cagr / abs(max_dd) else NA_real_,
    TerminalWealth = tail(wealth, 1))
}

make_performance_table <- function(results, net = TRUE) {
  do.call(rbind, lapply(names(results), function(name) {
    d <- results[[name]]
    r <- if (net) d$NetReturn else d$GrossReturn
    
    data.frame(
      Strategy = name,
      as.list(performance_metrics(r)),
      AverageEquity_pct = 100 * mean(d$EquityWeight),
      AnnualTurnover_pct = 100 * sum(d$Turnover) / years,
      row.names = NULL
    )
  }))
}

gross_performance <- make_performance_table(results, net = FALSE)
net_performance <- make_performance_table(results)

metrics <- c("CAGR_pct", "Volatility_pct", "Sharpe",
             "MaxDrawdown_pct", "Calmar", "AverageEquity_pct")

comparison <- data.frame(
  Metric = c("CAGR (%)", "Volatility (%)", "Sharpe",
             "Maximum drawdown (%)", "Calmar", "Average equity exposure (%)"),
  Adaptive_HMM = as.numeric(net_performance[1, metrics]),
  Exposure_Matched = as.numeric(net_performance[5, metrics])
)

comparison$Difference <- comparison$Adaptive_HMM - comparison$Exposure_Matched

cost_sensitivity <- do.call(rbind, lapply(c(0, 10, 25, 50), function(bps) {
  scenario <- lapply(weights, simulate_portfolio, cost_rate = bps / 10000)
  perf <- make_performance_table(scenario)
  perf <- perf[perf$Strategy %in% c("Adaptive HMM", "Exposure matched"), ]
  
  data.frame(Cost_bps = bps,
             perf[, c("Strategy", "CAGR_pct", "Volatility_pct",
                      "Sharpe", "MaxDrawdown_pct", "AnnualTurnover_pct")])
}))

threshold_sensitivity <- do.call(rbind, lapply(c(0.95, 0.90, 0.85, 0.75, 0.50),
                                               function(threshold) {
                                                 w <- regime_weights(threshold)
                                                 d <- simulate_portfolio(w, cost_rate = 0.001)
                                                 m <- performance_metrics(d$NetReturn)
                                                 
                                                 data.frame(Threshold = threshold,
                                                            CAGR_pct = unname(m["CAGR_pct"]),
                                                            Sharpe = unname(m["Sharpe"]),
                                                            Switches = sum(abs(diff(w))))
                                               }))

dir.create("output/backtest", recursive = TRUE, showWarnings = FALSE)

saveRDS(results, "output/backtest/portfolio_results.rds")

saveRDS(list(
  confidence_threshold = confidence_threshold,
  transaction_cost_bps = transaction_cost_bps,
  average_equity = average_equity,
  gross_performance = gross_performance,
  net_performance = net_performance,
  comparison = comparison,
  cost_sensitivity = cost_sensitivity
), "output/backtest/backtest_summary.rds")

saveRDS(threshold_sensitivity, "output/backtest/threshold_sensitivity.rds")
