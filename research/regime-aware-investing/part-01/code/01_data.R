
library(readxl)

start <- as.Date("2005-01-01")
split <- as.Date("2006-12-31")
end   <- as.Date("2026-11-25")

read_index <- function(file, column) {
  raw <- read_excel(file)
  d <- data.frame(Date = as.Date(raw$Date, tz = "UTC"),
                  Close = as.numeric(raw[[column]]))
  
  stopifnot(!anyNA(d$Date))
  d <- unique(subset(d, Date >= "2004-12-01" & Date <= end))
  d <- d[order(d$Date), ]
  
  stopifnot(nrow(d) > 0, !anyDuplicated(d$Date),
            all(is.finite(d$Close)), all(d$Close > 0))
  
  if (max(rle(d$Close)$lengths) >= 10)
    warning("Potentially stale prices: ", file)
  
  d
}

equity <- read_index("data/equity.xlsx", "Total Return (Gross, Unhedged)")
bonds  <- read_index("data/bonds.xlsx", "Total Return (Gross, Hedged)")

names(equity)[2] <- "EquityClose"
names(bonds)[2]  <- "BondClose"

# Align index levels before calculating returns.
market <- merge(equity, bonds, by = "Date")
stopifnot(nrow(market) > 1, all(diff(market$Date) > 0))

n <- nrow(market)

market$PreviousDate <- c(as.Date(NA), market$Date[-n])
market$CalendarDays <- c(NA_integer_, as.integer(diff(market$Date)))

market$EquityReturn <- c(NA_real_, market$EquityClose[-1] / market$EquityClose[-n] - 1)
market$BondReturn   <- c(NA_real_, market$BondClose[-1] / market$BondClose[-n] - 1)

market$EquityLogReturn <- c(NA_real_, diff(log(market$EquityClose)))
market$BondLogReturn   <- c(NA_real_, diff(log(market$BondClose)))

market$EquityLogReturnPct <- 100 * market$EquityLogReturn
market$BondLogReturnPct   <- 100 * market$BondLogReturn

market <- subset(market, Date >= start & Date <= end)
rownames(market) <- NULL

# Risk-free return over each holding period.
cash_file <- "data/DGS3MO.csv"

if (!file.exists(cash_file))
  download.file(paste0("https://fred.stlouisfed.org/graph/fredgraph.csv",
                       "?id=DGS3MO&cosd=2004-01-01&coed=", end),
                cash_file, mode = "wb")

raw <- read.csv(cash_file, na.strings = c(".", "", "NA"))
cash <- na.omit(data.frame(Date = as.Date(raw[[1]]), Yield = raw$DGS3MO))
cash <- cash[order(cash$Date), ]
stopifnot(nrow(cash) > 0, !anyDuplicated(cash$Date),
          all(is.finite(cash$Yield)))

idx <- findInterval(as.numeric(market$PreviousDate) - 1, as.numeric(cash$Date))
stopifnot(all(idx > 0))

market$RiskFreeYieldDate <- cash$Date[idx]
market$RiskFreeYield     <- cash$Yield[idx]
market$RiskFreeYieldAge  <- as.integer(market$PreviousDate - market$RiskFreeYieldDate)
market$RiskFreeReturn    <- market$RiskFreeYield / 100 * market$CalendarDays / 365

market$EquityExcessReturn <- market$EquityReturn - market$RiskFreeReturn
market$BondExcessReturn   <- market$BondReturn - market$RiskFreeReturn
market$Period <- ifelse(market$Date <= split, "Training", "OOS")

training <- subset(market, Period == "Training")
oos      <- subset(market, Period == "OOS")

stopifnot(!anyNA(market), all(market$RiskFreeYieldAge <= 10),
          all(market$RiskFreeYieldAge > 0),
          all(is.finite(market$EquityReturn)),
          all(is.finite(market$BondReturn)),
          nrow(training) > 0, nrow(oos) > 0)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

saveRDS(market, "data/processed/market_clean.rds")
saveRDS(training, "data/processed/training.rds")
saveRDS(oos, "data/processed/oos.rds")
