# Adaptive Hidden Markov Models

Implementation accompanying *Regime-Aware Investing — Part I*.

The analysis applies an adaptive two-state Gaussian Hidden Markov Model to global equity returns and uses one-step-ahead regime forecasts to allocate between equities and government bonds.

## Scripts

| Script | Description |
|---|---|
| `01_data.R` | Data preparation |
| `02_hmm.R` | HMM estimation and initialization |
| `03_forecasts.R` | Adaptive estimation and forecasting |
| `04_backtest.R` | Portfolio allocation and performance evaluation |
| `05_figures.R` | Full-sample HMM and research figures |

## Requirements

R 4.4.2 with the following packages:

- readxl
- Rcpp
- ggplot2
- scales
- patchwork

A working C++ compiler is required for Rcpp.

## Data

The analysis uses daily gross total return indices in USD:

- MSCI ACWI (unhedged)
- FTSE WGBI (USD hedged)

The underlying financial data are proprietary and are not redistributed. The three-month US Treasury yield (DGS3MO) is obtained from FRED.

## Reproduction

Copy the scripts into a separate local working directory. Place the index files in its `data/` subdirectory as `equity.xlsx` and `bonds.xlsx`, using the original FactSet column names.

Run the five scripts sequentially from that working directory.

## Methodological notes

The model is initialized using observations from 2005–2006 and updated sequentially from 2007 onwards.

The allocation threshold is selected retrospectively. The backtest assumes execution at the closing levels used to generate the forecasts. Results should therefore be interpreted as exploratory historical evidence.

## Reference

Nystrup, P., Madsen, H., & Lindström, E. (2017). Long Memory of Financial Time Series and Hidden Markov Models with Time-Varying Parameters. *Journal of Forecasting*, 36(8), 989–1002.