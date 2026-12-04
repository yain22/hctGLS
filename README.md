<img src="man/figures/logo.svg" align="right" alt="hctGLS package logo" width="120" />

# hctGLS

[![R version](https://img.shields.io/badge/R-%3E%3D%204.2.0-276DC3?logo=r&logoColor=white)](DESCRIPTION)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

`hctGLS` estimates a treatment effect in a randomized trial by borrowing information from external controls. Code the randomized arms as `a = 1` for treatment and `a = 0` for control. The package includes a toy analysis, and the repository provides [R code to reproduce Tables 1, S3 and S4](#reproduce-the-paper-tables).

## Installation

```r
install.packages("remotes")
remotes::install_github("yain22/hctGLS", dependencies = TRUE)
```

## hctGLS implementation

Following Algorithm S1 in the supplement, fit the external control regression with inverse inclusion weights, average its predictions over the trial participants, and combine that prediction with the randomized arm estimates by generalized least squares. The allowance `B` bounds the error in the predicted control mean, in outcome units. It determines both how much the estimate borrows and how the interval accounts for bias. The [HTML manual](https://yain22.github.io/hctGLS/hctgls-implementation.html) works through these calculations in R. The [R Markdown source](docs/hctgls-implementation.Rmd) is editable.

## Toy analysis

Six randomized participants have outcomes `2, 4, 3` on control and `6, 4, 8` on treatment. Among the four synthetic external controls, those with outcomes 1 and 2 had half the inclusion probability of those with outcomes 3 and 5.

```r
library(hctGLS)

external <- external_regression(
  y = c(1, 2, 3, 5),
  inclusion_prob = c(0.25, 0.25, 0.50, 0.50)
)
trial <- trial_moments(
  y = c(2, 4, 3, 6, 4, 8),
  a = c(0, 0, 0, 1, 1, 1),
  external = external, arm_divisor = "unbiased"
)

rct  <- gls_fit(trial, method = "trial")
full <- gls_fit(trial, method = "full")
fit  <- gls_fit(trial, method = "fixed", B = 0.5)

round(c(RCT = rct$estimate, full = full$estimate, bounded = fit$estimate), 3)
#   RCT  full bounded
# 3.000 3.295   3.222
round(fixed_interval(fit)[c("lower", "upper")], 3)
# lower upper
# 0.777 5.666
```

The trial control mean is 3.000 and the weighted external mean is 2.333. Borrowing lowers the estimated control mean and increases the treatment contrast. The interval uses the estimated sampling covariance from these ten observations.

## Reproduce the paper tables

From the repository root, run this line in R or RStudio. It uses base R and the saved simulation replicates.

```r
source("reproduce_tables.R")
```

The command-line equivalent is `Rscript reproduce_tables.R`. Both write the following files to `results/tables/`.

| Paper table | Calculation | Output |
| --- | --- | --- |
| Table 1 | [Bias, RMSE, coverage and interval width](replication/simulation/recruitment_table.R) for nine estimates under five sampling settings | `table_1.csv` |
| Table S3 | [Linear and quadratic regression fits](replication/simulation/recruitment_table.R) on the same 1,000 simulated trials in setting S2 | `table_s3.csv` |
| Table S4 | [Coverage and width of paired intervals](replication/simulation/paired/paired_table.R) under unequal randomization | `table_s4.csv` |

## Run the toy example, simulations and clinical application

| Study | R script | Result |
| --- | --- | --- |
| Toy example | [toy_example.R](inst/reproduce/toy_example.R) | Trial-only, full-borrowing and bounded estimates with a bias-adjusted interval |
| Five sampling settings | [refit_recruitment.R](replication/simulation/refit_recruitment.R) | Seed-based refits for seven columns of Tables 1 and S3. The [simulation instructions](replication/simulation/README.md) describe the saved fits for the two additional bounds. |
| Unequal randomization | [strata_comparison.R](replication/simulation/paired/strata_comparison.R) | Paired GLS and adaptive-lasso fits. The [paired simulation instructions](replication/simulation/paired/README.md) give the interval calculations. |
| Continuous glucose monitoring | [reproduce.R](replication/clinical/reproduce.R) | Six-month HbA1c contrasts. The [clinical instructions](replication/clinical/README.md) identify the two study archives available through the data custodian. |

To run the toy script from the installed package in R or RStudio:

```r
source(system.file("reproduce", "toy_example.R", package = "hctGLS"))
```

## References

Li, X., Miao, W., Lu, F. and Zhou, X.-H. (2023). [Improving efficiency of inference in clinical trials with external control data](https://doi.org/10.1111/biom.13583). *Biometrics*, **79**, 394–403.

Gao, C., Yang, S., Shan, M., Ye, W., Lipkovich, I. and Faries, D. (2025). [Improving randomized controlled trial analysis via data-adaptive borrowing](https://doi.org/10.1093/biomet/asae069). *Biometrika*, **112**, asae069.

Armstrong, T. B. and Kolesár, M. (2020). [Simple and honest confidence intervals in nonparametric regression](https://doi.org/10.3982/QE1199). *Quantitative Economics*, **11**, 1–39.

For the package citation in R, use `citation("hctGLS")`.

## License and copyright

Copyright © 2026 hctGLS contributors. The original package and replication code are released under the [MIT license](LICENSE.md). The simulation directory includes the licenses for third-party code. Clinical data are subject to the custodian’s access terms.
