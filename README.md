<img src="man/figures/logo.svg" align="right" alt="hctGLS package logo" width="120" />

# hctGLS

[![R version](https://img.shields.io/badge/R-%3E%3D%204.2.0-276DC3?logo=r&logoColor=white)](DESCRIPTION)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

`hctGLS` estimates a treatment effect in a randomized trial by borrowing information from external controls. The randomized arms are coded `a = 1` for treatment and `a = 0` for control. The repository includes a toy analysis, [R code for Tables 1, S3 and S4](#run-the-toy-example-simulations-and-clinical-application), and a continuous glucose monitoring application.

## Installation

```r
install.packages("remotes")
remotes::install_github("yain22/hctGLS", dependencies = TRUE)
```

## hctGLS implementation

Following Algorithm S1 in the supplement, hctGLS fits an external control regression with inverse inclusion weights, averages its predictions over trial participants, and combines that prediction with the randomized arm estimates by generalized least squares. The analyst specifies a bound `B` on the absolute bias of the predicted control mean, in outcome units. It determines how much to borrow and how to adjust the interval. The [HTML manual](https://yain22.github.io/hctGLS/hctgls-implementation.html) works through one estimate and its interval in R. The [R Markdown source](docs/hctgls-implementation.Rmd) contains all four calculations.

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

<a name="reproduce-the-paper-tables"></a>

## Run the toy example, simulations and clinical application

To reproduce **Tables 1, S3 and S4**, [download the repository](https://github.com/yain22/hctGLS/archive/refs/heads/main.zip), unzip it and run the following line in R or RStudio from the folder containing `reproduce_tables.R`.

```r
source("reproduce_tables.R")
```

The command uses base R to calculate the tables from saved simulation replicates and writes three CSVs to `results/tables/`. From a terminal, run `Rscript reproduce_tables.R`.

| Study | R script | Results |
| --- | --- | --- |
| Toy example | [toy_example.R](inst/reproduce/toy_example.R) | RCT-only, full-borrowing and bounded GLS estimates, with a bias-adjusted interval for the bounded estimate |
| Table 1 · Five sampling settings | [recruitment_table.R](replication/simulation/recruitment_table.R) | Bias, RMSE, coverage and interval width for nine estimates. [View Table 1](replication/simulation/tests/published/table_1.csv) |
| Table S3 · Choice of regression terms | [recruitment_table.R](replication/simulation/recruitment_table.R) | Linear and quadratic fits on the same 1,000 simulated trials in S2. [View Table S3](replication/simulation/tests/published/table_s3.csv) |
| Table S4 · Unequal randomization | [paired_table.R](replication/simulation/paired/paired_table.R) | Coverage and width for four interval procedures on paired replicates. [View Table S4](replication/simulation/tests/published/table_s4.csv) |
| Table S5 and clinical forest plots | [paper_results.R](replication/clinical/paper_results.R) | The nine six-month HbA1c estimates and their intervals, and the plotted values for Figure 2 and Figure S11. [Trial estimates](replication/clinical/reference/trial_estimates.csv) · [Published trials](replication/clinical/reference/published_trials.csv) |

To refit all nine columns of Tables 1 and S3 from their simulation seeds, follow the [five-setting simulation instructions](replication/simulation/README.md). The [unequal-randomization instructions](replication/simulation/paired/README.md) give the refit commands for Table S4.

The paper used an **analytic plug-in variance** for Design-weighted Borrowing GLS and calibrated its 95% intervals to the specified bias bound. All results in the paper and supplement were obtained **without bootstrapping**. The extended clinical workflow includes a patient bootstrap solely as an optional diagnostic.

For Table S5, `Rscript replication/clinical/paper_results.R` formats the published aggregate estimates. With the two study archives, run [reproduce.R](replication/clinical/reproduce.R) with `--paper-only` to refit the nine methods using 442 trial participants and 273 external controls. The [clinical instructions](replication/clinical/README.md) give the data-access links and commands.

The installed package also includes the toy analysis. Run it in R or RStudio with the following command.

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
