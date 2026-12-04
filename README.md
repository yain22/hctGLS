<img src="man/figures/logo.svg" align="right" alt="hctGLS package logo" width="115" />

# hctGLS

[![R package version 0.1.1](man/figures/r-package.svg)](DESCRIPTION)
[![R-CMD-check](https://github.com/yain22/hctGLS/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/yain22/hctGLS/actions/workflows/R-CMD-check.yaml)
[![MIT license](man/figures/license.svg)](LICENSE.md)

Estimate a treatment effect in a hybrid randomized trial using a regression summary from external controls. The randomized trial supplies both treatment arms and defines the target population. The external regression supplies an additional estimate of the control mean after averaging its predictions over trial participants. The package combines these summaries using their joint covariance and lets the analyst specify how far the transported mean may differ from the trial control mean.

## Reproduce the simulation tables

Run this command from the repository root.

```sh
Rscript reproduce_tables.R
```

The script uses base R and the saved simulated trials. It writes three CSV files to `results/tables/`.

| File | Paper table |
| --- | --- |
| `table_1.csv` | Bias, RMSE, coverage and interval width across five sampling settings |
| `table_s3.csv` | Sensitivity to linear or quadratic adjustment in S2 |
| `table_s4.csv` | Coverage and width of four intervals under unequal randomization |

The [HTML implementation guide](https://yain22.github.io/hctGLS/hctgls-implementation.html) works through the estimator and interval calculations. [R Markdown source](docs/hctgls-implementation.Rmd).

## Installation

From R 4.2 or later, install the package from GitHub.

~~~r
install.packages("remotes")
remotes::install_github("yain22/hctGLS")
~~~

Installation includes the `gmp` dependency. The solver uses rational arithmetic when ordinary floating-point calculations cannot reliably distinguish a small source discrepancy or resolve the covariance.

## How the estimator works

| Function | What it computes |
| --- | --- |
| `external_regression()` | Fits the control regression with inverse inclusion weights and returns its coefficients and their sampling covariance. |
| `trial_moments()` | Averages the fitted external predictions over trial participants and stacks that estimate with the arm-specific trial summaries. |
| `gls_fit()` | Estimates the trial treatment contrast by generalized least squares or a data-adaptive borrowing rule. |
| `fixed_interval()` | Calibrates a two-sided interval for a fixed linear rule over a prespecified range of discrepancies. |

The [implementation guide](docs/implementation.md) follows the same quantities from the control regression to the treatment contrast.

If outcomes or covariates share a large offset relative to the differences of interest, subtract a common reference value from the original observations before fitting the external regression or forming trial summaries. Use the same reference and units in both sources. The external coefficients and their covariance must correspond to that centred regression. Once rounding has erased a difference from a supplied summary, subsequent centring cannot recover it.

## Toy analysis

The concurrent controls have mean 3 and the treated participants have mean 6. External controls with outcomes 1 and 2 were half as likely to be sampled as those with outcomes 3 and 5. Inverse inclusion weighting gives an external mean of 2.33. The amount by which this estimate moves the trial contrast depends on its precision and on the allowance for disagreement.

~~~r
library(hctGLS)

external <- external_regression(
    y = c(1, 2, 3, 5),
    inclusion_prob = c(0.25, 0.25, 0.50, 0.50)
)
stack <- trial_moments(
    y = c(2, 4, 3, 6, 4, 8),
    a = c(0, 0, 0, 1, 1, 1),
    external = external,
    arm_divisor = "unbiased"
)
fit <- gls_fit(stack, method = "fixed", B = 0.5)
fit$estimate
fixed_interval(fit, B = 0.5)
~~~

The trial-only estimate is 3.000. Full borrowing moves it to 3.295. Allowing a gap of 0.5 gives 3.222, with a working 95% interval of [0.777, 5.666].

Both allowances are in outcome units. In `gls_fit()`, `B` determines the external weight. In `fixed_interval()`, `B` specifies the range of true gaps protected by the interval under the Gaussian model with known covariance. The example estimates its covariance from data, so its interval is a working interval. The randomized arms also support a trial-only estimate.

## Run the example, simulations and clinical analysis

| Analysis | Entry point | Data |
| --- | --- | --- |
| Toy example | `Rscript inst/reproduce/toy_example.R` | Six illustrative trial observations and four external controls defined in the script. |
| Simulation refits and additional studies | [Five sampling settings](replication/simulation/README.md) and [unequal randomization](replication/simulation/paired/README.md) | Synthetic data generated from fixed seeds. |
| Continuous glucose monitoring | [Clinical instructions](replication/clinical/README.md) | Obtain the trial and registry files from the study custodian, then supply the two archives to the analysis script. |

To run the toy analysis from an installed package, use `source(system.file("reproduce", "toy_example.R", package = "hctGLS"))`. The full replication scripts are in the repository checkout. For questions or reproducibility reports, [open an issue](https://github.com/yain22/hctGLS/issues).

## References

Li, X., Miao, W., Lu, F. and Zhou, X.-H. (2023). Improving efficiency of inference in clinical trials with external control data. *Biometrics*. [DOI](https://doi.org/10.1111/biom.13583)

Gao, C., Yang, S., Shan, M., Ye, W., Lipkovich, I. and Faries, D. (2025). Improving randomized controlled trial analysis via data-adaptive borrowing. *Biometrika*. [DOI](https://doi.org/10.1093/biomet/asae069)

Armstrong, T. B. and Kolesár, M. (2020). Simple and honest confidence intervals in nonparametric regression. *Quantitative Economics*. [DOI](https://doi.org/10.3982/QE1199)

## License

The original package and replication code use the [MIT license](LICENSE.md). The simulation directory identifies third-party code and preserves its notices. Clinical data access and use are governed by the study custodian.
