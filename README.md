<img src="man/figures/logo.svg" align="right" alt="hctGLS logo showing the control outcome projected onto the regression space" width="120" />

# hctGLS

[![R version](https://img.shields.io/badge/R-%3E%3D%204.2.0-276DC3?logo=r&logoColor=white)](DESCRIPTION)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

`hctGLS` estimates a treatment effect in a randomized trial by borrowing information from external controls. Use the R package to fit the estimators to your own data, or run the replication scripts to recover the results in the paper.

## Contents

| | Section | What you can do |
| ---: | --- | --- |
| 1 | [Interactive materials](#interactive-materials) | Explore the randomized trial benchmarks and borrowing methods, or compare all eleven fits side by side. |
| 2 | [Method and R manual](#method-and-r-manual) | Fit fixed-bound GLS or test-and-pool GLS and calculate the interval for that borrowing rule. |
| 3 | [Repository map](#repository-map) | Find the R functions, editable manuals and replication scripts. |
| 4 | [Installation](#installation) | Install the package and its comparator dependencies. |
| 5 | [Reproduce the simulation tables](#reproduce-the-simulation-tables) | Rebuild Tables 1, S3 and S4 with one R command. |
| 6 | [Worked GLS example](#worked-gls-example) | Calculate a treatment effect and interval using six trial participants and four external controls. |
| 7 | [Comparator methods](#comparator-methods) | Fit AIPW, ACW and adaptive lasso to the same data. |
| 8 | [Clinical application](#clinical-application) | Reproduce Table S5 and the values plotted in Figures 2 and S12. |
| 9 | [References and license](#references-and-license) | Find the method references, package citation and reuse terms. |

## Interactive materials

| Manual | What you can explore | R Markdown |
| --- | --- | --- |
| [RCT-only ANOVA and ANCOVA](https://yain22.github.io/hctGLS/hctgls-rct.html) | [Compare the unadjusted and baseline-adjusted estimates](https://yain22.github.io/hctGLS/hctgls-rct.html#rct-explorer) and their 95% confidence intervals using the same randomized participants. | [RCT-only source](docs/hctgls-rct.Rmd) |
| [Design-weighted Borrowing GLS (Fixed B)](https://yain22.github.io/hctGLS/hctgls-implementation.html) | Follow Algorithm S1. [Choose the trial profiles](https://yain22.github.io/hctGLS/hctgls-implementation.html#prediction-explorer) and [vary the bias bound](https://yain22.github.io/hctGLS/hctgls-implementation.html#borrowing-curve-explorer) to see how the treatment estimate changes. | [Fixed-bound source](docs/hctgls-implementation.Rmd) |
| [Design-weighted Borrowing GLS — Test-and-pool (TAP)](https://yain22.github.io/hctGLS/hctgls-tap.html) | Follow Algorithm S2. [Change the external outcomes and first-stage level](https://yain22.github.io/hctGLS/hctgls-tap.html#tap-explorer), then compare the selected estimate and its selection-adjusted interval. | [TAP source](docs/hctgls-tap.Rmd) |
| [AIPW, ACW and adaptive lasso](https://yain22.github.io/hctGLS/hctgls-comparators.html) | [Shift the external outcomes](https://yain22.github.io/hctGLS/hctgls-comparators.html#method-explorer). Compare the three estimates and intervals, and see how many external residuals adaptive lasso selects. | [Comparator source](docs/hctgls-comparators.Rmd) |
| [Comparison of all methods](https://yain22.github.io/hctGLS/hctgls-comparators.html#all-methods) | [Compare the eleven point estimates and 95% confidence intervals in Figure S6](https://yain22.github.io/hctGLS/hctgls-comparators.html#point-estimates-95-ci) or [read the results table](replication/simulation/README.md#point-estimates-and-95-intervals-for-one-trial-figure-s6). Vary the external outcomes in the worked cohort to compare estimates and 95% intervals. | [Comparison source](docs/hctgls-comparators.Rmd) |

<a name="hctgls-implementation"></a>

## Method and R manual

Algorithm S1 fits a regression to external controls using inverse inclusion weights, averages its predictions over trial participants, and combines that prediction with the randomized arm estimates by generalized least squares (GLS). The analyst specifies `B`, a bound on the absolute bias of the predicted control mean, in outcome units. It determines how much to borrow and how to calibrate the interval using the analytic plug-in covariance.

Algorithm S2 uses the same design-weighted prediction and joint covariance. It tests whether the adjusted control gap is zero. The simulations and CGM analysis use a two-sided 50% first-stage significance level. TAP uses full borrowing on nonrejection and RCT-only GLS on rejection. Its 95% interval accounts for the choice across possible true control gaps. [Work through Algorithm S2](https://yain22.github.io/hctGLS/hctgls-tap.html#test-and-pool)

The GLS manual starts with six participant records and follows the five steps of Algorithm S1 through the estimate and its bias-calibrated interval. [Participant data structure](https://yain22.github.io/hctGLS/hctgls-implementation.html#data-structure) · [Work through Algorithm S1](https://yain22.github.io/hctGLS/hctgls-implementation.html#implementation-steps) · [Editable R Markdown](docs/hctgls-implementation.Rmd)

The comparator manual fits AIPW, ACW and adaptive lasso to a common synthetic cohort. Use its interactive example to see how each method uses the external controls, then compare its estimate and interval with the GLS fits on the same data. [Explore the three comparators](https://yain22.github.io/hctGLS/hctgls-comparators.html#method-explorer) · [Compare all eleven fits](https://yain22.github.io/hctGLS/hctgls-comparators.html#all-methods) · [Editable R Markdown](docs/hctgls-comparators.Rmd)

## Repository map

| Location | Contents |
| --- | --- |
| [R/](R/) | Estimator functions, including the GLS fits and the three comparators. |
| [man/](man/) | Function arguments, return values and examples available through R help. |
| [docs/](docs/) | The RCT-only, borrowing GLS and comparator manuals, with their editable R Markdown sources. |
| [inst/reproduce/](inst/reproduce/) | The worked GLS example installed with the package. |
| [reproduce_tables.R](reproduce_tables.R) | The single command that reconstructs Tables 1, S3 and S4. |
| [replication/worked_examples.R](replication/worked_examples.R) | Prints the six records in Table S2 and the weighted means, coverage probabilities and borrowing calculations used in Figures S1, S2, S4 and S5. |
| [replication/illustrations.R](replication/illustrations.R) | Draws three method diagrams and the eleven estimates with 95% intervals in Figure S6. Run `Rscript replication/illustrations.R results/illustrations` from the repository root. |
| [replication/simulation/](replication/simulation/) | Saved simulation replicates and scripts to refit the methods from their seeds. |
| [replication/clinical/](replication/clinical/) | Reported trial estimates, published trial comparisons and clinical refit instructions. |

## Installation

Use R 4.2 or later. Installing with `dependencies = TRUE` includes the packages needed for the comparator example below.

```r
install.packages("remotes")
remotes::install_github("yain22/hctGLS", dependencies = TRUE)
```

<a name="reproduce-the-paper-tables"></a>
<a name="run-the-toy-example-simulations-and-clinical-application"></a>

## Reproduce the simulation tables

[Download the repository](https://github.com/yain22/hctGLS/archive/refs/heads/main.zip), unzip it, and open R in the folder containing `reproduce_tables.R`. This command uses only base R and the saved simulation replicates.

```r
source("reproduce_tables.R")
```

The three CSV files appear in `results/tables/`. From a terminal, the equivalent command is `Rscript reproduce_tables.R`. Each setting uses 1,000 replicates with 300 treated participants, 150 concurrent controls and 1,000 external controls. Tables 1 and S3 use ten independently generated, prognostic baseline covariates and a true treatment effect of zero. Table S4 uses a three-stratum model with a true effect of 0.25.

| Manuscript table | What it compares | Reported values |
| --- | --- | --- |
| Table 1 | Bias, RMSE, coverage and interval width for ten estimates under five sampling settings | [Table 1 CSV](replication/simulation/tests/published/table_1.csv) |
| Table S3 | Linear and quadratic regression terms on the same 1,000 simulated trials in setting S2 | [Table S3 CSV](replication/simulation/tests/published/table_s3.csv) |
| Table S4 | Coverage and width for six interval procedures under unequal randomization | [Table S4 CSV](replication/simulation/tests/published/table_s4.csv) |

Figure S6 shows the point estimate and 95% confidence interval for every method on the first S0 trial. Table 1 reports RCT-only ANOVA and ANCOVA with HC2 intervals. Figure S6 also includes RCT-only GLS as the no-borrowing limit of design-weighted GLS. Fixed-bound GLS and TAP use their joint sampling covariance. [View the eleven estimates and intervals](replication/simulation/README.md#point-estimates-and-95-intervals-for-one-trial-figure-s6). [Download the full-precision CSV](replication/simulation/reference/method_intervals.csv).

The TAP comparison uses a 50% first-stage significance level and a 95% treatment-effect interval. Of the eight levels examined on the Table 1 trials, 50% gave the smallest maximum absolute departure from 95% coverage across S0–S4. Figure S7 plots coverage against the first-stage significance level for S0–S4. The sensitivity results also give RMSE and the percentage of trials that borrow at each of the eight levels. The validation script repeats the calculation on 5,000 fresh trials per setting with the first-stage level fixed at 50%. [Figure S7 (PDF)](docs/tap-screen-coverage.pdf) · [Results by level](replication/simulation/reference/tap_screen_sensitivity.csv) · [First-stage sensitivity analysis in R](replication/simulation/tap_screen_sensitivity.R) · [Independent validation in R](replication/simulation/validate_tap_screen.R) · [Independent validation results](replication/simulation/reference/tap_screen_validation.csv)

To refit the methods from their simulation seeds, use the [instructions for Tables 1 and S3](replication/simulation/README.md) or the [instructions for Table S4](replication/simulation/paired/README.md). Run `Rscript replication/worked_examples.R` from the repository root to print the worked calculations. The illustrations command in the repository map writes `sampling_structure.pdf`, `recruitment_discrepancy.pdf`, `gls_borrowing.pdf` and `borrowing_methods.pdf` to `results/illustrations/`.

<a name="toy-analysis"></a>

## Worked GLS example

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

To fit TAP on the same weighted data, run `tap <- test_and_pool(trial, test_level = 0.50)`. Inspect `tap$p_value` and `tap$pooled` for the decision, and `tap$lower` and `tap$upper` for its selection-adjusted interval. The variance at a specified true control gap `delta` is `tap_variance(tap, delta)`. [TAP calculation and worked R example](https://yain22.github.io/hctGLS/hctgls-tap.html#test-and-pool)

The trial control mean is 3.000 and the weighted external mean is 2.333. Borrowing lowers the estimated control mean and increases the treatment contrast. The interval uses the estimated sampling covariance from these ten observations.

For the unweighted full GLS benchmark, omit `inclusion_prob` in `external_regression()`, pass the resulting fit to `trial_moments()`, and call `gls_fit()` with `method = "full"`.

The complete [example script](inst/reproduce/toy_example.R) is also available in an installed package. Run `source(system.file("reproduce", "toy_example.R", package = "hctGLS"))` in R.

<a name="fit-the-comparator-methods-to-your-data"></a>

## Comparator methods

Version 0.2.0 provides the three comparators used in Tables 1, S3 and S5. Each takes two participant-level data frames with a continuous outcome and shared baseline covariates. The trial also has a treatment indicator (1 for treatment, 0 for control). This example uses the default outcome and treatment names, `Y` and `A`, and the paper's 2:1 randomization.

```r
library(hctGLS)
set.seed(17)
trial_data <- data.frame(x = rnorm(450), A = sample(rep(0:1, c(150, 300))))
trial_data$Y <- 0.4 * trial_data$A + trial_data$x + rnorm(nrow(trial_data))
external_data <- data.frame(x = rnorm(1000))
external_data$Y <- external_data$x + rnorm(nrow(external_data))

fits <- list(
  AIPW = aipw_fit(trial_data, external_data, "x", treatment_prob = 2/3),
  ACW = acw_fit(trial_data, external_data, "x", treatment_prob = 2/3),
  adaptive_lasso = adaptive_lasso_fit(trial_data, external_data, "x", treatment_prob = 2/3)
)
t(vapply(fits, function(fit) unlist(fit[c("estimate", "se", "lower", "upper")]), numeric(4)))
fits$adaptive_lasso$selected   # Row indices in the supplied external controls
```

| Function | Implementation used in the manuscript |
| --- | --- |
| `aipw_fit()` | Li et al., Section 2.4, implemented here with a pooled control regression and a unit working variance ratio. The authors also provide simulation code with their article. [Li et al. (2023)](https://doi.org/10.1111/biom.13583) |
| `acw_fit()` | Gao et al., equation (1) and Remark 1, implemented here with entropy calibration and an estimated constant control-variance ratio. [Gao et al. (2025)](https://doi.org/10.1093/biomet/asae069) |
| `adaptive_lasso_fit()` | Calls the authors’ `SelectiveIntegrative` v0.5 code and returns `acw.lasso` before matching. If no external control is selected, it returns the software’s trial-only AIPW fit. [Pinned upstream code](https://github.com/IntegrativeStats/SelectiveIntegrative/tree/9aa23352402c467892ae8f817630bc98d312603c) |

Each fit returns a treatment-minus-control estimate, standard error and approximate 95% interval. Li et al.’s original R routines estimate the variance ratio and use a stacked sandwich variance. The AIPW comparator here fixes the ratio at one and calculates the score variance within the three observed groups. For a runnable example with synthetic data, run `example(aipw_fit)` after loading the package. [Comparator manual and worked examples](https://yain22.github.io/hctGLS/hctgls-comparators.html) · [Li et al. supporting information](https://onlinelibrary.wiley.com/doi/abs/10.1111/biom.13583#support-information-section)

## Clinical application

In Figure 2 the RCT-only ANOVA and ANCOVA benchmarks use 442 complete randomized records. The Design-weighted Borrowing GLS group shows full borrowing, two positive bias bounds, the RCT-only GLS limit and TAP. TAP uses a selection-adjusted interval on either branch. The intervals for DIAMOND, GOLD and CITY come from the published reports.

The application compares six-month HbA1c change for continuous glucose monitoring versus control. All 442 participants with complete randomized trial records contribute to the treatment comparison. We fit the external regression to 273 registry controls, then average its predictions over the 440 trial participants whose baseline profiles meet the registry criteria.

From the repository root, run `Rscript replication/clinical/paper_results.R` to replay eleven estimates. The trial regression benchmarks use aggregate coefficients and HC2 standard errors, five GLS-family estimates use unrounded trial moments, and the other four use the comparator reference table. It writes Table S5 and the values plotted in Figures 2 and S12 to `replication/clinical/results/`. The figures include the published DIAMOND, GOLD and CITY trial comparisons. [Trial estimates](replication/clinical/reference/trial_estimates.csv) · [Published trials and sources](replication/clinical/reference/published_trials.csv)

Refitting the eleven methods requires the two study archives from the data custodian. The clinical guide gives the access links and the `--paper-only` command. [Clinical replication guide](replication/clinical/README.md)

<a name="references"></a>

## References and license

Li, X., Miao, W., Lu, F. and Zhou, X.-H. (2023). [Improving efficiency of inference in clinical trials with external control data](https://doi.org/10.1111/biom.13583). *Biometrics*, **79**, 394–403.

Gao, C., Yang, S., Shan, M., Ye, W., Lipkovich, I. and Faries, D. (2025). [Improving randomized controlled trial analysis via data-adaptive borrowing](https://doi.org/10.1093/biomet/asae069). *Biometrika*, **112**, asae069.

Armstrong, T. B. and Kolesár, M. (2020). [Simple and honest confidence intervals in nonparametric regression](https://doi.org/10.3982/QE1199). *Quantitative Economics*, **11**, 1–39.

For the package citation in R, use `citation("hctGLS")`.

### License and copyright

Copyright © 2026 hctGLS contributors. The original package and replication code are released under the [MIT license](LICENSE.md). The [bundled upstream sources and license notices](inst/vendor/) accompany the adaptive-lasso implementation. Clinical data are subject to the custodian’s access terms.
