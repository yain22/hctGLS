<img src="man/figures/logo.svg" align="right" alt="hctGLS logo showing the control outcome projected onto the regression space" width="120" />

# hctGLS

[![R version](https://img.shields.io/badge/R-%3E%3D%204.2.0-276DC3?logo=r&logoColor=white)](DESCRIPTION)
[![MIT license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

`hctGLS` estimates the treatment effect among randomized trial participants. When the relative inclusion probabilities of external controls are known, a design-weighted regression predicts the trial control mean. Fixed-bound generalized least squares (GLS) uses a prespecified bound on the remaining prediction error to determine both the borrowing weight and the treatment-effect interval. Test-and-pool (TAP) uses the observed disagreement to choose between full borrowing and RCT-only GLS, and its interval accounts for that choice.

To fit the methods in R, start with [installation](#installation) and the [worked GLS example](#worked-gls-example). To reproduce the paper, go directly to the [simulation tables](#reproduce-the-simulation-tables) or the [clinical analysis](#clinical-application).

<a name="contents"></a>
<a name="hctgls-implementation"></a>
<a name="method-and-r-manual"></a>

## Interactive materials

| Manual | What you can explore | R Markdown |
| --- | --- | --- |
| [RCT-only ANOVA and ANCOVA](https://yain22.github.io/hctGLS/hctgls-rct.html) | [Compare the unadjusted and baseline-adjusted estimates](https://yain22.github.io/hctGLS/hctgls-rct.html#rct-explorer) and their 95% confidence intervals using the same randomized participants. | [RCT-only source](docs/hctgls-rct.Rmd) |
| [AIPW, ACW and adaptive lasso](https://yain22.github.io/hctGLS/hctgls-comparators.html) | [Shift the external outcomes](https://yain22.github.io/hctGLS/hctgls-comparators.html#method-explorer). Compare the three estimates and intervals, and see how many external residuals adaptive lasso selects. | [Comparator source](docs/hctgls-comparators.Rmd) |
| [Design-weighted Borrowing GLS (Fixed B)](https://yain22.github.io/hctGLS/hctgls-implementation.html) | Follow Algorithm S1. [Choose the trial profiles](https://yain22.github.io/hctGLS/hctgls-implementation.html#prediction-explorer) and [vary the bias bound](https://yain22.github.io/hctGLS/hctgls-implementation.html#borrowing-curve-explorer) to see how the treatment estimate changes. | [Fixed-bound source](docs/hctgls-implementation.Rmd) |
| [Design-weighted Borrowing GLS — Test-and-pool (TAP)](https://yain22.github.io/hctGLS/hctgls-tap.html) | Follow Algorithm S2. [Change the external outcomes and first-stage level](https://yain22.github.io/hctGLS/hctgls-tap.html#tap-explorer), then compare the selected estimate and its selection-adjusted interval. | [TAP source](docs/hctgls-tap.Rmd) |
| [Comparison of all methods](https://yain22.github.io/hctGLS/hctgls-comparators.html#all-methods) | [Compare the eleven point estimates and 95% confidence intervals in Figure S6](https://yain22.github.io/hctGLS/hctgls-comparators.html#point-estimates-95-ci) or [read the results table](replication/simulation/README.md#point-estimates-and-95-intervals-for-one-trial-figure-s6). Vary the external outcomes in the worked cohort to compare estimates and 95% intervals. | [Comparison source](docs/hctgls-comparators.Rmd) |

## Installation

The paper uses tag v0.3.1. Version 0.3.2 improves numerical precision for extreme confidence levels and gives the same 95% results. See the [release notes](NEWS.md).

Use R 4.2 or later. Download the source archive for the chosen tag, unzip it and start R in the directory containing DESCRIPTION. Installing with `dependencies = TRUE` includes the packages needed for the comparator example below.

```r
install.packages("remotes")
remotes::install_local(".", dependencies = TRUE)
```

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

The trial control mean is 3.000 and the weighted external mean is 2.333. Borrowing lowers the estimated control mean and increases the treatment contrast. The interval uses the estimated sampling covariance from these ten observations. As the bias bound grows, the estimate approaches RCT-only GLS.

To fit TAP on the same weighted data, run `tap <- test_and_pool(trial, test_level = 0.50)`. Inspect `tap$p_value` and `tap$pooled` for the decision, and `tap$lower` and `tap$upper` for its selection-adjusted interval. The variance at a specified true control gap `delta` is `tap_variance(tap, delta)`. [TAP calculation and worked R example](https://yain22.github.io/hctGLS/hctgls-tap.html#test-and-pool)

For the unweighted full GLS benchmark, omit `inclusion_prob` in `external_regression()`, pass the resulting fit to `trial_moments()`, and call `gls_fit()` with `method = "full"`.

The complete [example script](inst/reproduce/toy_example.R) is also available in an installed package. Run `source(system.file("reproduce", "toy_example.R", package = "hctGLS"))` in R.

<a name="fit-the-comparator-methods-to-your-data"></a>

## Comparator methods

The package provides the three comparators used in Tables 1, S3 and S5. Each takes two participant-level data frames with a continuous outcome and shared baseline covariates. The trial also has a treatment indicator (1 for treatment, 0 for control). This example uses the default outcome and treatment names, `Y` and `A`, and the paper's 2:1 randomization.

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

<a name="reproduce-the-paper-tables"></a>
<a name="run-the-toy-example-simulations-and-clinical-application"></a>

## Reproduce the simulation tables

[Download the repository](https://github.com/yain22/hctGLS/archive/refs/heads/main.zip), unzip it, and open R in the folder containing `reproduce_tables.R`. This command uses only base R, the saved replicate-level fits and the archived summary for Table S4b.

```r
source("reproduce_tables.R")
```

The four tables and a paired width comparison appear in `results/tables/`. From a terminal, the equivalent command is `Rscript reproduce_tables.R`. Tables 1, S3 and S4 use 1,000 replicates per setting with 300 treated participants, 150 concurrent controls and 1,000 external controls. Tables 1 and S3 use ten independently generated, prognostic baseline covariates and a true treatment effect of zero. Table S4 uses a three-stratum model with a true effect of 0.25.

| Manuscript table | What it compares | Reported values |
| --- | --- | --- |
| Table 1 | Bias, RMSE, coverage and interval width for ten estimates under five sampling settings | [Table 1 CSV](replication/simulation/tests/published/table_1.csv) |
| Table S3 | Linear and quadratic regression terms on the same 1,000 simulated trials in setting S2 | [Table S3 CSV](replication/simulation/tests/published/table_s3.csv) |
| Table S4 | Coverage and width for six interval procedures under unequal randomization | [Table S4 CSV](replication/simulation/tests/published/table_s4.csv) |
| Table S4b | Fixed-bound and trial-only GLS over 50,000 paired trials per configuration | [Table S4b CSV](replication/simulation/tests/published/table_s4b.csv) |

At B = 0.50, mean intervals were 0.68% to 0.82% shorter than for trial-only GLS across S0–S4. The comparison with trial-only ANCOVA (3.65% to 4.04% shorter) also reflects different adjustment slopes and covariance estimators. The file `paired_widths.csv` gives both ratios of unrounded mean widths and their paired Monte Carlo standard errors.

Table S4b adds 49,000 trials to the original 1,000 for two GLS fits. With B = 0.25, fixed GLS coverage was 94.64% to 94.73% within the bound and 93.87% when the gap was 0.30. Trial-only GLS coverage ranged from 93.93% to 94.16%. Both methods use estimated covariances, so the Gaussian calibration is approximate. [Reproduce the 50,000-trial comparison](replication/simulation/paired/README.md#table-s4b) · [Unrounded results](replication/simulation/reference/strata_50000.csv)

Figure S6 shows the point estimate and 95% confidence interval for every method on the first S0 trial. Table 1 reports RCT-only ANOVA and ANCOVA with HC2 intervals. Figure S6 also includes RCT-only GLS as the no-borrowing limit of design-weighted GLS. Fixed-bound GLS and TAP use their joint sampling covariance. [View the eleven estimates and intervals](replication/simulation/README.md#point-estimates-and-95-intervals-for-one-trial-figure-s6). [Download the full-precision CSV](replication/simulation/reference/method_intervals.csv).

The TAP comparison uses a 50% first-stage significance level and a 95% treatment-effect interval. Of the eight levels examined on the Table 1 trials, 50% gave the smallest maximum absolute departure from 95% coverage across S0–S4. Figure S7 plots coverage against the first-stage significance level for S0–S4. The sensitivity results also give RMSE and the percentage of trials that borrow at each of the eight levels. The validation script repeats the calculation on 5,000 fresh trials per setting with the first-stage level fixed at 50%. [Figure S7 (PDF)](docs/tap-screen-coverage.pdf) · [Results by level](replication/simulation/reference/tap_screen_sensitivity.csv) · [First-stage sensitivity analysis in R](replication/simulation/tap_screen_sensitivity.R) · [Independent validation in R](replication/simulation/validate_tap_screen.R) · [Independent validation results](replication/simulation/reference/tap_screen_validation.csv)

To refit the methods from their simulation seeds, use the [instructions for Tables 1 and S3](replication/simulation/README.md) or the [instructions for Tables S4 and S4b](replication/simulation/paired/README.md). Run `Rscript replication/worked_examples.R` from the repository root to print the worked calculations. The illustrations command in the [repository map](#repository-map) writes `sampling_structure.pdf`, `recruitment_discrepancy.pdf`, `gls_borrowing.pdf` and `borrowing_methods.pdf` to `results/illustrations/`.

## Clinical application

The application compares six-month HbA1c change for continuous glucose monitoring versus control. All 442 participants with complete randomized trial records contribute to the treatment comparison. We fit the external regression to 273 registry controls, then average its predictions over the 440 trial participants whose baseline profiles meet the registry criteria.

Registry weights address follow-up among enrolled members. Relative probabilities of registry entry are unknown. The analysis therefore illustrates borrowing for a descriptive complete-record comparison. The GLS covariance includes estimation of the adjustment slopes and the follow-up model, variation in eligible counts within arms and the overlap between trial summaries.

Figure 2 compares RCT-only ANOVA and ANCOVA with the design-weighted GLS estimates. In the GLS family, increasing the bias bound moves the estimate towards RCT-only GLS. TAP selects between that endpoint and full borrowing. The published DIAMOND, GOLD and CITY contrasts provide clinical context.

From the repository root, run `Rscript replication/clinical/paper_results.R` to replay eleven estimates. The trial regression benchmarks use aggregate coefficients and HC2 standard errors, five GLS-family estimates use unrounded trial moments, and the other four use the comparator reference table. It writes Table S5 and the values plotted in Figures 2 and S12 to `replication/clinical/results/`. [Trial estimates](replication/clinical/reference/trial_estimates.csv) · [Published trials and sources](replication/clinical/reference/published_trials.csv)

Refitting the eleven methods requires the two study archives from the data custodian. The clinical guide gives the access links and the `--paper-only` command. [Clinical replication guide](replication/clinical/README.md)

## Repository map

| Location | Contents |
| --- | --- |
| [R/](R/) | Estimator functions, including the GLS fits and the three comparators. |
| [man/](man/) | Function arguments, return values and examples available through R help. |
| [docs/](docs/) | The RCT-only, borrowing GLS and comparator manuals, with their editable R Markdown sources. |
| [inst/reproduce/](inst/reproduce/) | The worked GLS example installed with the package. |
| [reproduce_tables.R](reproduce_tables.R) | Reconstructs Tables 1, S3, S4 and S4b and the paired width comparison. |
| [replication/worked_examples.R](replication/worked_examples.R) | Prints the six records in Table S2 and the weighted means, coverage probabilities and borrowing calculations used in Figures S1, S2, S4 and S5. |
| [replication/illustrations.R](replication/illustrations.R) | Draws three method diagrams and the eleven estimates with 95% intervals in Figure S6. Run `Rscript replication/illustrations.R results/illustrations` from the repository root. |
| [replication/simulation/](replication/simulation/) | Saved simulation replicates and scripts to refit the methods from their seeds. |
| [replication/clinical/](replication/clinical/) | Reported trial estimates, published trial comparisons and clinical refit instructions. |

<a name="references"></a>

## References and license

Li, X., Miao, W., Lu, F. and Zhou, X.-H. (2023). [Improving efficiency of inference in clinical trials with external control data](https://doi.org/10.1111/biom.13583). *Biometrics*, **79**, 394–403.

Gao, C., Yang, S., Shan, M., Ye, W., Lipkovich, I. and Faries, D. (2025). [Improving randomized controlled trial analysis via data-adaptive borrowing](https://doi.org/10.1093/biomet/asae069). *Biometrika*, **112**, asae069.

Armstrong, T. B. and Kolesár, M. (2020). [Simple and honest confidence intervals in nonparametric regression](https://doi.org/10.3982/QE1199). *Quantitative Economics*, **11**, 1–39.

For the package citation in R, use `citation("hctGLS")`.

### License and copyright

Copyright © 2026 hctGLS contributors. The original package and replication code are released under the [MIT license](LICENSE.md). The [bundled upstream sources and license notices](inst/vendor/) accompany the adaptive-lasso implementation. Clinical data are subject to the custodian’s access terms.
