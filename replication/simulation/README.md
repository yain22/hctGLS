# Simulation tables

From the repository root, run `Rscript reproduce_tables.R`. Base R reads the archived fits and the 50,000-trial summary, then writes `table_1.csv`, `table_s3.csv`, `table_s4.csv`, `table_s4b.csv` and `paired_widths.csv` to `results/tables/`.

## Design and methods for Tables 1 and S3

We generated 1,000 trials per setting. Each had 300 treated participants, 150 concurrent controls and 1,000 external controls. The true treatment effect was zero. The ten prognostic baseline covariates were independent uniform draws on [−1, 1] in the eligible population. The control outcome had a slope of 1.5 for X1, alternating slopes of +0.2 and −0.2 for X2 through X10, and an independent standard normal residual.

S0 selects on baseline covariates alone. S1 adds outcome-dependent external sampling. S2 has a curved control regression and covariate-dependent trial entry. In S3 trial entry depends on the control outcome even at fixed baseline, and in S4 both sources share that dependence. All adjusted Table 1 fits use the ten covariates and include X1² in S2, where the outcome also contains 2(X1² − 1/3). Table S3 compares the fits with and without X1² on the same S2 records.

Table 1 compares the randomized ANOVA and ANCOVA benchmarks, four external-control comparators and four design-weighted GLS rules. Three rules fix the bias bound at 0, 0.25 or 0.50. The fourth, test-and-pool (TAP), uses full borrowing when the two-sided test of zero adjusted control gap gives a p-value of at least 0.50. Otherwise it uses RCT-only GLS. Its 95% interval accounts for this choice. Table S3 also reports the RCT-only GLS limit. Table S4 uses a separate [three-stratum experiment](paired/README.md).

The two augmented estimates use normal intervals. AIPW uses a pooled control regression and a unit working variance ratio. ACW uses entropy calibration and an estimated constant variance ratio. Adaptive lasso uses the software estimate and standard error before post-selection matching. [Li et al., Section 2.4](https://doi.org/10.1111/biom.13583) and [Gao et al., equation (1) and Remark 1](https://doi.org/10.1093/biomet/asae069).

## Mean interval widths

The trial-only GLS fit uses the same arm covariance estimates and baseline terms as fixed-bound GLS. To measure the change from borrowing at B = 0.50, compare these two fits on each set of 1,000 trials. The mean interval width fell by 0.68% to 0.82% across settings. Compared with trial-only ANCOVA, the reduction was 3.65% to 4.04%. ANCOVA uses a common least-squares slope and HC2 standard errors. GLS estimates the adjustment by minimizing the variance of the contrast using empirical arm covariances. The two slope estimates can differ with unequal allocation.

For each setting, let U be the GLS interval width at B = 0.50 and V the comparator width in the same trial. The ratio in `paired_widths.csv` is r = mean(U) / mean(V). The percentage reduction is 100(1 − r). Its paired Monte Carlo standard error in percentage points is 100 sd(U − r V) / (mean(V) sqrt(n)), where n counts trials.

## Replaying TAP

New fits save `gap_z`, the adjusted control gap divided by its standard error. For earlier archives the selection decision can be recovered from the fitted contrasts and variances when the adjustment variance is positive and numerically distinguishable from zero. If the variances coincide, the two contrasts alone cannot identify which branch the test selected. In that case the replay requires `gap_z`. The direct `test_and_pool()` function computes the test from the moment stack.

## Point estimates and 95% intervals for one trial (Figure S6)

Figure S6 uses the first Table 1 replicate in S0. The trial had 300 treated participants and 150 concurrent controls. The borrowing methods also had 1,000 external controls available. The [manual plots the eleven estimates and intervals together](https://yain22.github.io/hctGLS/hctgls-comparators.html#point-estimates-95-ci). The [reported values](reference/method_intervals.csv) give the point estimate and the lower and upper limits of the two-sided 95% confidence interval for each method. ANOVA and ANCOVA use HC2 standard errors. The RCT-only GLS endpoint uses the covariance of the randomized arm summaries. Table 1 evaluates 95% interval coverage across 1,000 trials per setting.

| Method | Point estimate | 95% CI lower | 95% CI upper |
| --- | ---: | ---: | ---: |
| **RCT-only** | | | |
| ANOVA | 0.259 | 0.001 | 0.518 |
| ANCOVA | 0.304 | 0.112 | 0.497 |
| **External-control comparators** | | | |
| Unweighted full GLS | 0.124 | 0.001 | 0.247 |
| AIPW | 0.112 | -0.011 | 0.236 |
| ACW | 0.116 | -0.009 | 0.240 |
| Adaptive lasso | 0.303 | 0.198 | 0.408 |
| **Design-weighted Borrowing GLS** | | | |
| B = 0 (full borrowing) | 0.119 | -0.005 | 0.243 |
| B = 0.25 | 0.279 | 0.099 | 0.460 |
| B = 0.50 | 0.294 | 0.109 | 0.479 |
| B → ∞ (RCT-only GLS) | 0.300 | 0.113 | 0.486 |
| Test-and-pool (TAP) | 0.300 | 0.108 | 0.491 |

After [installing the package and comparator dependencies](../../README.md#installation), run the following command from this directory. The [script](method_intervals.R) regenerates the records from the original seed and refits every method. It applies the bias-aware interval at each fixed bound and the selection-adjusted TAP interval with the 50% first-stage significance level.

```sh
Rscript method_intervals.R reference/method_intervals.csv
```

## Performance across repeated trials

To reproduce the numerical comparisons in the text accompanying Tables 1 and S3, run `Rscript recruitment_table.R` from this directory. In `results/informative_sampling/`, `bounded_adjustment.csv` gives the average fraction of the full GLS adjustment retained and the percentage reduction in RMSE relative to RCT-only GLS. `paired_coverage_changes.csv` gives the within-replicate coverage changes and their Monte Carlo standard errors in percentage points. For the population prediction errors in each setting, run `Rscript population_truth.R results/truth`.

## Sensitivity to the first-stage significance level

Supplementary Section S2.5 and Figure S7 compare eight first-stage significance levels on the Table 1 trials, each with 300 treated patients, 150 concurrent controls and 1,000 external controls. The two-sided 50% level gave the smallest maximum absolute departure from 95% coverage across the five settings on the Table 1 trials. The other seven levels show how borrowing frequency and coverage change as the first-stage test requires closer or looser agreement. Run `Rscript tap_screen_sensitivity.R` from this directory. The script recalibrates the 95% treatment-effect interval at each level and reports borrowing frequency, coverage, interval width and RMSE. It also evaluates Gaussian coverage across true gaps at the median fitted ratio of standard errors. [R script](tap_screen_sensitivity.R) · [Simulation results](reference/tap_screen_sensitivity.csv) · [Gaussian coverage](reference/tap_screen_gaussian.csv). Viele et al. compared 20%, 10%, 5% and 1% levels for a first-stage equality test in a historical-control example. [Viele et al. (2014), Figure 3](https://doi.org/10.1002/pst.1589)

Run `Rscript validate_tap_screen.R` to evaluate the selected 50% first-stage level on 5,000 independently generated trials per setting. [Validation results](reference/tap_screen_validation.csv)

## Optional refits for Tables 1 and S3

For a worked example of how the bias bound changes the GLS estimate, see the [implementation guide](https://yain22.github.io/hctGLS/hctgls-implementation.html).

For the optional refits, install the R dependencies once.

```r
install.packages(c("glmnet", "MASS", "nleqslv", "caret", "gmp"))
```

Run these commands from `replication/simulation/` to refit the GLS and comparator estimates, refit the two randomized regressions on the same trials, and regenerate the tables.

```sh
Rscript refit_recruitment.R 1000 4
Rscript refit_rct_benchmarks.R 4
Rscript recruitment_table.R results/informative_sampling/refitted.csv.gz results/informative_sampling results/informative_sampling/rct_benchmarks.csv.gz
```

Each fitted method has 1,000 replicates per setting and basis used in its table. The tabulator matches the [GLS and comparator fits](reference/paper_replicates.csv.gz) and the [RCT benchmarks for Table 1](reference/rct_benchmarks.csv.gz) by scenario, basis and replicate and checks that their randomized GLS estimates agree.

The RCT-only GLS endpoint uses the sampling covariance of the adjusted randomized contrast. The TAP calculation pairs the RCT-only and full design-weighted fits from each replication using the joint covariance. Their difference has variance equal to the RCT-only variance minus the full-borrowing variance under the common GLS covariance. Dividing the absolute difference by this standard error gives the absolute adjusted-gap statistic. The tabulator then computes the same selection-adjusted critical values as the package function `test_and_pool()`. The output `test_and_pool_selection.csv` reports the percentage of replications selecting full borrowing in each setting and basis.

## Historical one-covariate, 12-method simulation

This earlier study compares 12 methods, including several adaptive borrowing rules, under the same five sampling mechanisms with one measured covariate, 200 treated participants, 100 concurrent controls and 1,000 external controls. Its 72,000 archived results are in `reference/replicates.csv.gz`. The ten-covariate paper tables use `reference/paper_replicates.csv.gz`. It also reports Monte Carlo standard errors and lower-limit probabilities under additive treatment shifts.

The standalone summary helper also uses the R package `gmp` when large terms nearly cancel in a trial prediction or variance, or when summing variance components would erase the independent external contribution. The packaged estimator installs this dependency automatically.

```sh
# Quick check with two datasets per setting
Rscript run_simulation.R 2 1 results/smoke

# Full 12-method study with 1,000 datasets per setting and four workers
Rscript run_simulation.R 1000 4 results/study
```

The first argument is the number of replicates per setting, the second is the worker count, and the third is the output directory. Each dataset has a scenario-specific seed independent of scheduling. Full runs fit the selective comparator 6,000 times. The two-replicate run checks execution and has substantial Monte Carlo uncertainty.

| Output | Contents |
|---|---|
| `replicates.csv` | Treatment-effect estimate and 95% interval half-width for each method, analysis cell and replicate |
| `performance.csv` | Bias, RMSE, coverage, width, Monte Carlo standard errors and shifted-effect lower-limit probabilities |
| `paired.csv` | Seven prespecified method contrasts and their paired Monte Carlo standard errors in the original outcome and probability units |
| `retention.csv` | Mean fraction of the full GLS point adjustment and its Monte Carlo standard error over replicates with an absolute full-minus-trial difference above `1e-12`. The file counts defined and undefined fractions. The selective comparator uses the observed fraction of external individuals retained. All replicates contribute to the performance and paired comparisons. |
| `fits.csv`, `critical_bins.csv` | Point fits, Gaussian scales and grid cells used to calculate the five adaptive intervals |

To reproduce the full Monte Carlo summaries directly from the archived 72,000 synthetic method-level results, run `Rscript summarize.R`. It writes to `results/`. To summarize a new run, use `Rscript summarize.R results/study/replicates.csv results/study`.

### Sampling and borrowing rules

The scenarios and data generator are in `R/gls_methods.R`. S0 selects both sources on covariates. S1 adds outcome-dependent external selection, S2 combines curvature with covariate-dependent trial entry, S3 selects trial entrants on their control outcome residual, and S4 gives both sources the same residual-dependent selection factor. The design regressions weight each external outcome by its inverse inclusion probability. Raw GLS uses an unweighted external fit. All GLS fits propagate the external coefficient covariance and trial covariance through the stacked summaries.

Fixed-bound GLS uses the folded-normal critical value with $B=0.5$. The REML, thresholded REML, two fixed-cutoff L1 and empirical-Bayes L1 rules use Gaussian selection-aware critical values calibrated over the same prespecified gap range. The fixed-size empirical covariance enters the reported intervals. Coverage in these simulations is measured across repeated datasets.

The `Gao_paper_ACW` comparator implements the baseline equation (1), using the article's working variance ratio and within-source influence-function variance. The `Gao_official_acw.lasso` comparator reports the authors' direct postselection software output. The upstream implementation uses its own variance ratio, zero-bias indicators and tuning criterion. With no selected external controls the adapter returns its trial AIPW fit. The article's subsequent matching step caps the eligible subset at the randomized arm-size difference, which was 100 in the historical design. The table uses the selected subset returned by version 0.5 before matching. In the historical one-covariate experiment, across the 6,000 setting-by-basis fits, one selected 106 controls and the other 5,999 selected at most 100. All six settings and bases included at least one selected control in every replicate. These two comparator labels distinguish the implementations used. See the [article](https://doi.org/10.1093/biomet/asae069) and [pinned upstream release](https://github.com/IntegrativeStats/SelectiveIntegrative/tree/9aa23352402c467892ae8f817630bc98d312603c).

### Additional R calculations

The commands below produce exhibits for the additional 12-method study. Its historical filenames `table_0.tex`, `table_2.tex` and `table_4.tex` refer to that study. Use the paper-table command at the top of this page for Tables 1, S3 and S4. To regenerate the additional study’s critical values, install the R package `jsonlite`.

```sh
Rscript exhibits.R reference/replicates.csv.gz results/exhibits
Rscript population_truth.R results/truth
Rscript calibration.R results/study 4
Rscript finalize.R results/study
Rscript covariance_stress.R results/gaussian
Rscript covariance_unbiased.R results/gaussian
Rscript coverage_geometry.R results/gaussian
Rscript clipped_gap.R
```

The two covariance experiments use the same R seed. Their finite Monte Carlo draws can differ from older releases generated with another random-number stream. The population and Gaussian calibration calculations are deterministic. The source package uses stored method-specific critical values for the archived simulation, while the calibration command can calculate new cells. The Gaussian diagnostics compare a quadrature rule against a refined rule at the least favourable grid point. The direct Gao implementation is vendored under its original licence.

`Rscript design_study.R` refits both augmented estimators and three GLS rules in the two informative-sampling settings. It calculates population prediction gaps by quadrature and the paired change in coverage when design weights are introduced. It writes to `results/informative_sampling/`.
