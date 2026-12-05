# Simulation tables

From the repository root, run `Rscript reproduce_tables.R`. Base R reads the archived replicate-level fits and writes `table_1.csv`, `table_s3.csv` and `table_s4.csv` to `results/tables/`.

Tables 1 and S3 compare nine estimates on the same 1,000 simulated trials per setting. Each trial has 200 treated participants, 100 concurrent controls and 1,000 external controls, with randomized arm sizes fixed in every replicate. Both sources measure ten independently generated uniform covariates on [−1, 1]. The slopes for X1 through X10 are 1.5, 0.2, −0.2, 0.2, −0.2, 0.2, −0.2, 0.2, −0.2 and 0.2. The control outcome adds an independent standard normal residual. Sampling depends on X1 and, in designated settings, the residual. In S2 the control outcome also includes 2(X1² − 1/3). Every Table 1 estimator includes all ten covariates and adds X1² in S2. Table S3 omits only X1² on the same S2 records. Both tables report RCT-only GLS, unweighted full GLS, AIPW, ACW, adaptive lasso and four design-weighted borrowing rules. The first three design-weighted fits use bias bounds of 0, 0.25 and 0.50. The last column, TAP, tests the null hypothesis of zero adjusted control gap using a two-sided first-stage test at the 20% significance level. It selects full borrowing when the observed absolute standardized gap is at most 1.28155 and RCT-only GLS otherwise. Its 95% treatment-effect interval accounts for that choice over all true gaps. Table S4 uses a separate [three-stratum experiment](paired/README.md).

To reproduce the numerical comparisons in the text accompanying Tables 1 and S3, run `Rscript recruitment_table.R` from this directory. In `results/informative_sampling/`, `bounded_adjustment.csv` gives the average fraction of the full GLS adjustment retained and the percentage reduction in RMSE relative to RCT-only GLS. `paired_coverage_changes.csv` gives the within-replicate coverage changes and their Monte Carlo standard errors in percentage points. For the population prediction errors in each setting, run `Rscript population_truth.R results/truth`.

## Point estimates and 95% intervals for one trial (Figure S6)

Figure S6 uses the first Table 1 replicate in S0. The trial had 200 treated participants and 100 concurrent controls. The borrowing methods also had 1,000 external controls available. The [manual plots the nine estimates and intervals together](https://yain22.github.io/hctGLS/hctgls-comparators.html#point-estimates-95-ci). The [reported values](reference/method_intervals.csv) give the point estimate and the lower and upper limits of the two-sided 95% confidence interval for each method. The RCT-only row reports a within-arm delete-one jackknife standard error. Table 1 evaluates 95% interval coverage across 1,000 trials per setting.

| Method | Point estimate | 95% CI lower | 95% CI upper |
| --- | ---: | ---: | ---: |
| RCT-only GLS | 0.192 | -0.048 | 0.431 |
| Unweighted full GLS | 0.078 | -0.076 | 0.232 |
| AIPW | 0.072 | -0.083 | 0.227 |
| ACW | 0.082 | -0.072 | 0.236 |
| Adaptive lasso | 0.194 | 0.053 | 0.335 |
| Design-weighted Borrowing GLS (B = 0, full borrowing) | 0.073 | -0.081 | 0.227 |
| Design-weighted Borrowing GLS (B = 0.25) | 0.176 | -0.037 | 0.389 |
| Design-weighted Borrowing GLS (B = 0.50) | 0.187 | -0.031 | 0.406 |
| Design-weighted Borrowing GLS (test-and-pool) | 0.192 | -0.055 | 0.438 |

After [installing the package and comparator dependencies](../../README.md#installation), run the following command from this directory. The [script](method_intervals.R) regenerates the records from the original seed and refits every method. It applies the bias-aware interval at each fixed bound and the selection-adjusted TAP interval with the original 20% first-stage significance level.

```sh
Rscript method_intervals.R reference/method_intervals.csv
```

## Optional refits for Tables 1 and S3

For a worked example of how the bias bound changes the GLS estimate, see the [implementation guide](https://yain22.github.io/hctGLS/hctgls-implementation.html).

For the optional refits, install the R dependencies once.

```r
install.packages(c("glmnet", "MASS", "nleqslv", "caret", "gmp"))
```

Run the commands below from `replication/simulation/`. The first regenerates the trials and external records and computes all nine methods. The second tabulates those fits.

```sh
Rscript refit_recruitment.R 1000 4
Rscript recruitment_table.R results/informative_sampling/refitted.csv.gz
```

The tabulator expects 1,000 replicates per setting and basis. The [paper archive](reference/paper_replicates.csv.gz) includes all nine fits on each trial, with a common replicate identifier for paired comparisons.

For Tables 1 and S3, the RCT-only interval uses `rct_gls_jackknife()`. It leaves out each trial participant in turn, refits the baseline adjustment, and adds the two within-arm jackknife variance contributions. The point estimate uses all trial participants. The archive records this standalone interval in `halfwidth` and the first-order RCT variance from the joint GLS covariance in `rct_joint_variance` on trial-only rows. Earlier archives stored the first-order Wald half-width alone. The TAP calculation pairs the RCT-only and full design-weighted fits from each replication using the joint covariance. Their difference has variance equal to the RCT-only variance minus the full-borrowing variance under the common GLS covariance. Dividing the absolute difference by this standard error gives the absolute adjusted-gap statistic. The tabulator then computes the same selection-adjusted critical values as the package function `test_and_pool()`. The output `test_and_pool_selection.csv` reports the percentage of replications selecting full borrowing in each setting and basis.

To verify the standalone RCT-only interval independently, run the following from this directory. The first 1,000 trials per setting reproduce Tables 1 and S3. A further 5,000 trials per setting use fresh seed indices 40001 through 45000. Each trial is evaluated with both the jackknife and the original first-order standard error. [Independent validation in R](validate_rct_jackknife.R). [Coverage, width and Monte Carlo errors](reference/rct_jackknife_validation.csv).

```sh
Rscript validate_rct_jackknife.R . results/rct_jackknife 4
```

Supplementary Section S2.5 and Figure S7 compare eight first-stage significance levels on the Table 1 trials, each with 200 treated patients, 100 concurrent controls and 1,000 external controls. The primary comparison uses the two-sided 20% level. The other seven levels show how borrowing frequency and coverage change as the first-stage test requires closer or looser agreement. Run `Rscript tap_screen_sensitivity.R` from this directory. The script recalibrates the 95% treatment-effect interval at each level and reports borrowing frequency, coverage, interval width and RMSE. It also evaluates Gaussian coverage across true gaps at the median fitted ratio of standard errors. [R script](tap_screen_sensitivity.R) · [Simulation results](reference/tap_screen_sensitivity.csv) · [Gaussian coverage](reference/tap_screen_gaussian.csv). Viele et al. compared 20%, 10%, 5% and 1% levels for a first-stage equality test in a historical-control example. [Viele et al. (2014), Figure 3](https://doi.org/10.1002/pst.1589)

The two augmented estimates use normal intervals. AIPW uses a pooled control regression and a unit working variance ratio. ACW uses entropy calibration and an estimated constant variance ratio. Adaptive lasso uses the software estimate and standard error before post-selection matching. [Li et al., Section 2.4](https://doi.org/10.1111/biom.13583) and [Gao et al., equation (1) and Remark 1](https://doi.org/10.1093/biomet/asae069).

## Historical one-covariate, 12-method simulation

This earlier study compares 12 methods, including several adaptive borrowing rules, under the same five sampling mechanisms with one measured covariate. Its 72,000 archived results are in `reference/replicates.csv.gz`. The ten-covariate paper tables use `reference/paper_replicates.csv.gz`. It also reports Monte Carlo standard errors and lower-limit probabilities under additive treatment shifts.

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

## Sampling and borrowing rules

The scenarios and data generator are in `R/gls_methods.R`. S0 selects both sources on covariates. S1 adds outcome-dependent external selection, S2 combines curvature with covariate-dependent trial entry, S3 selects trial entrants on their control outcome residual, and S4 gives both sources the same residual-dependent selection factor. The design regressions weight each external outcome by its inverse inclusion probability. Raw GLS uses an unweighted external fit. All GLS fits propagate the external coefficient covariance and trial covariance through the stacked summaries.

Fixed-bound GLS uses the folded-normal critical value with $B=0.5$. The REML, thresholded REML, two fixed-cutoff L1 and empirical-Bayes L1 rules use Gaussian selection-aware critical values calibrated over the same prespecified gap range. The fixed-size empirical covariance enters the reported intervals. Coverage in these simulations is measured across repeated datasets.

The `Gao_paper_ACW` comparator implements the baseline equation (1), using the article's working variance ratio and within-source influence-function variance. The `Gao_official_acw.lasso` comparator reports the authors' direct postselection software output. The upstream implementation uses its own variance ratio, zero-bias indicators and tuning criterion. With no selected external controls the adapter returns its trial AIPW fit. The article's subsequent matching step caps the eligible subset at 100, the difference between the randomized arm sizes. The table uses the selected subset returned by version 0.5 before matching. In the historical one-covariate experiment, across the 6,000 setting-by-basis fits, one selected 106 controls and the other 5,999 selected at most 100. All six settings and bases included at least one selected control in every replicate. These two comparator labels distinguish the implementations used. See the [article](https://doi.org/10.1093/biomet/asae069) and [pinned upstream release](https://github.com/IntegrativeStats/SelectiveIntegrative/tree/9aa23352402c467892ae8f817630bc98d312603c).

## Additional R calculations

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
