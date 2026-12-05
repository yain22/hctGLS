# Simulation tables

From the repository root, run `Rscript reproduce_tables.R`. Base R reads the archived replicate-level fits and writes `table_1.csv`, `table_s3.csv` and `table_s4.csv` to `results/tables/`.

Tables 1 and S3 compare nine estimates on the same 1,000 simulated trials per setting. Each trial has 200 participants per randomized arm and 800 external controls. Table 1 uses a quadratic fit in S2. Table S3 compares it with the linear fit on the same trials. The nine columns cover RCT-only GLS, unweighted full GLS, AIPW, ACW, adaptive lasso and Design-weighted Borrowing GLS at four bias bounds (0, 0.10, 0.25 and 0.50). Table S4 uses a separate [unequal-randomization experiment](paired/README.md).

To reproduce the numerical comparisons in the text accompanying Tables 1 and S3, run `Rscript recruitment_table.R` from this directory. In `results/informative_sampling/`, `bounded_adjustment.csv` gives the average fraction of the full GLS adjustment retained and the percentage reduction in RMSE relative to RCT-only GLS. `paired_coverage_changes.csv` gives the within-replicate coverage changes and their Monte Carlo standard errors in percentage points. For the population prediction errors in each setting, run `Rscript population_truth.R results/truth`.

## Optional refits for Tables 1 and S3

For a worked example of how the bias bound changes the GLS estimate, see the [implementation guide](https://yain22.github.io/hctGLS/hctgls-implementation.html).

For the optional refits, install the R dependencies once.

```r
install.packages(c("glmnet", "MASS", "nleqslv", "caret", "gmp"))
```

Run the commands below from `replication/simulation/`. The first refits all nine columns from their seeds, including Design-weighted Borrowing GLS at all four bias bounds. The second tabulates those fits.

```sh
Rscript refit_recruitment.R 1000 4
Rscript recruitment_table.R results/informative_sampling/refitted.csv.gz
```

The tabulator expects 1,000 replicates per setting and basis. The earlier archive stores the two bounds 0.10 and 0.25 separately. When reading an earlier seven-column file, the tabulator matches its trial IDs and the RCT-only, full design-weighted and 0.50-bound estimates and interval half-widths to the archive before using those saved fits.

The two augmented estimates use normal intervals. AIPW uses a pooled control regression and a unit working variance ratio. ACW uses entropy calibration and an estimated constant variance ratio. Adaptive lasso uses the software estimate and standard error before post-selection matching. [Li et al., Section 2.4](https://doi.org/10.1111/biom.13583) and [Gao et al., equation (1) and Remark 1](https://doi.org/10.1093/biomet/asae069).

## Additional 12-method simulation study

This earlier study compares 12 methods, including several adaptive borrowing rules, on the same five sampling settings. It also reports Monte Carlo standard errors and lower-limit probabilities under additive treatment shifts.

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

The `Gao_paper_ACW` comparator implements the baseline equation (1), using the article's working variance ratio and within-source influence-function variance. The `Gao_official_acw.lasso` comparator reports the authors' direct postselection software output. The upstream implementation uses its own variance ratio, zero-bias indicators and tuning criterion. With no selected external controls the adapter returns its trial AIPW fit. All 6,000 reported fits selected some external controls. The published selective algorithm includes a matching cap that would select zero controls in this balanced trial. These two comparator labels distinguish the implementations used. See the [article](https://doi.org/10.1093/biomet/asae069) and [pinned upstream release](https://github.com/IntegrativeStats/SelectiveIntegrative/tree/9aa23352402c467892ae8f817630bc98d312603c).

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
