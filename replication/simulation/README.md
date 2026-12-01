# Synthetic hybrid-trial study

The five settings compare 12 treatment-effect estimators on the same simulated trials. Four hundred participants are randomized in equal numbers to treatment and control. An independent sample contributes 800 external control outcomes. In S2 the same observations are analyzed with linear and quadratic bases, giving six analysis cells. The control outcome is generated under a zero treatment effect. Positive lower limits under additive treatment shifts use the paired estimates plus the specified shift.

## Run from the seeds

From this directory, install the four R dependencies once.

```r
install.packages(c("glmnet", "MASS", "nleqslv", "caret"))
```

The standalone summary helper also uses the R package `gmp` when large terms nearly cancel in a trial prediction or variance, or when summing variance components would erase the independent external contribution. The packaged estimator installs this dependency automatically.

```sh
# Quick check with two datasets per setting
Rscript run_simulation.R 2 1 results/smoke

# Paper run with 1,000 datasets per setting and four workers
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

From this directory, use the archived replicate file or supply a fresh simulation output file. Exhibits use paired replicates from all six study cells. To regenerate the critical values, install the R package `jsonlite`.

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

## Four-setting comparison

See [the matched GLS and adaptive-lasso comparison](paired/README.md) for the study with 200 treated patients, 80 concurrent controls and 120 external controls.

## Main simulation table and sensitivity to regression terms

Run the following commands from this directory.

    Rscript recruitment_table.R
    Rscript refit_recruitment.R 1000 4
    Rscript recruitment_table.R results/informative_sampling/refitted.csv.gz
    Rscript design_study.R

The first command rebuilds two tables from the archived paired estimates. Main Table 1 reports S0 through S4, with a quadratic fit for S2. The supplementary sensitivity table compares linear and quadratic fits for all seven methods on the same S2 trials. The output directory `results/informative_sampling/` contains their table rows in `design_results.tex` and `design_basis_results.tex`, respectively, and all 42 method-by-setting summaries in `six_cell_performance.csv`. The second command regenerates the 42,000 estimates and interval half-widths from the seeds. The third command rebuilds both tables from that file.

The seven methods are trial-only GLS, unweighted full GLS, Li et al.'s full-data hybrid AIPW estimator, Gao et al.'s nonselective augmented calibration weighting estimator, their direct adaptive-lasso software fit, full design-weighted GLS and bounded design-weighted GLS. The hybrid AIPW fit uses a pooled control regression and a unit working variance ratio. The nonselective ACW fit uses entropy calibration and a constant estimated variance ratio. The two augmented estimators use normal intervals with fixed-group score variances. The direct lasso uses the software standard error with no matching cap. [Li et al., Section 2.4](https://doi.org/10.1111/biom.13583), [Gao et al., equation (1) and Remark 1](https://doi.org/10.1093/biomet/asae069).

The last command refits both augmented estimators and three GLS rules in the two informative-sampling settings. It calculates population prediction gaps by quadrature and the paired change in coverage when design weights are introduced. Outputs are under results/informative_sampling/.
