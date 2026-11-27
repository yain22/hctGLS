# Synthetic hybrid-trial study

The five settings compare 12 treatment-effect estimators on the same simulated trials. Four hundred participants are randomized in equal numbers to treatment and control. An independent sample contributes 800 external control outcomes. In S2 the same observations are analyzed with linear and quadratic bases, giving six analysis cells. The control outcome is generated under a zero treatment effect. Positive lower limits under additive treatment shifts use the paired estimates plus the specified shift.

## Run from the seeds

From this directory, install the four R dependencies once.

```r
install.packages(c("glmnet", "MASS", "nleqslv", "caret"))
```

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

## Optional Python calculations

Install NumPy, SciPy and Matplotlib in the Python environment used for these commands. Python 3.11 or later is required for the exhibit script. Versions used for the archived fits are in `reference/software_versions.csv`.

```sh
python -m pip install numpy scipy matplotlib

# Main simulation plot, adjustment plot and simulation tables from the archived fits
python python/exhibits.py reference/replicates.csv.gz results/exhibits

# Or generate these exhibits from the new R run
python python/exhibits.py results/study/replicates.csv results/study/exhibits

# Population expectations, projection coefficients and transported gaps
python python/population_truth.py results/truth

# Regenerate the adaptive critical values and apply them to the saved point fits
python python/calibration.py results/study 4
Rscript finalize.R results/study

# Separate 20,000-replicate Gaussian experiments, followed by Figure 2
python python/covariance_stress.py results/gaussian
python python/covariance_unbiased.py results/gaussian
python python/coverage_geometry.py results/gaussian

# Width and coverage for the bound-dependent clipped-gap example
python python/clipped_gap.py
```

`results/gaussian/figure2.pdf` reproduces both panels of Figure 2. `coverage_geometry.pdf` is a companion display of the borrowing rules and calibrated and uncalibrated coverage.

The R pipeline reads 1,100 stored method-specific critical values covering the paper's seeds. Python calibration regenerates values from the used grid cells, including the empirical-Bayes cutoff, quadrature and guard against between-grid gaps. The integration starts at order 16 and checks each bound at double the order. A failed check triggers recalibration of the whole rule/ratio group at successively finer orders through 128. New settings can require new cells. In that case the R driver saves its fits and cell list before requesting recalibration. Use the calibration and finalization commands above with that output directory. Slight differences at roughly the last few numerical digits can arise when a subset of replicates changes a quadrature integration endpoint. The clipped-gap calculation prints its results to standard output.

The `vendor/SelectiveIntegrative` directory contains the authors' R sources, package description and original licence declaration for version 0.5, with the corresponding MIT text in `vendor/LICENSE-MIT.txt`. The study sources these functions locally. The R package dependencies are resolved by the R installation.
