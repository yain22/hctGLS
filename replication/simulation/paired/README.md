# Paired interval comparisons in Tables S4 and S4b

From the repository root, run `Rscript reproduce_tables.R`. The script uses base R to summarize the archived replicate-level fits and writes Table S4 to `results/tables/table_s4.csv`, alongside Tables 1 and S3.

Each replicate contains 300 treated participants, 150 concurrent controls and 1,000 external controls. All methods use the same records. The first covariate defines low, middle and high strata. Nine additional independent Uniform(-1, 1) covariates have alternating prognostic slopes of +0.20 and -0.20. All estimators use the ten measured covariates and the square of the first. Four settings vary which strata have a control-mean discrepancy. The trial effect is 0.25 and the fixed GLS bias allowance is 0.25 in all four settings. The external design weights are equal in this experiment.

Table S4 reports two intervals for each estimate. For fixed GLS, the bias-calibrated and ordinary intervals use the same sampling standard error. TAP selects full design-weighted GLS when the absolute adjusted-gap statistic is at most 0.67449 (the cutoff for the two-sided first-stage test of zero adjusted control gap at the 50% significance level), and RCT-only GLS otherwise. Its primary 95% interval accounts for that choice over all true gaps. The selected-fit diagnostic uses the ordinary 95% interval from the chosen branch. The two adaptive-lasso intervals use the software and augmented RCT-only standard errors. Coverage is the percentage of the 1,000 intervals containing 0.25. Width is the mean interval length.

The [implementation guide](../../../docs/hctgls-implementation.html) shows how the bias bound determines the critical value for the calibrated GLS interval.

## Table S4b

The [50,000-trial summary](../reference/strata_50000.csv) compares fixed GLS at B = 0.25 with trial-only GLS. Each configuration uses replicate IDs 1 through 50,000, including the 1,000 in Table S4. Only these GLS comparisons were extended. The benchmark uses the same arm covariance estimator as fixed GLS. It is distinct from the adaptive-lasso interval using an augmented trial-only standard error in the last row of Table S4.

The generator uses seed 641830 plus the replicate ID. Within each ID, the four configurations share covariates, assignment, underlying random draws and external records. Trial outcomes can differ across configurations. The two fits use the same patients in each comparison. To repeat the extension from the repository root with four R workers, run

```r
system2(file.path(R.home('bin'), 'Rscript'),
        c('--vanilla', 'replication/simulation/paired/strata_50000.R', '4'))
```

The default output is `replication/simulation/results/strata_50000.csv`. The worker count is optional and defaults to one. A second argument changes the output filename. The script uses the study functions and the same fixed arm sizes as Table S4. The optional `gmp` package supports the numerical fallback for ill-conditioned covariance matrices.

For each method, coverage is the percentage of intervals containing the true effect of 0.25. The difference is fixed minus trial-only coverage in percentage points. The paired Monte Carlo standard error is 100 times the sample standard deviation of the within-trial difference of the two coverage indicators divided by the square root of 50,000. Table S4b rounds this difference only after averaging. The SE/SD ratio divides the mean estimated standard error by the empirical standard deviation of the estimates.

The four population gaps are 0, 0.10, 0 and 0.30. For the first three, the calibrated fixed interval covered 94.64% to 94.73% of the time. Its coverage was 93.87% for the last configuration, which exceeds the bound. Trial-only coverage was 93.93% to 94.16%. The mean SE/SD ratio was about 0.96 for both methods. The fixed-bound guarantee assumes a Gaussian experiment with known covariance and a valid bias bound. Here covariance was estimated from each trial and its external sample.

## Optional refit of Table S4

Install the R packages `MASS`, `glmnet`, `nleqslv`, `caret` and `gmp`. Run these commands from `replication/simulation/paired/`.

```sh
Rscript strata_comparison.R 1000 4
Rscript strata_summary.R
Rscript strata_intervals.R
Rscript strata_lasso_intervals.R
Rscript strata_exhibits.R
```

The first command fits the fixed GLS, TAP and adaptive-lasso estimates and saves their trial and full-borrowing reference fits. The second writes bias, root mean squared error, coverage, interval width and paired Monte Carlo errors. The third and fourth calculate the GLS and lasso interval diagnostics. The last command writes the six rows of Table S4 to `strata_results/paired_diagnostics.tex`. The direct lasso result is `acw.lasso` from the vendored version 0.5, with the software trial-only fallback when selection is empty. The article's subsequent matching cap is 150. The file `strata_selection.csv` reports how many replicates selected more than 150 controls before matching. Across the four settings, the 4,000 fits selected between 1 and 22 external controls each.

For a GLS-only refit paired with the archived lasso results, run `Rscript tap_intervals.R`, then `Rscript paired_table.R strata_results strata_results/paired_intervals.csv.gz`. The refit checks each trial-only, full and fixed GLS result against the archive before reusing the lasso results for the same generated trial.

To use another results directory, pass it as the fourth argument to `strata_comparison.R` (use `..` for the third argument) and as the single argument to each subsequent script.

The optional refit also saves the upstream combined estimate, `acw.final`. With one external source, version 0.5 uses the lasso trial-score variance in place of the cross-product with the AIPW trial score. This can affect its combination weights and standard error. Table S4 uses the direct `acw.lasso` output.
