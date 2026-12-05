# Table S4. Paired interval comparison

From the repository root, run `Rscript reproduce_tables.R`. The script uses base R to summarize the archived replicate-level fits and writes Table S4 to `results/tables/table_s4.csv`, alongside Tables 1 and S3.

The same trial of 200 treated and 80 concurrent controls and the same 120 external controls are used for both methods in each replicate. Four settings change which baseline groups have a discrepancy. The trial effect is 0.25 and the fixed GLS allowance is 0.10 in all settings. The external design weights are equal in this experiment.

Within each setting, Table S4 compares two intervals around the same GLS estimate (calibrated and ordinary) and two around the same adaptive-lasso estimate (software and RCT-only standard errors). Coverage is the percentage of the 1,000 intervals containing 0.25. Width is the mean interval length.

The [implementation guide](https://yain22.github.io/hctGLS/hctgls-implementation.html) shows how the bias bound determines the critical value for the calibrated GLS interval.

## Optional refit

Install the R packages `MASS`, `glmnet`, `nleqslv`, `caret` and `gmp`. Run these commands from `replication/simulation/paired/`.

```sh
Rscript strata_comparison.R 1000 4
Rscript strata_summary.R
Rscript strata_intervals.R
Rscript strata_lasso_intervals.R
Rscript strata_exhibits.R
```

The first command fits both methods on 1,000 replicates per setting. The second writes bias, root mean squared error, coverage, interval width and paired Monte Carlo errors. The third and fourth calculate the GLS and lasso interval diagnostics. The last command writes LaTeX table rows to `strata_results/`. The direct lasso result is `acw.lasso` from the vendored version 0.5, with the software trial-only fallback when selection is empty. The paired design makes the matching cap nonbinding.

To use another results directory, pass it as the fourth argument to `strata_comparison.R` (use `..` for the third argument) and as the single argument to each subsequent script.

The optional refit also saves the upstream combined estimate, `acw.final`. With one external source, version 0.5 uses the lasso trial-score variance in place of the cross-product with the AIPW trial score. This can affect its combination weights and standard error. Table S4 uses the direct `acw.lasso` output.
