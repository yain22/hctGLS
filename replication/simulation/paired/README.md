# Paired comparison of bounded GLS and adaptive-lasso borrowing

The same trial of 200 treated and 80 concurrent controls and the same 120 external controls are used for both methods in each replicate. Four settings change which baseline groups have a discrepancy. The trial effect is 0.25 and the fixed GLS allowance is 0.10 in all settings. The external design weights are equal in this experiment.

Install the R packages `MASS`, `glmnet`, `nleqslv` and `caret`. Run from this directory:

```sh
Rscript strata_comparison.R 1000 4
Rscript strata_summary.R
Rscript strata_intervals.R
Rscript strata_lasso_intervals.R
Rscript strata_exhibits.R
```

The first command fits both methods on 1,000 replicates per setting. The second writes bias, root mean squared error, coverage, interval width and paired Monte Carlo errors. The third holds the GLS estimates fixed and compares its ordinary and bounded-bias critical values. The fourth holds the direct lasso estimates fixed and checks the scale of the returned standard error against the trial-only augmented standard error. This is a simulation diagnostic, not a general variance estimator. The last command writes LaTeX table rows to `strata_results/`. The direct lasso result is `acw.lasso` from the vendored version 0.5, with the software trial-only fallback when selection is empty. The paired design makes the matching cap nonbinding.

The extra acw.final row preserves the upstream combined estimate for reproducibility. With one external source, version 0.5 uses the lasso trial-score variance in place of the cross-product with the AIPW trial score. This can affect its combination weights and standard error. Both paper tables use the direct acw.lasso output.
