# Six-month continuous glucose monitoring analysis

The paper compares six-month change in glycated haemoglobin (HbA1c) between the 229 trial participants assigned to continuous glucose monitoring and the 213 assigned to control. All 442 had complete trial records. We fit the external regression using the 273 registry controls with six-month outcomes and average its predictions over the 440 trial participants who met the registry baseline criteria. One participant in each trial arm had baseline HbA1c of 10% or higher. Both contribute to the adjusted comparison of the two retained trial arms.

## Table S5 and the clinical forest plots

ANOVA compares the two randomized arm means. ANCOVA adjusts for baseline HbA1c, age, diabetes duration, sex and pump use with common slopes. Both use HC2 standard errors. Design-weighted Borrowing GLS combines the randomized GLS contrast with the adjusted external-minus-trial control gap using their estimated joint covariance. The fixed-bound interval accounts for the chosen bias allowance. As the bound increases, the fit approaches RCT-only GLS.

Run the following command from the repository root to reproduce Table S5 and the values plotted in Figure 2 and Supplementary Figure S12. It calculates the two RCT-only regression intervals from unrounded estimates and HC2 standard errors, and the five GLS-family results from the trial contrast, adjusted control gap and their joint covariance. The four external-control comparators and published trial results come from the reference tables. This replay uses base R and the package source included in the repository. [RCT-only regression inputs](reference/rct_benchmarks.csv) · [Aggregate GLS inputs](reference/design_moments.csv)

```sh
Rscript replication/clinical/paper_results.R
```

The outputs appear in `replication/clinical/results/`. Table S5 gives the estimate and approximate 95% interval for all eleven methods. Figure 2 shows ANOVA and ANCOVA under RCT-only, followed by the five Design-weighted Borrowing GLS rows (three fixed bounds, the RCT-only GLS limit and TAP). Figure S12 also includes unweighted full GLS, AIPW, ACW and adaptive lasso. Both figures include the reported intervals from DIAMOND, GOLD and CITY. GOLD compared end-of-period HbA1c in a crossover design. The other studies compared change from baseline. [JDRF results as printed](reference/trial_estimates.csv) · [Published trials and source articles](reference/published_trials.csv)

The first stage of TAP is a two-sided test of zero adjusted control gap. The CGM analysis and simulation comparisons use a first-stage significance level of 0.50. The clinical test gave `p = 0.0458`, so TAP selected the RCT-only estimate of −0.226 percentage points. Its selection-adjusted 95% interval was (−0.330, −0.122). The branch standard errors were 0.0490 under full borrowing and 0.0528 for RCT-only GLS. The sampling variance of TAP depends on the true gap. The file `tap_details.csv` reports those two standard errors, the TAP standard error at a true gap of zero, the test level, the interval level and its calibrated half-width.

## Refit the estimates from the clinical records

Obtain the two study archives directly from the Jaeb Center for Health Research under the custodian’s access terms. Use the JDRF randomized clinical trial archive and the longitudinal registry release dated 28 March 2025. The analysis and conclusions are the authors’ responsibility and have not been reviewed or approved by the study groups or the Jaeb Center. [JDRF trial, dataset 563](https://public.jaeb.org/dataset/563) and [T1D Exchange registry, dataset 536](https://public.jaeb.org/dataset/536).

Install the R packages `digest`, `MASS`, `caret`, `glmnet` and `nleqslv`. From the repository root, supply the trial and registry ZIP files. This command refits all eleven methods for Table S5. It also reproduces the clinical figure values, draws Figure S11, summarizes registry follow-up weights and fits the supplementary analysis without an upper HbA1c limit.

```sh
Rscript replication/clinical/reproduce.R --paper-only data/trial.zip data/registry.zip
```

To run the cutoff check, rebuild the registry with no upper HbA1c limit and evaluate the same trial comparison. At `B = 0.25`, this gives −0.229 percentage points using 297 external controls and all 442 trial profiles.

```sh
Rscript replication/clinical/full_trial.R --no-upper-limit data/trial.zip data/registry.zip replication/clinical/results/full_trial_no_upper_limit.csv
```

## Additional clinical analyses

The full run also requires `lpSolve` and includes additional sensitivity analyses and an optional patient bootstrap. The `--paper-only` command above skips the bootstrap.

```sh
Rscript replication/clinical/reproduce.R data/trial.zip data/registry.zip
```

The cohort readers use the designated baseline and week-26 central-laboratory measurements in the trial. For the registry they find the earliest eligible visit with baseline nonuse of continuous monitoring, then the HbA1c measurement closest to month 6 within months 5–7 inclusive. Measurements equally far from month 6 are resolved in favor of the earlier date. The [synthetic endpoint test](tests/registry-endpoint.R) exercises both boundaries, ties and assay priority. All private patient-level processing takes place locally. The runner builds a temporary cohort cache once and removes it after the R analyses.

The driver builds the cohorts, fits the trial and external regressions, and writes the treatment contrasts. It also computes the three clinical projections, checks their derivatives and estimates uncertainty in the fitted adjustment slopes. The optional bootstrap resamples patients 3,000 times to assess sampling variability in quantities such as the adjusted external-minus-trial control gap. Its results are written separately to `bootstrap.csv`. Outputs are in `replication/clinical/results/`, apart from `replication/clinical/borrowing_sensitivity.pdf`.

| Files in `results/` | Contents |
| --- | --- |
| `rct_benchmarks.csv` | ANOVA and ANCOVA estimates, HC2 standard errors and 95% intervals for the 442 complete trial records |
| `affine.csv`, `adaptive_intervals.csv` | Trial-only, raw and response-weighted borrowing estimates and working intervals |
| `summaries.csv`, `external_coefficients.csv`, `*_coefficient_covariance.csv` | Transported predictions, regression coefficients and the full coefficient covariance of each fit |
| `response_weights.csv`, `covariates.csv`, `joint_support.csv` | Registry follow-up, covariate balance and overlap |
| `arm_retention.csv`, `cohort_arm_retention.csv` | Eligibility and follow-up in the randomized arms |
| `nonresponse_shift.csv` | Fixed-weight sensitivity to a difference in mean response between measured and unmeasured registry outcomes |
| `stratified_gls.csv`, `stratified_intervals.csv` | Working sensitivity analyses using approximate trial randomization strata |
| `full_trial.csv` | `Complete trial` gives the 442-participant contrasts and approximate intervals. The additional `Shared eligibility` rows give a separate contrast restricted to 440 participants. |
| `full_trial_unweighted.csv`, `clinical_comparators.csv` | Unit-weight full GLS and the three augmented or selective comparators. The adaptive-lasso fit selected 15 registry controls. |
| `projections.csv`, `paired_changes.csv`, `curvature_decomposition.csv` | Raw, response-weighted and quadratic predictions, paired changes and their standard errors |
| `missing_outcome_envelope.csv`, `clinical_projection.pdf` | Sensitivity to missing registry outcomes and the clinical projection figure |
| `retained_slopes.csv` | Uncertainty from estimating the adjustment slopes |
| `bootstrap.csv` | Optional diagnostic only. Patient-bootstrap standard errors and percentile intervals |
| `known_sampling_experiment.csv` | Bias and root mean squared error over 3000 imposed probability samples of the 273 measured registry controls |
| `adaptive_points.csv`, `calibration_check.csv` | Inputs and checks for the complete adaptive borrowing rules |

The primary effect analysis uses response probabilities estimated in the 18,571 registry patients with complete baseline covariates. The imposed sampling experiment uses known probabilities in the 273 people with measured outcomes and an observed complete-cohort benchmark. The `design_` method names in the primary output refer to the fitted response-weighted regression. Table S5 illustrates discrepancy bounds of 0, 0.25 and 0.50 HbA1c percentage points and TAP with a first-stage significance level of 0.50.

The paper-only refit writes the counts for Figure S8 to `figure_s8_flow.csv`. For Figure S9, `outcome_visits.csv` gives each visit mean and its pointwise 95% interval, and `outcome_changes.csv` gives the group means and quantiles of paired change. For Figure S10, `clinical_balance.csv` and `clinical_source_scores.csv` describe trial membership among 440 trial profiles and 273 registry responders. The paired projection changes and missing-outcome sensitivity results produce `clinical_projection.pdf` for Figure S11.

The [repository map](../../README.md#repository-map) also lists three diagrams of sampling and borrowing and the eleven treatment-effect estimates with 95% confidence intervals in Figure S6. To draw these in base R, supply an output directory from the repository root.

```sh
Rscript replication/illustrations.R results/illustrations
```
