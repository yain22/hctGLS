# Six-month continuous glucose monitoring analysis

This analysis combines randomized treatment and concurrent-control information from the JDRF continuous glucose monitoring trial with a regression summary from the T1D Exchange registry. It estimates a descriptive contrast in six-month change in glycated haemoglobin for the 440 eligible trial participants with complete records.

## Data

Obtain the two study archives directly from the Jaeb Center for Health Research under the custodian’s access terms. Use the JDRF randomized clinical trial archive and the longitudinal registry release dated 28 March 2025. The analysis and conclusions are the authors’ responsibility and have not been reviewed or approved by the study groups or the Jaeb Center. [JDRF trial, dataset 563](https://public.jaeb.org/dataset/563) and [T1D Exchange registry, dataset 536](https://public.jaeb.org/dataset/536).

## Reproduce the analysis

Install R with the packages `digest` and `lpSolve`. From the repository root, supply the trial and registry ZIP files to the R driver.

```sh
Rscript replication/clinical/reproduce.R data/trial.zip data/registry.zip
```

The cohort readers use the designated baseline and week-26 central-laboratory measurements in the trial. For the registry they find the earliest eligible visit with baseline nonuse of continuous monitoring, then the HbA1c measurement closest to month 6 within months 5–7 inclusive. Measurements equally far from month 6 are resolved in favor of the earlier date. The [synthetic endpoint test](tests/registry-endpoint.R) exercises both boundaries, ties and assay priority. All private patient-level processing takes place locally. The runner builds a temporary cohort cache once and removes it after the R analyses.

The scripts write aggregate CSVs under `replication/clinical/results/` and produce `replication/clinical/borrowing_sensitivity.pdf`. The table lists the principal outputs.

| Files in `results/` | Contents |
| --- | --- |
| `affine.csv`, `adaptive_intervals.csv` | Trial-only, raw and response-weighted borrowing estimates and working intervals |
| `summaries.csv`, `external_coefficients.csv`, `*_coefficient_covariance.csv` | Transported predictions, regression coefficients and the full coefficient covariance of each fit |
| `response_weights.csv`, `covariates.csv`, `joint_support.csv` | Registry follow-up, covariate balance and overlap |
| `arm_retention.csv`, `cohort_arm_retention.csv` | Eligibility and follow-up in the randomized arms |
| `nonresponse_shift.csv` | Fixed-weight sensitivity to a difference in mean response between measured and unmeasured registry outcomes |
| `stratified_gls.csv`, `stratified_intervals.csv` | Working sensitivity analyses using approximate trial randomization strata |
| Full trial and eligible subset | Running the R driver also writes full_trial.csv, containing aggregate effect estimates and working intervals for all complete trial patients and for patients meeting the common eligibility criteria. |
| `known_sampling_experiment.csv` | Bias and root mean squared error over 3000 imposed probability samples of the 273 measured registry controls |
| `adaptive_points.csv`, `calibration_check.csv` | Inputs and checks for the complete adaptive borrowing rules |

The primary effect analysis uses response probabilities estimated in the 18,571 registry patients with complete baseline covariates. The imposed sampling experiment uses known probabilities in the 273 people with measured outcomes and an observed complete-cohort benchmark. The `design_` method names in the primary output refer to the fitted response-weighted regression. The primary clinical adaptive intervals use a discrepancy bound of 0.10 HbA1c percentage points. The proxy-stratified thresholds use the same point rule and the archived sensitivity intervals use a bound of 0.50.
