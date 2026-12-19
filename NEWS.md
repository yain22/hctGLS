# hctGLS 0.3.2

* Preserve very small positive confidence levels in fixed-bound intervals
  and trial-only GLS jackknife intervals. Use the upper tail directly for
  fixed-bound intervals with confidence levels close to one. The paper's
  95% results are unchanged and remain reproducible at tag v0.3.1.

# hctGLS 0.3.1

* The clinical replication now propagates uncertainty in the fitted adjustment
  slopes and in the number of eligible participants within each retained arm.
  The revised covariance changes nine rounded confidence limits in Table S5.
  All eleven point estimates and the TAP decision are unchanged.
* New simulation fits retain the standardized control gap. The TAP replay
  uses it directly and flags historical pairs whose equal variances leave the
  first-stage decision unidentified. The direct TAP calculation also handles
  very small confidence and first-stage levels.
* The replication now includes the paired comparison of fixed-bound GLS
  and trial-only GLS over 50,000 trials per configuration (Table S4b).
  The original six interval procedures in Table S4 retain their common
  1,000 trials. The independent TAP validation includes trial-only RMSE.
