"""Paired oracle and estimated-covariance coverage at an interior and boundary gap."""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import ndtr, ndtri

HERE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results/gaussian")
HERE.mkdir(parents=True, exist_ok=True)
from calibration import calibrate_row, coverage_factory

N = (25, 25, 50)
SD = .5
B = .5
REPS = 20000
METHODS = ("Trial only", "Full GLS", "Fixed-$B$ GLS", "Thresholded REML")
Z975 = ndtri(.975)


def scales(variances):
    vt, vc, ve = variances
    s = np.sqrt(vc + ve)
    w = vc / (vc + ve)
    sigma = np.sqrt(vt + vc * ve / (vc + ve))
    return s, w, sigma, w * s / sigma


def critical_bins(r, s):
    return np.stack((np.ceil(r / .025), np.ceil(B / s / .25))).astype(int)


def folded_critical(bias_ratio):
    low = np.zeros_like(bias_ratio)
    high = bias_ratio + 9.
    for _ in range(40):
        mid = (low + high) / 2
        above = ndtr(mid - bias_ratio) - ndtr(-mid - bias_ratio) >= .95
        low, high = np.where(above, low, mid), np.where(above, mid, high)
    return high


def intervals(variances, means, threshold_critical):
    vt, vc, ve = variances
    trial, control, external = means
    s, w, sigma, _ = scales(variances)
    D = external - control
    T = D / s
    psi = np.array(T)
    above = abs(T) > Z975
    psi[above] = 1 / T[above]
    fixed = vc / (vc + ve + B**2)
    fixed_se = np.sqrt(vt + (1 - fixed)**2 * vc + fixed**2 * ve)
    trial_est = trial - control
    estimates = (trial_est, trial_est - w * D, trial_est - fixed * D, trial_est - w * s * psi)
    widths = (Z975*np.sqrt(vt + vc), Z975*sigma,
              fixed_se*folded_critical(B*fixed/fixed_se), sigma*threshold_critical)
    return [(abs(est) <= width).astype(float) for est, width in zip(estimates, widths)]


rng = np.random.default_rng(20261126)
means, empirical = [], []
for n in N:
    outcomes = rng.normal(scale=SD, size=(REPS, n))
    means.append(outcomes.mean(axis=1))
    empirical.append(outcomes.var(axis=1, ddof=0) / n)
oracle = SD**2 / np.array(N)
s0, _, _, r0 = scales(oracle)
s_hat, _, _, r_hat = scales(empirical)
oracle_key = tuple(critical_bins(r0, s0))
fit_keys = critical_bins(r_hat, s_hat).T
all_keys = np.unique(np.vstack((oracle_key, fit_keys)), axis=0)
critical = {}
for ri in np.unique(all_keys[:, 0]):
    bounds = all_keys[all_keys[:, 0] == ri, 1] * .25
    calibrated = calibrate_row(("design_REML_95", ri * .025, bounds, "."))
    for row in calibrated:
        critical[ri, round(row["critical_b_upper"] / .25)] = row["critical_value"]
c0 = critical[oracle_key]
c_hat = np.array([critical[tuple(key)] for key in fit_keys])

# Locate minimum actual coverage at the oracle rule's implemented critical value.
def probability(t):
    fn = coverage_factory("design_REML_95", r0, B/s0, HERE, np.atleast_1d(t), order=40)
    return fn(c0)

grid = np.linspace(0, B/s0, 501)
worst = int(np.argmin(probability(grid)))
assert 0 < worst < len(grid)-1
minimum = minimize_scalar(lambda t: probability(t)[0], method="bounded",
                          bounds=(grid[worst-1], grid[worst+1]),
                          options={"xatol": 1e-10})
assert minimum.success
gaps = {"Interior": minimum.x*s0, "Boundary": B}
rows = []
table = []
for setting, gap in gaps.items():
    both_signs = []
    for sign in (-1, 1):
        observed = (means[0], means[1], means[2] + sign*gap)
        both_signs.append((intervals(oracle, observed, c0), intervals(empirical, observed, c_hat)))
    for j, method in enumerate(METHODS):
        known, fitted = np.array(both_signs)[:, :, j, :].transpose(1,0,2)
        for label, K, E in (("negative", known[0], fitted[0]), ("positive", known[1], fitted[1]),
                            ("sign average", known.mean(axis=0), fitted.mean(axis=0))):
            diff = E - K
            rows.append(dict(setting=setting, sign=label, method=method, replications=REPS,
                             absolute_gap=gap, standardized_abs_gap=gap/s0,
                             oracle_r=r0, oracle_critical_threshold_reml=c0,
                             integral_threshold_reml=probability(gap/s0)[0],
                             coverage_oracle=K.mean(), coverage_feasible=E.mean(),
                             mcse_oracle=K.std(ddof=1)/np.sqrt(REPS),
                             mcse_feasible=E.std(ddof=1)/np.sqrt(REPS),
                             paired_difference=diff.mean(), paired_mcse=diff.std(ddof=1)/np.sqrt(REPS)))
            if label == "sign average":
                table.append(f"{setting if j == 0 else ''} & {method} & {100*K.mean():.2f} & "
                             f"{100*E.mean():.2f} & {100*diff.mean():+.2f} & "
                             f"{100*diff.std(ddof=1)/np.sqrt(REPS):.2f} " + r"\\")

with (HERE/"covariance_stress.csv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
with (HERE/"covariance_table.tex").open("w", encoding="utf-8") as stream:
    stream.write(r"\begin{tabular}{@{}llrrrr@{}}\toprule" + "\n")
    stream.write(r"Gap magnitude & Interval & Oracle & Feasible & Difference & MCSE\\\midrule" + "\n")
    stream.write("\n".join(table) + "\n" + r"\bottomrule\end{tabular}" + "\n")
print(f"Oracle s={s0:.6f}, r={r0:.6f}, thresholded REML critical value={c0:.6f}.")
print(f"Interior |delta|={gaps['Interior']:.6f}, |t|={minimum.x:.6f}, coverage={minimum.fun:.6f}.")
print("\n".join(table))
