"""Recompute the paper's simulation summaries and exhibits from paired replicates."""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

reference = Path(__file__).resolve().parents[1] / "reference"
here = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results")
here.mkdir(parents=True, exist_ok=True)
method_names = {
    "trial_gls": "Trial-only GLS",
    "raw_gls": "Raw GLS",
    "AIPW_R": "AIPW-R",
    "Gao_paper_ACW": "Baseline ACW",
    "Gao_official_acw.lasso": r"Direct \texttt{acw.lasso}",
    "design_gls": "Full GLS",
    "design_gls_B05": "Fixed-$B$ GLS",
    "design_REML": "REML",
    "design_REML_95": "Thresholded REML",
    "design_L1_1345": r"$L_1$, $c=1.345$",
    "design_L1_196": r"$L_1$, $c=1.96$",
    "design_L1_EB": r"$L_1$, empirical Bayes",
}
cells = [("S0", 1), ("S1", 1), ("S2", 1), ("S2", 2), ("S3", 1), ("S4", 1)]
cell_labels = ["S0", "S1", "S2 linear", "S2 quadratic", "S3", "S4"]
groups = defaultdict(list)
source_file = Path(sys.argv[1]) if len(sys.argv) > 1 else reference / "replicates.csv.gz"
open_input = gzip.open if source_file.suffix == ".gz" else open
with open_input(source_file, "rt", newline="", encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["method"] not in method_names:
            continue
        if row.get("error", "ok") != "ok":
            raise ValueError(f"Failed simulation replicate: {row['rep']}")
        key = (row["scenario"][:2], int(row["degree"]), row["method"])
        groups[key].append((int(row["rep"]), float(row["estimate"]), float(row["halfwidth"])))

def mcse(values):
    return np.std(values, ddof=1) / np.sqrt(len(values))

metrics = ["bias", "rmse", "coverage", "width"]
outputs = {}
for scenario, degree in cells:
    trial_rows = sorted(groups[scenario, degree, "trial_gls"])
    trial_ids, trial_estimates, trial_halfwidths = np.array(trial_rows).T
    assert len(trial_ids) >= 2 and np.array_equal(trial_ids, np.arange(1, len(trial_ids)+1))
    trial_coverage = (np.abs(trial_estimates) <= trial_halfwidths).astype(float)
    for method in method_names:
        rep, estimate, halfwidth = np.array(sorted(groups[scenario, degree, method])).T
        assert np.array_equal(rep, trial_ids)
        assert np.isfinite(estimate).all() and (np.isfinite(halfwidth) & (halfwidth > 0)).all()
        squared = estimate**2
        coverage = (np.abs(estimate) <= halfwidth).astype(float)
        width = 2 * halfwidth
        rmse = np.sqrt(squared.mean())
        delta_mse = squared - trial_estimates**2
        delta_cov = coverage - trial_coverage
        outputs[scenario, degree, method] = dict(
            scenario=scenario, degree=degree, method=method, replicates=len(rep),
            bias=estimate.mean(), rmse=rmse, coverage=coverage.mean(), width=width.mean(),
            bias_mcse=mcse(estimate), rmse_mcse=mcse(squared) / (2 * rmse),
            coverage_mcse=mcse(coverage), width_mcse=mcse(width),
            mse_difference_vs_trial=delta_mse.mean(), mse_difference_mcse=mcse(delta_mse),
            coverage_difference_vs_trial=delta_cov.mean(), coverage_difference_mcse=mcse(delta_cov),
            lower_limit_positive_null=(estimate > halfwidth).mean(),
            lower_limit_positive_at_025=(estimate + .25 > halfwidth).mean(),
            lower_limit_positive_at_05=(estimate + .5 > halfwidth).mean(),
        )

with (here / "performance.csv").open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=next(iter(outputs.values())).keys())
    writer.writeheader()
    writer.writerows(outputs.values())

for first in (0, 2, 4):
    labels = cell_labels[first:first + 2]
    contents = [
        r"\begin{table}[!htbp]\centering",
        rf"\caption{{Treatment-effect operating characteristics in {labels[0]} and {labels[1]}.}}"
        rf"\label{{tab:sim-supp-{first}}}",
        r"\small\setlength{\tabcolsep}{3.5pt}",
        r"\begin{tabular}{@{}lrrrr@{\quad}rrrr@{}}\toprule",
        rf"& \multicolumn{{4}}{{c}}{{{labels[0]}}} & \multicolumn{{4}}{{c}}{{{labels[1]}}}\\",
        r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}",
        r"Method & Bias & RMSE & Cov.\ (\%) & Width & Bias & RMSE & Cov.\ (\%) & Width\\\midrule",
    ]
    for method, label in method_names.items():
        if method == "design_gls":
            contents.append(r"\midrule")
        values = []
        for scenario, degree in cells[first:first + 2]:
            result = outputs[scenario, degree, method]
            for key in metrics:
                value = result[key]
                value = 0 if abs(value) < .0005 else value
                values.append(f"{100 * value:.1f}" if key == "coverage" else f"{value:.3f}")
        contents.append(" & ".join([label] + values) + r"\\")
    contents.extend([r"\bottomrule\end{tabular}", r"\end{table}"])
    (here / f"table_{first}.tex").write_text("\n".join(contents) + "\n", encoding="utf-8")

shown = [
    ("trial_gls", "Trial-only GLS", "o", "#494949"),
    ("raw_gls", "Raw GLS", "s", "#a14816"),
    ("design_gls", "Full GLS", "^", "#18679d"),
    ("design_gls_B05", "Fixed-$B$ GLS", "D", "#34775f"),
    ("design_REML", "REML", "P", "#7a508d"),
]
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
fig, axes = plt.subplots(1, 3, figsize=(8.3, 3.55))
ylabs = ["Root mean squared error", "Coverage (%)", "Mean interval width"]
for ax, metric, ylabel in zip(axes, ["rmse", "coverage", "width"], ylabs):
    for offset, (method, label, marker, color) in enumerate(shown):
        values = [outputs[s, d, method][metric] for s, d in cells]
        if metric == "coverage":
            values = np.array(values) * 100
        ax.scatter(np.arange(6) + (offset-2)*.14, values, marker=marker, color=color, s=21)
    if metric == "coverage":
        ax.axhline(95, color="#777777", linestyle="--", lw=.8, zorder=0)
        ax.set(ylim=(-4, 104), yticks=[0, 25, 50, 75, 100])
    ax.set_ylabel(ylabel)
    ax.set_xticks(range(6), ["S0", "S1", "S2\nL", "S2\nQ", "S3", "S4"])
    ax.set_xlim(-.48, 5.48)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dedede", linewidth=.55)
    ax.set_axisbelow(True)
handles = [Line2D([], [], linestyle="none", marker=m, color=c, markersize=5, label=l)
           for _, l, m, c in shown]
fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, handletextpad=.3)
fig.subplots_adjust(left=.075, right=.99, bottom=.24, top=.98, wspace=.49)
fig.savefig(here/"performance.pdf", metadata={"Title": "Paired simulation operating characteristics",
                                             "Creator": "Matplotlib", "CreationDate": None})
plt.close(fig)

# Compare methods on the same data, including the two bases fitted in S2.
contrasts = [
    ("S0", "Full versus trial only", (1, "design_gls"), (1, "trial_gls")),
    ("S1", "Full versus raw", (1, "design_gls"), (1, "raw_gls")),
    ("S2", "Full, quadratic versus linear", (2, "design_gls"), (1, "design_gls")),
    ("S3", "REML versus full", (1, "design_REML"), (1, "design_gls")),
    ("S3", "Fixed-$B$ versus trial only", (1, "design_gls_B05"), (1, "trial_gls")),
    ("S4", "Raw versus full", (1, "raw_gls"), (1, "design_gls")),
    ("S0", r"Direct \texttt{acw.lasso} versus trial only", (1, "Gao_official_acw.lasso"), (1, "trial_gls")),
]
paired_lines = [
    r"\begin{tabular}{@{}llrrr@{}}\toprule",
    r"Setting & Contrast & $10^3\Delta$MSE & $\Delta$Coverage (pp) & $10^3\Delta$Width\\\midrule",
]
for scenario, label, a, b in contrasts:
    ids_a, est_a, half_a = np.array(sorted(groups[scenario, *a])).T
    ids_b, est_b, half_b = np.array(sorted(groups[scenario, *b])).T
    assert np.array_equal(ids_a, ids_b)
    changes = [1000*(est_a**2-est_b**2),
               100*((abs(est_a)<=half_a).astype(int)-(abs(est_b)<=half_b).astype(int)),
               2000*(half_a-half_b)]
    paired_lines.append(" & ".join([scenario, label] +
                        [f"{d.mean():+.2f} ({mcse(d):.2f})" for d in changes]) + r"\\")
paired_lines.append(r"\bottomrule\end{tabular}")
(here / "paired_table.tex").write_text("\n".join(paired_lines)+"\n", encoding="utf-8")

shrinkage_rows = [
    ("design_gls_B05", "Fixed-$B$ GLS"), ("design_REML", "REML"),
    ("design_REML_95", "Thresholded REML"), ("design_L1_1345", "$L_1$, $c=1.345$"),
    ("design_L1_196", "$L_1$, $c=1.96$"), ("design_L1_EB", "$L_1$, empirical Bayes"),
]
fractions = np.empty((len(shrinkage_rows),len(cells)))
for col, (scenario,degree) in enumerate(cells):
    trial = np.array(sorted(groups[scenario,degree,"trial_gls"]))[:,1]
    full = np.array(sorted(groups[scenario,degree,"design_gls"]))[:,1]
    change = full-trial
    defined = np.abs(change) > 1e-12
    if not np.all(defined):
        print(f"{scenario}, degree {degree}: retention undefined for "
              f"{np.count_nonzero(~defined)} of {len(defined)} replicates")
    for j,(key,label) in enumerate(shrinkage_rows):
        est = np.array(sorted(groups[scenario,degree,key]))[:,1]
        ratio = (est-trial)[defined]/change[defined]
        assert np.all((ratio >= -1e-7) & (ratio <= 1+1e-7))
        fractions[j,col] = ratio.mean() if ratio.size else np.nan

fig, ax = plt.subplots(figsize=(6.6,2.9))
ax.imshow(fractions, cmap="Blues", vmin=0, vmax=1, aspect="auto", interpolation="none")
ax.set_yticks(range(len(shrinkage_rows)), [m[1] for m in shrinkage_rows])
ax.set_xticks(range(len(cells)), ["S0", "S1", "S2 linear", "S2 quadratic", "S3", "S4"], fontsize=9)
ax.xaxis.tick_top()
ax.tick_params(axis="both", length=0, pad=5)
for row,col in np.ndindex(fractions.shape):
    v=fractions[row,col]
    label = f"{100*v:.0f}%" if np.isfinite(v) else "N/A"
    ax.text(col,row,label,ha="center",va="center",color="white" if v>.64 else "#141f2b")
ax.spines[:].set_visible(False)
fig.subplots_adjust(left=.224, right=.99, top=.88, bottom=.02)
fig.savefig(here/"adjustment_retained.pdf",
            metadata={"Title":"Mean fractions of the full GLS adjustment retained", "Creator":"Matplotlib","CreationDate":None})
plt.close(fig)
