"""Draw Gaussian borrowing curves and known-covariance coverage for the example."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, ndtri
from numpy.polynomial.legendre import leggauss

import sys
root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results/gaussian")
root.mkdir(parents=True, exist_ok=True)
with (root / "covariance_stress.csv").open(newline="") as stream:
    inputs = next(csv.DictReader(stream))
r = float(inputs["oracle_r"])
critical = float(inputs["oracle_critical_threshold_reml"])
s = .5 * np.sqrt(1/25 + 1/50)
bound = .5 / s
z = ndtri(.975)
t = np.linspace(0, bound, 301)

def coverage(c, standardized_gaps=None):
    # Integrate against N(t,1), breaking at the jumps of the thresholded rule.
    if standardized_gaps is None:
        standardized_gaps = t
    t_grid = np.atleast_1d(standardized_gaps)
    result = np.zeros_like(t_grid, dtype=float)
    nodes, weights = leggauss(96)
    for left, right in [(-14., -z), (-z, z), (z, bound+14.)]:
        v = (right-left)/2 * nodes + (right+left)/2
        g = np.zeros_like(v)
        outside = np.abs(v) > z
        g[outside] = v[outside] - 1/v[outside]
        shift = r*(t_grid[:, None]-g)
        probability = ndtr(c-shift) - ndtr(-c-shift)
        density = np.exp(-.5*(v-t_grid[:, None])**2)/np.sqrt(2*np.pi)
        result += (right-left)/2 * ((density*probability) @ weights)
    return result

fig, (rules, cov) = plt.subplots(1, 2, figsize=(8.1, 3.5))
u = np.linspace(0, 4.1, 420)
rules.plot(u, u, color="#343b45", label="Full GLS")
rules.plot(u, np.where(u <= 1, u, 1/np.maximum(u, 1)), color="#007d7d", label="REML")
line = rules.plot([0, z], [0, z], color="#9c355d", label="Thresholded REML")[0]
tail = np.linspace(z, 4.1, 200)
rules.plot(tail, 1/tail, color=line.get_color())
rules.scatter([z], [1/z], facecolors="white", edgecolors=line.get_color(), s=18, zorder=4)
rules.scatter([z], [z], color=line.get_color(), s=15, zorder=4)
rules.plot(u, np.minimum(u, 1.345), "--", color="#976514", label="L1, cutoff 1.345")
rules.set(xlabel=r"Observed discrepancy $T$", ylabel=r"Retained adjustment $\psi(T)$",
          xlim=(0, 4.1), ylim=(-.06, 4.1), title="A   How much is borrowed?")
full = ndtr(z-r*t)-ndtr(-z-r*t)
protected = coverage(critical)
unguarded = coverage(z)
cov.plot(t, 100*full, color="#343b45", label="Full GLS, zero-gap interval")
cov.plot(t, 100*unguarded, color="#9c355d", linestyle="--", label="Thresholded, uncalibrated")
cov.plot(t, 100*protected, color="#007d7d", label="Thresholded, calibrated")
cov.axhline(95, color=".55", linewidth=.8, linestyle=":")
worst = np.argmin(protected)
cov.scatter(t[worst], 100*protected[worst], color="#007d7d", s=19, zorder=3)
cov.set(xlabel=r"True discrepancy $|\delta|/s_*$", ylabel="Coverage (%)",
        xlim=(0, bound), ylim=(0, 101), title="B   Which gaps are protected?")
for ax in (rules, cov):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8)
    ax.set_title(ax.get_title(), fontsize=10, fontweight="semibold")
    ax.grid(axis="y", color=".91", linewidth=.6)
    ax.set_axisbelow(True)
rules.legend(frameon=False, fontsize=7.3, loc="upper left")
cov.legend(frameon=False, fontsize=7.3, loc="lower left")
fig.tight_layout(w_pad=2.0)
fig.savefig(root/"coverage_geometry.pdf", metadata={"CreationDate": None, "ModDate": None})
assert abs(protected[worst] - float(inputs["integral_threshold_reml"])) < 2e-6
plt.close(fig)

# Figure 2 in the article. Panel (a) allows a standardized bias up to one.
bias = np.linspace(0, 1, 201)
def fixed_coverage(c, v):
    return ndtr(c-v) - ndtr(-c-v)

folded = brentq(lambda c: fixed_coverage(c, 1) - .95, z, z+1)
fig, (fixed, thresholded) = plt.subplots(1, 2, figsize=(7.3, 3.0))
fixed.plot(bias, 100*fixed_coverage(z, bias), "k--")
fixed.plot(bias, 100*fixed_coverage(folded, bias), "k-")
fixed.set(title="(a) Fixed external weight", xlabel=r"Absolute standardized bias $|v|$",
          ylabel="Coverage (%)", xlim=(0, 1), ylim=(80, 100), xticks=[0, .5, 1])

# Panel (b) uses the gap in outcome units. Refine the minimum between grid points.
minimum = minimize_scalar(lambda u: coverage(critical, u)[0],
                          bounds=(t[worst-1], t[worst+1]), method="bounded")
thresholded.plot(s*t, 100*protected, "k-")
thresholded.plot(s*minimum.x, 100*minimum.fun, "ko", markersize=4)
thresholded.set(title="(b) Thresholded borrowing", xlabel=r"Absolute gap $|\delta|$",
                xlim=(0, .5), ylim=(94, 100), xticks=[0, .25, .5])
for panel in (fixed, thresholded):
    panel.axhline(95, color=".4", linestyle=":", linewidth=.8)
    panel.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(root/"figure2.pdf", metadata={"CreationDate": None, "ModDate": None})
