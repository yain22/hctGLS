"""Draw Gaussian borrowing curves and known-covariance coverage for the example."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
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

def coverage(c):
    # Integrate against N(t,1), breaking at the jumps of the thresholded rule.
    result = np.zeros_like(t)
    nodes, weights = leggauss(96)
    for left, right in [(-14., -z), (-z, z), (z, bound+14.)]:
        v = (right-left)/2 * nodes + (right+left)/2
        g = np.zeros_like(v)
        outside = np.abs(v) > z
        g[outside] = v[outside] - 1/v[outside]
        shift = r*(t[:, None]-g)
        probability = ndtr(c-shift) - ndtr(-c-shift)
        density = np.exp(-.5*(v-t[:, None])**2)/np.sqrt(2*np.pi)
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
