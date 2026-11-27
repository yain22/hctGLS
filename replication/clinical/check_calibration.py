"""Recompute Gaussian coverage independently from the two aggregate clinical tables."""
import csv
from math import ceil, exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erfcx, ndtr, ndtri, roots_legendre


RESULTS = Path(__file__).resolve().parent / "results"
SQRT_2PI = sqrt(2 * pi)


def mills(x):
    return sqrt(pi / 2) * erfcx(x / sqrt(2))


def eb_score(rate, u):
    # Derivative of the log normal-Laplace marginal density in the rate.
    left, right = mills(rate - u), mills(rate + u)
    return 1 / rate + ((rate - u) * left + (rate + u) * right - 2) / (left + right)


EB_KINK = brentq(lambda u: eb_score(u, u), 1.2, 1.7, xtol=1e-14)
KINK = {
    "design_REML": 1.0, "design_REML_95": ndtri(.975),
    "design_L1_1345": 1.345, "design_L1_196": 1.96, "design_L1_EB": EB_KINK,
}


def retained(u, method):
    v = abs(u)
    cutoff = KINK[method]
    if v <= cutoff:
        return u
    if method.startswith("design_REML"):
        return 1 / u
    if method == "design_L1_EB":
        cutoff = brentq(eb_score, 1e-6, v, args=(v,), xtol=2e-14)
    return np.copysign(cutoff, u)


def check_eb_maxima(limit, observed):
    # Compare the retained cutoff with a direct search over the marginal density,
    # including the limiting point mass (log density ratio zero).
    rates = np.unique(np.r_[np.geomspace(.001, 100, 800), np.geomspace(100, 1e4, 60)])
    locations = np.unique(np.r_[np.linspace(0, limit, 221), .99, 1, 1.001, 1.1, 1.2,
                                1.3, 1.4, 1.42, EB_KINK, EB_KINK + 1e-5, observed,
                                18.75, 20, 21, 22])
    difference = 0.
    for u in locations:
        def log_ratio(c):
            return np.log(c / 2) + np.log(mills(c - u) + mills(c + u))

        values = log_ratio(rates)
        peaks = np.where((values[1:-1] > values[2:]) &
                         (values[1:-1] >= values[:-2]))[0] + 1
        best, rate = 0., np.inf
        for j in peaks:
            fit = minimize_scalar(lambda x: -log_ratio(np.exp(x)), method="bounded",
                                  bounds=np.log(rates[[j - 1, j + 1]]),
                                  options={"xatol": 1e-13})
            if -fit.fun > best + 1e-10:
                best, rate = -fit.fun, np.exp(fit.x)
        difference = max(difference, abs(min(u, rate) - retained(u, "design_L1_EB")))
    print(f"EB marginal-density check at {len(locations)} points, maximum "
          f"absolute difference in retained cutoff {difference:.2g}")
    assert difference < 2e-6


def quadrature_nodes(method, limit):
    # Integrate in T, splitting at each rule boundary and at each integer.
    grid = np.unique(np.r_[np.arange(-limit, limit + 1), -KINK[method], KINK[method]])
    base, weights = roots_legendre(28)
    lo, hi = grid[:-1, None], grid[1:, None]
    nodes = ((hi + lo) / 2 + (hi - lo) * base / 2).ravel()
    weights = ((hi - lo) * weights / 2).ravel() / SQRT_2PI
    residual = np.array([retained(x, method) - x for x in nodes])
    return nodes, weights, residual


def coverage(t, critical, r, nodes):
    u, weights, residual = nodes
    t = np.atleast_1d(t)[:, None]
    shift = r * (t + residual)
    conditional = ndtr(critical - shift) - ndtr(-critical - shift)
    return (np.exp(-(u - t)**2 / 2) * weights * conditional).sum(axis=1)


def adaptive_integral(t, critical, r, method):
    # A second calculation integrates in the centered noise Z=T-t with QUADPACK.
    def integrand(z):
        shift = r * (retained(t + z, method) - z)
        return (ndtr(critical - shift) - ndtr(-critical - shift)) * exp(-z*z/2) / SQRT_2PI

    cuts = np.unique(np.clip([-12., -KINK[method] - t, KINK[method] - t, 12.], -12, 12))
    return sum(quad(integrand, lo, hi, epsabs=1e-12, epsrel=1e-12)[0]
               for lo, hi in zip(cuts[:-1], cuts[1:]))


def check_interval(out, point, nodes):
    method, B = out["method"], float(out["B"])
    sigma, s = float(point["sigma0"]), float(point["s_star"])
    r, bound = abs(float(point["a0b"])) * s / sigma, B / s
    critical = float(out["critical_value"])
    half_width = (float(out["upper"]) - float(out["lower"])) / 2
    assert abs(half_width - critical * sigma) < 1e-12
    t = np.linspace(0, bound, ceil(bound / .001) + 1)
    p = np.concatenate([coverage(t[i:i + 150], critical, r, nodes)
                        for i in range(0, len(t), 150)])
    if method in ("design_L1_1345", "design_L1_196"):
        # For a fixed clip the derivative in t>=0 is nonpositive.
        worst_t, minimum = bound, p[-1]
    else:
        candidates = [(0., p[0]), (bound, p[-1])]
        valleys = np.where((p[1:-1] < p[:-2]) & (p[1:-1] <= p[2:]))[0] + 1
        for j in valleys:
            fit = minimize_scalar(lambda x: coverage(x, critical, r, nodes)[0],
                                  bounds=(t[j - 1], t[j + 1]), method="bounded",
                                  options={"xatol": 1e-12})
            candidates.append((fit.x, fit.fun))
        worst_t, minimum = min(candidates, key=lambda pair: pair[1])
    second = adaptive_integral(worst_t, critical, r, method)
    # TV for translating N(t,1) contributes 1/sqrt(2*pi) to the Lipschitz bound.
    # The conditional folded-normal probability contributes at most |r|/sqrt(2*pi).
    guard = (1 + r) / SQRT_2PI * (t[1] - t[0]) / 2
    return dict(method=method, B=B, r_abs=r, standardized_gap_bound=bound,
                worst_abs_t=worst_t, minimum_coverage=minimum,
                grid_lower_coverage=p.min() - guard,
                quadrature_difference=abs(second - minimum))


def main():
    with (RESULTS / "adaptive_points.csv").open(newline="") as stream:
        points = {(row["method"], float(row["B"])): row for row in csv.DictReader(stream)}
    with (RESULTS / "adaptive_intervals.csv").open(newline="") as stream:
        intervals = list(csv.DictReader(stream))
    largest_gap = max(B / float(point["s_star"]) for (_, B), point in points.items())
    limit = ceil(largest_gap) + 13
    observed = max(abs(float(point["T"])) for point in points.values())
    check_eb_maxima(limit, observed)
    nodes = {method: quadrature_nodes(method, limit) for method in KINK}
    rows = [check_interval(row, points[row["method"], float(row["B"])], nodes[row["method"]])
            for row in intervals]
    with (RESULTS / "calibration_check.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
