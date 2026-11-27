"""Known-covariance calibration for the bound-clipped trial discrepancy.

Reproduces the intercept-only example in the article using numpy and scipy.
The numerical integration and between-grid bounds are in the Supplementary Material.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri


def density(x):
    return np.exp(-0.5 * x**2) / np.sqrt(2 * np.pi)


def probability(critical, shift):
    return ndtr(critical - shift) - ndtr(-critical - shift)


def calibrate(bound, gap_se, compatible_se, ratio):
    b = bound / gap_se
    n = int(np.ceil(b / 0.0001))
    h = b / n
    x = np.arange(2 * n + 1) * h

    def grid(critical):
        p = probability(critical, ratio * x)
        integral = cumulative_trapezoid(p * density(x), dx=h, initial=0)
        half = integral + p * ndtr(-x)
        return half[n::-1] + half[n:]

    phi0, phi1 = density(0), density(1)
    integrand_curvature = phi0 + 2 * phi0 * phi1 * (ratio**2 + abs(ratio))
    coverage_curvature = 2 * (ratio**2 * phi1 + abs(ratio) * phi0**2)
    integration_error = 2 * b * h**2 * integrand_curvature / 12
    interpolation_error = h**2 * coverage_curvature / 8

    def grid_root(level):
        return brentq(lambda c: grid(c).min() - level, 1.9, 3.0, xtol=1e-13)

    low = grid_root(0.95 - integration_error)
    high = grid_root(0.95 + integration_error + interpolation_error)
    midpoint = (low + high) / 2
    t_min = grid(midpoint).argmin() * h

    # Cross-check both endpoints and the grid minimum using the observed contrast.
    def conditional_integral(t):
        tails = (ndtr(-b-t) * probability(midpoint, ratio * (t+b))
                 + ndtr(t-b) * probability(midpoint, ratio * (t-b)))
        area = quad(lambda u: probability(midpoint, ratio * (t-u)) * density(u-t),
                    -b, b, epsabs=1e-12, epsrel=1e-12)[0]
        return tails + area

    trial_width = 2 * ndtri(0.975) * compatible_se * np.sqrt(1 + ratio**2)
    width = 2 * compatible_se * midpoint
    print(f"{bound:.2f}  {t_min * gap_se:.6f}  {low:.9f}  {high:.9f}  "
          f"{width:.7f}  {width / trial_width:.7f}  "
          f"{conditional_integral(0):.9f}  {conditional_integral(b):.9f}")
    assert abs(conditional_integral(t_min) - grid(midpoint).min()) < 1e-8


if __name__ == "__main__":
    gap_se = np.sqrt(0.25 / 25 + 0.25 / 50)
    compatible_se = np.sqrt(0.25 / 25 + 0.25 / 75)
    ratio = -(2 / 3) * gap_se / compatible_se
    print("B  grid_min_abs_gap  critical_low  critical_high  width  "
          "width_ratio  coverage_zero  coverage_bound")
    for bound in (0.10, 0.25, 0.50):
        calibrate(bound, gap_se, compatible_se, ratio)
