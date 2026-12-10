"""
Day 9 — Enzyme kinetics: the Michaelis-Menten curve
====================================================

An enzyme converts substrate (S) into product at a rate v that depends
on how much substrate is around. Michaelis and Menten (1913) gave the
law every biochemistry student meets:

    v = Vmax * [S] / (Km + [S])

- Vmax is the ceiling: the rate when the enzyme is saturated.
- Km is the substrate concentration at which v = Vmax / 2. A small Km
  means the enzyme binds its substrate tightly (high affinity).

This script uses SAMPLE (simulated) data: reaction rates for an
invertase-like enzyme measured at 12 substrate concentrations, with a
little measurement noise added. It then:

1. Fits Vmax and Km by least squares (scipy.optimize.curve_fit).
2. Estimates the same two numbers the old way, from a
   Lineweaver-Burk plot (1/v against 1/[S]) — and shows why the
   textbook plot is a trap: it distorts the errors, so the low-rate
   points (the noisiest ones) end up pulling the fit.
3. Saves a chart (enzyme_kinetics.png) of the data and the fitted curve.

Run it:
    python enzyme_kinetics.py
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# --- Sample data -----------------------------------------------------------
# Substrate concentration [S] in mM, initial rate v in micromol/min.
# True values used to generate the data: Vmax = 100, Km = 1.0.
# The noise is deliberately small (2-3%) so the fit is meaningful.
SUBSTRATE = np.array(
    [0.10, 0.20, 0.35, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00, 5.00, 7.50, 10.00]
)
OBSERVED_RATE = np.array(
    [9.4, 17.3, 25.8, 32.5, 43.1, 49.2, 59.7, 67.4, 75.1, 84.2, 88.0, 91.3]
)


def michaelis_menten(s, vmax, km):
    """Michaelis-Menten equation: rate as a function of substrate."""
    return vmax * s / (km + s)


def fit_nonlinear(s, v):
    """Least-squares fit of Vmax and Km directly to the curve."""
    params, cov = curve_fit(michaelis_menten, s, v, p0=[90.0, 1.0])
    vmax, km = params
    # Standard errors from the covariance matrix (diagonal entries).
    errors = np.sqrt(np.diag(cov))
    return vmax, km, errors


def fit_lineweaver_burk(s, v):
    """Fit via the Lineweaver-Burk double-reciprocal plot.

    1/v = (Km / Vmax) * (1/[S]) + 1/Vmax, so a straight line through
    (1/[S], 1/v) has slope Km/Vmax and intercept 1/Vmax.
    """
    x = 1.0 / s
    y = 1.0 / v
    slope, intercept = np.polyfit(x, y, 1)
    vmax = 1.0 / intercept
    km = slope * vmax
    return vmax, km


def r_squared(observed, predicted):
    """Coefficient of determination: fraction of variance explained."""
    ss_res = np.sum((observed - predicted) ** 2)
    ss_tot = np.sum((observed - np.mean(observed)) ** 2)
    return 1 - ss_res / ss_tot


def main():
    vmax, km, errors = fit_nonlinear(SUBSTRATE, OBSERVED_RATE)
    fitted = michaelis_menten(SUBSTRATE, vmax, km)
    r2 = r_squared(OBSERVED_RATE, fitted)

    vmax_lb, km_lb = fit_lineweaver_burk(SUBSTRATE, OBSERVED_RATE)

    print("Enzyme kinetics — Michaelis-Menten fit (sample data)")
    print(f"  Data points: {len(SUBSTRATE)}")
    print()
    print("  Least-squares fit (curve_fit):")
    print(f"    Vmax = {vmax:.2f} +/- {errors[0]:.2f} micromol/min")
    print(f"    Km   = {km:.3f} +/- {errors[1]:.3f} mM")
    print(f"    R^2  = {r2:.4f}")
    print()
    print("  Lineweaver-Burk (double-reciprocal) fit:")
    print(f"    Vmax = {vmax_lb:.2f} micromol/min")
    print(f"    Km   = {km_lb:.3f} mM")
    print()
    print(f"  At [S] = Km = {km:.2f} mM, rate = Vmax/2 = {vmax / 2:.1f}")
    print(f"  At [S] = 10 mM, the enzyme runs at "
          f"{michaelis_menten(10.0, vmax, km) / vmax * 100:.0f}% of Vmax")
    print(f"  True values used to simulate the data: Vmax = 100, Km = 1.0")

    # --- Chart -----------------------------------------------------------
    s_smooth = np.linspace(0, 10, 200)
    plt.figure(figsize=(8, 5))
    plt.scatter(SUBSTRATE, OBSERVED_RATE, color="#1f77b4", s=55,
                zorder=3, label="Observed rate (sample data)")
    plt.plot(s_smooth, michaelis_menten(s_smooth, vmax, km),
             color="#d62728", linewidth=2,
             label=f"Fitted curve: Vmax = {vmax:.1f}, Km = {km:.2f} mM")
    plt.axhline(vmax, color="grey", linestyle="--", linewidth=1,
                label=f"Vmax = {vmax:.1f}")
    plt.axvline(km, color="grey", linestyle=":", linewidth=1,
                label=f"Km = {km:.2f} mM")
    plt.xlabel("Substrate concentration [S] (mM)")
    plt.ylabel("Initial rate v (micromol/min)")
    plt.title("Michaelis-Menten kinetics (sample data)")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("enzyme_kinetics.png", dpi=150)
    print()
    print("  Chart saved: enzyme_kinetics.png")


if __name__ == "__main__":
    main()
