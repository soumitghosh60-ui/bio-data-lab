"""
growth_curve.py — Bacterial growth: exponential model + logistic curve
=======================================================================
Day 4 of the Bio Data Lab.

Bacteria in a fresh culture grow exponentially while food is plentiful:
every cell divides, so the population doubles every generation. The
model is:

    N(t) = N0 * 2 ** (t / doubling_time)

Later, food runs out and growth slows towards a carrying capacity K —
the logistic model:

    N(t) = K / (1 + ((K - N0) / N0) * exp(-r * t))

This script does three things:
  1. Fits the doubling time from (simulated) optical-density readings
     taken during the log phase, by regressing log(N) on time.
  2. Fits a logistic curve to the full (simulated) growth curve.
  3. Plots both, so the two phases are visible at a glance.

Data note: the OD600 readings below are SAMPLE data — simulated to look
like a real E. coli culture at 37 C (doubling time ~20 min in rich
broth). They illustrate the method, not a real experiment.

Run:  python growth_curve.py
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")  # no display needed; save the chart to a file
import matplotlib.pyplot as plt


# ----------------------------------------------------------------------
# 1. Sample data — optical density (OD600) of an E. coli culture
#    over 6 hours, measured every 30 minutes (simulated, see note above).
# ----------------------------------------------------------------------
time_h = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5,
                   3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0])
od600 = np.array([0.05, 0.07, 0.11, 0.18, 0.30, 0.50,
                  0.78, 1.05, 1.25, 1.38, 1.45, 1.49, 1.50])

# ----------------------------------------------------------------------
# 2. Exponential phase: estimate the doubling time from log-phase data
#    log(N) is linear in t with slope ln(2) / doubling_time, so a
#    straight-line fit on the log phase gives the doubling time.
# ----------------------------------------------------------------------
log_phase = (time_h >= 0.5) & (time_h <= 2.5)  # the straight part of log(OD)
slope, intercept = np.polyfit(time_h[log_phase], np.log(od600[log_phase]), 1)
doubling_time_h = np.log(2) / slope
doubling_time_min = doubling_time_h * 60

# How good is the straight-line fit? R^2 on the log phase.
log_pred = slope * time_h[log_phase] + intercept
ss_res = np.sum((np.log(od600[log_phase]) - log_pred) ** 2)
ss_tot = np.sum((np.log(od600[log_phase]) - np.mean(np.log(od600[log_phase]))) ** 2)
r2 = 1 - ss_res / ss_tot

# ----------------------------------------------------------------------
# 3. Logistic model: carrying capacity K and growth rate r.
#    K is the plateau OD; r is fitted so the curve passes through the
#    log phase and the plateau (simple grid search, keeps it dependency-
#    free — no scipy needed).
# ----------------------------------------------------------------------
K = od600[-1]  # plateau, ~1.50
N0 = od600[0]
best_r, best_err = None, float("inf")
for r in np.linspace(0.1, 5.0, 491):
    model = K / (1 + ((K - N0) / N0) * np.exp(-r * time_h))
    err = np.sum((model - od600) ** 2)
    if err < best_err:
        best_err, best_r = err, r

t_fine = np.linspace(0, 6, 300)
exponential = N0 * 2 ** (t_fine / doubling_time_h)
logistic = K / (1 + ((K - N0) / N0) * np.exp(-best_r * t_fine))

# ----------------------------------------------------------------------
# 4. Report
# ----------------------------------------------------------------------
print(f"Doubling time (log phase): {doubling_time_min:.1f} minutes")
print(f"Log-phase fit quality:     R^2 = {r2:.4f}")
print(f"Carrying capacity K:       {K:.2f} OD600")
print(f"Logistic growth rate r:    {best_r:.2f} per hour")
print(f"Final OD600:               {od600[-1]:.2f} "
      f"({od600[-1] / od600[0]:.0f}x the starting density)")

# ----------------------------------------------------------------------
# 5. Plot: data points, exponential model, logistic model
# ----------------------------------------------------------------------
plt.figure(figsize=(9, 5.5))
plt.scatter(time_h, od600, color="#1f77b4", s=55, zorder=5,
            label="Sample OD600 readings")
plt.plot(t_fine, exponential, "--", color="#d62728",
         label=f"Exponential model (doubling every {doubling_time_min:.0f} min)")
plt.plot(t_fine, logistic, "-", color="#2ca02c",
         label=f"Logistic model (K = {K:.2f}, r = {best_r:.2f}/h)")
plt.axvspan(0.5, 2.5, color="#ffeb99", alpha=0.4,
            label="Log phase (used for the fit)")
plt.xlabel("Time (hours)")
plt.ylabel("Optical density (OD600)")
plt.title("Bacterial growth curve — exponential phase, then a plateau")
plt.legend(loc="upper left", fontsize=9)
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("growth_curve.png", dpi=150)
print("Chart saved to growth_curve.png")

# ----------------------------------------------------------------------
# Takeaway (from the learning notes): a chart must argue a point.
# Here the point is the two phases — the exponential model fits the
# log phase beautifully (R^2 ~ 1) but overshoots wildly after hour 3,
# which is exactly why the logistic model exists.
# ----------------------------------------------------------------------
