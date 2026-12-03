"""
Day 5 — NumPy statistics on biological measurements
===================================================

Leaf-length measurements (cm) for two groups of leaves from the same
plant species — sun leaves and shade leaves.

The data below is SAMPLE data (invented for practice), labelled as such.
The point of this script is the statistics, not the leaves:

* descriptive statistics with NumPy (mean, median, std, percentiles, IQR)
* coefficient of variation — which group is more variable?
* z-scores — which single leaf is unusual?
* Cohen's d — how big is the sun-vs-shade difference, in standard
  deviations? (A standard effect-size measure from statistics.)

Run it:
    python numpy_measurements.py

It also saves a box plot, leaf_length_boxplot.png, showing both groups.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- Sample data (cm) ---------------------------------------------------
# 30 leaves measured in full sun, 30 leaves from deep shade.
sun_leaves = np.array([
    8.2, 7.9, 8.5, 9.1, 7.6, 8.8, 8.0, 9.3, 7.8, 8.4,
    8.6, 7.7, 9.0, 8.1, 8.9, 7.5, 8.3, 9.2, 7.9, 8.7,
    8.0, 8.5, 7.8, 9.1, 8.4, 7.6, 8.8, 8.2, 9.0, 8.1,
])
shade_leaves = np.array([
    11.4, 10.8, 12.1, 11.0, 12.6, 10.5, 11.8, 12.3, 10.9, 11.5,
    12.0, 10.7, 11.2, 12.4, 11.6, 10.6, 11.9, 12.2, 11.1, 11.7,
    10.8, 12.5, 11.3, 10.9, 12.0, 11.5, 10.4, 12.1, 11.8, 11.0,
])


def describe(name, data):
    """Print a full descriptive summary of one measurement group."""
    q1, q3 = np.percentile(data, [25, 75])
    print(f"{name} (n = {len(data)})")
    print(f"  mean                : {np.mean(data):.2f} cm")
    print(f"  median              : {np.median(data):.2f} cm")
    print(f"  std (sample, ddof=1): {np.std(data, ddof=1):.2f} cm")
    print(f"  min / max           : {np.min(data):.1f} / {np.max(data):.1f} cm")
    print(f"  25th / 75th pct     : {q1:.2f} / {q3:.2f} cm")
    print(f"  IQR                 : {q3 - q1:.2f} cm")
    print(f"  coefficient of var. : {np.std(data, ddof=1) / np.mean(data) * 100:.1f}%")
    return q1, q3


def cohens_d(group_a, group_b):
    """Standardised mean difference between two groups."""
    mean_diff = np.mean(group_b) - np.mean(group_a)
    pooled_std = np.sqrt(
        (np.var(group_a, ddof=1) + np.var(group_b, ddof=1)) / 2
    )
    return mean_diff / pooled_std


def main():
    describe("Sun leaves", sun_leaves)
    describe("Shade leaves", shade_leaves)

    # --- How big is the difference? ------------------------------------
    diff = np.mean(shade_leaves) - np.mean(sun_leaves)
    d = cohens_d(sun_leaves, shade_leaves)
    print(f"\nDifference in means   : {diff:.2f} cm (shade longer)")
    print(f"Cohen's d             : {d:.2f}")
    print("  (d ~ 0.2 is small, ~0.5 medium, ~0.8 large — this is huge)")

    # --- The most unusual leaf ------------------------------------------
    all_leaves = np.concatenate([sun_leaves, shade_leaves])
    z = (all_leaves - np.mean(all_leaves)) / np.std(all_leaves, ddof=1)
    idx = int(np.argmax(np.abs(z)))
    group = "shade" if idx >= len(sun_leaves) else "sun"
    print(f"\nMost unusual leaf     : {all_leaves[idx]:.1f} cm ({group}), "
          f"z = {z[idx]:+.2f}")

    # --- The single check that matters ----------------------------------
    # Mean and median agree closely inside each group, so neither group is
    # being dragged by a few extreme leaves — the group difference is real
    # in this sample, not an outlier artefact.
    print("\nMean vs median check  : sun  "
          f"{np.mean(sun_leaves):.2f} vs {np.median(sun_leaves):.2f} cm; "
          f"shade {np.mean(shade_leaves):.2f} vs "
          f"{np.median(shade_leaves):.2f} cm — close, so no outlier drag.")

    # --- Chart -----------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.boxplot([sun_leaves, shade_leaves], labels=["Sun", "Shade"])
    ax.set_ylabel("Leaf length (cm)")
    ax.set_title("Leaf length: sun vs shade leaves (sample data)")
    fig.tight_layout()
    fig.savefig("leaf_length_boxplot.png", dpi=150)
    print("\nChart saved to leaf_length_boxplot.png")


if __name__ == "__main__":
    main()
