"""
Day 12 — Plant growth: does fertiliser help equally in low and high light?

An end-to-end mini analysis in the shape real work takes:
question -> data -> chart -> statistics -> conclusion.

The data are SAMPLE (simulated) data, labelled as such: 80 seedlings in
a balanced 2x2 experiment — light (low / high) x fertiliser (none /
added), 20 plants per cell, height in cm after 4 weeks. The true means
built into the simulation are 18.0, 19.5, 24.0 and 32.0 cm, so the
fertiliser effect is small in low light (+1.5 cm) and large in high
light (+8.0 cm). The analysis has to recover that from noisy data —
and, more importantly, has to notice that a single "fertiliser effect"
number would be a lie by averaging.

Statistics are built from scratch with NumPy/SciPy only (no statsmodels):
a two-way ANOVA for a balanced design, plus the interaction contrast
with its standard error. Building the ANOVA table by hand once is the
fastest way to understand what the library would print.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

rng = np.random.default_rng(12)

# ---------------------------------------------------------------- data
# Sample data: true cell means chosen so fertiliser only pays off when
# light is not the limiting factor (Liebig's law of the minimum).
TRUE_MEANS = {
    ("low", "none"): 18.0,
    ("low", "added"): 19.5,
    ("high", "none"): 24.0,
    ("high", "added"): 32.0,
}
N_PER_CELL = 20
SD = 3.0

rows = []
for (light, fert), mean in TRUE_MEANS.items():
    heights = rng.normal(mean, SD, N_PER_CELL)
    rows += [
        {"light": light, "fertiliser": fert, "height_cm": h} for h in heights
    ]
df = pd.DataFrame(rows)

print("Question: does fertiliser help equally in low and high light?")
print(f"Sample (simulated) data: {len(df)} seedlings, "
      f"{N_PER_CELL} per light x fertiliser cell.\n")

summary = (
    df.groupby(["light", "fertiliser"])["height_cm"]
    .agg(["mean", "std", "count"])
    .round(2)
)
print(summary, "\n")

cell = df.groupby(["light", "fertiliser"])["height_cm"].mean()
effect_low = cell[("low", "added")] - cell[("low", "none")]
effect_high = cell[("high", "added")] - cell[("high", "none")]
print(f"Fertiliser effect in low light : {effect_low:+.2f} cm")
print(f"Fertiliser effect in high light: {effect_high:+.2f} cm")
print(f"Interaction contrast (difference of effects): "
      f"{effect_high - effect_low:+.2f} cm\n")

# ------------------------------------------------- two-way ANOVA by hand
# Balanced design, so sums of squares decompose cleanly:
# SS_total = SS_light + SS_fertiliser + SS_interaction + SS_residual.
grand = df["height_cm"].mean()
ss_total = ((df["height_cm"] - grand) ** 2).sum()

def ss_for(column):
    means = df.groupby(column)["height_cm"].mean()
    counts = df.groupby(column)["height_cm"].count()
    return float((counts * (means - grand) ** 2).sum())

ss_light = ss_for("light")
ss_fert = ss_for("fertiliser")
ss_cells = float(
    (N_PER_CELL * (cell - grand) ** 2).sum()
)  # all between-cell variation
ss_interaction = ss_cells - ss_light - ss_fert
ss_residual = ss_total - ss_cells

df_residual = len(df) - 4
ms_residual = ss_residual / df_residual

print("Two-way ANOVA (built from scratch):")
print(f"{'source':<14}{'SS':>9}{'df':>4}{'MS':>10}{'F':>9}{'p':>12}")
for name, ss in [("light", ss_light), ("fertiliser", ss_fert),
                 ("interaction", ss_interaction)]:
    f_stat = ss / ms_residual  # each effect has df = 1
    p_val = stats.f.sf(f_stat, 1, df_residual)
    print(f"{name:<14}{ss:>9.1f}{1:>4}{ss:>10.1f}{f_stat:>9.2f}{p_val:>12.2e}")
print(f"{'residual':<14}{ss_residual:>9.1f}{df_residual:>4}"
      f"{ms_residual:>10.2f}")

# Interaction contrast: (high effect) - (low effect), with its SE.
# Each cell mean has variance MS_residual / n, and the contrast uses
# four cell means with coefficients +1/-1/-1/+1.
contrast = effect_high - effect_low
se_contrast = np.sqrt(4 * ms_residual / N_PER_CELL)
t_stat = contrast / se_contrast
p_contrast = 2 * stats.t.sf(abs(t_stat), df_residual)
ci = stats.t.interval(0.95, df_residual, loc=contrast, scale=se_contrast)
print(f"\nInteraction contrast = {contrast:+.2f} cm "
      f"(SE {se_contrast:.2f}, t = {t_stat:.2f}, p = {p_contrast:.2e})")
print(f"95% CI for the contrast: [{ci[0]:+.2f}, {ci[1]:+.2f}] cm")

# The trap: pooling both light levels into one fertiliser comparison.
pooled = df.groupby("fertiliser")["height_cm"].mean()
print(f"\nPooled fertiliser effect (ignoring light): "
      f"{pooled['added'] - pooled['none']:+.2f} cm — a number that is "
      f"true on average\nand wrong in both light conditions.")

# ---------------------------------------------------------------- chart
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))

# Left: interaction plot — non-parallel lines ARE the interaction.
ax = axes[0]
for fert, marker in [("none", "o"), ("added", "s")]:
    means = [cell[("low", fert)], cell[("high", fert)]]
    ses = [
        df[(df.light == lv) & (df.fertiliser == fert)]["height_cm"].std()
        / np.sqrt(N_PER_CELL)
        for lv in ("low", "high")
    ]
    ax.errorbar(["low light", "high light"], means, yerr=ses,
                marker=marker, capsize=4, label=f"fertiliser: {fert}")
ax.set_ylabel("mean height (cm)")
ax.set_title("Interaction plot (mean +/- SE)")
ax.legend()
ax.grid(alpha=0.3)

# Right: the raw plants behind the means.
ax = axes[1]
positions = {("low", "none"): 0, ("low", "added"): 1,
             ("high", "none"): 2, ("high", "added"): 3}
for key, pos in positions.items():
    values = df[(df.light == key[0]) & (df.fertiliser == key[1])][
        "height_cm"
    ]
    jitter = rng.normal(0, 0.06, len(values))
    ax.scatter(pos + jitter, values, alpha=0.6, s=18)
    ax.hlines(values.mean(), pos - 0.3, pos + 0.3, color="black", lw=2)
ax.set_xticks(list(positions.values()))
ax.set_xticklabels(["low\nnone", "low\nadded", "high\nnone", "high\nadded"])
ax.set_ylabel("height (cm)")
ax.set_title("Every seedling (bar = cell mean)")
ax.grid(alpha=0.3)

fig.tight_layout()
fig.savefig("plant_growth_analysis.png", dpi=150)
print("\nSaved chart: plant_growth_analysis.png")

print(
    "\nConclusion: fertiliser does NOT help equally. It adds "
    f"{effect_low:+.1f} cm in low light\nbut {effect_high:+.1f} cm in "
    "high light, and the interaction is far beyond noise.\n"
    "When light is the limiting factor, extra nutrients buy almost "
    "nothing —\nreport the effect per condition, not pooled."
)
