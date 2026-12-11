"""
Day 10 — Iris, seen properly: a Seaborn visual exploration
==========================================================

Day 2 explored the Iris dataset with numbers — means, ranges, correlations.
This is the same dataset, looked at with pictures. The rule for every chart
here (after Cole Nussbaumer Knaflic's "Storytelling with Data"): one chart,
one point. A chart should argue something, not just display numbers.

The three charts:
  1. A pair plot — all four measurements against each other, coloured by
     species. Point: the petal measurements separate the species; the
     sepal measurements mostly do not.
  2. Violin plots — the full distribution of each measurement, per species.
     Point: where the species' ranges actually overlap, and where they
     never touch.
  3. A correlation heatmap. Point: petal length and petal width move
     together almost perfectly (r ~ 0.96) — but that number is mostly a
     species effect, as the within-species correlations show.

The dataset is the real Iris data (Fisher, 1936): 150 flowers, 50 each of
Iris setosa, versicolor and virginica, four measurements in cm.

Run it:
    python iris_visuals.py
"""

import pandas as pd
import matplotlib
matplotlib.use("Agg")  # no display needed — just save the figures
import matplotlib.pyplot as plt
import seaborn as sns

FEATURES = ["sepal_length", "sepal_width", "petal_length", "petal_width"]
PALETTE = {"setosa": "#1f77b4", "versicolor": "#ff7f0e", "virginica": "#2ca02c"}

# --- 1. Load the data ---------------------------------------------------
try:
    iris = sns.load_dataset("iris")
except Exception:
    # Fallback: the same data as a plain CSV (UCI, via seaborn-data repo).
    iris = pd.read_csv(
        "https://raw.githubusercontent.com/mwaskom/seaborn-data/master/iris.csv"
    )

print("Shape (rows, columns):", iris.shape)
print("Flowers per species:", iris["species"].value_counts().to_dict())

# --- 2. Correlation: overall vs within each species ----------------------
# The overall correlation between petal length and petal width is ~0.96,
# but that mixes two effects: flowers of one species are similar to each
# other, AND longer petals are wider petals. Splitting by species shows
# how much of the link survives inside a single species.
corr_all = iris[FEATURES].corr()
print("\nOverall correlation between measurements:")
print(corr_all.round(2))

print("\nPetal length vs petal width — overall vs within each species:")
print(f"  overall:    {corr_all.loc['petal_length', 'petal_width']:.2f}")
for species, group in iris.groupby("species"):
    r = group["petal_length"].corr(group["petal_width"])
    print(f"  {species:11s} {r:.2f}")

print("\nSepal width vs petal length — overall vs within each species:")
print(f"  overall:    {corr_all.loc['sepal_width', 'petal_length']:.2f}")
for species, group in iris.groupby("species"):
    r = group["sepal_width"].corr(group["petal_length"])
    print(f"  {species:11s} {r:.2f}")

# --- 3. Chart 1: pair plot ----------------------------------------------
# Every measurement against every other measurement, one dot per flower,
# coloured by species. The off-diagonal panels show separation; the
# diagonal shows each feature's distribution per species.
pair = sns.pairplot(
    iris,
    hue="species",
    palette=PALETTE,
    diag_kind="kde",
    plot_kws={"alpha": 0.7},
    height=2.2,
)
pair.fig.suptitle("Iris: every measurement against every other", y=1.02)
pair.savefig("iris_pairplot.png", dpi=150)
plt.close("all")
print("\nSaved chart: iris_pairplot.png")

# --- 4. Chart 2: violin plots -------------------------------------------
# A violin shows the whole distribution — its width is how many flowers
# sit at that value. Where two violins stop overlapping, the species
# genuinely differ on that measurement; where they overlap, they do not.
fig, axes = plt.subplots(2, 2, figsize=(9, 7))
for ax, feature in zip(axes.flat, FEATURES):
    sns.violinplot(
        data=iris, x="species", y=feature, hue="species", palette=PALETTE,
        ax=ax, inner="quartile", legend=False,
    )
    ax.set_title(feature.replace("_", " ").title())
    ax.set_xlabel("")
    ax.grid(axis="y", alpha=0.3)
fig.suptitle("Iris: distribution of each measurement by species", y=1.00)
fig.tight_layout()
fig.savefig("iris_distributions.png", dpi=150)
plt.close("all")
print("Saved chart: iris_distributions.png")

# --- 5. Chart 3: correlation heatmap ------------------------------------
fig, ax = plt.subplots(figsize=(6.5, 5.5))
sns.heatmap(
    corr_all,
    annot=True,
    fmt=".2f",
    cmap="vlag",
    vmin=-1,
    vmax=1,
    center=0,
    square=True,
    linewidths=0.5,
    ax=ax,
)
ax.set_title("Iris: correlation between measurements")
fig.tight_layout()
fig.savefig("iris_correlation_heatmap.png", dpi=150)
plt.close("all")
print("Saved chart: iris_correlation_heatmap.png")

# --- Findings ------------------------------------------------------------
print("""
Findings
--------
* The pair plot shows the whole story at a glance: in the petal-length
  and petal-width panels the blue (setosa) cloud sits far apart from the
  orange and green clouds, while in the sepal panels all three colours
  pile on top of each other. Petals classify; sepals mostly do not.
* The violins make the overlap precise. Setosa's petal-length violin
  (1.0-1.9 cm) never touches the others (from 3.0 cm up). But
  versicolor and virginica overlap on every single feature — their
  violins always share a range, which is why a classifier needs more
  than one measurement to tell them apart.
* Petal length and petal width correlate at 0.96 overall — but inside
  a single species the link is weaker (0.32-0.79). Most of that 0.96 is
  a species effect: setosa flowers are small in both, virginica large
  in both. A correlation computed across groups can look much stronger
  than the relationship inside any one group — always check whether a
  grouping variable is doing the work.
* Sepal width tells the opposite story: overall it correlates
  negatively with petal length (r = -0.43), yet inside each species
  the link is positive (r = 0.18-0.56). The sign flips because the
  species differ: setosa has wide sepals but tiny petals, virginica
  narrow sepals but long petals, so pooling the species reverses the
  trend. This is the same grouping trap as the petal correlation, seen
  from the other side — and it is why a correlation always deserves a
  look at the groups inside it.
""")
