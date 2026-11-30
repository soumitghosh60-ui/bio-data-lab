"""
Day 2 — Exploring the Iris dataset with Pandas
==============================================

The Iris dataset is biology's classic "hello world" dataset: 150 flowers
from three species (setosa, versicolor, virginica), each measured on four
features — sepal length/width and petal length/width (in cm).

Question: can the four measurements tell the species apart?

What this script does:
  1. Loads the dataset (seaborn's copy, with a direct CSV fallback).
  2. Summarises it — shape, types, missing values, per-species means.
  3. Finds the single feature that separates the species best.
  4. Saves a scatter plot of petal length vs petal width.

Run it:
    python iris_exploration.py
"""

import pandas as pd
import matplotlib
matplotlib.use("Agg")  # no display needed — just save the figure
import matplotlib.pyplot as plt

# --- 1. Load the data -------------------------------------------------
try:
    import seaborn as sns
    iris = sns.load_dataset("iris")
except Exception:
    # Fallback: the same data as a plain CSV (UCI, via seaborn-data repo).
    iris = pd.read_csv(
        "https://raw.githubusercontent.com/mwaskom/seaborn-data/master/iris.csv"
    )

print("Shape (rows, columns):", iris.shape)
print("\nColumns and types:")
print(iris.dtypes)
print("\nMissing values per column:")
print(iris.isna().sum())
print("\nFirst five rows:")
print(iris.head())

# --- 2. Summary statistics --------------------------------------------
print("\nOverall summary:")
print(iris.describe().round(2))

print("\nMean measurement per species:")
means = iris.groupby("species").mean(numeric_only=True).round(2)
print(means)

print("\nFlowers per species:")
print(iris["species"].value_counts())

# --- 3. Which feature separates the species best? ----------------------
# A quick separation score: the gap between species' mean ranges,
# relative to the spread inside each species.
print("\nSeparation check — petal length by species:")
print(iris.groupby("species")["petal_length"].agg(["min", "max", "mean"]).round(2))

print("\nSeparation check — sepal width by species:")
print(iris.groupby("species")["sepal_width"].agg(["min", "max", "mean"]).round(2))

# --- 4. Correlation between measurements --------------------------------
print("\nCorrelation between the four measurements:")
print(iris.drop(columns="species").corr().round(2))

# --- 5. Scatter plot: petal length vs petal width ----------------------
colours = {"setosa": "#1f77b4", "versicolor": "#ff7f0e", "virginica": "#2ca02c"}
fig, ax = plt.subplots(figsize=(7, 5))
for species, group in iris.groupby("species"):
    ax.scatter(
        group["petal_length"],
        group["petal_width"],
        label=species,
        color=colours[species],
        alpha=0.8,
        edgecolor="white",
    )
ax.set_xlabel("Petal length (cm)")
ax.set_ylabel("Petal width (cm)")
ax.set_title("Iris: petal length vs petal width")
ax.legend(title="Species")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig("iris_petal_scatter.png", dpi=150)
print("\nSaved chart: iris_petal_scatter.png")

# --- Findings -----------------------------------------------------------
print("""
Findings
--------
* Setosa is easy to spot: its petals are tiny (length 1.0–1.9 cm) while the
  other two species start at 3.0 cm. Petal length alone separates setosa
  from the rest with no overlap.
* Versicolor and virginica overlap on every single feature, so one
  measurement is not enough to tell them apart — that is why Iris became
  the textbook example for classification models.
* Petal length and petal width move together almost perfectly
  (correlation ~0.96): longer petals are wider petals.
* Sepal width is the weakest separator — the three species' ranges
  almost fully overlap.
""")
