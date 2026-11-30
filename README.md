# 🧬 Bio Data Lab

Small, consistent Python projects where **data science meets biology** —
built one day at a time as I learn both fields.

The long-term goal: bioinformatics. The method: show up every day,
build something small and real, and explain it clearly.

## Projects

| # | Project | What it does |
|---|---------|--------------|
| 1 | `dna_toolkit.py` | Basic DNA sequence analysis: base counts, GC content, transcription to mRNA, reverse complement |
| 2 | `iris_exploration.py` | Exploring biology's classic Iris dataset with Pandas: per-species means, feature separation, correlation, scatter plot |

## Why GC content?

GC content (the share of G and C bases in a DNA sequence) is one of the
first real quantities computed in genomics. It differs between species,
influences how stable the DNA double helix is, and helps researchers spot
regions of a genome that behave differently from the rest.

## Day 2 — Iris exploration: what the numbers say

150 flowers, 50 per species. The headline finding: **petal length alone
separates setosa from the other two species with zero overlap**
(setosa 1.0–1.9 cm; versicolor and virginica start at 3.0 cm). Versicolor
and virginica overlap on every single feature, which is exactly why Iris
became the textbook dataset for classification. Petal length and petal
width correlate at 0.96, and sepal width is the weakest separator of all.
Running the script also saves a scatter plot
(`iris_petal_scatter.png`) of petal length vs petal width, coloured by
species.

```bash
python iris_exploration.py
```

## Run it

```bash
python dna_toolkit.py
```

## Roadmap
- Explore classic datasets with Pandas (Iris — biology's hello-world dataset)
- Protein sequence composition analysis
- Visualising growth curves and enzyme kinetics
- A Punnett-square / population-genetics simulator
- End-to-end mini analyses with real questions and honest conclusions

---
*Part of my journey: aspiring data scientist, future Biology student.*
