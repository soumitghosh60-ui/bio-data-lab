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
| 3 | `protein_analysis.py` | Amino-acid composition of real human insulin (UniProt P01308): counts, chemical groups, molecular weight, disulfide bonds |
| 4 | `growth_curve.py` | Bacterial growth curve: doubling time from the log phase, logistic model with carrying capacity, chart |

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

## Day 3 — Insulin: what a real protein is made of

Human insulin is 51 amino acids in two chains (A: 21, B: 30). The
composition tells a story: **cysteine and leucine tie as the most common
residues (6 each, 11.76%)** — the 6 cysteines form insulin's 3 disulfide
bonds, the cross-links that hold the two chains together, which is why
insulin was the first protein ever sequenced (Sanger, 1955). Chain A is
mostly polar (61.9%), chain B is much more hydrophobic (36.7%) — the
two chains have genuinely different characters. The estimated molecular
weight from the sequence is ~5,796 Da (real value ~5,808 Da; the gap is
just the rough average residue masses). No tryptophan and no methionine
in insulin at all — a small protein, but not a typical one.

```bash
python protein_analysis.py
```

## Day 4 — Bacterial growth: two phases, two models

Using **sample (simulated) OD600 readings** of an E. coli culture over
6 hours, the log phase fits an exponential model almost perfectly
(**R² = 0.9994**) with a **doubling time of ~42 minutes**. But the
exponential curve overshoots badly after hour 3 — real cultures run out
of food and plateau. A logistic model (carrying capacity **K = 1.50
OD600**, growth rate **r = 1.18/hour**) fits the whole curve: the
culture grows 30× from its starting density and then levels off. The
lesson: pick the model that matches the phase you are actually in.
Running the script also saves a chart (`growth_curve.png`) showing the
data, both models, and the log-phase window used for the fit.

```bash
python growth_curve.py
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
