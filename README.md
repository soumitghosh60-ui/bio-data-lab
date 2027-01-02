# 🧬 Bio Data Lab

By **Soumit Ghosh** · [![ORCID](https://img.shields.io/badge/ORCID-0009--0007--3998--7315-A6CE39?style=flat&logo=orcid&logoColor=white)](https://orcid.org/0009-0007-3998-7315)

Small, consistent Python projects where **data science meets biology** —
built one day at a time as I learn both fields.

The long-term goal: bioinformatics. The method: show up every day,
build something small and real, and explain it clearly.

## Research reports

- [Plant sampling bias and species identification](studies/plant-sampling/README.md) · [PDF](studies/plant-sampling/Plant-Sampling-Study.pdf) · [বাংলায় ফলাফল](studies/plant-sampling/Plant-Sampling-BN.html)  
  How equal species counts can hide large differences in recall across training samples.
- [Selective omission of short petals in the Iris dataset](studies/iris-selection/README.md)  
  What happens to a correlation when seven flowers lie just below a selection cutoff?

## Projects

| # | Project | What it does |
|---|---------|--------------|
| 1 | `dna_toolkit.py` | Basic DNA sequence analysis: base counts, GC content, transcription to mRNA, reverse complement |
| 2 | `iris_exploration.py` | Exploring biology's classic Iris dataset with Pandas: per-species means, feature separation, correlation, scatter plot |
| 3 | `protein_analysis.py` | Amino-acid composition of real human insulin (UniProt P01308): counts, chemical groups, molecular weight, disulfide bonds |
| 4 | `growth_curve.py` | Bacterial growth curve: doubling time from the log phase, logistic model with carrying capacity, chart |
| 5 | `numpy_measurements.py` | NumPy statistics on leaf-length measurements (sample data): descriptive stats, coefficient of variation, z-scores, Cohen's d, box plot |
| 6 | `punnett.py` | Mendelian genetics: Punnett squares (monohybrid 3:1, dihybrid 9:3:3:1) + a 10,000-offspring simulator with a chi-square check |
| 7 | Week 1 recap | Summary of Days 1–6: the numbers, and the five lessons the week taught me |
| 8 | `data_cleaning.py` | Cleaning a messy species-observation CSV (sample data): 20 rows in, 12 clean rows out — standardised names, parsed dates, dropped bad counts and duplicates |
| 9 | `enzyme_kinetics.py` | Enzyme kinetics: fitting Vmax and Km to a Michaelis–Menten curve (sample data) and why the Lineweaver–Burk plot is a trap |
| 10 | `iris_visuals.py` | Seaborn visual exploration of Iris: pair plot, violin distributions, correlation heatmap — and why pooled correlations can lie |
| 11 | `hardy_weinberg.py` | Population genetics simulator: Hardy–Weinberg equilibrium in one generation, genetic drift in small vs large populations, and why harmful recessive alleles hide |
| 12 | `plant_growth_analysis.py` | End-to-end mini analysis (sample data): does fertiliser help equally in low and high light? Interaction contrast, two-way ANOVA from scratch, and why the pooled average misleads |
| 13 | `sequence_alignment.py` | Needleman–Wunsch global alignment from scratch: human vs bovine insulin, a simulated deletion, and a shuffled-sequence control |
| 14 | Week 2 recap | Summary of Days 8–13: messy data, honest fits, grouping traps, drift, interactions and alignment |
| 15 | `motif_finding.py` | Motif discovery from scratch (sample data): enriched k-mers, a position weight matrix refined by a scan–rebuild loop, and a shuffled-sequence control |
| 16 | `local_alignment.py` | Smith–Waterman local alignment from scratch: a shared domain hidden in unrelated flanks (sample data), insulin again, and a shuffled control |
| 17 | `kmer_classifier.py` | k-mer Naive Bayes species classifier from scratch (sample data): GC-only baseline, k sweep, read-length decay, shuffled-sequence control |
| 18 | `bioqc/` | FASTQ quality-control CLI tool from scratch (stdlib only): strict parser, Phred/Q20/Q30, GC, per-position quality, JSON report, 11 unit tests |
| 19 | `bioqc/` adapter check | Adapter-content screening: full and partial-tail matches for Illumina/Nextera seeds, an 8 bp minimum-match threshold, custom `--adapter`, 18 unit tests |
| 20 | `bioqc/` duplication levels | Exact-duplicate read levels: unique sequences, duplicate-read percentage, FastQC-style level distribution, `--dup-prefix` comparison, 26 unit tests |
| 21 | Week 3 recap | Summary of Days 15–20: motifs, local alignment, k-mer classification, and building bioqc into a tested FASTQ QC tool |
| 22 | `bioqc/` real-data validation | bioqc vs FastQC v0.12.1 on a real public FASTQ (ENA ERR969284, 12,709 reads): numbers agreed, and both tools shared an adapter blind spot that real data exposed and a new TruSeq seed fixed |
| 23 | `bioqc/` distributions | Per-read GC / length / mean-Q histograms with median and quartiles: a synthetic bimodal file with mean GC exactly 50% that almost no read is near; 34 unit tests |
| 24 | `bioqc/` GC normality | FastQC-style per-sequence GC normality check on real ERR969284: naive binning manufactured a 50.18% "fail", quantisation-weighted binning gives 23.11% (warn), matching FastQC; 38 unit tests |
| 25 | `bioqc/` per-base content | Per-position A/C/G/T/N content with FastQC pair-difference verdicts: on real ERR969284 positions 1–79 all pass but position 80 has 0% A (fail, matching FastQC), hidden by balanced overall composition; 43 unit tests |
| 26 | `bioqc/` k-mer enrichment | Most-enriched 7-mers vs the file's own composition: a dinucleotide (Markov) null puts the adapter fragment `GGAAGAG` first on real ERR969284 (5.43x) where the naive independence null misleadingly ranks `AAAAAAA` first (9.27x); positional concentration separates adapter from genomic repeats; 49 unit tests |
| 27 | `bioqc/` per-tile quality | Lane/tile parsed from Illumina read names; tile mean Q per position vs the all-read mean (FastQC warn below -2, fail below -5). Reproduces FastQC's FAIL on ERR969284 (529 of 864 tiles) -- then a tile-label permutation control shows almost all of it is noise at a median of 15 reads per tile; 55 unit tests |
| 28 | Week 4 recap | Summary of Days 22–27: bioqc checked against FastQC on real public data, and what each new module taught about averages, binning, null models and noise |
| 29 | `rnaseq/` counts QC | RNA-seq flagship step 1: real GEO GSE60450 mouse mammary counts (27,179 genes x 12 samples) fetched with MD5 check and strictly parsed; library sizes are even (20.0–24.7M) but composition is not — top 10 genes take 53–54% of lactating luminal libraries vs ~6% in virgin, the bias median-of-ratios normalisation must correct; 9 unit tests |
| 30 | `rnaseq/` normalisation | Median-of-ratios size factors (DESeq2 method) from scratch vs library-size scaling on GSE60450: lactating luminal factors 0.57 vs 1.10; library scaling puts the median gene at log2FC -1.50 (lactating vs virgin luminal, 68.9% of genes apparently >2x down), median-of-ratios centres it at -0.07; basal control agrees under both; 19 unit tests |
| 31 | `rnaseq/` dispersion + Wald test | Negative-binomial dispersion (method of moments per group, precision-weighted, shrunk toward a winsorised-mean trend) and a Wald test from scratch on GSE60450: 14,723 genes tested, median alpha 0.0077 with 9.4% of gene-wise estimates at/below zero; Poisson calls 10,031 luminal genes at p<0.001 vs 7,132 under shrunk dispersion (raw p, FDR next); 37 unit tests |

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

## Day 5 — Leaf lengths: the difference is bigger than the noise

Using **sample (simulated) leaf-length measurements** — 30 sun leaves and
30 shade leaves — NumPy gives a full descriptive picture in a few lines.
Sun leaves average **8.37 cm** (median 8.35, SD 0.53); shade leaves
average **11.49 cm** (median 11.50, SD 0.64). The shade leaves are
**3.12 cm longer** on average, and the standardised difference is
**Cohen's d = 5.29** — far past the usual "large" mark of 0.8, so the
groups barely overlap at all (sun max 9.3 cm, shade min 10.4 cm).
That is what real shade leaves do — they grow larger to catch more
light — but remember this is sample data: the effect size here is a
property of the numbers I made up, not a biological finding.

Two checks worth keeping: the coefficient of variation is similar in
both groups (6.4% sun, 5.6% shade), so one group is not wildly more
variable than the other; and mean ≈ median inside each group, so no
single outlier is dragging either average. The most unusual leaf in
the whole sample is a 12.6 cm shade leaf, only z = +1.59 — nothing
suspicious. Running the script also saves a box plot
(`leaf_length_boxplot.png`) of the two groups.

```bash
python numpy_measurements.py
```

<a name="day-6"></a>

## Day 6 — Mendel's ratios are probability, not destiny

A Punnett square for a **Tt × Tt** cross (pea plant height) gives the
classic **3:1** — 75% tall, 25% dwarf — and the dihybrid **RrYy × RrYy**
cross (seed shape + colour) gives the famous **9:3:3:1**: 56.2% round
yellow, 18.8% round green, 18.8% wrinkled yellow, 6.2% wrinkled green.
Simulating **10,000 random offspring** of the dihybrid cross lands
almost exactly on those ratios — 56.13%, 19.03%, 18.38% and 6.46% —
with **chi-square = 1.88** on 3 degrees of freedom, well under the 5%
critical value of 7.81. The simulation agrees with Mendel because
random allele choice *is* the mechanism behind the ratio.

But the same cross with only **16 offspring** came out 93.8% round
yellow and 0% for two classes — Mendel's ratios describe a population,
not a single family. That is the same lesson as in statistics: a small
sample can look nothing like the true probability, and a chi-square
check tells you whether the gap is just noise.

```bash
python punnett.py
```

## Day 7 — Week 1 recap: six small projects, one pattern

Week 1 is done — six projects, one script a day, all tested and run
locally before posting. Here is what the week actually built, and what
each project taught me.

| Day | Project | The one number to remember |
|-----|---------|----------------------------|
| 1 | DNA toolkit | A 60-base insulin fragment is 71.67% GC |
| 2 | Iris exploration | Petal length alone separates setosa with zero overlap |
| 3 | Insulin composition | 51 amino acids, 6 cysteines = 3 disulfide bonds |
| 4 | Bacterial growth | Doubling time ~42 min; logistic K = 1.50 OD600 |
| 5 | Leaf measurements | Shade leaves 3.12 cm longer; Cohen's d = 5.29 |
| 6 | Punnett squares | 10,000 simulated offspring match 9:3:3:1 (chi-square 1.88) |

**What I learned this week**

1. **A sequence is data.** DNA and protein sequences are just strings
   with structure — count the letters, and real biology (GC content,
   disulfide bonds) falls out of the counts. That is the whole premise
   of bioinformatics, and it works with a few dozen lines of Python.
2. **Check the model against the phase.** The exponential growth model
   fit the log phase almost perfectly (R² = 0.9994) and failed
   completely after hour 3. A model is only as good as the conditions
   it was built for — in biology and in statistics.
3. **Effect size beats a p-value.** The leaf-length gap (Cohen's d =
   5.29) says more in one number than any significance test could:
   the two groups barely overlap. But the data was simulated, so the
   lesson is about the method, not about real leaves — honest labels
   matter.
4. **Ratios are probability, not destiny.** Mendel's 9:3:3:1 showed up
   cleanly at n = 10,000 and vanished at n = 16. Small samples lie;
   the chi-square test is how you tell a lie from a real deviation.
   The same idea — validation before belief — is what I carry into
   every competition model I build.
5. **A full working pipeline beats a clever fragment.** Each script
   runs end-to-end: data in, numbers out, chart saved, conclusion
   written. That discipline (baseline → analysis → validation →
   conclusion) is the same shape I use for real data-science work.

**Week 2 starts tomorrow:** data cleaning, enzyme kinetics, Iris
visuals, Hardy–Weinberg, and a pairwise alignment — the bioinformatics
arc continues from sequences toward real algorithms.

## Day 8 — Data cleaning: 40% of the rows were not data

Field biology data is messy, and this is **sample (simulated) data** —
20 species observations written the way tired observers actually
write them: the same bird as *Passer domesticus*, *House Sparrow*,
*P. domesticus* and *passer domesticus*; dates as `2026-03-01`,
`01/03/2026` and `Mar 2 2026`; counts as `9 birds`, `four`, `-2`, or
blank; and five rows that are the same sighting entered twice.

The script generates the messy CSV, then cleans it with pandas:

- **Species names** standardised through a mapping table — 4 species,
  one canonical scientific name each.
- **Dates** parsed with `format="mixed"` and `dayfirst=True`. Both
  flags matter: without `format="mixed"`, pandas infers one format
  for the whole column and silently turns the other formats into
  missing values; without `dayfirst=True`, `01/03/2026` is read as
  3 January instead of 1 March — a silently wrong date, worse than a
  missing one.
- **Counts** extracted with a regex (`9 birds` → 9); counts that are
  missing, word-only (`four`) or negative (`-2`) are dropped, not
  guessed — guessing is how bad data survives.
- **Duplicates** removed on date + species + location: the same
  sighting entered twice is one sighting.

The result: **20 rows in, 12 rows out (60% kept)** — 3 dropped for
bad counts, 5 as duplicates, 0 for bad dates. The clean file holds
**95 birds**: house sparrow 52, great tit 27, blackbird 10, robin 6.
The lesson from McKinney's *Python for Data Analysis*: most of real
data science is data wrangling — and the dangerous errors are the
silent ones, where a value looks fine but means the wrong thing.

```bash
python data_cleaning.py
```

## Day 9 — Enzyme kinetics: Vmax and Km from a curve, not a straight line

An enzyme's rate follows the Michaelis–Menten law, **v = Vmax·[S] /
(Km + [S])**. Using **sample (simulated) data** — 12 substrate
concentrations with rates generated from true values Vmax = 100
µmol/min and Km = 1.0 mM, plus a little measurement noise — a
least-squares fit recovers **Vmax = 100.56 ± 0.47 µmol/min** and
**Km = 1.015 ± 0.015 mM**, with **R² = 0.9997**. The fit is essentially
exact because the noise is small; the standard errors come straight
from the fit's covariance matrix, so the script reports the
uncertainty, not just the point estimate. At [S] = Km the enzyme runs
at exactly half its maximum rate, and at 10 mM it is already at 91%
of Vmax — past Km, more substrate buys almost nothing.

The classic textbook method, the **Lineweaver–Burk plot** (1/v against
1/[S]), gives a noticeably worse answer from the same data: Vmax =
96.56, Km = 0.929 mM. The reason is a statistics lesson, not a
biology one: taking reciprocals stretches the small-rate points, which
are the noisiest, into the largest values on the plot, so they pull
the line hardest. The old method is fine for sketching on a whiteboard,
but for real estimates you fit the curve directly — the same "fit the
model that matches the data" lesson as Day 4's growth curve, now with
error bars attached. Running the script also saves a chart
(`enzyme_kinetics.png`) of the data, the fitted curve, and the Vmax
and Km markers.

```bash
python enzyme_kinetics.py
```

<a name="day-10"></a>

## Day 10 — Iris, seen properly: three charts, three arguments

Day 2 explored Iris with numbers. This is the same dataset, looked at
with pictures — three Seaborn charts, each arguing one point (a chart
should argue something, not just display numbers).

**1. The pair plot** — every measurement against every other, one dot
per flower, coloured by species. The petal panels show three clouds
that barely touch; the sepal panels show all three colours piled on
top of each other. Petals classify; sepals mostly do not.

**2. The violin plots** — the full distribution of each measurement
per species. Setosa's petal-length violin (1.0–1.9 cm) never touches
the others (from 3.0 cm up). But versicolor and virginica overlap on
every single feature — their violins always share a range, which is
why telling them apart needs more than one measurement.

**3. The correlation heatmap** — and the trap it hides. Petal length
and petal width correlate at **r = 0.96 overall**, but inside a single
species the link is only **0.32–0.79**: most of that 0.96 is a species
effect, because setosa flowers are small in both and virginica large
in both. Sepal width shows the trap from the other side — it
correlates **negatively** with petal length overall (**r = −0.43**),
yet **positively** inside every species (**r = 0.18–0.56**): setosa
has wide sepals but tiny petals, virginica narrow sepals but long
petals, so pooling the species reverses the trend. The lesson, from
Knaflic's *Storytelling with Data* and the learning notes: a
correlation computed across groups can look much stronger — or point
the opposite way — than the relationship inside any one group, so
always check whether a grouping variable is doing the work. Running
the script also saves the three charts (`iris_pairplot.png`,
`iris_distributions.png`, `iris_correlation_heatmap.png`).

```bash
python iris_visuals.py
```

## Day 11 — Hardy–Weinberg: equilibrium, drift, and the hiding allele

Day 6 was Mendel inside one family. This is Mendel's alleles inside a
whole population — three simulated experiments (sample data, labelled
as such).

**1. Equilibrium takes one generation.** Start with genotype
frequencies far from Hardy–Weinberg proportions (AA = 0.60, Aa = 0.10,
aa = 0.30, so p = 0.65). One generation of random mating puts the
genotypes exactly at **p² = 0.423, 2pq = 0.455, q² = 0.122** — and
there they stay. The allele frequency p never moves: mating shuffles
alleles into genotypes, it does not create or destroy them. That is
the real content of Hardy–Weinberg — evolution needs a force that
changes p, and random mating is not one.

**2. Drift is that force in small populations.** In a Wright–Fisher
simulation (200 populations, 50 generations, p starting at 0.5), a
population of **N = 20** ends with p spread at SD = 0.44, and **66% of
the populations have fixed or lost the allele entirely** — by pure
chance, with no selection at all. At **N = 1000** the spread is only
SD = 0.08 and nothing fixes. The mean stays at 0.5 in both cases:
drift has no direction, only variance, and that variance grows as
p(1−p)/2N per generation — 50× faster at N = 20. This is the same
small-sample lesson as Day 6's 16 offspring, now with evolutionary
consequences: a tiny population can lose an allele selection never
touched.

**3. A harmful recessive allele hides.** With fitnesses AA = Aa = 1.0
and aa = 0.8 (s = 0.2), the recessive allele frequency falls from
q = 0.500 to 0.303 in 10 generations — then crawls, reaching only
**q = 0.098 after 50 generations**. The reason: at q = 0.1, **90% of
all a alleles sit in heterozygotes**, where selection cannot see them;
at q = 0.01 it is 99%. That is why recessive disease alleles persist
in real populations — 1 in 10,000 people affected (q²), but ~1 in 50
carriers holding almost all the copies. Running the script also saves
a three-panel chart (`hardy_weinberg.png`): drift paths at both
population sizes, and the slow selection curve.

```bash
python hardy_weinberg.py
```

<a name="day-12"></a>

## Day 12 — Plant growth: the average effect that is wrong twice

An end-to-end mini analysis — question → data → chart → statistics →
conclusion. **Question:** does fertiliser help seedlings equally in low
and high light? **Data:** sample (simulated, labelled as such) — 80
seedlings in a balanced 2×2 experiment, light (low/high) × fertiliser
(none/added), 20 plants per cell, height after 4 weeks. The true means
built into the simulation are 18.0, 19.5, 24.0 and 32.0 cm: fertiliser
is meant to help a little in low light (+1.5 cm) and a lot in high
light (+8.0 cm), because when light is the limiting factor, extra
nutrients have nothing to work with (Liebig's law of the minimum).

The recovered cell means are 18.57, 18.92, 25.30 and 31.25 cm, so the
estimated fertiliser effect is **+0.35 cm in low light** but
**+5.95 cm in high light**. The gap between those two effects — the
**interaction contrast, +5.60 cm (SE 1.21, 95% CI [+3.19, +8.02],
p = 1.5×10⁻⁵)** — is the real finding. The script builds the two-way
ANOVA table from scratch (no statsmodels): light F = 247.85,
fertiliser F = 27.04, interaction F = 21.42 on 76 residual degrees of
freedom — and as a built-in sanity check, the interaction F equals the
square of the contrast's t statistic (4.63² ≈ 21.4), as it must.

The trap this day exists to show: pool both light levels and
fertiliser "adds **+3.15 cm** on average" — a number that is true on
average and wrong in both conditions, too optimistic for a shaded bed
and too pessimistic for a sunny one. It is Day 10's grouping trap in
experimental form: when an effect depends on another variable, the
pooled average is not a summary, it is a distortion. Report the effect
per condition. Running the script also saves a chart
(`plant_growth_analysis.png`): an interaction plot — the non-parallel
lines *are* the interaction — beside every individual seedling, so the
means never float free of the plants behind them.

```bash
python plant_growth_analysis.py
```

## Day 13 — Sequence alignment: one gap is the truth

Day 3 counted insulin's amino acids. Counting cannot say *where* two
sequences differ — or whether a difference is one mutation or
everything after it shifting. That is alignment's job, and it is the
workhorse of bioinformatics: BLAST is, at heart, alignment plus
statistics. This script builds the original global aligner,
**Needleman–Wunsch (1970)**, from scratch: a score table where each
cell takes the best of diagonal (match/mismatch), up (gap), or left
(gap), then a traceback recovers the alignment. Scoring is stated
openly — match +2, mismatch −1, gap −2 — because it is a modelling
choice, not a fact of nature (real protein work uses BLOSUM62, which
rewards chemically similar residues; the mechanics are identical).
Two built-in invariants guard the code: removing the gaps must give
back the original sequences, and the alignment's columns must sum to
the table's final score.

**1. Real relatives.** Human vs bovine insulin A chain (21 amino
acids each) aligns with **no gaps, 19/21 identical (90.5%), score
36** — the only differences are position 8 (Thr→Ala) and position 10
(Ile→Val). Close evolution, clean alignment.

**2. The deletion trap.** Remove one residue (Ser9, a simulated
mutant) and compare position-by-position with no gaps allowed: only
**8/20 identical (40%)** — the sequence looks heavily mutated,
because every residue after the deletion is compared against the
wrong partner. Needleman–Wunsch inserts **one gap** and recovers the
truth: **20/21 identical (95.2%), score 38**. One deletion is not a
dozen mismatches; without gaps, you cannot tell the difference. The
gap penalty is worth interrogating too: at −1, −2, −5 or −10 the
algorithm still chooses exactly one gap here — the conclusion is
robust even though the reported score moves (39 down to 30), which is
why scores are only comparable within one scoring scheme.

**3. The shuffled control.** Shuffle insulin A's amino acids (same
composition, destroyed order) and the score collapses to **−15**,
even though the aligner spends six gaps trying to rescue matches.
One shuffle is an anecdote, so the script runs 200: mean score
**−8.21 (SD 4.18)**, best of 200 only 6 — bovine insulin's 36 sits
**10.6 standard deviations above that null**. Composition earns
almost nothing; order is the signal. That control is what turns "the
score is high" into "the similarity is real" — the same discipline
as a baseline in a competition model, applied to a sequence.

```bash
python sequence_alignment.py
```

## Day 14 — Week 2 recap: from counting letters to asking better questions

Two weeks in: **12 working scripts and 2 weekly recaps**, one post a
day, every script tested locally before it was pushed. Week 1 counted
things — bases, amino acids, offspring. Week 2 was about what can go
wrong between the data and the conclusion.

| Day | Project | The one number to remember |
|-----|---------|----------------------------|
| 8 | Data cleaning | 20 messy rows in, 12 clean rows out (60% kept) |
| 9 | Enzyme kinetics | Vmax = 100.56 ± 0.47, Km = 1.015 ± 0.015 mM (true 100 / 1.0) |
| 10 | Iris visuals | Sepal width vs petal length: r = −0.43 pooled, positive in every species |
| 11 | Hardy–Weinberg | At N = 20, 66% of populations fixed or lost the allele by chance |
| 12 | Plant growth | Fertiliser: +0.35 cm in low light, +5.95 cm in high light |
| 13 | Sequence alignment | One gap turns 40% identity back into 95.2% |

**What I learned this week**

1. **The dangerous errors are silent.** A date parsed as 3 January
   instead of 1 March, a correlation that flips sign when species are
   pooled, a pooled "+3.15 cm average" fertiliser effect that is wrong
   in both light conditions — none of these crash. They just quietly
   mislead. Checking *how* a number was produced matters as much as
   the number.
2. **Fit the model that matches the data, and report uncertainty.**
   Direct Michaelis–Menten fitting recovered Vmax and Km almost
   exactly, with standard errors; the textbook Lineweaver–Burk
   straight line did worse from the same data, because reciprocals
   amplify the noisiest points.
3. **Small populations and small samples obey the same maths.**
   Genetic drift at N = 20 is Day 6's 16-offspring lesson with
   evolutionary consequences: chance alone can erase an allele.
4. **Controls turn a score into evidence.** A shuffled insulin chain
   has identical composition and scores −15 against bovine insulin's
   36 (10.6 SD above the shuffle null). Order is the signal — and
   proving that took a control, not just a high score.
5. **Build the algorithm once by hand.** Needleman–Wunsch from
   scratch — score table, traceback, invariants — made alignment
   stop being magic. That is the path from here: motifs, local
   alignment, then profile models, one tested step at a time.

**Next:** keep the daily rhythm — one small, real, tested project a
day, sample data labelled honestly, weekly recap every seventh day.

## Day 15 — Motif finding: the pattern is a distribution, not a string

A transcription factor does not bind one exact DNA string — it binds
a family of similar ones. This script discovers such a motif blind,
on **sample (simulated) data**: 50 promoter-like sequences of 100
bases, each with one planted 8-base site drawn from a known position
weight matrix (PWM), consensus `TATAAATA` — a TATA-box-like pattern
where some positions are strict and some are sloppy. The planted
positions are never used until the final check.

**1. Enrichment finds the seed.** Counting every 6-mer and comparing
with what base composition alone predicts, the top hits are pieces
of the planted consensus: `ATAAAT` appears **21 times against 4.2
expected** (excess +16.8), followed by `TATAAA` and `TAAATA`. The
ranking uses excess count, not a z-score — a z-score promotes rare
GC-rich k-mers whose expected count is a fraction of one, where a
handful of chance hits looks like many standard deviations. (My
first version made exactly that mistake on a smaller dataset and
"discovered" `CCGGCG`.)

**2. A PWM, refined by scanning.** Windows around the seed 6-mer
build a first PWM; then the loop that real motif finders (MEME and
friends) are built on: scan every sequence with the PWM, rebuild it
from the best windows, repeat until stable (5 rounds here). Trying
each offset of the seed inside the 8-wide window and keeping the
alignment whose PWM carries the most information recovers the
consensus **exactly: `TATAAATA`**, at **7.84 bits** total. The
per-position information tells the real story — positions 3, 4 and 7
carry 1.3–1.4 bits each (nearly always the same base), while the
last position carries 0.16 bits (barely better than background).
That is why a motif is a distribution: a strict string search would
miss most real sites, and a loose one would drown in false hits.

**3. Honest recovery, shuffled control.** Scanning back, the
best-scoring window overlaps the planted site in **31 of 50**
promoters (28 at the exact position) — not 50 of 50, and that gap
is the truth about weak motifs: some planted sites mutated past
recognition, and some random AT-rich windows outscore them. What
proves the motif is real is the control: best-window scores average
**8.07 bits on the real sequences vs 3.74 bits after shuffling**
each sequence (same composition, destroyed order). The gap is the
motif, not the AT-richness — Day 13's shuffled-insulin discipline,
now applied to discovery instead of alignment.

```bash
python motif_finding.py
```

## Day 16 — Local alignment: ask where they match, not whether

Day 13's Needleman–Wunsch aligns two sequences end to end. That is
the right question for close relatives and the wrong one for proteins
that share a single domain: forcing unrelated flanks into the
alignment buries the real match under penalties. **Smith–Waterman
(1981)** changes two things — no cell in the score table may go below
zero, so a bad stretch can always be abandoned, and traceback starts
at the highest cell anywhere and stops at zero. The answer is the
best-matching *region*, wherever it sits. Same stated scoring as
Day 13 (match +2, mismatch −1, gap −2), same invariants guarding the
code: the ungapped strings must be the claimed regions of the
originals, and the columns must sum to the table's best score.

**1. A domain hidden in noise (sample data).** Two simulated
140-residue proteins with unrelated flanks and one shared 30-residue
domain — planted at A[41..70] and B[86..115], each copy mutated 15%
from a common ancestor. Global alignment scores **−86** at 16.4%
identity: read naively, these proteins are unrelated. Local alignment
finds the domain blind, recovering **A[42..70] against B[87..115]**
— 29 of the 30 planted residues in each protein, 19/29 identical
(65.5%), score **28**. It trims the first residue of each copy
because that column is a mismatch: the best local alignment is not
obliged to include the whole domain, only the part that earns its
place. That is the honest behaviour of the method, and worth seeing
rather than smoothing over.

**2. When local loses nothing.** Human vs bovine insulin A chain
(real sequences, Day 13) gives local score **36** over the full
21 residues — identical to the global result, because the whole
chain is the best-matching region. Asking the local question costs
nothing when the sequences really are homologous end to end.

**3. The cherry-picking null.** Local alignment gets to choose its
favourite region, so even nonsense earns a positive score: shuffling
protein B 200 times (same composition, destroyed order) gives a mean
best-local score of **6.63 (SD 0.94)**, best of 200 only 10. The real
domain's 28 sits **22.8 SD above that null**. This is why Day 13's
shuffled control matters even more here — a local score is never
compared against zero, it is compared against what cherry-picking
alone can produce. (Real tools like BLAST turn exactly this
comparison into an E-value.)

```bash
python local_alignment.py
```

## Day 17 — k-mer classification: word frequencies beat composition

Alignment compares two sequences directly. But given a short DNA read
and a reference panel, there is a cheaper idea: chop sequences into
overlapping words of length k (**k-mers**) and compare word
frequencies — genomes have characteristic word usage. This script
builds that classifier from scratch (multinomial Naive Bayes over
k-mer counts, Laplace smoothing, strict train/test split) on
**sample (simulated) data**: three fictional species, 150 train +
150 test reads each, 300 bases per read. Species A and B are designed
to be the hard case — identical GC content (**0.501 vs 0.502**) but
different dinucleotide habits (A alternates purine/pyrimidine, B
favours runs like `AAAA`); species C is GC-rich (0.597).

**1. Baselines first.** Always guessing one species scores **33.3%**
(chance). A GC-only classifier scores **62.0%** — it finds C (95%)
but A and B collapse into each other (47% and 44%), exactly as
designed. Any model that cannot beat 62% here has learned nothing.

**2. k is the whole story.** Naive Bayes with k = 1 scores **63.1%** —
single bases are just composition, GC in disguise. At **k = 2 it
jumps to 99.6%**, because dinucleotides are where A and B actually
differ. Larger k adds nothing here (k = 3: 99.3%, k = 6: 99.1% with
a 4,096-word vocabulary): once the words capture the real signal,
longer words only make the counts sparser. That trade-off — too small
misses the signal, too large starves the counts — is why real tools
tune k instead of maximising it.

**3. Short reads, honest decay.** With k = 3, accuracy falls from
**98.9% at 300 bases to 96.0% (150), 87.8% (75), 74.9% (40) and
65.6% at 20 bases**. Fewer k-mers per read means noisier frequencies,
so the same classifier quietly gets worse — read length is part of
the method, not a detail.

**4. The control.** Shuffling the bases inside each test read keeps
GC content *exactly* the same but destroys every word of length ≥ 2.
Accuracy collapses to **55.1%**, back near the GC-only level. The gap
between 55% and 99% is the k-mer signal itself — Day 13's
shuffled-control discipline, now for a classifier. (One trap found
while building this: a shuffled-*label* control is misleading for
Naive Bayes, because tiny random differences between scrambled
classes get amplified into a near-perfect clustering with permuted
labels, so its accuracy swings wildly instead of sitting at chance.)

```bash
python kmer_classifier.py
```

## Day 18 — bioqc: my first real tool, a FASTQ quality checker

The first 17 days were scripts. Today the work changes shape: from
small analyses toward the tools a bioinformatics job actually uses,
starting with the first step of every sequencing workflow — quality
control. Before any alignment or counting, someone has to answer:
*are these reads good enough to trust?* FastQC is the standard tool,
but I wanted to know what it computes, so `bioqc/` is my own small
version, standard library only: a strict FASTQ parser (plain or
gzipped), read lengths, GC content, Phred quality (mean plus the
share of bases at Q20/Q30 or better), mean quality by position, a
JSON report for pipelines, and 11 unit tests.

The example file is **synthetic and labelled as such** — 6 hand-made
reads of 20 bp, designed so every number can be checked by hand: one
good read, one with a decaying tail, one low-quality read, one
GC-rich read, one mixed, one borderline Q20 read with Ns. The tool
reports **mean Q 25.83, 79.17% of bases ≥ Q20, 50.0% ≥ Q30, GC
58.12%**, and flags exactly the one read it should
(`read3_low_quality`, mean Q 10) — the borderline read at exactly Q20
is *not* flagged, because "below 20" and "20 or below" are different
rules and the boundary is tested.

Three lessons built into the tool:

1. **Phred scores are logarithms, not grades.** Q20 means 1 error in
   100 bases, Q30 means 1 in 1,000 — ten times better, not 50%
   better. Averaging Q scores directly is a simplification, which is
   why the report also gives Q20/Q30 base fractions.
2. **Quality decays toward the 3′ tail.** Mean Q falls from 30.0 at
   position 1 to 21.67 at position 20 in the toy file. On real data
   that decay is why trimming tools exist.
3. **Fail loudly.** A truncated record or a sequence/quality length
   mismatch exits with code 2 and says which record is wrong, instead
   of producing a plausible-looking report from broken input — Day
   8's silent-error lesson, applied to a file format.

Next steps for bioqc: length/GC distributions, then run it on a real
public FASTQ from NCBI SRA and compare against FastQC on the same
file. Honest limit: this is a learning tool, not a FastQC
replacement — no adapter or duplication analysis yet.

```bash
cd bioqc && python bioqc.py example.fastq
python -m unittest test_bioqc -v
```

## Day 19 — bioqc learns to spot adapters

Day 18's bioqc could say whether reads were *accurate*; it could not
say whether they were *contaminated*. When a DNA insert is shorter
than the read length, the sequencer runs past the insert into the
adapter, and adapter sequence ends up at the 3′ end of the read —
sometimes the whole adapter, sometimes only its first few bases.
Today bioqc screens every read for three 12-base adapter seeds (the
same starting sequences FastQC uses: Illumina universal
`AGATCGGAAGAG`, Nextera transposase `CTGTCTCTTATA`, Illumina small
RNA 3′ `TGGAATTCTCGG`), plus any custom `--adapter NAME=SEQUENCE`.

The interesting design choice is the partial tail. A full adapter
inside a read is unambiguous, but a partial one is a judgement call:
how many matching bases at the read's end before it stops being
coincidence? A specific 7-mer is expected by chance once per
4⁷ = 16,384 bases, so bioqc counts partial tails only at **8 bases
or more** (`--adapter-min-match`), and only when the adapter prefix
sits exactly at the end of the read — the same sequence in the
middle of a read is not adapter read-through.

A second **synthetic test file** (`bioqc/adapter_example.fastq`,
planted adapters, hand-checkable) proves it: one full universal,
one 8 bp partial tail, one full Nextera, one 7 bp tail, two clean
reads. The tool reports **33.33% universal (1 full, 1 partial),
16.67% Nextera**, and correctly ignores the 7 bp tail — while
lowering the threshold to 7 pulls that borderline read in and
inflates the figure to 50.0%. That one flag is the whole
sensitivity-versus-false-positives trade-off in miniature, the same
trade-off behind every threshold in bioinformatics. 18 unit tests
now, including the mid-read and too-short-tail cases.

Honest limit: matching is exact, so one sequencing error inside the
adapter hides it — FastQC also watches k-mer enrichment for exactly
this reason. Next for bioqc: duplication levels, then a real public
FASTQ from NCBI SRA checked against FastQC itself.

```bash
cd bioqc && python bioqc.py adapter_example.fastq
python bioqc.py adapter_example.fastq --adapter-min-match 7
```

## Day 20 — bioqc counts duplicate reads

Day 18 asked whether reads are *accurate*, Day 19 whether they are
*contaminated*. Day 20 asks a third question: are they *the same read
over and over*? During library preparation, PCR can copy one DNA
fragment many times, so a sequencing run can contain thousands of
reads that add no new information. FastQC calls this duplication
levels, and now bioqc computes it too: two reads are duplicates when
their sequences are identical (quality strings ignored — the same
fragment sequenced twice still gets two different quality strings).

A third **synthetic test file** (`bioqc/duplication_example.fastq`,
planted copies, hand-checkable) proves the counting: sequence A ×4,
B ×3, C ×2, a copy of A with one base changed, two unique reads.
The tool reports **6 unique sequences, 50.0% duplicate reads, max 4
copies**. That file hides the classic trap in this metric — two
different percentages: 50.0% of reads are *extra copies beyond the
first*, but **75.0%** *belong to a repeated sequence* (first copies
included, 9 of 12). Reporting one while meaning the other is how
duplication numbers get misread, so the JSON carries both, plus a
FastQC-style distribution over levels (1, 2, 3, … 10000+).

The one-base-off copy of A is the honest limit, and it is tested:
exact matching counts it as unique, so real duplication is
**understated** whenever a sequencing error lands in a copied read.
`--dup-prefix 19` compares only the first 19 bases (FastQC truncates
long reads to 50 bp for this check), pulls the near-copy into A, and
the figure rises to 58.33%. And a high level still does not prove
PCR duplicates — a highly expressed gene in RNA-seq, or an amplicon
experiment, duplicates reads on purpose. The tool reports the level;
the experiment design decides what it means. 26 unit tests now.

Next for bioqc: a real public FASTQ from NCBI SRA, checked against
FastQC itself on the same file.

```bash
cd bioqc && python bioqc.py duplication_example.fastq
python bioqc.py duplication_example.fastq --dup-prefix 19
```

## Day 21 — Week 3 recap: from algorithms to a tool

Three weeks in: **15 standalone scripts, one CLI tool built over
three days, and 3 weekly recaps** — one post a day, every script
tested locally before it was pushed, and every number below
re-checked by re-running the code today. Week 1 counted things.
Week 2 was about what can go wrong between data and conclusion.
Week 3 changed the question twice: first from "does it match?" to
"where and how does it match?", then from scripts to a tool someone
could actually run.

| Day | Project | The one number to remember |
|-----|---------|----------------------------|
| 15 | Motif finding | Consensus recovered exactly (`TATAAATA`, 7.84 bits); real 8.07 bits vs shuffled 3.74 |
| 16 | Local alignment | Global score −86 hid a domain that local alignment found at 19/29 identical, 22.8 SD above the shuffle null |
| 17 | k-mer classification | GC-only 62.0%, k = 1: 63.1%, k = 2: 99.6% — the signal was in the words, not the composition |
| 18 | bioqc v1 | Mean Q 25.83, 79.17% of bases ≥ Q20 on the synthetic example; 11 unit tests |
| 19 | bioqc adapter check | 33.33% universal adapter (1 full, 1 partial); a 7 bp tail correctly ignored at the 8 bp threshold |
| 20 | bioqc duplication | 50.0% duplicate reads vs 75.0% in duplicated sequences — two percentages, two different meanings; 26 unit tests |

**What I learned this week**

1. **A baseline and a control are what turn a score into
   evidence.** A GC-only classifier at 62.0% set the bar the k-mer
   model had to clear; shuffling destroyed the signal in all three
   sequence projects (motif scores fell to 3.74 bits, local
   alignment's cherry-picking null averaged 6.63, k-mer accuracy
   collapsed to 55.1%) while keeping composition identical. Order
   is the signal — and proving it takes a control, not a headline
   number.
2. **Representation decides what you can see.** A motif is a
   distribution, not a string, so a PWM found what exact matching
   would miss. Local alignment found a domain that global alignment
   scored −86. Single bases (k = 1) saw only composition; dinucleotides
   (k = 2) saw species. Choosing how to represent the data is most
   of the method.
3. **Every threshold is a decision with a price on both sides.**
   Counting adapter tails at 7 bp instead of 8 inflated
   contamination from 33.33% to 50.0% on the test file. "Below Q20"
   and "Q20 or below" flag different reads. Exact duplicate
   matching understates duplication whenever a sequencing error
   lands in a copied read. There is no neutral setting — only a
   stated one.
4. **A tool is a script plus promises.** bioqc grew a strict
   parser that fails loudly on broken input, a JSON report for
   pipelines, synthetic hand-checkable test files, and a test suite
   that grew 11 → 18 → 26 as features landed. The tests are not
   decoration: each one pins down a boundary (the 7 bp tail, the
   one-base-off duplicate, the borderline Q20 read) so a future
   change cannot silently move it.
5. **Honest limits are part of the result.** Days 15–20 ran on
   labelled sample and synthetic data, designed so every number
   could be checked by hand. That proves the code computes what it
   claims — it does not yet prove bioqc agrees with FastQC on real
   sequencing data. That check is next, and until it passes, bioqc
   is a learning tool, not a FastQC replacement.

**Next:** run bioqc on a real public FASTQ from NCBI SRA and
compare it against FastQC on the same file — the first test where
the data was not designed by me. Then keep building in the same
direction: real public data, tested code, stated limits.

## Day 22 — bioqc meets real data (and FastQC)

The Week 3 recap ended with a promise: run bioqc on a real public
FASTQ and compare it against FastQC. Today: ENA run **ERR969284**
(*E. coli*, Illumina NextSeq 500, 12,709 reads, 1,011,491 bases;
downloaded from the European Nucleotide Archive, MD5 verified
against the archive record before analysis).

**Agreement first.** bioqc and FastQC v0.12.1 matched on reads,
length range (72–80 bp), GC (49.91% vs FastQC's whole-percent 49%),
position-1 mean quality (29.04 both), low-quality reads (9 both),
and duplication once definitions matched — FastQC truncates to
50 bp for that module, and bioqc's `--dup-prefix 50` reproduced it
exactly: 12,565 unique sequences, top sequence ×62. Real data also
broke two synthetic-data assumptions: only 7 distinct Phred values
exist in the file (NextSeq quality binning, 61.9% of bases at Q37),
and mean quality *rises* toward the 3′ end (29.04 → 31.68) instead
of decaying like my toy example.

**Then the find.** The most-duplicated read in the file is pure
adapter: `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC...`. In total 105 reads
(0.83%) start with the TruSeq adapter seed — adapter-dimer /
empty-insert reads. Yet bioqc reported 0.0% adapter content,
because it screened for the universal seed `AGATCGGAAGAG` and these
reads start one base *into* the adapter. FastQC's Adapter Content
module reported 0.0% too (PASS) — the same blind spot — and only
its Overrepresented Sequences module caught it ("TruSeq Adapter,
Index 11"). Agreement between two tools is not correctness when
both share an assumption; looking at the top duplicate is what
caught it.

**Fix:** bioqc now screens the TruSeq seed `GATCGGAAGAGC` by
default and reports 0.83% adapter reads (105 full + 1 partial
tail) on this file, with a regression test built from the exact
real read. 27 unit tests pass. Full comparison, reproduction
commands and honest limits (one small run; no per-tile or k-mer
modules yet): [`bioqc/real_data_validation.md`](bioqc/real_data_validation.md).

## Day 23 — bioqc learns distributions: the average can lie

Day 22 ended with a blind spot that an average hid. Today is the
general fix: bioqc now reports **distributions**, not just means --
per-read GC content in 10-point bins, exact read-length counts with
median/quartiles/mode, and per-read mean quality in 5-point bins
(FastQC's Per Sequence GC Content, Sequence Length Distribution and
Per Sequence Quality Scores modules).

To prove why it matters I built `distribution_example.fastq`, a
labelled synthetic file: 5 AT-rich reads at exactly 20% GC, 5 GC-rich
reads at exactly 80%, 2 short reads at 50%. Every headline number
looks healthy -- overall GC 50.0%, per-read mean GC 50.0%, median
50.0% -- and every one of them is misleading: the histogram is
bimodal (20-30%: 5 reads, 50-60%: 2, 80-90%: 5; SD 27.39), and only
2 of 12 reads are near the average. In a real run that shape is the
signature of two populations mixed together, e.g. contamination --
invisible in the mean, obvious in the distribution. Length tells the
same story smaller: mean 18.33 bp, but median and mode are 20 bp
(10 of 12 reads); two short reads drag the mean.

Details I had to decide and document: quartiles by linear
interpolation (NumPy's default), population SD (the file is the
whole run, not a sample), bin edges half-open with the last bin
closed so a 100%-GC read is counted instead of dropped, and all-N
reads excluded from the GC histogram (counted separately) instead
of plotted at a fake 0%. One more subtlety surfaced on the old
example file: overall GC 58.12% is base-weighted, per-read mean GC
57.84% weights reads equally -- different questions, both reported.
34 unit tests pass, including the bimodal file's hand-checked
numbers. Next: run these distributions on the real ERR969284 file
and compare the GC histogram with FastQC's.

## Day 24 — GC normality, and the binning bug that faked a failure

Today the distributions met the real file, and bioqc gained a
FastQC-style **GC normality check**: fit a normal curve to the
per-read GC histogram (centre at its smoothed mode, spread from
the observed counts) and report the summed deviation -- FastQC
warns above 15% and fails above 30%.

My first implementation reported a **50.18% deviation, a hard
fail**, on ERR969284 -- where FastQC's Per Sequence GC module says
WARN. One of us was wrong, and it was me. The bug is quantisation:
an 80 bp read can only have GC percentages in steps of 1.25, so
rounding each read to the nearest integer percent piles reads into
some 1% bins (54% GC: 829 reads) and starves their neighbours
(53%: 266). The deviation metric then punishes that sawtooth,
which is an artefact of my binning, not the biology. FastQC's
GCModel avoids it by letting each GC count claim every
integer-percent bin consistent with it, weighted by 1 / (how many
counts claim the bin). Implementing that weighting, bioqc reports
**23.11% deviation -- warn**, mode 52.5% GC, SD 9.21, agreeing
with FastQC. A regression test pins the lesson: synthetic 80 bp
reads with bell-shaped GC counts must pass, not trip the artefact.

The real shape behind the warn: one peak, left-skewed. Per-read GC
mean 49.91%, median 51.25%, SD 8.82, range 11.39-79.22%; the peak
is sharper than the fitted curve (weighted count 851 at 53% GC vs
693 expected), the AT-rich tail is heavier than normal and the
GC-rich tail thinner. That is a skew to explain, not a second
population. The other distributions agreed with Day 22's FastQC
numbers too: length median/mode 80 bp (8,767 of 12,709 reads),
per-read mean Q median 32.79 (IQR 30.31-34.29), 9 reads below Q20.
38 unit tests pass. Details:
[`bioqc/real_data_validation.md`](bioqc/real_data_validation.md).

## Day 25 — Per-base content: the position with no A at all

bioqc gained FastQC's Per Base Sequence Content check: the
A/C/G/T/N share at every read position, judged by complementary
pairs -- A should track T and G should track C, so a pair differing
by more than 10 percentage points at any position warns, more than
20 fails. A fixed primer, random-priming bias or a trimming
artefact shows up here before anywhere else.

On the real ERR969284 file this explains FastQC's FAIL verdict on
that module, and the culprit is a single position. Positions 1–79
all pass comfortably (largest A–T difference 4.81 points at
position 1, largest G–C difference 3.98 at position 4 -- mild
first-cycle bias, nothing more). Position 80, reached by the
8,767 full-length reads, is **A 0.00% / C 36.57% / G 29.14% /
T 34.29%**: not one A among 8,767 bases, an A–T difference of
34.29 points. Yet the overall composition looks textbook-balanced
(A 25.69%, C 25.05%, G 24.86%, T 24.40%) -- one position in eighty
cannot move the average, which is exactly why this check exists.

What removed the terminal As? Honestly, I don't know yet. The
pattern -- variable lengths 72–80 bp, A depleted at position 79
among 80 bp reads (18.0%) and absent at 80, but present as the
last base of shorter reads -- is consistent with some processing
step acting at the 3′ end before the file was archived, not with
sequencing chemistry (no basecaller refuses to call A on one cycle
only). A simple poly-A trim does not fit either, since shorter
reads still end in A. Naming the mechanism needs the study's
processing record, not more staring at the FASTQ; the check's job
is to make the anomaly impossible to miss, and it does.

The synthetic control is `base_content_example.fastq` (labelled
sample data): 4 reads that all start with A, like a fixed primer,
with positions 2–8 exactly balanced. bioqc fails position 1 only
(A 100%, A–T difference 100 points) and passes the rest -- the
verdict points at the primer, not at the whole file. Definitions
stated in the code: percentages use reads covering each position
(N included in the denominator), every position is reported rather
than FastQC's position bins, and the 10/20 thresholds are strict
("more than", so exactly 10 passes). 43 unit tests pass. Details:
[`bioqc/real_data_validation.md`](bioqc/real_data_validation.md).

## Day 26 — K-mer enrichment: the null model is the check

bioqc can now ask the open-ended question behind adapter
screening: which short words occur far more often than this
file's own composition predicts? Count every overlapping 7-mer,
rank by observed vs expected -- and everything depends on how
"expected" is defined.

On real ERR969284 (935,216 windows) the naive null -- bases as
independent letters -- ranks `AAAAAAA` first: 640 observed vs 69
expected, 9.27x enriched. That is not contamination; it is
genome structure, because AA dinucleotides are genuinely common
in DNA. A first-order Markov null, built from the file's own
dinucleotide transition probabilities, expects 191.6 copies and
deflates the homopolymer to 3.34x -- and promotes the adapter
fragment `GGAAGAG` to first place: 220 observed vs 40.5
expected, 5.43x. Other top words (`ACTCCAG`, `CTCCAGT`,
`ACGTCTG`, `TCCAGTC`, all above 4.3x) are substrings of the
Day 22 adapter-dimer read, so the table reconstructs the
contaminant piece by piece without being told its sequence.
This is the check that would have found the dimer on Day 22
without anyone reading duplicated sequences by eye.

Position is the second witness. Adapter words start within the
first 5 bases in 53-79% of their occurrences, because dimer
reads begin with adapter. Genomic repeats that stay enriched
under both nulls (the CTGCTG family, around 4x) start there
under 5% of the time, spread across the read as real repeats
are. Enrichment says "look here"; position helps say what kind
of thing it is.

Stated limits: no pass/fail verdict and no p-value --
overlapping windows are not independent observations, and
16,384 words are ranked at once, so a z-score would overstate
certainty. Words seen fewer than 10 times are not ranked. The
synthetic control (`kmer_example.fastq`: 12 of 40 reads planted
with the TruSeq seed, rest random, labelled sample data)
recovers all six seed 7-mers at the top, each exactly 12 times
and over 100x its Markov expectation. 49 unit tests pass.
Details: [`bioqc/real_data_validation.md`](bioqc/real_data_validation.md).

## Day 27 — Per-tile quality: a FAIL made mostly of noise

The last FastQC module bioqc could not see was Per Tile Sequence
Quality -- FAIL on ERR969284. Illumina read names carry the
flow-cell coordinates (`...:lane:tile:x:y`), so bioqc now parses
them and, for each tile and position, compares the tile's mean
quality with the mean over all reads at that position: FastQC's
check, FastQC's thresholds (warn more than 2 Phred below the
mean, fail more than 5).

It reproduces the FAIL at once: 864 tiles across 4 lanes, 529 of
them (61%) with a fail position somewhere, 1,983 failing
tile-position cells, worst cell lane 3 tile 23607 position 75 at
deviation -17.51. But look at the denominator: this file has
12,709 reads spread over 864 tiles -- a median of **15 reads per
tile**. Each tile-position mean is an average of about 15 binned
quality scores, so a couple of low reads drag it down several
Phred points. The check was designed for full runs with thousands
of reads per tile.

The control that settles it is a label shuffle: permute the tile
labels among reads, keeping tile sizes, and recompute. Pure noise
still gives 1,680-1,757 fail cells and 532-551 failing tiles --
essentially the same FAIL, worst cells included. The real labels
carry only a modest excess (about 13-18% more fail cells; tile
mean-Q spread SD 0.98 vs 0.81-0.87 shuffled), so a small genuine
tile effect probably exists, but at this depth no individual tile
can be identified as bad, and filtering by tile would mostly
filter noise.

That is why bioqc prints reads-per-tile next to the verdict, and
why names without coordinates return `not_applicable` instead of
a fake pass. The synthetic control (`tile_example.fastq`, labelled
sample data) plants one tile dropping from Q40 to Q10 at positions
5-8; bioqc fails exactly those four cells at deviation -20. 55
unit tests pass. Details:
[`bioqc/real_data_validation.md`](bioqc/real_data_validation.md).

## Day 28 — Week 4 recap: real data argues back

Four weeks in: **15 standalone scripts, one CLI tool, and 4 weekly
recaps.** Week 3 ended with a promise — run bioqc on data I did not
design, and compare it with FastQC. Week 4 kept that promise, then
spent five days on what the comparison exposed. Every number below
comes from the same real public file (ENA run ERR969284, *E. coli*,
12,709 reads) unless it says synthetic, and the test suite was
re-run today: **55 unit tests, all passing.**

| Day | Project | The one number to remember |
|-----|---------|----------------------------|
| 22 | bioqc vs FastQC on real data | 105 reads (0.83%) were adapter dimer that *both* tools' adapter checks missed; a new TruSeq seed fixed it |
| 23 | Distributions | A synthetic file with mean GC exactly 50.0% that almost no read is near — the average described no actual read |
| 24 | GC normality | Naive binning manufactured a 50.18% "fail"; quantisation-weighted binning gives 23.11% (warn), matching FastQC |
| 25 | Per-base content | Positions 1–79 pass, position 80 has 0% A — a fail hidden by balanced overall composition |
| 26 | k-mer enrichment | The naive null ranks `AAAAAAA` first (9.27x); a dinucleotide null puts the adapter fragment `GGAAGAG` first (5.43x) |
| 27 | Per-tile quality | 529 of 864 tiles "fail", but shuffling tile labels gives almost the same FAIL at a median of 15 reads per tile |

**What I learned this week**

1. **Real data finds blind spots that designed data cannot.**
   My synthetic test files proved bioqc computed what I claimed.
   They could not prove I had claimed the right things: the real
   file contained an adapter form neither bioqc nor FastQC's
   adapter module was looking for, and only FastQC's
   overrepresented-sequences module named it. A reference tool is
   not just a scoreboard — it is a second pair of eyes with
   different blind spots.
2. **An average is a summary, not a description.** Mean, median
   and overall GC can all sit at 50% over a bimodal file (Day 23),
   and balanced overall base composition can hide a position with
   no A at all (Day 25). Distributions and per-position views are
   not decoration; they are where the structure lives.
3. **The null model is the check.** Day 26's enrichment ranking
   flipped when the expected counts came from a dinucleotide
   model instead of base independence, and Day 27's FAIL mostly
   evaporated under a label shuffle. "Enriched" and "failing" only
   mean something against a stated expectation — choose the
   expectation carelessly and the tool manufactures findings.
4. **Implementation details are scientific decisions.** How GC
   values are binned moved a verdict from 50.18% fail to 23.11%
   warn (Day 24). That was not a cosmetic bug; the binning *was*
   the result. The same held for thresholds all month: every
   cutoff has a price on both sides, so it gets stated, tested,
   and printed next to the verdict.
5. **Honest limits, still.** bioqc has now been checked against
   FastQC on one small public file — 12,709 reads, one organism,
   one instrument run. That is evidence, not proof: paired-end
   data, larger runs and other species may expose new gaps, and
   bioqc remains a learning tool, not a FastQC replacement. What
   Week 4 did establish is a method I trust: real public data
   first, a reference to argue with, a control for every claim,
   and limits written down where a reader can see them.

**Next:** the same method on the next flagship step — RNA-seq
differential expression from real public counts, with the data
source and licence checked before any analysis, and a baseline
and control stated before any result.

## Day 29 — RNA-seq flagship step 1: check the counts before testing anything

Week 4 ended with a promise: the same method on RNA-seq differential
expression from real public counts, source and licence checked first.
Today is that first step, in the new `rnaseq/` folder — no tests yet,
just fetching and interrogating the matrix.

**Data:** GEO **GSE60450** (Fu et al., *Nat Cell Biol* 2015): luminal
and basal cells from the mouse mammary gland at virgin, pregnant and
lactating stages, 2 replicates per group, 12 samples, 27,179 genes. The
counts file is public in the GEO archive and is downloaded by the
script, not committed here; its MD5 is recorded and checked, and the
sample metadata (with GEO accessions) is committed as
`rnaseq/sample_metadata.csv`. One limit is stated before any result:
lane is confounded with cell type (luminal = L001, basal = L002), so
stage comparisons within a cell type will lead, not luminal-vs-basal.

**What the QC found:** 5,787 genes are zero in every sample. Library
sizes sit in a narrow band, 20.0–24.7M — depth is not the story.
Composition is: the top 10 genes take **53–54%** of lactating luminal
libraries (milk-protein genes switching on) versus about **6%** in
virgin samples, and detected genes drop from ~18,400 to ~16,700 along
the same gradient. That single table is why library-size normalisation
would mislead here — it would shift every other gene's fold change —
and it sets up tomorrow's step: median-of-ratios size factors, checked
against the naive scaling. 9 unit tests cover the strict parser
(duplicate IDs, negative/float counts, column-order mismatch all
rejected).

## Day 30 — RNA-seq step 2: the median gene, not the total

Yesterday's QC set the trap; today is the correction, implemented from
scratch in `rnaseq/normalise.py`: library-size scaling (the naive
baseline) against median-of-ratios size factors (Anders & Huber 2010,
the DESeq2 method), on the same real GSE60450 counts. 14,483 of 27,179
genes are positive in every sample and form the ratios; the rest are
excluded and counted, not patched over.

**The numbers:** lactating luminal samples get a library factor of
1.10 but a median-of-ratios factor of **0.57** — the median gene there
really does sit at about half its cross-sample level, because
milk-protein genes took half the reads. The check is the median gene's
log2 fold change, lactating vs virgin luminal (14,669 genes): no
normalisation gives -1.27, library-size scaling makes it *worse*
(-1.50, with 68.9% of genes apparently more than two-fold down),
median-of-ratios centres it at **-0.07**. Basal cells are the built-in
control — composition barely moves, both methods roughly agree, median
log2FC 0.02 under median-of-ratios — which is how I know the luminal
shift was composition, not a bug. A synthetic test pins the mechanism:
99 identical genes plus one giant gene, library scaling claims ~2x
depth, median-of-ratios correctly says 1. The assumption underneath —
most genes do not change — is stated in the README, with its limit:
37% of luminal genes still pass |log2FC| > 1 after normalisation,
because lactation really is that big a change. 19 unit tests pass
across the rnaseq folder. Next: dispersion and a negative-binomial
test, so fold changes get uncertainty attached.

## Day 31 — RNA-seq step 3: fold changes get uncertainty

Normalisation put the samples on a common scale; today
`rnaseq/dispersion_wald.py` asks whether a fold change is larger than
replicate noise, using the negative-binomial model behind DESeq2 and
edgeR: variance = mean + alpha * mean^2. The dispersion alpha is
estimated per gene by method of moments within each of the six
groups, precision-weighted across groups, and shrunk toward a
mean-expression trend -- borrowing strength, because two replicates
per group cannot pin down a gene's variance alone.

**The numbers:** 14,723 genes tested (base mean >= 10); median
gene-wise alpha **0.0077**, with **9.4%** of estimates at or below
zero -- impossible for a true alpha, and the visible signature of
estimating variance from pairs. Two diagnostics changed the design.
First, alpha estimates are right-skewed, so the trend uses a
winsorised mean: in every expression bin the median sits about
two-fold below it (base mean 1,000-3,000: median 0.0050, trend
0.0088), and a median trend would have made every test
anti-conservative. Second, weighting groups by mean^2 let one gene's
tight, enormous lactating replicates hide its two-fold-variable
virgin replicates (-log10p = 1,786); precision weights fixed that.
The payoff comparison, lactating vs virgin luminal at raw p < 0.001:
Poisson (alpha = 0) calls **10,031** genes, shrunk dispersion calls
**7,132** -- that gap is the cost of pretending replicates vary only
by counting noise. Gene-wise, trend-only and shrunk variants agree
closely on |log2FC| > 1 counts (4,368 / 4,449 / 4,426), so the
conclusion does not hinge on the shrinkage choice. No FDR yet, so
nothing here is called a discovery; Benjamini-Hochberg, a volcano
plot and a shuffled-label control are next. 37 unit tests pass
across the rnaseq folder.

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
