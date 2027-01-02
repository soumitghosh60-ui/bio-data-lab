# RNA-seq differential expression from real public counts

A flagship project built step by step: take a real, public RNA-seq count
matrix, check it properly, then implement differential expression from
scratch (normalisation, dispersion, testing, FDR) with a stated baseline
and controls at every step.

## The question

Which genes change expression as the mouse mammary gland moves from
virgin to pregnant to lactating — and can I build the analysis honestly
enough that the answer means something?

## The data (checked before use)

- **Source:** GEO series **GSE60450**, "Transcriptome analysis of luminal
  and basal cells from the mouse mammary gland" (Fu et al., *Nature Cell
  Biology* 2015, 17:365–375). The counts file
  `GSE60450_Lactation-GenewiseCounts.txt.gz` is deposited in the public
  GEO archive at NCBI; please cite GEO and the original study if you
  reuse it. The data file itself is **not** committed here — the script
  downloads it from GEO.
- **Design:** 2 cell types (luminal, basal) x 3 stages (virgin,
  pregnant 18.5 d, lactating 2 d) x 2 biological replicates = 12 samples,
  27,179 Entrez genes. Sample metadata with GEO accessions is in
  `sample_metadata.csv`.
- **Known limit, stated up front:** sequencing lane is confounded with
  cell type (all luminal samples are lane L001, all basal are L002), so
  luminal-vs-basal comparisons cannot separate biology from lane. Stage
  comparisons within a cell type are not affected, and those are the
  comparisons this project will lead with.
- **File check:** MD5 `5c33ed8e02fbb6e79ff11cf24cdef4fb` as downloaded
  from GEO. GEO publishes no checksum for this file, so this is a
  recorded observation: if a future download differs, the script stops
  rather than analysing a changed file silently.

## Step 1 (Day 29): fetch + count-matrix QC

`counts_qc.py` (standard library only) downloads the counts, verifies the
MD5, parses strictly (unique gene IDs, non-negative integer counts,
columns matched to the metadata in order — no silent reordering), and
reports per-sample library size, detected genes, and composition.

```bash
python3 counts_qc.py            # download from GEO if needed, then QC
python3 -m unittest test_counts_qc   # 9 unit tests (synthetic matrices)
```

### What the QC found

| Sample | Group | Library | Genes >0 | Genes >=10 | Top-10 share |
|---|---|---:|---:|---:|---:|
| MCL1-DG | basal/virgin | 23,227,641 | 18,515 | 14,892 | 5.88% |
| MCL1-DH | basal/virgin | 21,777,891 | 18,387 | 14,886 | 5.51% |
| MCL1-DI | basal/pregnant | 24,100,765 | 18,533 | 14,795 | 7.39% |
| MCL1-DJ | basal/pregnant | 22,665,371 | 18,473 | 14,687 | 8.44% |
| MCL1-DK | basal/lactating | 21,529,331 | 18,097 | 14,345 | 8.67% |
| MCL1-DL | basal/lactating | 20,015,386 | 18,010 | 14,323 | 8.51% |
| MCL1-LA | luminal/virgin | 20,392,113 | 17,932 | 14,274 | 6.53% |
| MCL1-LB | luminal/virgin | 21,708,152 | 18,351 | 14,598 | 5.90% |
| MCL1-LC | luminal/pregnant | 22,241,607 | 17,376 | 13,514 | 22.23% |
| MCL1-LD | luminal/pregnant | 21,988,240 | 17,275 | 13,473 | 24.81% |
| MCL1-LE | luminal/lactating | 24,723,827 | 16,701 | 12,879 | 54.06% |
| MCL1-LF | luminal/lactating | 24,657,293 | 16,745 | 12,892 | 53.06% |

5,787 of 27,179 genes are zero in every sample and will be filtered
before testing. Library sizes are all in a narrow band (20.0–24.7M), so
depth is not the story — **composition is**. In lactating luminal
samples the top 10 genes alone take 53–54% of the library (milk-protein
genes switching on), versus about 6% in virgin samples. Any
normalisation that only scales by library size will therefore shift
every other gene's apparent fold change; that is exactly the bias the
next step (median-of-ratios size factors) exists to correct, and this
table is the evidence it is needed before a single test is run.

## Step 2 (Day 30): normalisation — the median gene, not the total

`normalise.py` implements two scalings from scratch (standard library
only): library-size factors (the naive baseline, geometric-mean centred)
and median-of-ratios size factors (Anders & Huber 2010, the DESeq2
method — each sample's factor is the median ratio of its counts to each
gene's geometric mean across samples, over the 14,483 genes positive in
every sample; genes with a zero anywhere cannot form a ratio and are
excluded and counted, not patched over).

```bash
python3 normalise.py                     # download if needed, then compare
python3 -m unittest test_normalise       # 10 unit tests (known answers)
```

### What the comparison found

| Sample | Group | Library factor | Median-of-ratios | Ratio |
|---|---|---:|---:|---:|
| MCL1-DG | basal/virgin | 1.038 | 1.294 | 1.246 |
| MCL1-DH | basal/virgin | 0.974 | 1.193 | 1.226 |
| MCL1-DI | basal/pregnant | 1.077 | 1.211 | 1.124 |
| MCL1-DJ | basal/pregnant | 1.013 | 1.077 | 1.063 |
| MCL1-DK | basal/lactating | 0.962 | 0.986 | 1.024 |
| MCL1-DL | basal/lactating | 0.895 | 0.973 | 1.087 |
| MCL1-LA | luminal/virgin | 0.911 | 1.282 | 1.407 |
| MCL1-LB | luminal/virgin | 0.970 | 1.361 | 1.403 |
| MCL1-LC | luminal/pregnant | 0.994 | 1.032 | 1.038 |
| MCL1-LD | luminal/pregnant | 0.983 | 0.919 | 0.935 |
| MCL1-LE | luminal/lactating | 1.105 | 0.570 | 0.515 |
| MCL1-LF | luminal/lactating | 1.102 | 0.576 | 0.522 |

The diagnostic is the median gene's log2 fold change in a stage
contrast (genes with mean raw count >= 10 in a group; 0.5 pseudocount).
If normalisation worked it sits near 0 — that is the method's working
assumption, that most genes do not change:

| Contrast | Method | Median log2FC | \|log2FC\| > 1 | log2FC < -1 |
|---|---|---:|---:|---:|
| Luminal lactating vs virgin (14,669 genes) | none | -1.268 | 65.85% | 60.61% |
| | library size | **-1.497** | 73.32% | **68.87%** |
| | median-of-ratios | **-0.067** | 37.01% | 20.76% |
| Basal lactating vs virgin (15,173 genes) | none | -0.319 | 25.50% | 19.71% |
| | library size | -0.203 | 23.44% | 16.72% |
| | median-of-ratios | **0.024** | 22.01% | 12.36% |

Library-size scaling is worse than doing nothing here: lactating
libraries are slightly *larger*, so it scales the already-shrunken
ordinary genes down further, and 69% of genes look more than two-fold
down-regulated. That is the composition bias from Step 1 made numeric —
milk-protein genes taking half the pie shrink every other slice.
Median-of-ratios centres the median gene at -0.07 (not exactly 0: the
contrast filter and pseudocount differ from the factor estimation, and
some real shift may remain). The basal contrast is the built-in
control: composition barely moves there, both methods roughly agree,
and median-of-ratios still centres best (0.02). Even after correct
normalisation 37% of luminal genes pass |log2FC| > 1 — lactation is a
genuinely large transcriptional change, which is exactly why the
assumption "most genes unchanged" is stated rather than hidden: if it
failed completely, no scaling could separate biology from depth, and
spike-ins would be needed. A synthetic unit test pins the mechanism: 99
identical genes plus one gene taking half of sample B's library —
library scaling claims B was sequenced ~2x deeper, median-of-ratios
correctly returns a factor ratio of 1.

## Step 3 (Day 31): dispersion and a negative-binomial Wald test

A fold change alone does not say whether a gene really changed. With
two replicates per group, `dispersion_wald.py` attaches uncertainty
using the negative-binomial model DESeq2/edgeR are built on:
variance = mean + alpha * mean^2, where alpha (dispersion) measures
how much more replicates vary than counting noise alone. A Poisson
model sets alpha = 0 and, at counts in the thousands, calls almost
everything significant.

Alpha is estimated per gene by method of moments within each of the
six groups (groups averaging under 10 normalised counts are skipped
for that gene), combined across groups with precision weights, and
shrunk toward a mean-expression trend. Two design choices were forced
by diagnostics, and both are stated in the code:

- **The trend is a winsorised mean, not the median.** With one degree
  of freedom per group, alpha estimates are strongly right-skewed:
  in every expression bin the median sits about two-fold below the
  trend value (e.g. base mean 1,000-3,000: median 0.0050, trend
  0.0088). A median trend would understate dispersion and make every
  test anti-conservative.
- **Groups are precision-weighted, not mean^2-weighted.** Weighting
  by mean^2 lets a gene's highest-expression group dominate: an early
  version gave -log10p = 1,786 for a gene whose virgin replicates
  differed two-fold, because its lactating replicates were tight and
  enormous. Equal weights would instead let a low-count group
  dominate. Precision weights 1/(alpha_trend + 1/group_mean)^2 sit
  between those failure modes.

```bash
python3 dispersion_wald.py                 # download if needed, then test
python3 -m unittest test_dispersion_wald   # 18 unit tests (known answers)
```

### What the comparison found

14,723 of 27,179 genes have base mean >= 10 and are tested. Gene-wise
alpha: median 0.0077, and 9.4% of estimates land at or below zero --
impossible for a true alpha, and exactly the noise that shrinkage
toward the trend exists to absorb. The trend falls with expression
(0.0408 at base mean 10-30, down to 0.0088 at 1,000-3,000) then rises
again for the most highly expressed genes (0.0198 above 10,000),
which are dominated by the milk-protein programme.

Raw p-values only -- no FDR correction yet, so these counts compare
methods, they are not discoveries:

| Contrast | Method | p < 0.001 | \|log2FC\| > 1 and p < 0.001 |
|---|---|---:|---:|
| Luminal lactating vs virgin | Poisson (alpha = 0) | 10,031 | 4,649 |
| | gene-wise alpha | 7,727 | 4,368 |
| | trend-only alpha | 6,834 | 4,449 |
| | shrunk alpha | 7,132 | 4,426 |
| Basal lactating vs virgin | Poisson (alpha = 0) | 9,483 | 2,781 |
| | gene-wise alpha | 6,144 | 2,486 |
| | trend-only alpha | 4,944 | 2,608 |
| | shrunk alpha | 5,214 | 2,551 |

Poisson calls roughly 3,000-4,500 more genes than any
negative-binomial variant: that gap is the price of pretending
replicates vary only by counting noise. The three NB variants land
close together on the |log2FC| > 1 counts, so the biological
conclusion does not hinge on the shrinkage choice. The strongest
luminal changes are enormous (Entrez 14663: log2FC +11.18; 12992:
+11.43) and their exact p-values are beyond meaningful ranking --
the script caps the display at -log10p > 300 rather than printing a
model-extrapolated tail as if it were evidence. Gene symbols are not
in the counts file, so IDs are reported as-is; annotation comes with
the reference comparison. Next step: Benjamini-Hochberg FDR, a
volcano plot, and a shuffled-label control -- only then does a gene
get called differentially expressed.


## Roadmap

1. ~~Fetch + QC the count matrix~~ (Day 29)
2. ~~Median-of-ratios normalisation, checked against library-size scaling~~ (Day 30)
3. ~~Dispersion estimation and a negative-binomial Wald test from scratch~~ (Day 31)
4. Benjamini–Hochberg FDR, volcano plot, and a shuffled-label control
5. Compare against a reference implementation and write up the limits

## Limits

Two replicates per group is small; dispersion estimates will borrow
strength across genes and results should be read as exploratory. This is
a learning implementation, not a DESeq2/edgeR replacement.
