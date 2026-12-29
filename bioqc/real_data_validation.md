# bioqc on real data: ENA run ERR969284 vs FastQC

Day 22. Until today bioqc had only seen synthetic files I designed,
so every number could be checked by hand — that proves the code
computes what it claims, not that it agrees with the real world.
Today it ran on a real public FASTQ, next to FastQC v0.12.1 on the
same file. It agreed almost everywhere, and where it did not, the
disagreement taught more than the agreement.

## The data

- **Run:** ERR969284 (study PRJEB9718, "Growth dynamics of gut
  microbiota in health and disease inferred from single metagenomic
  samples"), labelled *Escherichia coli*, Illumina NextSeq 500,
  single-end WGS, first public 2015-07-30.
- **Source:** European Nucleotide Archive (ENA), the European mirror
  of NCBI SRA — public data, free to download and re-analyse.
- **File:** `ERR969284.fastq.gz`, 834,351 bytes,
  MD5 `97f4282d4d622b1098a9ded86330aa1a` (matches the ENA record —
  verified before analysis, so the file analysed is the file
  archived).

Reproduce it:

```bash
curl -O https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR969/ERR969284/ERR969284.fastq.gz
md5sum ERR969284.fastq.gz   # 97f4282d4d622b1098a9ded86330aa1a
python bioqc.py ERR969284.fastq.gz
python bioqc.py ERR969284.fastq.gz --dup-prefix 50
fastqc ERR969284.fastq.gz   # v0.12.1
```

The FASTQ itself is not committed to this repo — it belongs to the
archive, and the accession + MD5 above are enough to fetch the
identical bytes.

## Where bioqc and FastQC agree

| Measure | bioqc | FastQC v0.12.1 / ENA record |
|---------|-------|------------------------------|
| Reads | 12,709 | 12,709 (both) |
| Total bases | 1,011,491 | 1,011,491 (ENA); "1 Mbp" (FastQC) |
| Read length | 72–80 bp, mean 79.59 | 72–80 |
| GC content | 49.91% | 49% (FastQC reports whole percent) |
| Mean Q, position 1 | 29.04 | 29.04 |
| Reads with mean Q < 20 | 9 (0.07%) | 9 (3 at Q18 + 6 at Q19 in per-sequence quality) |
| Duplication, first 50 bp | 12,565 unique, 1.13% duplicate reads, max 62 copies | 98.867% deduplicated (= 12,565/12,709), top sequence ×62 |
| Adapter content (universal seed) | 0.0% | PASS, 0.0% at every position |

An independent recount with separate code (not bioqc's parser)
reproduced reads, bases, GC 49.91%, mean Q 31.94, Q20 87.83%,
Q30 77.54% and 12,623 unique full-length sequences exactly.

Two real-data details the synthetic files never showed:

- **Quality binning.** Only 7 distinct Phred values appear in the
  whole file (Q2, 8, 13, 22, 27, 32, 37) — NextSeq bins quality
  scores to save space, and 61.9% of bases sit in the top bin, Q37.
  Mean Q 31.94 is an average over bins, not raw measurements.
- **No 3′ quality decay.** Mean Q *rises* from 29.04 at position 1
  to 31.68 at the last position. The toy example decayed because I
  designed it to; this run does not. Assumptions from synthetic
  data are hypotheses, not facts.

## Where they disagreed — and the blind spot both shared

bioqc's full-length duplication (0.68% duplicate reads, max 30
copies) looked different from FastQC's until `--dup-prefix 50`
reproduced FastQC exactly: FastQC truncates reads to 50 bp for
this module, so reads differing only after base 50 count as
copies. Same data, different definition — stated definitions are
what make numbers comparable.

The bigger find: **the most-duplicated read in the file is pure
adapter.** It starts `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC...` — the
Illumina TruSeq adapter — and 105 reads (0.83%) start with that
seed, 81 of them matching the first 33 adapter bases exactly.
These are adapter-dimer / empty-insert reads. Yet both tools
reported **0.0% adapter content**: bioqc screened for the
universal seed `AGATCGGAAGAG`, and these reads start one base
*into* the adapter (`GATCGGAAGAGC...`), so the seed never occurs.
FastQC's Adapter Content module has the same blind spot here
(PASS, 0.0% everywhere) — but its Overrepresented Sequences module
caught it, naming the source: "TruSeq Adapter, Index 11".

Fix applied today: bioqc now also screens the TruSeq seed
`GATCGGAAGAGC` by default, and reports **0.83%** adapter reads
(105 full + 1 partial tail) on this file. A regression test pins
the exact real read so the blind spot cannot silently return.
27 unit tests pass.

## Day 24 update: distributions and GC normality on the same file

Day 23 gave bioqc distributions; today they ran on ERR969284, plus
a new FastQC-style GC normality check.

| Measure | bioqc | FastQC v0.12.1 |
|---------|-------|----------------|
| Length distribution | median/mode 80 bp (8,767 of 12,709 reads, 68.98%), IQR 79-80, shortest 72 | 72-80 bp |
| Per-read mean Q | median 32.79, IQR 30.31-34.29, range 18.43-36.50; 9 reads below Q20 | 9 reads below Q20 (3 at Q18 + 6 at Q19) |
| Per-read GC | mean 49.91%, median 51.25%, SD 8.82, range 11.39-79.22% | 49% overall |
| GC normality deviation | 23.11% -- warn (mode 52.5% GC, SD 9.21) | Per Sequence GC: WARN |

The GC shape is one peak, left-skewed: sharper than the fitted
normal curve at the centre (weighted count 851 at 53% GC vs 693
expected), heavier AT-rich tail (the 20-30% and 30-40% bands sit
above expectation), thinner GC-rich tail (60-80% below). Median
GC (51.25%) above mean GC (49.91%) says the same thing in one
line. That is a skew to explain -- genome GC heterogeneity and
sample composition can both do it -- not a second population and
not, by itself, a failed run.

The implementation lesson mattered more than the number. My first
version binned per-read GC by rounding to the nearest integer
percent and got a **50.18% deviation -- a hard fail** that
contradicted FastQC's warn. The bug: 80 bp reads can only have GC
percentages in steps of 1.25, so rounding piles reads into some
1% bins and starves their neighbours, and the deviation metric
punishes that sawtooth. FastQC's GCModel avoids it by letting
each GC count claim every integer bin consistent with it,
weighted by 1 / (how many counts claim the bin). Implementing
that weighting brought bioqc to 23.11% -- warn, agreeing with
FastQC. A regression test pins it: synthetic 80 bp reads with
bell-shaped GC counts must pass, not trip the artefact. 38 unit
tests pass.

## Day 25 update: per-base content, and the position with no A

FastQC's Per Base Sequence Content module failed on this file;
until today bioqc could not see why. Now it can, and the failure
is a single position.

| Measure | bioqc | FastQC v0.12.1 |
|---------|-------|----------------|
| Per-base content, positions 1–79 | all pass (max A–T difference 4.81 points at position 1; max G–C difference 3.98 at position 4) | — |
| Per-base content, position 80 | A 0.00% / C 36.57% / G 29.14% / T 34.29% over 8,767 reads; A–T difference 34.29 points — fail | Per Base Sequence Content: FAIL |
| Overall composition | A 25.69% / C 25.05% / G 24.86% / T 24.40% | GC 49% |

Position 80 contains **not one A in 8,767 bases**. The rest of the
read is unremarkable: mild first-cycle bias (position 1: A 27.27%
vs T 22.46%) of the kind random priming and fragmentation produce,
settling to near-equal shares within a few cycles. The overall
composition is balanced because one position in eighty cannot move
the average -- which is the entire reason per-position checks exist
alongside overall ones.

What removed the terminal As is not identifiable from the FASTQ
alone, and I am not going to guess a named tool. The constraints
any explanation must fit: lengths vary 72–80 bp; among 80 bp reads
A is already depleted at position 79 (18.0% vs ~25% elsewhere) and
absent at 80; shorter reads still end in A (32.4% of 79 bp reads),
so a simple poly-A trim -- which would leave no read ending in A --
does not fit; and no basecaller refuses to call one base on one
cycle only. Some 3′ processing step before archiving, acting
differently depending on the terminal bases, is the shape of the
answer; the study's processing record would be needed to name it.
For downstream use the practical point is smaller: the last cycle
of full-length reads carries no A information, so trimming the
final base (or treating position 80 as missing) is safer than
trusting it.

Definitions, stated so the numbers stay comparable: percentages
use reads covering each position (N in the denominator; this file
has 3 N bases total, none at position 80), every position is
reported instead of FastQC's position bins, and FastQC's
thresholds are strict -- a pair difference of exactly 10 points
passes, exactly 20 warns. A synthetic control
(`base_content_example.fastq`, 4 reads with a fixed A at position
1 and balanced positions 2–8) fails at position 1 only, as
designed. 43 unit tests pass.

## Day 26 — k-mer enrichment, and why the null model is the check

Day 22's adapter dimer was found by reading the most-duplicated
sequence by eye. K-mer enrichment is the systematic version:
count every overlapping 7-mer (935,216 windows, 16,381 of 16,384
possible words observed) and rank words by observed vs expected.
Everything depends on "expected".

| 7-mer | Observed | Expected (independence) | Enrichment | Expected (Markov-1) | Enrichment | Starts in first 5 bases |
|-------|----------|------------------------|------------|---------------------|------------|--------------------------|
| `AAAAAAA` | 640 | 69.0 | 9.27x | 191.6 | 3.34x | 3.3% |
| `GGAAGAG` | 220 | 60.5 | 3.63x | 40.5 | **5.43x** | 57.3% |
| `CGGAAGA` | 228 | 61.0 | 3.74x | 54.4 | 4.19x | 53.1% |
| `GATCGGA` | 141 | 57.9 | 2.43x | 53.3 | 2.65x | 78.7% |
| `GCTGGCG` | 381 | 54.7 | 6.97x | 90.3 | 4.22x | 4.7% |

The independence null (bases as independent letters with the
file's overall frequencies) puts `AAAAAAA` first -- a statement
about genome structure, not contamination, since AA dinucleotides
are genuinely common in DNA. The Markov-1 null (expected from
the file's own dinucleotide transition probabilities) deflates
the homopolymer to 3.34x and promotes the adapter fragment
`GGAAGAG` to first place at 5.43x. Several other top words under
the Markov null (`ACTCCAG` 4.81x, `CTCCAGT` 4.81x, `ACGTCTG`
4.50x, `TCCAGTC` 4.36x) are substrings of the adapter-dimer read
itself, so the enrichment table reconstructs the contaminant
sequence piece by piece without being told it.

Position is the corroborating witness. The adapter words start
within the first 5 bases in 53-79% of their occurrences (mean
start 8.5 for `GATCGGA`), because dimer reads begin with adapter.
Genomic words that stay enriched under both nulls, like the
CTGCTG family (`GCTGGCG` 4.22x, `CTGCTGC` about 4x), start in
the first 5 bases under 5% of the time with mean start 35-37 --
spread through the read, as real repeats are. Enrichment says
"look here"; position helps say what kind of thing it is.

Honest limits of this check: no verdict and no p-value, because
overlapping windows are not independent observations and 16,384
words are being ranked at once; a minimum observed count of 10
keeps rare-word noise out of the table; and a Markov-1 null is
still a simple model of a genome -- repeat families will always
look "enriched", which is why the output is a suspect list, not
an accusation. A synthetic control (`kmer_example.fastq`, 12 of
40 reads planted with the TruSeq seed) recovers all six seed
7-mers at the top, each exactly 12 times. 49 unit tests pass.

## Day 27 — per-tile quality, and a FAIL made mostly of noise

The last FastQC module bioqc could not see was Per Tile Sequence
Quality, FAIL on this file. Read names here keep their Illumina
coordinates (`ERR969284.1 NS500640:15:H5Y5HBGXX:1:11101:18351:2043/1`),
so bioqc now parses lane and tile from the name and, for each tile
and position, reports the tile's mean quality minus the mean over
all reads at that position -- FastQC's check, with FastQC's
thresholds (warn below -2 Phred, fail below -5).

It reproduces the FAIL immediately:

| Measure | Value |
|---------|-------|
| Tiles (4 lanes) | 864 |
| Reads per tile | median 15, range 4-31 |
| Tiles with a warn position | 857 of 864 |
| Tiles with a fail position | 529 of 864 (61%) |
| Fail cells (tile x position) | 1,983 of 69,120 (2.87%) |
| Worst cell | lane 3, tile 23607, position 75: Q13.38 vs 30.89 overall, deviation -17.51, from 8 reads |
| Tile overall mean Q | 28.26-34.44 across tiles (SD 0.98) |

A failure on 61% of tiles is not a picture of a few bad regions;
it is a sign the statistic itself is unstable. Each tile-position
mean rests on about 15 reads (fewer at late positions), and this
file's quality scores are binned to seven values (Q2, 8, 13, 22,
27, 32, 37), so a couple of low-bin reads drag a 15-read mean
down by several Phred points. The check was designed for full
runs with thousands of reads per tile.

The control that settles it: shuffle the tile labels among the
12,709 reads, keeping every tile's size, and recompute. Five
permutations give 1,680-1,757 fail cells and 532-551 tiles with a
fail position -- against 1,983 and 529 for the real labels. Pure
noise, with no tile structure at all, produces essentially the
same FAIL, including worst cells of -13 to -17. The real labels
do carry a modest excess -- roughly 13-18% more fail cells than
shuffled, and tile mean-Q spread slightly wider than permuted
(SD 0.98 vs 0.81-0.87) -- so a small genuine tile effect probably
exists in this run. But at 15 reads per tile it cannot be
localised: no individual tile on the fail list can be trusted as
actually bad, and filtering reads by tile from this file would
mostly filter noise.

Definitions, stated: the reference mean at each position is
read-weighted over tile-parsed reads (all 12,709 here); thresholds
are strict (exactly -2 passes, exactly -5 warns); every position
is reported, not FastQC's position bins. The synthetic control
(`tile_example.fastq`, labelled sample data: two Q40 tiles and
one tile dropping to Q10 at positions 5-8) fails exactly those
four cells at deviation -20. 55 unit tests pass.

The lesson generalises past this module: a QC verdict is a
statistic with a sample size behind it. FastQC's thresholds assume
a full run; on a subsampled archive file the same thresholds
manufacture failures. Reporting reads-per-tile next to the
verdict -- and running a label-shuffle control before believing a
surprising one -- is what separates "the flow cell had a bad
corner" from "we divided by 15".

## Honest limits

- One small run (12,709 reads) is a first check, not a benchmark.
  Larger files, paired-end data and other instruments are untested.
- Adapter matching is still exact: a sequencing error inside the
  seed hides the adapter. The Day 26 k-mer enrichment check is
  the safety net for that -- it needs no seed -- but it ranks
  suspects rather than giving a verdict.
- Every FastQC module that flagged this file is now covered:
  per-sequence GC (WARN, Day 24), per-base sequence content
  (FAIL, Day 25) and per-tile quality (FAIL, Day 27 -- reproduced,
  and shown by permutation to be mostly small-sample noise at
  this depth). Agreement on the verdict is not the same as
  agreement on the meaning.
- Agreement with FastQC is not the same as correctness — today
  both tools shared the adapter blind spot. Cross-checks catch
  implementation errors; only looking at the data itself catches
  shared assumptions.
