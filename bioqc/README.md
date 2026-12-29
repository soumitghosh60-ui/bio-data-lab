# bioqc — FASTQ quality control from scratch

A small command-line tool that reads a FASTQ file and reports whether
the reads look trustworthy: read lengths, GC content, Phred quality
(mean, % of bases ≥ Q20 / ≥ Q30), mean quality by position, the
reads that fall below a mean-quality threshold you choose, adapter
content (full adapter matches and partial adapter tails),
duplication levels (how many reads are exact copies of another),
distributions -- read length, per-read GC and per-read mean
quality as histograms with median and quartiles, not just averages
-- a FastQC-style GC normality check (how far the per-read GC
histogram sits from a normal curve), per-base sequence content
(the A/C/G/T/N share at each read position, judged by
complementary pairs), k-mer enrichment (words occurring far more
often than the file's own composition predicts), and per-tile
quality (whether one region of the flow cell produced worse base
calls than the rest).

Written with the Python standard library only — no dependencies — as
part of learning what tools like FastQC actually compute before
relying on them. It is a learning tool, not a FastQC replacement:
adapter and duplication matching are exact (see below).

## Usage

```bash
python bioqc.py reads.fastq
python bioqc.py reads.fastq.gz --min-mean-q 25
python bioqc.py reads.fastq --json report.json
python bioqc.py reads.fastq --adapter my_adapter=AGATCGGAAGAGC
python bioqc.py reads.fastq --adapter-min-match 10
python bioqc.py reads.fastq --dup-prefix 50
```

Exit code is `0` on success and `2` on a malformed file (truncated
record, sequence/quality length mismatch, quality characters outside
the Phred+33 range), so it can sit in a shell pipeline and fail loudly
instead of producing quietly wrong numbers.

## Example

`example.fastq` is a tiny **synthetic test file** (6 reads × 20 bp,
hand-made so every number can be checked by hand): one good read, one
with a decaying tail, one low-quality read, one GC-rich read, one
mixed read, and one borderline Q20 read containing Ns.

```text
$ python bioqc.py example.fastq
bioqc report -- example.fastq
  reads                 : 6
  total bases           : 120
  read length           : 20-20 bp (mean 20.0)
  GC content            : 58.12%
  N bases               : 2.5%
  mean Phred score      : 25.83
  bases >= Q20 / >= Q30 : 79.17% / 50.0%
  reads with mean Q < 20 : 1 (16.67%)
  flagged reads         : read3_low_quality
  mean Q first / last position : 30.0 / 21.67
  length distribution   : median 20 bp (IQR 20-20), mode 20 bp (6 reads)
  per-read GC           : mean 57.84%, median 50.0%, SD 18.88 (bins 40-50%: 1, 50-60%: 4, 90-100%: 1)
  GC normality          : deviation 145.45% from a normal curve (mode 50.5% GC, SD 15.65) -- fail (FastQC-style: warn > 15%, fail > 30%)
  per-read mean Q       : median 27.5 (IQR 21.25-30, range 10-40)
  per-base content      : fail (worst position 2: A 0% / C 100% / G 0% / T 0% / N 0%, A-T difference 0 points, G-C difference 100 points; FastQC-style: warn > 10, fail > 20)
    fail positions      : 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20
  adapter illumina_universal       : 0.0% of reads (0 full, 0 partial tail)
  adapter illumina_truseq          : 0.0% of reads (0 full, 0 partial tail)
  adapter nextera_transposase      : 0.0% of reads (0 full, 0 partial tail)
  adapter illumina_small_rna_3prime : 0.0% of reads (0 full, 0 partial tail)
  duplication (exact full sequence) : 3 unique sequences, 50.0% duplicate reads (3 extra copies, max 4 copies of one sequence)
    top duplicate x4 (66.67% of reads): ACGTACGTACGTACGTACGT
  k-mer enrichment (k=7, Markov/dinucleotide null, min 10 observed):
    CGTACGT : 16 observed vs 10.14 expected (1.58x; independence null 3564.88x), 66.67% of reads, mean start 8, 25% starting in first 5 bases
    ACGTACG : 16 observed vs 10.56 expected (1.52x; independence null 3422.28x), 66.67% of reads, mean start 7, 50% starting in first 5 bases
    GTACGTA : 12 observed vs 10.14 expected (1.18x; independence null 3636.18x), 66.67% of reads, mean start 7, 33.33% starting in first 5 bases
    TACGTAC : 12 observed vs 10.14 expected (1.18x; independence null 3636.18x), 66.67% of reads, mean start 8, 33.33% starting in first 5 bases
  per-tile quality      : not applicable (0 of 6 reads carry lane/tile coordinates, 0 tile(s))
```

Two details worth knowing:

- **Q20/Q30 fractions matter more than mean Q.** Phred scores are
  logarithmic (Q20 = 1 error in 100 bases, Q30 = 1 in 1,000), so a
  plain average of them is a simplification; the report gives both.
- **Quality decays toward the tail.** Mean Q falls from 30.0 at the
  first position to 21.67 at the last, even in this toy file — that
  3′ decay is why trimming exists.

## Adapter content

When a DNA insert is shorter than the read length, sequencing runs
past the insert into the adapter, so adapter sequence appears at the
3′ end of the read — sometimes the whole adapter, sometimes only its
first few bases. bioqc screens every read for four 12-base adapter
seeds (Illumina universal `AGATCGGAAGAG`, Illumina TruSeq
`GATCGGAAGAGC`, Nextera transposase `CTGTCTCTTATA`, Illumina small
RNA 3′ `TGGAATTCTCGG`), plus any `--adapter NAME=SEQUENCE` you add.
A partial match counts only if an adapter prefix of at least 8 bases
(`--adapter-min-match`) sits exactly at the end of the read: a
specific 7-mer is expected by chance once per 4⁷ = 16,384 bases, so
shorter tails would mostly be noise.

`adapter_example.fastq` is a second **synthetic test file** with
planted adapters: one full Illumina universal, one 8 bp partial
tail, one full Nextera, one 7 bp tail (below the threshold), and two
clean reads. The tool reports **33.33%** of reads with the universal
adapter (1 full, 1 partial) and **16.67%** with Nextera — and
lowering `--adapter-min-match` to 7 pulls the borderline read in,
raising the universal figure to 50.0%, which is exactly the
false-positive trade-off the threshold exists to control.

Honest limit: matching is exact, so a sequencing error inside the
adapter hides it. FastQC also watches k-mer enrichment for this
reason; bioqc does not (yet).

## Duplication levels

Two reads are duplicates when their sequences are identical (quality
strings are ignored — the same fragment sequenced twice still gets
two different quality strings). bioqc reports the number of unique
sequences, the **duplicate-read percentage** (extra copies beyond the
first occurrence of each sequence: 0% when every read is unique,
approaching 100% when one sequence dominates), the most-copied
sequence, and a FastQC-style distribution over duplication levels
(1, 2, 3, 4, 5, 6–9, 10–49, … 10000+) in the JSON report.

`duplication_example.fastq` is a third **synthetic test file** with
planted copies: sequence A ×4, B ×3, C ×2, a copy of A with one base
changed, and two unique reads — 12 reads, 6 unique sequences. The
tool reports **50.0% duplicate reads** (6 extra copies) and a maximum
of 4 copies. Two different percentages hide in that file, and mixing
them up is the classic mistake: 50.0% of reads are *extra copies*,
but **75.0%** of reads *belong to a repeated sequence* (first copies
included, 9 of 12). The report's headline is the first number; the
JSON carries both.

The one-base-off copy of A is the honest limit: exact matching counts
it as unique, so duplication is **understated** whenever a sequencing
error lands in a copied read. `--dup-prefix N` compares only the
first N bases instead (FastQC truncates long reads to 50 bp for this
check): on the synthetic file `--dup-prefix 19` pulls the near-copy
into A and the figure rises to 58.33% with a maximum of 5 copies.

And the interpretation limit: a high duplication level does not prove
PCR duplicates. It can be real biology — a highly expressed gene in
RNA-seq, or an amplicon experiment where every read is meant to cover
the same locus. The tool reports the level; deciding what it means
needs the experiment design.

## Distributions: the average can lie

A single mean hides the shape of the data. Mean GC of 50% can mean
every read sits near 50% -- or half the reads at 20% and half at 80%,
two populations mixed together (contamination is the classic cause).
bioqc therefore reports three distributions, matching FastQC's Per
Sequence GC Content, Sequence Length Distribution and Per Sequence
Quality Scores modules: per-read GC in 10-point bins, exact length
counts with median/quartiles/mode, and per-read mean Q in 5-point
bins. Quartiles use linear interpolation (the NumPy default), the
standard deviation is the population SD (the file is the whole run,
not a sample of it), and a read with no called bases (all N) is
counted separately rather than plotted at 0% GC.

`distribution_example.fastq` is a fourth **synthetic test file**
built to make the point: 5 AT-rich reads at exactly 20% GC, 5 GC-rich
reads at exactly 80%, and 2 short reads at 50%. The headline numbers
look perfectly normal -- overall GC **50.0%**, per-read mean GC
50.0%, even the median is 50.0% -- while the histogram shows the
truth: bins 20-30%: 5 reads, 50-60%: 2, 80-90%: 5, with SD 27.39.
Only 2 of 12 reads are anywhere near the average. The length
distribution tells its own small story the same way: mean 18.33 bp,
but median and mode are both 20 bp (10 of 12 reads), with two short
10 bp reads dragging the mean down.

One weighting subtlety: overall GC (58.12% on `example.fastq`) is
base-weighted -- longer reads count more -- while per-read mean GC
(57.84% on the same file) weights every read equally. They answer
different questions, so the report carries both.

## GC normality: is the histogram one bell curve?

For a uniform whole-genome library, per-read GC percentages form
roughly a normal curve. FastQC's Per Sequence GC Content module
fits that curve to the data itself -- centre at the smoothed mode
of the 1%-bin histogram, spread from the observed counts around
that mode -- and reports the summed absolute deviation between
observed and theoretical counts: **above 15% warns, above 30%
fails**. A second peak or a sharp spike (contamination, adapter
dimer, an amplicon library) pushes the deviation up. The verdict
is a prompt to look, not proof of a bad run, and the thresholds are
calibrated for whole-genome shotgun data; on a 6-read toy file like
`example.fastq` the "fail" above means nothing at all.

The subtle part is the binning. An 80 bp read can only have GC
percentages that are multiples of 1.25, so rounding each read to
the nearest integer percent piles reads into some bins and starves
their neighbours -- a sawtooth artefact of the binning, not the
biology. My first implementation did exactly that and reported a
**50.18% deviation (hard fail)** on the real ERR969284 run, where
FastQC says warn. The fix is the quantisation-aware weighting
FastQC's GCModel uses: a read with a given GC count claims every
integer-percent bin consistent with that count (the percentages
for count ± 0.5 bases), each weighted by 1 / (how many GC counts
claim that bin). With that, bioqc reports **23.11% deviation --
warn**, mode 52.5% GC, SD 9.21, matching FastQC's verdict on the
same file. The shape behind the number: a sharper peak than the
fitted curve (weighted count 851 at 53% GC vs 693 expected), a
heavier AT-rich left tail (20-40% GC bands above expectation) and
a thinner GC-rich right tail -- a left-skewed distribution, not a
second population. Per-read GC on this run: mean 49.91%, median
51.25%, SD 8.82, range 11.39-79.22%; the median sitting above the
mean is the same skew in one line.

One stated definition difference: the normality check counts GC
over the full read length (an N base counts as not-GC), as FastQC
does, while the per-read GC distribution above excludes Ns. On
ERR969284 there are 3 N bases in 1,011,491, so it changes nothing
here -- but definitions are what make numbers comparable.

## Per-base sequence content: pairs should track each other

Overall composition is an average over every position, so it can
look balanced while one end of the read is badly biased. FastQC's
Per Base Sequence Content module instead plots the A/C/G/T/N share
at each position and judges the complementary pairs: A should
track T and G should track C, so a pair differing by **more than
10 percentage points at any position warns, more than 20 fails**.
A fixed primer or barcode, random-hexamer priming bias, adapter
read-through and trimming artefacts all appear here first.

bioqc reports every position (FastQC groups long reads into
position bins, which can average one bad cycle into its
neighbours), with percentages over the reads covering that
position -- N included in the denominator, so shares sum to 100%
and late positions visibly rest on fewer reads when lengths vary.
The JSON report carries the full per-position table; the text
report names the worst position and lists warn/fail positions.

`base_content_example.fastq` is a **synthetic test file** for this:
4 reads that all start with A, as a fixed primer would cause, with
positions 2–8 exactly balanced (one of each base per position).
bioqc fails position 1 only (A 100%, A–T difference 100 points)
and passes positions 2–8 -- the verdict points at the primer, not
the whole file. On the 6-read `example.fastq` above every position
"fails", which means nothing: hand-made repeat reads are not a
library, and the thresholds assume thousands of reads.

On real ERR969284 this check explains FastQC's FAIL on the module:
positions 1–79 all pass (largest A–T difference 4.81 points,
largest G–C difference 3.98), but position 80 -- reached by the
8,767 full-length reads -- is **A 0.00% / C 36.57% / G 29.14% /
T 34.29%**, an A–T difference of 34.29 points, while the overall
composition is balanced (A 25.69%, T 24.40%). No basecaller
refuses A on one cycle only, so some 3′ processing step before
archiving is the likely cause; which one is not identifiable from
the FASTQ alone (a simple poly-A trim does not fit, since shorter
reads still end in A). See
[real_data_validation.md](real_data_validation.md).

## K-mer enrichment: the words the file repeats too often

Adapter screening only finds adapters you already know about.
K-mer enrichment asks the open-ended version: which short words
(7-mers by default, `--kmer-size`) occur far more often than this
file's own composition predicts? Adapter fragments, primer
sequence and repeated elements all surface here without being
named in advance.

The expected count is where the science is. The naive null treats
bases as independent letters, so on real ERR969284 it ranks
`AAAAAAA` first: 640 observed vs 69 expected, 9.3x enriched. But
real DNA is not independent letters -- AA dinucleotides are
common -- so a first-order Markov (dinucleotide) null, estimated
from the file itself, expects 192 and the enrichment drops to
3.3x. Under that better null the top word becomes the adapter
fragment `GGAAGAG`: 220 observed vs 40.5 expected, 5.4x. The
null model decides what counts as surprising, so bioqc reports
both expected counts side by side and ranks by the Markov one.

Enrichment alone still does not prove contamination -- genomes
contain real repeats, and several CTGCTG-family words stay around
4x enriched on ERR969284 under either null. The second witness is
position: adapter fragments start at the same end of nearly every
read containing them (`GGAAGAG` and `CGGAAGA` start within the
first 5 bases in 57% and 53% of their occurrences; `GATCGGA`,
the Day 22 dimer seed, in 79%), while genomic words are spread
across the read (under 5% in the first 5 bases, mean start
position 35-55). Several of the top enriched words --
`ACTCCAG`, `CTCCAGT`, `ACGTCTG`, `TCCAGTC` -- are substrings of
the most-duplicated read in the file, the adapter-dimer sequence
itself, which is the two checks corroborating each other.

Stated choices: overlapping windows are counted, windows
containing N are skipped, and only words seen at least 10 times
(`--kmer-min-count`) are ranked -- with 16,384 possible 7-mers, a
word seen 3 times against 0.1 expected is a 30x "enrichment"
made of noise. There is deliberately no pass/fail verdict and no
p-value: overlapping windows are not independent observations, so
a Poisson z-score would overstate certainty. The table is a
ranked list of suspects to inspect.

`kmer_example.fastq` is a **synthetic test file**: 40 reads of
30 bp, 12 of them starting with the TruSeq seed
`GATCGGAAGAGC` and the rest random. The six 7-mer windows of
that seed top the table, each observed exactly 12 times (30% of
reads, over 100x the Markov expectation), each starting at the
same position in every read -- the planted signal, recovered
without telling the tool what to look for.

## Per-tile quality: is one corner of the flow cell bad?

A sequencing flow cell is imaged in tiles, and a bubble, smudge or
focus problem can ruin one region while the rest of the run is
fine. Illumina read names carry the coordinates
(`instrument:run:flowcell:lane:tile:x:y`), so for each tile and
each position bioqc compares the tile's mean quality with the
mean over all tile-parsed reads at that position. FastQC's
thresholds: **warn when a tile is more than 2 Phred below the
mean at any position, fail when more than 5 below** (exactly -2
passes, exactly -5 warns). Names without coordinates -- renamed
reads, other instruments -- are excluded and counted, and with
fewer than two tiles the verdict is `not_applicable` rather than
a meaningless pass.

The number that decides whether to believe the verdict is reads
per tile, so the report always states it. This check was designed
for full runs, where a tile holds thousands of reads and its
per-position mean is stable. On a small or subsampled file the
same mean may rest on a dozen reads, and ordinary sampling noise
crosses a 5-Phred threshold regularly.

`tile_example.fastq` is a **synthetic test file**: three tiles of
4 reads, two at Q40 throughout and tile 1103 dropping to Q10 for
positions 5-8. The overall mean there is Q30, so tile 1103's
deviation is exactly -20 at those four positions -- fail, 4 fail
cells, worst cell named -- while positions 1-4 pass everywhere.

On real ERR969284 this check reproduces FastQC's FAIL, and then
explains why the fail should not be taken at face value. The file
has 864 tiles across 4 lanes but only 12,709 reads -- a median of
15 reads per tile (range 4-31). 529 tiles have a fail position
somewhere and 1,983 of 69,120 tile-position cells fail; the worst
cell is lane 3, tile 23607, position 75 (tile mean Q13.38 vs
30.89 overall, deviation -17.51, from just 8 reads). But a
permutation control -- shuffling the tile labels among reads,
keeping tile sizes -- still produces 1,680-1,757 fail cells and
532-551 failing tiles. In other words, almost the whole FAIL is
what pure noise looks like at 15 reads per tile; the real labels
add only a modest excess (about 13-18% more fail cells than
shuffled). There may be a small real tile effect in this run, but
this file, at this depth, cannot identify bad tiles -- and a
verdict that fires on 61% of tiles is describing the sample size,
not the flow cell. See
[real_data_validation.md](real_data_validation.md).

## Real-data validation (Day 22, extended Days 24–27)

bioqc ran on a real public FASTQ — ENA run **ERR969284**
(*E. coli*, NextSeq 500, 12,709 reads; MD5 verified against the
archive record) — side by side with FastQC v0.12.1. Reads, bases,
length range, GC (49.91% vs FastQC's 49%), position-1 mean Q
(29.04 both), low-quality read count (9 both) and 50 bp duplication
(12,565 unique, top sequence ×62, both) all agreed. The one real
find: 105 reads (0.83%) are adapter-dimer reads starting
`GATCGGAAGAGC...`, one base into the universal adapter, so the
original seed reported 0.0% — FastQC's Adapter Content module
missed them too, and only its Overrepresented Sequences module
named the TruSeq adapter. bioqc now screens the TruSeq seed by
default. Day 24 added the distributions and GC normality check
above on the same file: length median/mode 80 bp (8,767 of 12,709
reads), per-read mean Q median 32.79 (IQR 30.31-34.29, 9 reads
below Q20 -- the same 9 FastQC counts), and the 23.11% GC
deviation (warn) matching FastQC's Per Sequence GC verdict.
Day 25 added per-base sequence content on the same file:
positions 1–79 pass, position 80 has 0% A among 8,767 reads
(A–T difference 34.29 points, fail), matching FastQC's Per Base
Sequence Content FAIL and locating it in a single position.
Day 26 added k-mer enrichment: under a dinucleotide (Markov)
null the adapter fragment `GGAAGAG` is the most enriched 7-mer
in the file (220 vs 40.5 expected), while the naive independence
null misleadingly ranks `AAAAAAA` first -- the check that would
have found the Day 22 adapter dimer without knowing its name.
Day 27 added per-tile quality, the last FastQC module that failed
on this file: bioqc reproduces the FAIL (529 of 864 tiles), but a
tile-label permutation control shows almost all of it is
small-sample noise at a median of 15 reads per tile.
Full write-up: [real_data_validation.md](real_data_validation.md).

## Tests

```bash
python -m unittest test_bioqc -v   # or: pytest test_bioqc.py
```

55 tests: Phred+33 decoding, GC ignoring N bases, the example files'
hand-checked numbers, the borderline-Q20 boundary, adapter full /
partial-tail / too-short-tail / mid-read cases, duplication counts
(including the one-base-off near-copy and the prefix comparison),
distributions (bimodal GC behind a 50% mean, bin edges, all-N reads
excluded, quartile interpolation), GC normality (bimodal file
fails, bell-shaped GC counts pass, fixed 80 bp reads pass instead
of tripping the quantisation artefact), per-base content (fixed
first base fails at position 1 only, strict 10/20 thresholds, N in
the denominator, shorter reads dropping out of later positions),
k-mer enrichment (planted adapter fragments top the synthetic
file, Markov null deflates homopolymers, rare-word filter,
N-window skipping), per-tile quality (modern / archive-prefixed /
old-style name parsing, planted bad tile fails at late positions
only, strict -2/-5 thresholds, not-applicable cases), and
rejection of truncated / mismatched / bad-header files.

## Next steps

- A larger real run (enough reads per tile for the per-tile
  verdict to mean something) and paired-end data
