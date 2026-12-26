# bioqc — FASTQ quality control from scratch

A small command-line tool that reads a FASTQ file and reports whether
the reads look trustworthy: read lengths, GC content, Phred quality
(mean, % of bases ≥ Q20 / ≥ Q30), mean quality by position, the
reads that fall below a mean-quality threshold you choose, adapter
content (full adapter matches and partial adapter tails),
duplication levels (how many reads are exact copies of another),
distributions -- read length, per-read GC and per-read mean
quality as histograms with median and quartiles, not just averages
-- and a FastQC-style GC normality check (how far the per-read GC
histogram sits from a normal curve).

Written with the Python standard library only — no dependencies — as
part of learning what tools like FastQC actually compute before
relying on them. It is a learning tool, not a FastQC replacement:
no per-tile analysis, and adapter and duplication matching are
exact (see below).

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
  adapter illumina_universal       : 0.0% of reads (0 full, 0 partial tail)
  adapter illumina_truseq          : 0.0% of reads (0 full, 0 partial tail)
  adapter nextera_transposase      : 0.0% of reads (0 full, 0 partial tail)
  adapter illumina_small_rna_3prime : 0.0% of reads (0 full, 0 partial tail)
  duplication (exact full sequence) : 3 unique sequences, 50.0% duplicate reads (3 extra copies, max 4 copies of one sequence)
    top duplicate x4 (66.67% of reads): ACGTACGTACGTACGTACGT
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

## Real-data validation (Day 22, extended Day 24)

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
Full write-up: [real_data_validation.md](real_data_validation.md).

## Tests

```bash
python -m unittest test_bioqc -v   # or: pytest test_bioqc.py
```

38 tests: Phred+33 decoding, GC ignoring N bases, the example files'
hand-checked numbers, the borderline-Q20 boundary, adapter full /
partial-tail / too-short-tail / mid-read cases, duplication counts
(including the one-base-off near-copy and the prefix comparison),
distributions (bimodal GC behind a 50% mean, bin edges, all-N reads
excluded, quartile interpolation), GC normality (bimodal file
fails, bell-shaped GC counts pass, fixed 80 bp reads pass instead
of tripping the quantisation artefact),
and rejection of truncated / mismatched / bad-header files.

## Next steps

- A larger real run, paired-end data, and a k-mer enrichment check
- Per-base sequence content (the other FastQC module that failed
  on ERR969284)
