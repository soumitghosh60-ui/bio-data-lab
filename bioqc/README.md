# bioqc — FASTQ quality control from scratch

A small command-line tool that reads a FASTQ file and reports whether
the reads look trustworthy: read lengths, GC content, Phred quality
(mean, % of bases ≥ Q20 / ≥ Q30), mean quality by position, the
reads that fall below a mean-quality threshold you choose, adapter
content (full adapter matches and partial adapter tails), and
duplication levels (how many reads are exact copies of another).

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

## Real-data validation (Day 22)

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
default. Full write-up: [real_data_validation.md](real_data_validation.md).

## Tests

```bash
python -m unittest test_bioqc -v   # or: pytest test_bioqc.py
```

27 tests: Phred+33 decoding, GC ignoring N bases, the example files'
hand-checked numbers, the borderline-Q20 boundary, adapter full /
partial-tail / too-short-tail / mid-read cases, duplication counts
(including the one-base-off near-copy and the prefix comparison),
and rejection of truncated / mismatched / bad-header files.

## Next steps

- Per-read GC and length distributions (histograms) for real files
- A larger real run, paired-end data, and a k-mer enrichment check
