# bioqc — FASTQ quality control from scratch

A small command-line tool that reads a FASTQ file and reports whether
the reads look trustworthy: read lengths, GC content, Phred quality
(mean, % of bases ≥ Q20 / ≥ Q30), mean quality by position, the
reads that fall below a mean-quality threshold you choose, and
adapter content (full adapter matches and partial adapter tails).

Written with the Python standard library only — no dependencies — as
part of learning what tools like FastQC actually compute before
relying on them. It is a learning tool, not a FastQC replacement:
no duplication levels, no per-tile analysis, and adapter matching is
exact (see below).

## Usage

```bash
python bioqc.py reads.fastq
python bioqc.py reads.fastq.gz --min-mean-q 25
python bioqc.py reads.fastq --json report.json
python bioqc.py reads.fastq --adapter my_adapter=AGATCGGAAGAGC
python bioqc.py reads.fastq --adapter-min-match 10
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
  adapter nextera_transposase      : 0.0% of reads (0 full, 0 partial tail)
  adapter illumina_small_rna_3prime : 0.0% of reads (0 full, 0 partial tail)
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
first few bases. bioqc screens every read for three 12-base adapter
seeds (the same starting sequences FastQC uses: Illumina universal
`AGATCGGAAGAG`, Nextera transposase `CTGTCTCTTATA`, Illumina small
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

## Tests

```bash
python -m unittest test_bioqc -v   # or: pytest test_bioqc.py
```

18 tests: Phred+33 decoding, GC ignoring N bases, the example files'
hand-checked numbers, the borderline-Q20 boundary, adapter full /
partial-tail / too-short-tail / mid-read cases, and rejection of
truncated / mismatched / bad-header files.

## Next steps

- Per-read GC and length distributions (histograms) for real files
- Run it on a real public FASTQ (e.g. from NCBI SRA) and compare
  against FastQC on the same file
- Duplication levels (how many reads are exact copies)
