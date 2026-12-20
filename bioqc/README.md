# bioqc — FASTQ quality control from scratch

A small command-line tool that reads a FASTQ file and reports whether
the reads look trustworthy: read lengths, GC content, Phred quality
(mean, % of bases ≥ Q20 / ≥ Q30), mean quality by position, and the
reads that fall below a mean-quality threshold you choose.

Written with the Python standard library only — no dependencies — as
part of learning what tools like FastQC actually compute before
relying on them. It is a learning tool, not a FastQC replacement:
no adapter detection, no duplication levels, no per-tile analysis.

## Usage

```bash
python bioqc.py reads.fastq
python bioqc.py reads.fastq.gz --min-mean-q 25
python bioqc.py reads.fastq --json report.json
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
```

Two details worth knowing:

- **Q20/Q30 fractions matter more than mean Q.** Phred scores are
  logarithmic (Q20 = 1 error in 100 bases, Q30 = 1 in 1,000), so a
  plain average of them is a simplification; the report gives both.
- **Quality decays toward the tail.** Mean Q falls from 30.0 at the
  first position to 21.67 at the last, even in this toy file — that
  3′ decay is why trimming exists.

## Tests

```bash
python -m unittest test_bioqc -v   # or: pytest test_bioqc.py
```

11 tests: Phred+33 decoding, GC ignoring N bases, the example file's
hand-checked numbers, the borderline-Q20 boundary, and rejection of
truncated / mismatched / bad-header files.

## Next steps

- Per-read GC and length distributions (histograms) for real files
- Run it on a real public FASTQ (e.g. from NCBI SRA) and compare
  against FastQC on the same file
- Adapter-content check
