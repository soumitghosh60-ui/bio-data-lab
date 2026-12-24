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

## Honest limits

- One small run (12,709 reads) is a first check, not a benchmark.
  Larger files, paired-end data and other instruments are untested.
- Adapter matching is still exact: a sequencing error inside the
  seed hides the adapter. FastQC's k-mer enrichment module exists
  for this reason; bioqc does not have one yet.
- FastQC modules bioqc does not attempt: per-tile quality (FAIL on
  this file), per-base sequence content (FAIL), per-sequence GC
  (WARN). Those failures are real information about this run that
  bioqc currently cannot see.
- Agreement with FastQC is not the same as correctness — today
  both tools shared the adapter blind spot. Cross-checks catch
  implementation errors; only looking at the data itself catches
  shared assumptions.
