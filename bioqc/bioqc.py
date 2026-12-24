#!/usr/bin/env python3
"""bioqc -- a small FASTQ quality-control tool, written from scratch.

Why this exists
---------------
Every sequencing run starts with the same question: are these reads good
enough to trust? Tools like FastQC answer it, but I wanted to understand
what is actually inside a FASTQ file before relying on a black box, so
this tool parses FASTQ itself (standard library only) and reports the
numbers a first QC pass needs:

* how many reads, and how long they are;
* GC content overall and per read;
* base quality: mean Phred score, and the share of bases at Q20 / Q30
  or better (Q20 = 1 error in 100 bases, Q30 = 1 in 1,000);
* mean quality by position in the read (quality usually decays toward
  the 3' end -- this is where you see it);
* how many reads fall below a mean-quality threshold you choose;
* adapter content: the share of reads containing a known adapter
  sequence, including a partial adapter at the 3' tail (what you get
  when the DNA insert is shorter than the read and sequencing runs
  into the adapter). Exact matching only -- a read with a sequencing
  error inside the adapter will be missed, which is why real tools
  also look at k-mer enrichment;
* duplication levels: how many reads are exact copies of another read.
  A high level can mean PCR duplicates (the same fragment copied
  during library preparation, adding no new information), but it can
  also be real biology -- a highly expressed gene in RNA-seq, or an
  amplicon experiment where every read is meant to cover the same
  locus. The number alone does not say which, so the report gives
  the level and the distribution, not a verdict. Exact matching also
  *understates* duplication: one sequencing error turns a copy into
  a "unique" read.

Phred scores here use the modern Illumina encoding: Q = ord(char) - 33.
Averaging Phred scores directly is a known simplification (they are
logarithmic), so the report also gives the Q20/Q30 base fractions,
which do not have that problem.

Usage
-----
    python bioqc.py reads.fastq
    python bioqc.py reads.fastq --min-mean-q 25 --json report.json
    python bioqc.py reads.fastq --adapter my_adapter=AGATCGGAAGAGC

Exit code is 0 on success, 2 on a malformed file, so the tool can sit
in a shell pipeline and fail loudly instead of silently.
"""

from __future__ import annotations

import argparse
import gzip
import json
import statistics
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


@dataclass
class FastqRecord:
    name: str
    sequence: str
    quality: str  # raw ASCII, Phred+33

    @property
    def phred(self) -> list[int]:
        return [ord(c) - 33 for c in self.quality]

    @property
    def mean_q(self) -> float:
        scores = self.phred
        return sum(scores) / len(scores) if scores else 0.0

    @property
    def gc_fraction(self) -> float:
        seq = self.sequence.upper()
        called = sum(1 for b in seq if b in "ACGT")
        if called == 0:
            return 0.0
        return sum(1 for b in seq if b in "GC") / called


class FastqError(ValueError):
    """Raised when a file is not valid 4-line FASTQ."""


# 12-base adapter seeds, the same starting sequences FastQC screens for.
# The full adapters are longer; the first 12 bases are already specific
# enough that finding them inside a read is not a coincidence.
#
# illumina_truseq was added on Day 22 after real data exposed a blind
# spot: in ENA run ERR969284, 105 reads (0.83%) were adapter-dimer
# reads starting GATCGGAAGAGC... -- one base INTO the universal
# adapter -- so the AGATCGGAAGAG seed reported 0.0% adapter content
# while the most-duplicated read in the file was pure adapter.
# Screening for the TruSeq seed as well catches that offset.
DEFAULT_ADAPTERS = {
    "illumina_universal": "AGATCGGAAGAG",
    "illumina_truseq": "GATCGGAAGAGC",
    "nextera_transposase": "CTGTCTCTTATA",
    "illumina_small_rna_3prime": "TGGAATTCTCGG",
}


def find_adapter(
    sequence: str, adapter: str, min_match: int = 8
) -> dict | None:
    """Find an adapter in one read, full or as a partial 3' tail.

    Returns {"kind": "full" | "partial_tail", "position": 1-based start,
    "matched_bases": n}, or None. A partial match must be a prefix of
    the adapter sitting exactly at the end of the read, at least
    ``min_match`` bases long: shorter tails occur by chance too often
    (a specific 7-mer is expected once per 4^7 = 16,384 bases).
    """
    seq = sequence.upper()
    adapter = adapter.upper()
    if not adapter or any(b not in "ACGT" for b in adapter):
        raise ValueError(f"adapter must be A/C/G/T only: {adapter!r}")
    if min_match < 1:
        raise ValueError("min_match must be at least 1")

    index = seq.find(adapter)
    if index != -1:
        return {
            "kind": "full",
            "position": index + 1,
            "matched_bases": len(adapter),
        }
    longest = min(len(adapter) - 1, len(seq))
    for k in range(longest, min_match - 1, -1):
        if seq.endswith(adapter[:k]):
            return {
                "kind": "partial_tail",
                "position": len(seq) - k + 1,
                "matched_bases": k,
            }
    return None


def adapter_content(
    records: list[FastqRecord],
    adapters: dict[str, str] | None = None,
    min_match: int = 8,
) -> dict:
    """Per-adapter share of reads containing it (full or partial tail)."""
    if adapters is None:
        adapters = DEFAULT_ADAPTERS
    result = {}
    for name, adapter in adapters.items():
        hits = [
            hit
            for r in records
            if (hit := find_adapter(r.sequence, adapter, min_match))
        ]
        result[name] = {
            "sequence": adapter.upper(),
            "reads_with_adapter": len(hits),
            "percent_of_reads": round(100 * len(hits) / len(records), 2)
            if records
            else 0.0,
            "full_matches": sum(1 for h in hits if h["kind"] == "full"),
            "partial_tail_matches": sum(
                1 for h in hits if h["kind"] == "partial_tail"
            ),
            "earliest_position": min((h["position"] for h in hits), default=None),
        }
    return result


# FastQC-style duplication buckets: (lowest copies, highest copies, label).
DUPLICATION_BUCKETS = [
    (1, 1, "1"),
    (2, 2, "2"),
    (3, 3, "3"),
    (4, 4, "4"),
    (5, 5, "5"),
    (6, 9, "6-9"),
    (10, 49, "10-49"),
    (50, 99, "50-99"),
    (100, 499, "100-499"),
    (500, 999, "500-999"),
    (1000, 4999, "1000-4999"),
    (5000, 9999, "5000-9999"),
    (10000, None, "10000+"),
]


def duplication_levels(
    records: list[FastqRecord], prefix_length: int = 0
) -> dict:
    """Exact-duplicate levels: how many reads copy another read.

    Two reads count as duplicates when their sequences are identical
    (case-insensitively); quality strings are ignored, because the
    same fragment sequenced twice still gets two different quality
    strings. With ``prefix_length`` > 0 only that many leading bases
    are compared -- FastQC truncates long reads to their first 50 bp
    for this check, which also makes a copy with one late sequencing
    error still count as a duplicate.

    ``percent_duplicate_reads`` is the share of reads that are extra
    copies beyond the first occurrence of each sequence, so it is
    0% when every read is unique and approaches 100% when one
    sequence dominates. ``percent_reads_in_duplicated_sequences`` is
    the larger, different number: every read belonging to a sequence
    seen more than once, first copies included.
    """
    if prefix_length < 0:
        raise ValueError("prefix_length must be 0 (full sequence) or more")
    keys = [
        r.sequence.upper()[:prefix_length]
        if prefix_length
        else r.sequence.upper()
        for r in records
    ]
    counts = Counter(keys)
    total = len(records)
    unique = len(counts)
    extra_copies = total - unique
    reads_in_duplicated = sum(c for c in counts.values() if c > 1)

    distribution = []
    for low, high, label in DUPLICATION_BUCKETS:
        at_level = [
            c
            for c in counts.values()
            if c >= low and (high is None or c <= high)
        ]
        reads_at_level = sum(at_level)
        distribution.append(
            {
                "duplication_level": label,
                "unique_sequences": len(at_level),
                "reads": reads_at_level,
                "percent_of_reads": round(100 * reads_at_level / total, 2)
                if total
                else 0.0,
            }
        )

    top = [
        {
            "sequence": sequence,
            "copies": copies,
            "percent_of_reads": round(100 * copies / total, 2) if total else 0.0,
        }
        for sequence, copies in sorted(
            counts.items(), key=lambda item: (-item[1], item[0])
        )[:5]
        if copies > 1
    ]

    return {
        "method": (
            f"exact first {prefix_length} bases"
            if prefix_length
            else "exact full sequence"
        ),
        "prefix_length": prefix_length or None,
        "unique_sequences": unique,
        "extra_copies": extra_copies,
        "percent_duplicate_reads": round(100 * extra_copies / total, 2)
        if total
        else 0.0,
        "reads_in_duplicated_sequences": reads_in_duplicated,
        "percent_reads_in_duplicated_sequences": round(
            100 * reads_in_duplicated / total, 2
        )
        if total
        else 0.0,
        "max_copies": max(counts.values(), default=0),
        "distribution": distribution,
        "top_duplicated_sequences": top,
    }


def parse_fastq(path: str | Path) -> list[FastqRecord]:
    """Parse a (optionally gzipped) FASTQ file, validating as we go.

    Validation is strict on purpose: a truncated record or a quality
    string that does not match the sequence length means every number
    downstream would be quietly wrong, so we stop and say where.
    """
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        lines = [line.rstrip("\n").rstrip("\r") for line in handle]

    # Tolerate one trailing blank line; anything else odd is an error.
    while lines and lines[-1] == "":
        lines.pop()
    if len(lines) % 4 != 0:
        raise FastqError(
            f"{path}: {len(lines)} lines is not a multiple of 4 -- "
            "the file looks truncated"
        )

    records: list[FastqRecord] = []
    for i in range(0, len(lines), 4):
        header, sequence, plus, quality = lines[i : i + 4]
        record_no = i // 4 + 1
        if not header.startswith("@"):
            raise FastqError(
                f"{path}: record {record_no} header does not start with '@': {header!r}"
            )
        if not plus.startswith("+"):
            raise FastqError(
                f"{path}: record {record_no} separator does not start with '+': {plus!r}"
            )
        if len(sequence) != len(quality):
            raise FastqError(
                f"{path}: record {record_no} ({header[1:]}) sequence length "
                f"{len(sequence)} != quality length {len(quality)}"
            )
        if any(ord(c) < 33 or ord(c) > 74 for c in quality):
            raise FastqError(
                f"{path}: record {record_no} ({header[1:]}) has quality "
                "characters outside the Phred+33 range (! to J)"
            )
        records.append(FastqRecord(header[1:], sequence, quality))
    return records


def summarise(
    records: list[FastqRecord],
    min_mean_q: float = 20.0,
    adapters: dict[str, str] | None = None,
    adapter_min_match: int = 8,
    duplication_prefix_length: int = 0,
) -> dict:
    """Compute the QC summary for a list of records."""
    if not records:
        raise FastqError("no reads found -- nothing to summarise")

    lengths = [len(r.sequence) for r in records]
    all_phred = [q for r in records for q in r.phred]
    total_bases = sum(lengths)
    gc_bases = sum(
        1 for r in records for b in r.sequence.upper() if b in "GC"
    )
    called_bases = sum(
        1 for r in records for b in r.sequence.upper() if b in "ACGT"
    )
    n_bases = sum(1 for r in records for b in r.sequence.upper() if b == "N")

    # Mean quality per position, over the reads long enough to reach it.
    max_len = max(lengths)
    per_position_q: list[float] = []
    for pos in range(max_len):
        scores = [r.phred[pos] for r in records if len(r.sequence) > pos]
        per_position_q.append(round(statistics.fmean(scores), 2))

    low_quality = [r.name for r in records if r.mean_q < min_mean_q]

    return {
        "reads": len(records),
        "total_bases": total_bases,
        "read_length_min": min(lengths),
        "read_length_max": max(lengths),
        "read_length_mean": round(statistics.fmean(lengths), 2),
        "gc_percent": round(100 * gc_bases / called_bases, 2) if called_bases else 0.0,
        "n_percent": round(100 * n_bases / total_bases, 2) if total_bases else 0.0,
        "mean_phred": round(statistics.fmean(all_phred), 2),
        "q20_base_percent": round(
            100 * sum(1 for q in all_phred if q >= 20) / len(all_phred), 2
        ),
        "q30_base_percent": round(
            100 * sum(1 for q in all_phred if q >= 30) / len(all_phred), 2
        ),
        "min_mean_q_threshold": min_mean_q,
        "reads_below_threshold": len(low_quality),
        "reads_below_threshold_percent": round(
            100 * len(low_quality) / len(records), 2
        ),
        "low_quality_read_names": low_quality,
        "mean_q_by_position": per_position_q,
        "adapter_content": adapter_content(
            records, adapters=adapters, min_match=adapter_min_match
        ),
        "duplication": duplication_levels(
            records, prefix_length=duplication_prefix_length
        ),
    }


def format_report(summary: dict, source: str) -> str:
    lines = [
        f"bioqc report -- {source}",
        f"  reads                 : {summary['reads']}",
        f"  total bases           : {summary['total_bases']}",
        "  read length           : "
        f"{summary['read_length_min']}-{summary['read_length_max']} bp "
        f"(mean {summary['read_length_mean']})",
        f"  GC content            : {summary['gc_percent']}%",
        f"  N bases               : {summary['n_percent']}%",
        f"  mean Phred score      : {summary['mean_phred']}",
        f"  bases >= Q20 / >= Q30 : {summary['q20_base_percent']}% / "
        f"{summary['q30_base_percent']}%",
        f"  reads with mean Q < {summary['min_mean_q_threshold']:g} : "
        f"{summary['reads_below_threshold']} "
        f"({summary['reads_below_threshold_percent']}%)",
    ]
    if summary["low_quality_read_names"]:
        lines.append(
            "  flagged reads         : "
            + ", ".join(summary["low_quality_read_names"])
        )
    by_pos = summary["mean_q_by_position"]
    if by_pos:
        lines.append(
            f"  mean Q first / last position : {by_pos[0]} / {by_pos[-1]}"
        )
    for name, stats in summary.get("adapter_content", {}).items():
        lines.append(
            f"  adapter {name:<24} : {stats['percent_of_reads']}% of reads "
            f"({stats['full_matches']} full, "
            f"{stats['partial_tail_matches']} partial tail)"
        )
    duplication = summary.get("duplication")
    if duplication:
        lines.append(
            f"  duplication ({duplication['method']}) : "
            f"{duplication['unique_sequences']} unique sequences, "
            f"{duplication['percent_duplicate_reads']}% duplicate reads "
            f"({duplication['extra_copies']} extra copies, "
            f"max {duplication['max_copies']} copies of one sequence)"
        )
        for entry in duplication["top_duplicated_sequences"][:3]:
            sequence = entry["sequence"]
            shown = sequence if len(sequence) <= 40 else sequence[:37] + "..."
            lines.append(
                f"    top duplicate x{entry['copies']} "
                f"({entry['percent_of_reads']}% of reads): {shown}"
            )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="FASTQ quality control: lengths, GC, Phred quality."
    )
    parser.add_argument("fastq", help="FASTQ file (.fastq or .fastq.gz)")
    parser.add_argument(
        "--min-mean-q",
        type=float,
        default=20.0,
        help="flag reads whose mean Phred score is below this (default 20)",
    )
    parser.add_argument(
        "--json",
        metavar="PATH",
        help="also write the full summary as JSON to PATH",
    )
    parser.add_argument(
        "--adapter",
        metavar="NAME=SEQUENCE",
        action="append",
        default=[],
        help="also screen for this adapter (repeatable); "
        "the built-in Illumina/Nextera seeds are always checked",
    )
    parser.add_argument(
        "--dup-prefix",
        type=int,
        default=0,
        help="compare only this many leading bases for duplication "
        "(0 = full sequence; FastQC uses 50 for long reads)",
    )
    parser.add_argument(
        "--adapter-min-match",
        type=int,
        default=8,
        help="shortest partial adapter tail to count (default 8)",
    )
    args = parser.parse_args(argv)

    adapters = dict(DEFAULT_ADAPTERS)
    for item in args.adapter:
        name, sep, sequence = item.partition("=")
        if not sep or not name or not sequence:
            print(
                f"bioqc: error: --adapter expects NAME=SEQUENCE, got {item!r}",
                file=sys.stderr,
            )
            return 2
        adapters[name] = sequence

    try:
        records = parse_fastq(args.fastq)
        summary = summarise(
            records,
            min_mean_q=args.min_mean_q,
            adapters=adapters,
            adapter_min_match=args.adapter_min_match,
            duplication_prefix_length=args.dup_prefix,
        )
    except (FastqError, OSError, ValueError) as exc:
        print(f"bioqc: error: {exc}", file=sys.stderr)
        return 2

    print(format_report(summary, args.fastq))
    if args.json:
        Path(args.json).write_text(json.dumps(summary, indent=2) + "\n")
        print(f"  JSON summary written  : {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
