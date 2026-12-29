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
* distributions, not just averages: read lengths, per-read GC content
  and per-read mean quality as histograms with median and quartiles.
  A mean GC of 50% can mean every read is near 50%, or half the reads
  at 20% and half at 80% (two populations mixed together, e.g.
  contamination) -- only the distribution tells those apart;
* a FastQC-style GC normality check: how far the per-read GC
  histogram sits from a normal curve centred on its own mode
  (deviation above 15% warns, above 30% fails in FastQC). The
  binning is quantisation-aware -- see gc_normality() for why naive
  rounding of GC percentages manufactures a fake failure on
  fixed-length reads;
* per-base sequence content: the A/C/G/T/N share at each position
  in the read. In an unbiased library A tracks T and G tracks C at
  every position (they are complementary pairs), so FastQC warns
  when a pair differs by more than 10 percentage points at any
  position and fails above 20. A fixed primer, random-hexamer
  priming bias, adapter read-through or a trimming artefact all
  show up here first -- and an overall composition can look
  perfectly balanced while one position is completely wrong;
* k-mer enrichment: which short words (7-mers by default) occur far
  more often than the file's own base composition predicts. This is
  the check that finds contamination you did not know to screen
  for -- adapter fragments, primer sequence, a repeated element.
  The expected count matters as much as the observed one: a null
  model that treats bases as independent calls poly-A the most
  enriched word in almost any genome, because real DNA is not
  independent letters. bioqc therefore also computes the expected
  count under a first-order Markov (dinucleotide) null, and reports
  where in the read each enriched k-mer starts -- an adapter
  fragment piles up at one end, a genomic repeat is spread out;
* adapter content: the share of reads containing a known adapter
  sequence, including a partial adapter at the 3' tail (what you get
  when the DNA insert is shorter than the read and sequencing runs
  into the adapter). Exact matching only -- a read with a sequencing
  error inside the adapter will be missed, which is why real tools
  also look at k-mer enrichment;
* per-tile quality: whether one physical region of the flow cell
  produced worse base calls than the rest. Illumina read names carry
  lane/tile coordinates; for each tile and position bioqc compares
  the tile's mean quality with the mean over all tile-parsed reads
  at that position (FastQC warns when a tile is more than 2 Phred
  below that mean, fails above 5). The catch is coverage: the check
  was designed for full runs with thousands of reads per tile, so
  on a small or subsampled file a tile-position mean may rest on a
  handful of reads and cross the thresholds by chance. The report
  therefore always states reads per tile alongside the verdict;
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
import math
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


def _percentile(sorted_values: list[float], percent: float) -> float:
    """Percentile by linear interpolation (the NumPy default method)."""
    if not sorted_values:
        raise ValueError("percentile of an empty list")
    if len(sorted_values) == 1:
        return float(sorted_values[0])
    rank = (len(sorted_values) - 1) * percent / 100
    low = int(rank)
    high = min(low + 1, len(sorted_values) - 1)
    fraction = rank - low
    return sorted_values[low] * (1 - fraction) + sorted_values[high] * fraction


def _distribution_stats(values: list[float]) -> dict:
    """Mean/median/quartiles/spread for one per-read quantity."""
    ordered = sorted(values)
    return {
        "count": len(values),
        "mean": round(statistics.fmean(values), 2),
        "median": round(_percentile(ordered, 50), 2),
        "q1": round(_percentile(ordered, 25), 2),
        "q3": round(_percentile(ordered, 75), 2),
        "min": round(min(values), 2),
        "max": round(max(values), 2),
        # Population SD: these reads are the whole file, not a sample
        # drawn to estimate some larger run.
        "stdev": round(statistics.pstdev(values), 2) if len(values) > 1 else 0.0,
    }


def _histogram(values: list[float], edges: list[float], labels: list[str]) -> list[dict]:
    """Count values into [edge, next edge) bins; the last bin is closed
    on both ends so a value exactly on the top edge (e.g. 100% GC)
    is counted, not dropped."""
    bins = []
    for i, label in enumerate(labels):
        low, high = edges[i], edges[i + 1]
        if i == len(labels) - 1:
            count = sum(1 for v in values if low <= v <= high)
        else:
            count = sum(1 for v in values if low <= v < high)
        bins.append(
            {
                "bin": label,
                "reads": count,
                "percent_of_reads": round(100 * count / len(values), 2)
                if values
                else 0.0,
            }
        )
    return bins


def length_distribution(records: list[FastqRecord]) -> dict:
    """Exact read-length counts plus median/quartiles/mode.

    A single sharp peak is normal for untrimmed Illumina data; a long
    tail of short reads usually means trimming (or adapter read-
    through) has already happened, which changes how the other
    numbers should be read.
    """
    lengths = [len(r.sequence) for r in records]
    counts = Counter(lengths)
    mode_length, mode_reads = sorted(
        counts.items(), key=lambda item: (-item[1], item[0])
    )[0]
    return {
        **_distribution_stats([float(n) for n in lengths]),
        "mode_length": mode_length,
        "mode_reads": mode_reads,
        "counts": [
            {
                "length": length,
                "reads": counts[length],
                "percent_of_reads": round(100 * counts[length] / len(records), 2),
            }
            for length in sorted(counts)
        ],
    }


def gc_distribution(records: list[FastqRecord]) -> dict:
    """Per-read GC percent in 10-point bins (FastQC's Per Sequence GC
    Content module). Reads with no called bases (all N) have no GC
    content to plot, so they are counted separately instead of being
    silently plotted at 0%."""
    values = []
    without_called = 0
    for record in records:
        seq = record.sequence.upper()
        called = sum(1 for b in seq if b in "ACGT")
        if called == 0:
            without_called += 1
        else:
            values.append(100 * sum(1 for b in seq if b in "GC") / called)
    edges = [float(n) for n in range(0, 101, 10)]
    labels = [f"{n}-{n + 10}" for n in range(0, 100, 10)]
    result = {
        "reads_without_called_bases": without_called,
        "histogram": _histogram(values, edges, labels),
    }
    if values:
        result.update(_distribution_stats(values))
    return result


_GC_WEIGHT_CACHE: dict[int, list[list[tuple[int, float]]]] = {}


def _gc_bin_weights(length: int) -> list[list[tuple[int, float]]]:
    """For each possible GC count in a read of ``length`` bases, which
    integer GC-percent bins it contributes to, and with what weight.

    This is the quantisation fix FastQC's GCModel applies, and it
    matters: an 80 bp read can only have GC percentages that are
    multiples of 1.25, so rounding each read to the nearest integer
    percent piles reads into some bins (50, 51, 54, ...) and starves
    their neighbours (53, 57, ...). The resulting sawtooth is an
    artefact of the binning, not the biology -- on the real run
    ERR969284 naive rounding gives a 50.2% deviation from normality
    (a hard "fail"), while the weighted binning below gives 23.1%
    ("warn"), matching FastQC's own verdict on the same file.

    The idea: a GC count of ``pos`` in a read of ``length`` bases is
    consistent with any true GC percentage between the percentages
    for ``pos - 0.5`` and ``pos + 0.5`` bases, so the read claims
    every integer bin in that range. Each bin's weight is
    1 / (how many GC counts claim that bin), which exactly undoes
    the uneven claiming that fixed read lengths cause.
    """
    if length in _GC_WEIGHT_CACHE:
        return _GC_WEIGHT_CACHE[length]

    def round_half_up(value: float) -> int:
        return math.floor(value + 0.5)

    ranges = []
    claiming = [0] * 101
    for pos in range(length + 1):
        low = round_half_up((pos - 0.5) * 100 / length)
        high = round_half_up((pos + 0.5) * 100 / length)
        low = max(0, min(100, low))
        high = max(0, min(100, high))
        ranges.append((low, high))
        for percent in range(low, high + 1):
            claiming[percent] += 1
    weights = [
        [(percent, 1.0 / claiming[percent]) for percent in range(low, high + 1)]
        for low, high in ranges
    ]
    _GC_WEIGHT_CACHE[length] = weights
    return weights


def gc_normality(records: list[FastqRecord]) -> dict:
    """FastQC-style per-sequence GC normality check.

    For a uniform whole-genome library, per-read GC percentages form
    roughly a normal curve. FastQC fits that curve to the data
    itself -- centre at the (smoothed) mode of the 1%-bin histogram,
    spread from the observed counts around that mode -- then reports
    the summed absolute deviation between observed and theoretical
    counts as a percentage: above 15% warns, above 30% fails. A
    second peak or a sharp spike (contamination, adapter dimer,
    amplicon libraries) pushes the deviation up; the verdict is a
    prompt to look, not proof of a bad run, and it is calibrated for
    whole-genome shotgun data.

    GC counts here use the full read length as the denominator, as
    FastQC does (an N base counts as not-GC); gc_distribution()
    instead excludes Ns. On typical data the difference is tiny --
    ERR969284 has 3 N bases in 1,011,491 -- but the definitions are
    stated so the numbers stay comparable.
    """
    bins = [0.0] * 101
    for record in records:
        seq = record.sequence.upper()
        if not seq:
            continue
        gc_count = sum(1 for base in seq if base in "GC")
        for percent, weight in _gc_bin_weights(len(seq))[gc_count]:
            bins[percent] += weight
    total = sum(bins)
    if total <= 1:
        return {"verdict": "not_applicable", "deviation_percent": None}

    mode_bin = max(range(101), key=lambda percent: bins[percent])
    # Smooth the mode: average the run of adjacent bins that stay
    # above 90% of the modal count, so a flat-topped peak or a
    # duplicated spike does not pick an arbitrary centre. If that
    # run reaches the edge of the scale, keep the modal bin itself.
    threshold = bins[mode_bin] * 0.9
    low = mode_bin
    while low - 1 >= 0 and bins[low - 1] > threshold:
        low -= 1
    high = mode_bin
    while high + 1 <= 100 and bins[high + 1] > threshold:
        high += 1
    mode = (low + high) / 2 if low > 0 and high < 100 else float(mode_bin)

    variance = (
        sum(((percent - mode) ** 2) * bins[percent] for percent in range(101))
        / (total - 1)
    )
    stdev = math.sqrt(variance)
    if stdev == 0:
        return {"verdict": "not_applicable", "deviation_percent": None}

    expected = [
        math.exp(-0.5 * ((percent - mode) / stdev) ** 2)
        / (stdev * math.sqrt(2 * math.pi))
        * total
        for percent in range(101)
    ]
    deviation_percent = (
        100
        * sum(abs(expected[percent] - bins[percent]) for percent in range(101))
        / total
    )
    if deviation_percent > 30:
        verdict = "fail"
    elif deviation_percent > 15:
        verdict = "warn"
    else:
        verdict = "pass"
    return {
        "method": "FastQC-style: 1% bins, quantisation-weighted, "
        "normal curve centred on the smoothed mode",
        "mode_gc_percent": round(mode, 2),
        "stdev_around_mode": round(stdev, 2),
        "deviation_percent": round(deviation_percent, 2),
        "verdict": verdict,
        "warn_above_percent": 15,
        "fail_above_percent": 30,
        "bins": [
            {
                "gc_percent": percent,
                "weighted_count": round(bins[percent], 2),
                "expected_count": round(expected[percent], 2),
            }
            for percent in range(101)
        ],
    }


def mean_q_distribution(records: list[FastqRecord]) -> dict:
    """Per-read mean Phred score in 5-point bins (FastQC's Per Sequence
    Quality Scores module): is low quality spread thinly over every
    read, or concentrated in a bad subset that filtering can remove?"""
    values = [r.mean_q for r in records]
    edges = [float(n) for n in range(0, 45, 5)] + [float("inf")]
    labels = [f"{n}-{n + 5}" for n in range(0, 40, 5)] + ["40+"]
    return {
        **_distribution_stats(values),
        "histogram": _histogram(values, edges, labels),
    }


def base_content_by_position(records: list[FastqRecord]) -> dict:
    """A/C/G/T/N share at each read position (FastQC's Per Base
    Sequence Content module).

    Percentages use the reads covering that position as the
    denominator, N and any other symbol included, so the shares at
    a position sum to 100% and a position reached by only a few
    long reads is visibly based on fewer reads. FastQC groups long
    reads into position bins; bioqc reports every position, which
    keeps a single bad cycle visible instead of averaged into its
    neighbours (at the cost of a longer JSON report on long reads).

    The verdict follows FastQC: warn when A vs T or G vs C differ
    by more than 10 percentage points at any position, fail above
    20. The pairs are the point -- overall GC can be exactly right
    while A and T are wildly unbalanced at one end of the read.
    """
    max_len = max((len(r.sequence) for r in records), default=0)
    positions = []
    for pos in range(max_len):
        counts = Counter(
            r.sequence[pos].upper() for r in records if len(r.sequence) > pos
        )
        covering = sum(counts.values())
        percent = {
            base: round(100 * counts.get(base, 0) / covering, 2)
            for base in "ACGTN"
        }
        percent["other"] = round(
            100
            * sum(n for base, n in counts.items() if base not in "ACGTN")
            / covering,
            2,
        )
        at_difference = round(abs(percent["A"] - percent["T"]), 2)
        gc_difference = round(abs(percent["G"] - percent["C"]), 2)
        worst = max(at_difference, gc_difference)
        positions.append(
            {
                "position": pos + 1,
                "reads_covering": covering,
                "percent": percent,
                "a_t_difference_percent": at_difference,
                "g_c_difference_percent": gc_difference,
                "verdict": "fail" if worst > 20 else "warn" if worst > 10 else "pass",
            }
        )
    warn_positions = [p["position"] for p in positions if p["verdict"] == "warn"]
    fail_positions = [p["position"] for p in positions if p["verdict"] == "fail"]
    worst_position = max(
        positions,
        key=lambda p: max(
            p["a_t_difference_percent"], p["g_c_difference_percent"]
        ),
        default=None,
    )
    return {
        "method": "percent of reads covering each position; "
        "FastQC-style pair differences (warn > 10 points, fail > 20)",
        "verdict": "fail" if fail_positions else "warn" if warn_positions else "pass",
        "warn_above_percent": 10,
        "fail_above_percent": 20,
        "warn_positions": warn_positions,
        "fail_positions": fail_positions,
        "worst_position": worst_position,
        "positions": positions,
    }


def kmer_enrichment(
    records: list[FastqRecord],
    k: int = 7,
    top: int = 10,
    min_observed: int = 10,
) -> dict:
    """Most enriched k-mers versus the file's own composition.

    Overlapping windows are counted (a 80 bp read contributes 74
    7-mers); windows containing N or any non-ACGT symbol are
    skipped, since a word with an unknown letter is not a word.
    Two expected counts are reported for each k-mer:

    * independence: total windows x product of the overall base
      frequencies -- the naive null, kept for comparison;
    * Markov-1: total windows x P(first base) x product of the
      dinucleotide transition probabilities P(next | previous),
      estimated from the file itself. This is the headline number.

    The difference is not academic. On the real run ERR969284 the
    independence null ranks AAAAAAA first (640 observed vs 69
    expected, 9.3x) -- but AA dinucleotides are common in real DNA,
    so the Markov null expects 192 and the enrichment drops to
    3.3x. Meanwhile the adapter fragment GGAAGAG rises to first
    place under the Markov null (220 vs 40.5 expected, 5.4x): the
    better null stops shouting about genome structure and points
    at the contamination instead.

    Enrichment alone still does not prove contamination -- real
    genomes contain repeats, and ERR969284's list keeps several
    CTGCTG-family words at 4x or more under either null. The
    positional columns are the second witness: ``mean_start_position``
    and ``percent_starting_in_first_5``. Adapter-dimer k-mers start
    at the same end of nearly every read that contains them
    (GATCGGA: mean start 8.5, 78.7% within the first 5 bases);
    genomic k-mers are spread across the read (mean start ~35-55).

    Only k-mers seen at least ``min_observed`` times are ranked:
    with 4^k possible words, a word seen 3 times against 0.1
    expected is a 30x "enrichment" made of noise. For the same
    reason there is no pass/fail verdict and no p-value here --
    overlapping windows are not independent observations, so the
    usual Poisson z-score would overstate certainty; treat the
    table as a ranked list of suspects to inspect, not a test.
    """
    if k < 1:
        raise ValueError("k must be at least 1")
    if top < 1:
        raise ValueError("top must be at least 1")
    if min_observed < 1:
        raise ValueError("min_observed must be at least 1")

    sequences = [r.sequence.upper() for r in records]
    base_counts = Counter(
        base for seq in sequences for base in seq if base in "ACGT"
    )
    called = sum(base_counts.values())
    base_frequency = {
        base: base_counts.get(base, 0) / called if called else 0.0
        for base in "ACGT"
    }
    # Dinucleotide transitions, counted within reads only -- the
    # last base of one read and the first of the next are not
    # neighbours in any molecule.
    transitions: dict[str, Counter] = {base: Counter() for base in "ACGT"}
    for seq in sequences:
        for first, second in zip(seq, seq[1:]):
            if first in "ACGT" and second in "ACGT":
                transitions[first][second] += 1
    transition_probability = {}
    for first in "ACGT":
        row_total = sum(transitions[first].values())
        for second in "ACGT":
            transition_probability[first + second] = (
                transitions[first][second] / row_total if row_total else 0.0
            )

    observed: Counter = Counter()
    start_positions: dict[str, list[int]] = {}
    reads_containing: Counter = Counter()
    total_windows = 0
    for seq in sequences:
        seen_in_read = set()
        for start in range(len(seq) - k + 1):
            word = seq[start : start + k]
            if any(base not in "ACGT" for base in word):
                continue
            observed[word] += 1
            total_windows += 1
            start_positions.setdefault(word, []).append(start + 1)
            seen_in_read.add(word)
        reads_containing.update(seen_in_read)

    ranked = []
    for word, count in observed.items():
        if count < min_observed:
            continue
        expected_independence = total_windows * math.prod(
            base_frequency[base] for base in word
        )
        markov_probability = base_frequency[word[0]] * math.prod(
            transition_probability[word[i : i + 2]] for i in range(k - 1)
        )
        expected_markov = total_windows * markov_probability
        positions = start_positions[word]
        ranked.append(
            {
                "kmer": word,
                "observed": count,
                "expected_markov": round(expected_markov, 2),
                "enrichment_markov": round(count / expected_markov, 2)
                if expected_markov
                else None,
                "expected_independence": round(expected_independence, 2),
                "enrichment_independence": round(
                    count / expected_independence, 2
                )
                if expected_independence
                else None,
                "reads_containing": reads_containing[word],
                "percent_of_reads": round(
                    100 * reads_containing[word] / len(records), 2
                )
                if records
                else 0.0,
                "mean_start_position": round(statistics.fmean(positions), 2),
                "percent_starting_in_first_5": round(
                    100 * sum(1 for p in positions if p <= 5) / len(positions),
                    2,
                ),
            }
        )
    ranked.sort(
        key=lambda row: (
            -(row["enrichment_markov"] or 0.0),
            -row["observed"],
            row["kmer"],
        )
    )
    return {
        "method": "overlapping windows, non-ACGT windows skipped; "
        "expected counts under independence and first-order Markov "
        "(dinucleotide) nulls estimated from the file itself; "
        "ranked by Markov enrichment",
        "k": k,
        "total_windows": total_windows,
        "distinct_kmers_observed": len(observed),
        "possible_kmers": 4**k,
        "min_observed": min_observed,
        "base_frequency": {
            base: round(freq, 4) for base, freq in base_frequency.items()
        },
        "top_enriched": ranked[:top],
    }


def parse_tile_coordinates(name: str) -> tuple[int, int] | None:
    """Extract (lane, tile) from an Illumina-style read name.

    Modern names look like
    ``NS500640:15:H5Y5HBGXX:1:11101:18351:2043`` (instrument, run,
    flow cell, lane, tile, x, y), sometimes preceded by an archive
    accession and a space, as in ENA files, and sometimes followed
    by ``/1`` or ``/2``. Older names have five fields
    (instrument, lane, tile, x, y). Anything else returns None --
    a name without coordinates is not an error, it just cannot take
    part in the per-tile check, and guessing would be worse.
    """
    for token in name.split():
        fields = token.split(":")
        if len(fields) == 7:
            lane, tile, x, y = fields[3], fields[4], fields[5], fields[6]
        elif len(fields) == 5:
            lane, tile, x, y = fields[1], fields[2], fields[3], fields[4]
        else:
            continue
        # A trailing /1 or /2 (mate number) can ride on the y field.
        y = y.split("/", 1)[0]
        try:
            lane_i, tile_i = int(lane), int(tile)
            int(x)
            int(y)
        except ValueError:
            continue
        if lane_i > 0 and tile_i > 0:
            return lane_i, tile_i
    return None


def per_tile_quality(records: list[FastqRecord]) -> dict:
    """Mean quality per flow-cell tile, as deviation from the mean.

    For each tile and each read position, deviation = the tile's
    mean Phred score at that position minus the mean over all
    tile-parsed reads covering that position (read-weighted, so a
    tile with more reads pulls the reference mean toward itself --
    stated because FastQC's wording, "the mean for that base
    across all tiles", does not say how tiles are weighted).
    FastQC's thresholds: warn when any tile-position is more than
    2 Phred below the mean, fail when more than 5 below; exactly
    -2 passes and exactly -5 warns.

    Coverage is reported, not hidden: ``reads_per_tile`` gives the
    min/median/max, because the verdict means very different
    things at 15 reads per tile and at 15,000. On ERR969284 (864
    tiles, median 15 reads each) 529 tiles "fail" somewhere -- but
    shuffling the tile labels produces almost as many failures, so
    most of that verdict is small-sample noise, not a broken flow
    cell. Reads whose names carry no coordinates are excluded and
    counted; with fewer than two tiles there is nothing to compare
    and the verdict is ``not_applicable``.
    """
    grouped: dict[tuple[int, int], list[FastqRecord]] = {}
    without_coordinates = 0
    for record in records:
        coordinates = parse_tile_coordinates(record.name)
        if coordinates is None:
            without_coordinates += 1
        else:
            grouped.setdefault(coordinates, []).append(record)
    parsed = sum(len(reads) for reads in grouped.values())
    base = {
        "method": "tile mean Q per position minus mean Q over all "
        "tile-parsed reads at that position (read-weighted); "
        "FastQC-style thresholds (warn below -2, fail below -5)",
        "reads_with_tile_coordinates": parsed,
        "reads_without_tile_coordinates": without_coordinates,
        "percent_reads_with_tile_coordinates": round(
            100 * parsed / len(records), 2
        )
        if records
        else 0.0,
        "tiles": len(grouped),
        "lanes": sorted({lane for lane, _tile in grouped}),
        "warn_below_deviation": -2,
        "fail_below_deviation": -5,
    }
    if len(grouped) < 2:
        return {
            **base,
            "verdict": "not_applicable",
            "reason": "fewer than two tiles in the read names",
            "reads_per_tile": None,
            "tiles_with_warn": 0,
            "tiles_with_fail": 0,
            "warn_cells": 0,
            "fail_cells": 0,
            "worst_cell": None,
            "tile_summaries": [],
        }

    tile_reads = [len(reads) for reads in grouped.values()]
    max_len = max(
        len(r.sequence) for reads in grouped.values() for r in reads
    )
    overall_mean_q = []
    for pos in range(max_len):
        scores = [
            r.phred[pos]
            for reads in grouped.values()
            for r in reads
            if len(r.sequence) > pos
        ]
        overall_mean_q.append(statistics.fmean(scores))

    summaries = []
    worst_cell = None
    worst_raw_deviation = None
    warn_cells = 0
    fail_cells = 0
    for (lane, tile), reads in sorted(grouped.items()):
        deviations = []
        for pos in range(max_len):
            scores = [r.phred[pos] for r in reads if len(r.sequence) > pos]
            if not scores:
                continue
            tile_mean = statistics.fmean(scores)
            deviations.append(
                {
                    "position": pos + 1,
                    "reads_covering": len(scores),
                    "tile_mean_q": round(tile_mean, 2),
                    "overall_mean_q": round(overall_mean_q[pos], 2),
                    "deviation": tile_mean - overall_mean_q[pos],
                }
            )
        worst = min(deviations, key=lambda cell: cell["deviation"])
        tile_warn = sum(1 for c in deviations if c["deviation"] < -2)
        tile_fail = sum(1 for c in deviations if c["deviation"] < -5)
        warn_cells += tile_warn
        fail_cells += tile_fail
        all_scores = [q for r in reads for q in r.phred]
        summaries.append(
            {
                "lane": lane,
                "tile": tile,
                "reads": len(reads),
                "mean_q": round(statistics.fmean(all_scores), 2),
                "worst_deviation": round(worst["deviation"], 2),
                "worst_position": worst["position"],
                "warn_positions": tile_warn,
                "fail_positions": tile_fail,
            }
        )
        candidate = {"lane": lane, "tile": tile, "reads": len(reads), **worst}
        candidate["deviation"] = round(candidate["deviation"], 2)
        if worst_cell is None or worst["deviation"] < worst_raw_deviation:
            worst_cell = candidate
            worst_raw_deviation = worst["deviation"]

    summaries.sort(key=lambda row: (row["worst_deviation"], row["lane"], row["tile"]))
    return {
        **base,
        "verdict": "fail" if fail_cells else "warn" if warn_cells else "pass",
        "reads_per_tile": {
            "min": min(tile_reads),
            "median": statistics.median(tile_reads),
            "max": max(tile_reads),
        },
        "tiles_with_warn": sum(1 for s in summaries if s["warn_positions"]),
        "tiles_with_fail": sum(1 for s in summaries if s["fail_positions"]),
        "warn_cells": warn_cells,
        "fail_cells": fail_cells,
        "worst_cell": worst_cell,
        "tile_summaries": summaries,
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
    kmer_size: int = 7,
    kmer_top: int = 10,
    kmer_min_observed: int = 10,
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
        "base_content_by_position": base_content_by_position(records),
        "length_distribution": length_distribution(records),
        "gc_distribution": gc_distribution(records),
        "gc_normality": gc_normality(records),
        "mean_q_distribution": mean_q_distribution(records),
        "adapter_content": adapter_content(
            records, adapters=adapters, min_match=adapter_min_match
        ),
        "duplication": duplication_levels(
            records, prefix_length=duplication_prefix_length
        ),
        "kmer_enrichment": kmer_enrichment(
            records, k=kmer_size, top=kmer_top, min_observed=kmer_min_observed
        ),
        "per_tile_quality": per_tile_quality(records),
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
    length_dist = summary.get("length_distribution")
    if length_dist:
        lines.append(
            f"  length distribution   : median {length_dist['median']:g} bp "
            f"(IQR {length_dist['q1']:g}-{length_dist['q3']:g}), "
            f"mode {length_dist['mode_length']} bp "
            f"({length_dist['mode_reads']} reads)"
        )
    gc_dist = summary.get("gc_distribution")
    if gc_dist and "mean" in gc_dist:
        peak_bins = ", ".join(
            f"{b['bin']}%: {b['reads']}"
            for b in gc_dist["histogram"]
            if b["reads"]
        )
        lines.append(
            f"  per-read GC           : mean {gc_dist['mean']}%, "
            f"median {gc_dist['median']}%, SD {gc_dist['stdev']} "
            f"(bins {peak_bins})"
        )
    normality = summary.get("gc_normality")
    if normality and normality.get("deviation_percent") is not None:
        lines.append(
            f"  GC normality          : deviation "
            f"{normality['deviation_percent']}% from a normal curve "
            f"(mode {normality['mode_gc_percent']:g}% GC, "
            f"SD {normality['stdev_around_mode']:g}) -- "
            f"{normality['verdict']} "
            f"(FastQC-style: warn > 15%, fail > 30%)"
        )
    q_dist = summary.get("mean_q_distribution")
    if q_dist:
        lines.append(
            f"  per-read mean Q       : median {q_dist['median']:g} "
            f"(IQR {q_dist['q1']:g}-{q_dist['q3']:g}, "
            f"range {q_dist['min']:g}-{q_dist['max']:g})"
        )
    base_content = summary.get("base_content_by_position")
    if base_content and base_content.get("worst_position"):
        worst = base_content["worst_position"]
        pct = worst["percent"]
        lines.append(
            f"  per-base content      : {base_content['verdict']} "
            f"(worst position {worst['position']}: "
            f"A {pct['A']:g}% / C {pct['C']:g}% / "
            f"G {pct['G']:g}% / T {pct['T']:g}% / N {pct['N']:g}%, "
            f"A-T difference {worst['a_t_difference_percent']:g} points, "
            f"G-C difference {worst['g_c_difference_percent']:g} points; "
            f"FastQC-style: warn > 10, fail > 20)"
        )
        if base_content["fail_positions"]:
            lines.append(
                "    fail positions      : "
                + ", ".join(str(p) for p in base_content["fail_positions"])
            )
        if base_content["warn_positions"]:
            lines.append(
                "    warn positions      : "
                + ", ".join(str(p) for p in base_content["warn_positions"])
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
    kmers = summary.get("kmer_enrichment")
    if kmers and kmers.get("top_enriched"):
        lines.append(
            f"  k-mer enrichment (k={kmers['k']}, Markov/dinucleotide null, "
            f"min {kmers['min_observed']} observed):"
        )
        for row in kmers["top_enriched"][:5]:
            lines.append(
                f"    {row['kmer']} : {row['observed']} observed vs "
                f"{row['expected_markov']:g} expected "
                f"({row['enrichment_markov']:g}x; independence null "
                f"{row['enrichment_independence']:g}x), "
                f"{row['percent_of_reads']}% of reads, mean start "
                f"{row['mean_start_position']:g}, "
                f"{row['percent_starting_in_first_5']:g}% starting in "
                f"first 5 bases"
            )
    tile_quality = summary.get("per_tile_quality")
    if tile_quality:
        if tile_quality["verdict"] == "not_applicable":
            lines.append(
                "  per-tile quality      : not applicable "
                f"({tile_quality['reads_with_tile_coordinates']} of "
                f"{summary['reads']} reads carry lane/tile coordinates, "
                f"{tile_quality['tiles']} tile(s))"
            )
        else:
            worst = tile_quality["worst_cell"]
            per_tile = tile_quality["reads_per_tile"]
            lines.append(
                f"  per-tile quality      : {tile_quality['verdict']} "
                f"({tile_quality['tiles']} tiles, "
                f"{per_tile['median']:g} reads/tile median "
                f"[{per_tile['min']}-{per_tile['max']}], "
                f"{tile_quality['tiles_with_fail']} tiles with a fail "
                f"position, {tile_quality['fail_cells']} fail cells; "
                f"worst lane {worst['lane']} tile {worst['tile']} "
                f"position {worst['position']}: mean Q "
                f"{worst['tile_mean_q']:g} vs {worst['overall_mean_q']:g} "
                f"overall, deviation {worst['deviation']:g}; "
                f"FastQC-style: warn below -2, fail below -5)"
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
    parser.add_argument(
        "--kmer-size",
        type=int,
        default=7,
        help="word length for k-mer enrichment (default 7)",
    )
    parser.add_argument(
        "--kmer-top",
        type=int,
        default=10,
        help="how many enriched k-mers to keep in the JSON (default 10)",
    )
    parser.add_argument(
        "--kmer-min-count",
        type=int,
        default=10,
        help="minimum observed count for a k-mer to be ranked "
        "(default 10; lower it for small files)",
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
            kmer_size=args.kmer_size,
            kmer_top=args.kmer_top,
            kmer_min_observed=args.kmer_min_count,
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
