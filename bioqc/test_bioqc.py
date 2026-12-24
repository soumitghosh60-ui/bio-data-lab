"""Tests for bioqc. Run with:  python -m unittest test_bioqc -v
(also pytest-compatible:  pytest test_bioqc.py)
"""

import tempfile
import unittest
from pathlib import Path

from bioqc import (
    FastqError,
    FastqRecord,
    adapter_content,
    duplication_levels,
    find_adapter,
    parse_fastq,
    summarise,
)

EXAMPLE = Path(__file__).with_name("example.fastq")
ADAPTER_EXAMPLE = Path(__file__).with_name("adapter_example.fastq")
DUPLICATION_EXAMPLE = Path(__file__).with_name("duplication_example.fastq")


class TestPhred(unittest.TestCase):
    def test_phred_plus_33_decoding(self):
        record = FastqRecord("r", "ACGT", "!5?I")
        self.assertEqual(record.phred, [0, 20, 30, 40])
        self.assertEqual(record.mean_q, 22.5)

    def test_gc_ignores_n_bases(self):
        record = FastqRecord("r", "GCATNN", "IIIIII")
        self.assertEqual(record.gc_fraction, 0.5)


class TestExampleFile(unittest.TestCase):
    def setUp(self):
        self.records = parse_fastq(EXAMPLE)
        self.summary = summarise(self.records)

    def test_six_reads_of_20_bp(self):
        self.assertEqual(self.summary["reads"], 6)
        self.assertEqual(self.summary["total_bases"], 120)
        self.assertEqual(self.summary["read_length_mean"], 20.0)

    def test_only_the_low_quality_read_is_flagged(self):
        self.assertEqual(self.summary["low_quality_read_names"], ["read3_low_quality"])

    def test_borderline_q20_read_is_not_below_q20(self):
        # read6 is exactly Q20 everywhere: "below 20" must not flag it.
        self.assertNotIn("read6_borderline_with_Ns", self.summary["low_quality_read_names"])

    def test_quality_decays_toward_the_tail(self):
        by_pos = self.summary["mean_q_by_position"]
        self.assertGreater(by_pos[0], by_pos[-1])

    def test_gc_and_n_percent(self):
        # 4 ACGT-repeat reads (50% GC) + 1 all-GC read + 1 read with 3 Ns.
        self.assertAlmostEqual(self.summary["gc_percent"], 58.12, places=2)
        self.assertAlmostEqual(self.summary["n_percent"], 2.5, places=2)


class TestAdapterContent(unittest.TestCase):
    def test_full_adapter_found_with_position(self):
        hit = find_adapter("ACGTACGTAGATCGGAAGAG", "AGATCGGAAGAG")
        self.assertEqual(
            hit, {"kind": "full", "position": 9, "matched_bases": 12}
        )

    def test_partial_tail_at_read_end(self):
        # Insert shorter than the read: only the first 8 adapter
        # bases were sequenced, sitting exactly at the 3' end.
        hit = find_adapter("TTTTCCCCAGATCGGA", "AGATCGGAAGAG")
        self.assertEqual(
            hit, {"kind": "partial_tail", "position": 9, "matched_bases": 8}
        )

    def test_seven_base_tail_is_below_the_default_threshold(self):
        self.assertIsNone(find_adapter("AAAACCCCAGATCGG", "AGATCGGAAGAG"))
        # ...but it is found if the caller lowers the threshold to 7.
        hit = find_adapter("AAAACCCCAGATCGG", "AGATCGGAAGAG", min_match=7)
        self.assertEqual(hit["matched_bases"], 7)

    def test_partial_match_must_be_at_the_end(self):
        # Adapter prefix in the middle of a read is not adapter
        # read-through; only a tail match counts as partial.
        self.assertIsNone(find_adapter("AGATCGGAACGTACGT", "AGATCGGAAGAG"))

    def test_adapter_example_file_percentages(self):
        # Synthetic file: 1 full + 1 partial universal, 1 full
        # Nextera, 1 too-short 7 bp tail, 2 clean reads.
        content = adapter_content(parse_fastq(ADAPTER_EXAMPLE))
        universal = content["illumina_universal"]
        self.assertEqual(universal["reads_with_adapter"], 2)
        self.assertEqual(universal["percent_of_reads"], 33.33)
        self.assertEqual(universal["full_matches"], 1)
        self.assertEqual(universal["partial_tail_matches"], 1)
        self.assertEqual(content["nextera_transposase"]["percent_of_reads"], 16.67)
        self.assertEqual(
            content["illumina_small_rna_3prime"]["percent_of_reads"], 0.0
        )

    def test_clean_example_file_has_no_adapter(self):
        content = adapter_content(parse_fastq(EXAMPLE))
        for stats in content.values():
            self.assertEqual(stats["reads_with_adapter"], 0)

    def test_invalid_adapter_rejected(self):
        with self.assertRaises(ValueError):
            find_adapter("ACGTACGT", "AGATCX")

    def test_truseq_adapter_dimer_read_from_real_data(self):
        # Day 22, ENA run ERR969284: the most-duplicated read in the
        # file (30 copies) was an adapter-dimer read starting one
        # base into the universal adapter. The universal seed misses
        # it; the TruSeq seed catches it at position 1.
        read = (
            "GATCGGAAGAGCACACGTCTGAACTCCAGTCACTGCTGCTGATCTCGTATGCCGT"
            "CTTCTGCTTGAAAAAAAAAAGGGGG"
        )
        self.assertIsNone(find_adapter(read, "AGATCGGAAGAG"))
        hit = find_adapter(read, "GATCGGAAGAGC")
        self.assertEqual(hit["kind"], "full")
        self.assertEqual(hit["position"], 1)


class TestDuplicationLevels(unittest.TestCase):
    def setUp(self):
        # Synthetic file: A x4, B x3, C x2, a one-base-off copy of A,
        # and two unique reads -- 12 reads, 6 unique sequences.
        self.records = parse_fastq(DUPLICATION_EXAMPLE)
        self.levels = duplication_levels(self.records)

    def test_hand_checked_counts(self):
        self.assertEqual(self.levels["unique_sequences"], 6)
        self.assertEqual(self.levels["extra_copies"], 6)
        self.assertEqual(self.levels["percent_duplicate_reads"], 50.0)
        self.assertEqual(self.levels["max_copies"], 4)

    def test_two_percentages_are_different_numbers(self):
        # Extra copies beyond the first: 6/12. Every read belonging to
        # a repeated sequence, first copies included: 9/12.
        self.assertEqual(
            self.levels["percent_reads_in_duplicated_sequences"], 75.0
        )

    def test_one_base_difference_is_not_a_duplicate(self):
        # The near-copy of A differs in its last base, so exact
        # matching counts it as unique -- duplication is understated
        # whenever a sequencing error lands in a copied read.
        top = self.levels["top_duplicated_sequences"]
        self.assertEqual([entry["copies"] for entry in top], [4, 3, 2])

    def test_prefix_comparison_catches_the_near_copy(self):
        # Comparing only the first 19 bases, the near-copy joins A:
        # 5 unique sequences, 7 extra copies, max 5 copies.
        levels = duplication_levels(self.records, prefix_length=19)
        self.assertEqual(levels["unique_sequences"], 5)
        self.assertEqual(levels["percent_duplicate_reads"], 58.33)
        self.assertEqual(levels["max_copies"], 5)

    def test_distribution_buckets_sum_to_all_reads(self):
        distribution = self.levels["distribution"]
        self.assertEqual(sum(b["reads"] for b in distribution), 12)
        by_level = {b["duplication_level"]: b for b in distribution}
        self.assertEqual(by_level["1"]["reads"], 3)
        self.assertEqual(by_level["4"]["percent_of_reads"], 33.33)
        self.assertEqual(by_level["10000+"]["reads"], 0)

    def test_case_and_quality_do_not_matter(self):
        records = [
            FastqRecord("r1", "ACGTACGT", "IIIIIIII"),
            FastqRecord("r2", "acgtacgt", "55555555"),
            FastqRecord("r3", "TTTTGGGG", "IIIIIIII"),
        ]
        levels = duplication_levels(records)
        self.assertEqual(levels["unique_sequences"], 2)
        self.assertEqual(levels["percent_duplicate_reads"], 33.33)

    def test_negative_prefix_rejected(self):
        with self.assertRaises(ValueError):
            duplication_levels(self.records, prefix_length=-1)

    def test_summary_includes_duplication(self):
        summary = summarise(self.records)
        self.assertEqual(summary["duplication"]["unique_sequences"], 6)


class TestMalformedInput(unittest.TestCase):
    def _write(self, text: str) -> Path:
        tmp = tempfile.NamedTemporaryFile(
            "w", suffix=".fastq", delete=False
        )
        tmp.write(text)
        tmp.close()
        return Path(tmp.name)

    def test_truncated_file_rejected(self):
        path = self._write("@r1\nACGT\n+\n")
        with self.assertRaises(FastqError):
            parse_fastq(path)

    def test_length_mismatch_rejected(self):
        path = self._write("@r1\nACGTAC\n+\nIII\n")
        with self.assertRaises(FastqError):
            parse_fastq(path)

    def test_bad_header_rejected(self):
        path = self._write("r1\nACGT\n+\nIIII\n")
        with self.assertRaises(FastqError):
            parse_fastq(path)

    def test_empty_summary_rejected(self):
        with self.assertRaises(FastqError):
            summarise([])


if __name__ == "__main__":
    unittest.main()
