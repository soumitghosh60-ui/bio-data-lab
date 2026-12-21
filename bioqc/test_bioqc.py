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
    find_adapter,
    parse_fastq,
    summarise,
)

EXAMPLE = Path(__file__).with_name("example.fastq")
ADAPTER_EXAMPLE = Path(__file__).with_name("adapter_example.fastq")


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
