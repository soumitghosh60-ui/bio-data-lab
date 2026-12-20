"""Tests for bioqc. Run with:  python -m unittest test_bioqc -v
(also pytest-compatible:  pytest test_bioqc.py)
"""

import tempfile
import unittest
from pathlib import Path

from bioqc import FastqError, FastqRecord, parse_fastq, summarise

EXAMPLE = Path(__file__).with_name("example.fastq")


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
