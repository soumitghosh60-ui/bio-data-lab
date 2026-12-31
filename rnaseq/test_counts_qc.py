#!/usr/bin/env python3
"""Unit tests for counts_qc.py (synthetic mini matrices, labelled as such)."""

import csv
import gzip
import os
import tempfile
import unittest

import counts_qc


def write_counts(dirpath, header_samples, rows):
    path = os.path.join(dirpath, "counts.txt.gz")
    with gzip.open(path, "wt") as fh:
        fh.write("\t".join(["EntrezGeneID", "Length"] + header_samples) + "\n")
        for gene, length, values in rows:
            fh.write("\t".join([gene, str(length)] +
                               [str(v) for v in values]) + "\n")
    return path


def write_metadata(dirpath, samples):
    path = os.path.join(dirpath, "meta.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "geo_accession", "cell_type", "stage", "lane",
                    "original_column"])
        for i, s in enumerate(samples):
            w.writerow([s, f"GSM{i}", "luminal", "virgin", "L001", s + "_col"])
    return path


class ParseTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def test_parses_valid_matrix(self):
        path = write_counts(self.dir, ["A_col", "B_col"],
                            [("1", 100, [5, 0]), ("2", 200, [0, 7])])
        genes, lengths, cols, counts = counts_qc.parse_counts(path)
        self.assertEqual(genes, ["1", "2"])
        self.assertEqual(lengths, [100, 200])
        self.assertEqual(cols, ["A_col", "B_col"])
        self.assertEqual(counts, [[5, 0], [0, 7]])

    def test_duplicate_gene_rejected(self):
        path = write_counts(self.dir, ["A_col"],
                            [("1", 100, [5]), ("1", 100, [6])])
        with self.assertRaises(ValueError):
            counts_qc.parse_counts(path)

    def test_negative_count_rejected(self):
        path = write_counts(self.dir, ["A_col"], [("1", 100, [-1])])
        with self.assertRaises(ValueError):
            counts_qc.parse_counts(path)

    def test_float_count_rejected(self):
        path = write_counts(self.dir, ["A_col"], [("1", 100, ["1.5"])])
        with self.assertRaises(ValueError):
            counts_qc.parse_counts(path)

    def test_bad_header_rejected(self):
        path = os.path.join(self.dir, "bad.txt.gz")
        with gzip.open(path, "wt") as fh:
            fh.write("gene\tA_col\n1\t5\n")
        with self.assertRaises(ValueError):
            counts_qc.parse_counts(path)


class QcTest(unittest.TestCase):
    def test_library_detection_and_top10(self):
        # 12 genes: counts 100, 50, then ten 1s -> library 160,
        # top10 = 100+50+8*1 = 158 -> 98.75%
        counts = [[100], [50]] + [[1]] * 10
        (stats,) = counts_qc.sample_qc(counts, 1)
        self.assertEqual(stats["library_size"], 160)
        self.assertEqual(stats["genes_detected_gt0"], 12)
        self.assertEqual(stats["genes_detected_ge10"], 2)
        self.assertEqual(stats["top10_share_pct"], 98.75)

    def test_zero_library_does_not_divide_by_zero(self):
        (stats,) = counts_qc.sample_qc([[0], [0]], 1)
        self.assertEqual(stats["top10_share_pct"], 0.0)


class RunTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def test_column_order_must_match_metadata(self):
        counts = write_counts(self.dir, ["B_col", "A_col"],
                              [("1", 100, [5, 6])])
        meta = write_metadata(self.dir, ["A", "B"])
        with self.assertRaises(ValueError):
            counts_qc.run(counts, meta)

    def test_full_run_report(self):
        counts = write_counts(self.dir, ["A_col", "B_col"],
                              [("1", 100, [5, 0]), ("2", 200, [0, 0]),
                               ("3", 300, [10, 20])])
        meta = write_metadata(self.dir, ["A", "B"])
        report = counts_qc.run(counts, meta)
        self.assertEqual(report["genes"], 3)
        self.assertEqual(report["samples"], 2)
        self.assertEqual(report["genes_all_zero"], 1)
        self.assertEqual(report["per_sample"][0]["library_size"], 15)
        self.assertEqual(report["per_sample"][1]["library_size"], 20)


if __name__ == "__main__":
    unittest.main()
