"""Unit tests for normalise.py on synthetic matrices with known answers."""

import math
import statistics
import unittest

import normalise


class TestLibrarySizeFactors(unittest.TestCase):
    def test_centred_to_geometric_mean_one(self):
        counts = [[10, 20, 40], [30, 60, 120]]
        factors = normalise.library_size_factors(counts)
        geo = math.exp(sum(math.log(f) for f in factors) / len(factors))
        self.assertAlmostEqual(geo, 1.0, places=12)
        # Libraries are 40/80/160, so factors double each step.
        self.assertAlmostEqual(factors[1] / factors[0], 2.0, places=12)
        self.assertAlmostEqual(factors[2] / factors[1], 2.0, places=12)

    def test_zero_library_rejected(self):
        with self.assertRaises(ValueError):
            normalise.library_size_factors([[10, 0], [5, 0]])


class TestMedianOfRatios(unittest.TestCase):
    def test_recovers_known_depth_ratio(self):
        # Every gene exactly doubles from sample A to B: factor ratio 2.
        counts = [[10, 20], [50, 100], [7, 14], [1000, 2000]]
        factors, used = normalise.median_of_ratios_factors(counts)
        self.assertEqual(used, 4)
        self.assertAlmostEqual(factors[1] / factors[0], 2.0, places=12)

    def test_hand_computed_median(self):
        # Geometric means: sqrt(8*2)=4, sqrt(9*1)=3, sqrt(25*25)=25.
        # Sample A ratios: 2, 3, 1 -> median 2. Sample B: 0.5, 1/3, 1 -> 0.5.
        counts = [[8, 2], [9, 1], [25, 25]]
        factors, used = normalise.median_of_ratios_factors(counts)
        self.assertEqual(used, 3)
        self.assertAlmostEqual(factors[0], 2.0, places=12)
        self.assertAlmostEqual(factors[1], 0.5, places=12)

    def test_genes_with_a_zero_are_excluded_and_counted(self):
        counts = [[10, 20], [0, 500], [30, 0], [40, 80]]
        factors, used = normalise.median_of_ratios_factors(counts)
        self.assertEqual(used, 2)
        self.assertAlmostEqual(factors[1] / factors[0], 2.0, places=12)

    def test_no_complete_gene_rejected(self):
        with self.assertRaises(ValueError):
            normalise.median_of_ratios_factors([[0, 5], [5, 0]])

    def test_composition_shift_fools_library_but_not_median(self):
        # 99 ordinary genes identical in both samples; one giant gene
        # switches on in B and takes half of B's library. True depth is
        # equal, so the correct factor ratio is 1.
        counts = [[100, 100]] * 99 + [[100, 10000]]
        lib = normalise.library_size_factors(counts)
        mor, _used = normalise.median_of_ratios_factors(counts)
        self.assertAlmostEqual(mor[1] / mor[0], 1.0, places=12)
        # Library scaling claims B was sequenced ~2x deeper: it would
        # halve every ordinary gene's apparent expression.
        self.assertGreater(lib[1] / lib[0], 1.9)

    def test_normalised_median_ratio_is_one(self):
        counts = [[12, 30, 9], [400, 900, 300], [55, 140, 40], [8, 21, 6]]
        factors, _used = normalise.median_of_ratios_factors(counts)
        norm = normalise.normalised(counts, factors)
        for j in range(3):
            ratios = []
            for raw_row, norm_row in zip(counts, norm):
                geo = math.exp(sum(math.log(n) for n in raw_row) / 3)
                ratios.append(norm_row[j] / geo)
            self.assertAlmostEqual(statistics.median(ratios), 1.0, places=9)


class TestContrast(unittest.TestCase):
    def test_log2fc_and_filter(self):
        counts = [[100, 100, 25, 25],   # 4x up in A
                  [50, 50, 50, 50],     # unchanged
                  [5, 5, 5, 5]]         # below the mean-count filter
        norm = normalise.normalised(counts, [1.0, 1.0, 1.0, 1.0])
        fcs = normalise.contrast_log2fc(norm, counts, [0, 1], [2, 3])
        self.assertEqual(len(fcs), 2)
        self.assertAlmostEqual(fcs[0], math.log2(100.5 / 25.5), places=12)
        self.assertAlmostEqual(fcs[1], 0.0, places=12)

    def test_summary_percentages(self):
        stats = normalise.summarise_contrast([-2.0, -0.5, 0.0, 0.5, 2.0])
        self.assertEqual(stats["genes"], 5)
        self.assertEqual(stats["median_log2fc"], 0.0)
        self.assertEqual(stats["pct_abs_log2fc_gt1"], 40.0)
        self.assertEqual(stats["pct_log2fc_lt_minus1"], 20.0)


if __name__ == "__main__":
    unittest.main()
