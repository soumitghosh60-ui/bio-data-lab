"""Unit tests for dispersion_wald.py (synthetic, known answers)."""

import math
import random
import unittest

import dispersion_wald as dw


class TestGroupDispersionEstimates(unittest.TestCase):
    def test_known_answer_per_group(self):
        # Group 1: mean 100, variance 200 -> alpha = (200-100)/100^2 = 0.01.
        # Group 2: mean 200, variance 200 -> alpha = (200-200)/200^2 = 0.
        estimates = dw.group_dispersion_estimates(
            [90, 110, 190, 210], [1.0, 1.0, 1.0, 1.0], [[0, 1], [2, 3]])
        self.assertEqual([m for m, _a in estimates], [100.0, 200.0])
        self.assertAlmostEqual(estimates[0][1], 0.01, places=12)
        self.assertAlmostEqual(estimates[1][1], 0.0, places=12)

    def test_low_mean_group_skipped(self):
        # A group averaging 5 normalised counts carries no usable
        # dispersion information and must be skipped, not averaged in.
        estimates = dw.group_dispersion_estimates(
            [0, 10, 90, 110], [1.0] * 4, [[0, 1], [2, 3]])
        self.assertEqual(len(estimates), 1)
        self.assertEqual(estimates[0][0], 100.0)

    def test_underdispersed_by_chance_stays_negative(self):
        estimates = dw.group_dispersion_estimates([99, 101], [1.0, 1.0], [[0, 1]])
        self.assertLess(estimates[0][1], 0)

    def test_size_factors_enter_poisson_part(self):
        # Same normalised counts, but sample 2 was sequenced shallower
        # (factor 0.5), so its Poisson variance on the normalised
        # scale is larger and the excess attributed to alpha smaller.
        even = dw.group_dispersion_estimates([90, 110], [1.0, 1.0], [[0, 1]])
        shallow = dw.group_dispersion_estimates([90, 110], [1.0, 0.5], [[0, 1]])
        self.assertLess(shallow[0][1], even[0][1])

    def test_recovers_simulated_alpha(self):
        # Synthetic counts, labelled as such: mean 100, true alpha
        # 0.05, gamma-distributed (the overdispersion carrier).
        rng = random.Random(42)
        mu, true_alpha = 100.0, 0.05
        vals = [rng.gammavariate(1.0 / true_alpha, true_alpha * mu)
                for _ in range(400)]
        estimates = dw.group_dispersion_estimates(
            vals, [1.0] * len(vals), [list(range(len(vals)))])
        self.assertAlmostEqual(estimates[0][1], true_alpha, delta=0.02)


class TestCombineDispersion(unittest.TestCase):
    def test_equal_weights_is_plain_mean(self):
        self.assertAlmostEqual(
            dw.combine_dispersion([(100, 0.01), (200, 0.0)]), 0.005)

    def test_precision_weights_favour_high_mean_group(self):
        # With a reference alpha, the mean-200 group (more precise
        # estimate) pulls the combination below the equal-weight mean,
        # but not all the way to its own value -- a variable
        # low-expression group still counts.
        combined = dw.combine_dispersion([(100, 0.01), (200, 0.0)],
                                         alpha_ref=0.01)
        self.assertLess(combined, 0.005)
        self.assertGreater(combined, 0.0)

    def test_no_estimates_is_zero(self):
        self.assertEqual(dw.combine_dispersion([]), 0.0)


class TestTrendAndShrinkage(unittest.TestCase):
    def test_trend_reports_median_and_winsorised_mean(self):
        # Right-skewed alphas: the winsorised mean must sit above the
        # median (that gap is why the trend is not the median).
        trend = dw.dispersion_trend([15, 20, 25, 28],
                                    [0.0, 0.01, 0.02, 0.20])
        first = trend[0]
        self.assertEqual(first["genes"], 4)
        self.assertAlmostEqual(first["median_alpha"], 0.015)
        self.assertGreater(first["trend_alpha"], first["median_alpha"])
        self.assertAlmostEqual(dw.trend_alpha(20, trend),
                               first["trend_alpha"])

    def test_shrinkage_equal_weights_is_midpoint(self):
        self.assertAlmostEqual(dw.shrink_dispersion(0.10, 0.02, df=6), 0.06)

    def test_shrinkage_clips_negative_gene_wise(self):
        self.assertAlmostEqual(dw.shrink_dispersion(-0.05, 0.02, df=6), 0.01)


class TestWaldTest(unittest.TestCase):
    def test_equal_means_give_zero(self):
        log2fc, _se, z, log10p = dw.wald_test(100, 100, [1, 1], [1, 1], 0.01)
        self.assertEqual((log2fc, z, log10p), (0.0, 0.0, 0.0))

    def test_dispersion_widens_standard_error(self):
        _lfc, se_poisson, _z, _p = dw.wald_test(200, 100, [1, 1], [1, 1], 0.0)
        _lfc, se_nb, _z, _p = dw.wald_test(200, 100, [1, 1], [1, 1], 0.05)
        self.assertGreater(se_nb, 2.5 * se_poisson)

    def test_pseudocount_keeps_off_gene_finite(self):
        log2fc, se, z, log10p = dw.wald_test(500, 0, [1, 1], [1, 1], 0.01)
        self.assertTrue(math.isfinite(log2fc))
        self.assertGreater(log2fc, 9)
        self.assertTrue(math.isfinite(z) and math.isfinite(log10p))

    def test_known_se_poisson(self):
        # mean 100 vs 100, n=2 each, alpha=0:
        # Var(log mean) each = 1/(2*100.5); SE_log2 = sqrt(2/201)/ln2.
        _lfc, se, _z, _p = dw.wald_test(100, 100, [1, 1], [1, 1], 0.0)
        self.assertAlmostEqual(se, math.sqrt(2 / 201) / math.log(2), places=12)


class TestNormalLog10P(unittest.TestCase):
    def test_z_196_is_about_005(self):
        self.assertAlmostEqual(10 ** dw.normal_log10_p(1.959964), 0.05, places=4)

    def test_huge_z_does_not_underflow_to_zero(self):
        log10p = dw.normal_log10_p(40)
        self.assertTrue(math.isfinite(log10p))
        self.assertLess(log10p, -300)

    def test_asymptotic_branch_matches_erfc_at_boundary(self):
        exact = math.log10(math.erfc(8 / math.sqrt(2)))
        self.assertAlmostEqual(dw.normal_log10_p(8), exact, delta=0.01)


if __name__ == "__main__":
    unittest.main()
