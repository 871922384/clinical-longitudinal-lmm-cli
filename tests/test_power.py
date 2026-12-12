"""Cluster-trial power and sample-size tests."""

import math
import unittest

from support import ROOT  # noqa: F401

from clinical_lmm_cli.data import DataError
from clinical_lmm_cli.power import (binary_power, continuous_power, design_effect,
                                    solve_binary_clusters, solve_continuous_clusters)


class DesignEffectTests(unittest.TestCase):
    def test_independent(self):
        self.assertAlmostEqual(design_effect(0.0, 10), 1.0, places=15)

    def test_balanced(self):
        self.assertAlmostEqual(design_effect(0.05, 20), 1 + 19 * 0.05, places=14)

    def test_cv_inflation(self):
        base = design_effect(0.1, 20, 0.0)
        inflated = design_effect(0.1, 20, 0.4)
        self.assertGreater(inflated, base)
        self.assertAlmostEqual(inflated, 1 + ((1 + 0.16) * 20 - 1) * 0.1, places=14)

    def test_negative_icc_allowed_but_bounded(self):
        self.assertGreater(design_effect(-0.01, 10), 0.0)

    def test_invalid_icc(self):
        with self.assertRaises(DataError):
            design_effect(1.2, 10)

    def test_invalid_cv(self):
        with self.assertRaises(DataError):
            design_effect(0.05, 10, -0.1)

    def test_invalid_size(self):
        with self.assertRaises(DataError):
            design_effect(0.05, 0)


class ContinuousPowerTests(unittest.TestCase):
    def test_matches_r(self):
        result = continuous_power(10, 20, 0.05, 0.3, 5, 12)
        self.assertAlmostEqual(result.power, 0.7877938904252423, places=10)

    def test_se_matches_r(self):
        result = continuous_power(10, 20, 0.05, 0.3, 5, 12)
        self.assertAlmostEqual(result.se_diff, 1.713942822850284, places=12)

    def test_critical_value(self):
        result = continuous_power(10, 20, 0.05, 0.3, 5, 12)
        self.assertAlmostEqual(result.critical_value, 2.1009220402410382, places=11)
        self.assertEqual(result.df, 18)

    def test_total_and_effective_n(self):
        result = continuous_power(10, 20, 0.05, 0.3, 5, 12)
        self.assertAlmostEqual(result.total_n, 400.0, places=12)
        self.assertAlmostEqual(result.effective_n, 400.0 / 2.04, places=10)

    def test_zero_icc_matches_plain_t_test(self):
        clustered = continuous_power(10, 20, 0.0, 0.0, 5, 12)
        plain_se = math.sqrt(2 * 12 ** 2 / 200)
        from clinical_lmm_cli import mathx
        self.assertAlmostEqual(clustered.power, mathx.t_test_power(5, plain_se, 18, 0.05), places=13)

    def test_power_monotone_in_clusters(self):
        values = [continuous_power(k, 20, 0.05, 0.3, 5, 12).power for k in (5, 10, 20, 40)]
        self.assertEqual(values, sorted(values))

    def test_power_monotone_in_icc(self):
        values = [continuous_power(12, 20, icc, 0.3, 5, 12).power for icc in (0.0, 0.05, 0.1)]
        self.assertEqual(values, sorted(values, reverse=True))

    def test_power_monotone_in_cv(self):
        values = [continuous_power(12, 20, 0.05, cv, 5, 12).power for cv in (0.0, 0.3, 0.6)]
        self.assertEqual(values, sorted(values, reverse=True))

    def test_alpha_increases_power(self):
        self.assertGreater(
            continuous_power(12, 20, 0.05, 0.3, 5, 12, alpha=0.10).power,
            continuous_power(12, 20, 0.05, 0.3, 5, 12, alpha=0.01).power,
        )

    def test_scale_invariance(self):
        base = continuous_power(12, 20, 0.05, 0.3, 5, 12)
        scaled = continuous_power(12, 20, 0.05, 0.3, 10, 24)
        self.assertAlmostEqual(base.power, scaled.power, places=9)

    def test_sign_symmetry(self):
        self.assertAlmostEqual(
            continuous_power(12, 20, 0.05, 0.3, -5, 12).power,
            continuous_power(12, 20, 0.05, 0.3, 5, 12).power,
            places=13,
        )

    def test_invalid_sd(self):
        with self.assertRaises(DataError):
            continuous_power(10, 20, 0.05, 0.3, 5, 0)

    def test_zero_delta(self):
        with self.assertRaises(DataError):
            continuous_power(10, 20, 0.05, 0.3, 0, 12)

    def test_single_cluster(self):
        with self.assertRaises(DataError):
            continuous_power(1, 20, 0.05, 0.3, 5, 12)

    def test_cluster_size_affects_power(self):
        self.assertGreater(
            continuous_power(8, 30, 0.05, 0.2, 5, 12).power,
            continuous_power(8, 10, 0.05, 0.2, 5, 12).power,
        )


class BinaryPowerTests(unittest.TestCase):
    def test_matches_r(self):
        result = binary_power(12, 25, 0.02, 0.2, 0.30, 0.45)
        self.assertAlmostEqual(result.power, 0.8500899687958056, places=10)

    def test_se_matches_r(self):
        result = binary_power(12, 25, 0.02, 0.2, 0.30, 0.45)
        self.assertAlmostEqual(result.se_diff, 0.04782781617427248, places=12)

    def test_design_effect(self):
        result = binary_power(12, 25, 0.02, 0.2, 0.30, 0.45)
        self.assertAlmostEqual(result.design_effect, 1.5, places=13)

    def test_total_n(self):
        result = binary_power(12, 25, 0.02, 0.2, 0.30, 0.45)
        self.assertAlmostEqual(result.total_n, 600.0, places=12)

    def test_larger_effect_more_power(self):
        small = binary_power(10, 25, 0.02, 0.2, 0.30, 0.36)
        large = binary_power(10, 25, 0.02, 0.2, 0.30, 0.50)
        self.assertGreater(large.power, small.power)

    def test_invalid_proportion(self):
        with self.assertRaises(DataError):
            binary_power(10, 25, 0.02, 0.2, 0.0, 0.4)
        with self.assertRaises(DataError):
            binary_power(10, 25, 0.02, 0.2, 0.3, 1.0)

    def test_equal_proportions(self):
        with self.assertRaises(DataError):
            binary_power(10, 25, 0.02, 0.2, 0.4, 0.4)


class SolveTests(unittest.TestCase):
    def test_continuous_solution(self):
        result = solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 0.8)
        self.assertEqual(result.k_per_arm, 11)
        self.assertGreaterEqual(result.power, 0.8)

    def test_continuous_minimal(self):
        result = solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 0.8)
        shorter = continuous_power(result.k_per_arm - 1, 20, 0.05, 0.3, 5, 12)
        self.assertLess(shorter.power, 0.8)

    def test_binary_solution(self):
        result = solve_binary_clusters(25, 0.02, 0.2, 0.30, 0.45, 0.8)
        self.assertEqual(result.k_per_arm, 11)
        self.assertGreaterEqual(result.power, 0.8)

    def test_binary_minimal(self):
        result = solve_binary_clusters(25, 0.02, 0.2, 0.30, 0.45, 0.8)
        shorter = binary_power(result.k_per_arm - 1, 25, 0.02, 0.2, 0.30, 0.45)
        self.assertLess(shorter.power, 0.8)

    def test_higher_target_needs_more_clusters(self):
        low = solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 0.8)
        high = solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 0.9)
        self.assertGreater(high.k_per_arm, low.k_per_arm)

    def test_solution_records_target(self):
        result = solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 0.85)
        self.assertAlmostEqual(result.target_power, 0.85, places=12)
        self.assertEqual(result.solved_for, "clusters")

    def test_invalid_target(self):
        with self.assertRaises(DataError):
            solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 1.2)


if __name__ == "__main__":
    unittest.main()
