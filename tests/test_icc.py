"""ICC(1) tests, including the exact unequal-cluster formulas."""

import math
import unittest

from support import EXAMPLES, balanced_cluster_data

from clinical_lmm_cli import mathx
from clinical_lmm_cli.data import read_csv
from clinical_lmm_cli.icc import icc_from_rows, one_way_icc


class BalancedLayoutTests(unittest.TestCase):
    def setUp(self):
        self.values, self.clusters = balanced_cluster_data()
        self.result = one_way_icc(self.values, self.clusters)

    def test_k_and_n(self):
        self.assertEqual(self.result.k, 4)
        self.assertEqual(self.result.n_total, 12)

    def test_ss_between(self):
        self.assertAlmostEqual(self.result.ss_between, 33.75, places=12)

    def test_ss_within(self):
        self.assertAlmostEqual(self.result.ss_within, 2.0, places=12)

    def test_ms(self):
        self.assertAlmostEqual(self.result.ms_between, 11.25, places=12)
        self.assertAlmostEqual(self.result.ms_within, 0.25, places=12)

    def test_icc(self):
        self.assertAlmostEqual(self.result.icc, 11.0 / 11.75, places=13)

    def test_f_and_p(self):
        self.assertAlmostEqual(self.result.f_stat, 45.0, places=12)
        self.assertAlmostEqual(self.result.p_value, mathx.f_sf(45, 3, 8), places=14)

    def test_n0_equals_cluster_size(self):
        self.assertAlmostEqual(self.result.n0, 3.0, places=13)

    def test_sigma_components(self):
        self.assertAlmostEqual(self.result.sigma_between2, (11.25 - 0.25) / 3.0, places=13)
        self.assertAlmostEqual(self.result.sigma_within2, 0.25, places=13)

    def test_variance_decomposition_matches_icc(self):
        r = self.result
        self.assertAlmostEqual(
            r.sigma_between2 / (r.sigma_between2 + r.sigma_within2), r.icc, places=13
        )

    def test_design_effect(self):
        self.assertAlmostEqual(self.result.design_effect, 1 + 2 * self.result.icc, places=13)

    def test_effective_n(self):
        self.assertAlmostEqual(self.result.effective_n, 12 / self.result.design_effect, places=12)

    def test_cluster_summaries(self):
        self.assertEqual(len(self.result.clusters), 4)
        self.assertAlmostEqual(self.result.clusters[0].mean, 9.0, places=13)
        self.assertAlmostEqual(self.result.clusters[0].sd, 0.5, places=13)
        self.assertEqual(self.result.clusters[0].n, 3)

    def test_ci_brackets_estimate(self):
        self.assertLess(self.result.ci_low, self.result.icc)
        self.assertGreater(self.result.ci_high, self.result.icc)

    def test_cv_zero_when_balanced(self):
        self.assertAlmostEqual(self.result.cv_cluster_size, 0.0, places=13)
        self.assertAlmostEqual(self.result.design_effect, self.result.design_effect_unequal, places=13)


class UnbalancedLayoutTests(unittest.TestCase):
    def setUp(self):
        self.values = [1.0, 2.0, 4.0, 6.0, 7.0, 10.0, 12.0, 14.0, 16.0]
        self.clusters = ["a", "a", "b", "b", "b", "c", "c", "c", "c"]
        self.result = one_way_icc(self.values, self.clusters)

    def test_n0_formula(self):
        sizes = [2, 3, 4]
        n = sum(sizes)
        expected = (n - sum(s * s for s in sizes) / n) / (len(sizes) - 1)
        self.assertAlmostEqual(self.result.n0, expected, places=13)

    def test_n0_below_mean_cluster_size(self):
        self.assertLess(self.result.n0, self.result.mean_cluster_size)

    def test_cv(self):
        sizes = [2.0, 3.0, 4.0]
        m = 3.0
        expected = math.sqrt(sum((s - m) ** 2 for s in sizes) / 2.0) / m
        self.assertAlmostEqual(self.result.cv_cluster_size, expected, places=13)

    def test_unequal_deff_exceeds_equal_deff(self):
        self.assertGreater(self.result.design_effect_unequal, self.result.design_effect)

    def test_icc_formula(self):
        msb, msw = self.result.ms_between, self.result.ms_within
        expected = (msb - msw) / (msb + (self.result.n0 - 1) * msw)
        self.assertAlmostEqual(self.result.icc, expected, places=14)

    def test_ci_order(self):
        self.assertLess(self.result.ci_low, self.result.ci_high)

    def test_alpha_widens_interval(self):
        wide = one_way_icc(self.values, self.clusters, alpha=0.01)
        narrow = one_way_icc(self.values, self.clusters, alpha=0.10)
        self.assertLess(wide.ci_low, narrow.ci_low)
        self.assertGreater(wide.ci_high, narrow.ci_high)


class ExampleDataTests(unittest.TestCase):
    def setUp(self):
        _, self.rows = read_csv(EXAMPLES / "cluster_cross_sectional_synthetic.csv")
        self.result = icc_from_rows(self.rows, "value", "cluster")

    def test_iccc_matches_r(self):
        self.assertAlmostEqual(self.result.icc, 0.29638033937141983, places=11)

    def test_ci_matches_r(self):
        self.assertAlmostEqual(self.result.ci_low, 0.18703009373386062, places=10)
        self.assertAlmostEqual(self.result.ci_high, 0.4527665605740576, places=10)

    def test_f_matches_r(self):
        self.assertAlmostEqual(self.result.f_stat, 5.782762728830712, places=10)

    def test_deff_matches_r(self):
        self.assertAlmostEqual(self.result.design_effect, 4.074946020978481, places=11)

    def test_deff_unequal_matches_r(self):
        self.assertAlmostEqual(self.result.design_effect_unequal, 4.26952113211491, places=11)

    def test_effective_n_matches_r(self):
        self.assertAlmostEqual(self.result.effective_n, 89.32633662533667, places=9)

    def test_summary_count(self):
        self.assertEqual(len(self.result.clusters), 32)
        self.assertEqual(self.result.n_total, 364)

    def test_all_cis_contain_mean(self):
        for c in self.result.clusters:
            self.assertLessEqual(c.ci_low, c.mean)
            self.assertGreaterEqual(c.ci_high, c.mean)


class ErrorTests(unittest.TestCase):
    def test_one_cluster(self):
        with self.assertRaises(ValueError):
            one_way_icc([1.0, 2.0, 3.0], ["a", "a", "a"])

    def test_no_replication(self):
        with self.assertRaises(ValueError):
            one_way_icc([1.0, 2.0], ["a", "b"])

    def test_length_mismatch(self):
        with self.assertRaises(ValueError):
            one_way_icc([1.0, 2.0, 3.0], ["a", "b"])

    def test_too_few_values(self):
        with self.assertRaises(ValueError):
            one_way_icc([1.0], ["a"])

    def test_missing_rows_are_skipped(self):
        rows = [
            {"value": "1", "cluster": "a"},
            {"value": "", "cluster": "a"},
            {"value": "2", "cluster": "b"},
            {"value": "3", "cluster": "b"},
            {"value": "4", "cluster": "b"},
        ]
        result = icc_from_rows(rows, "value", "cluster")
        self.assertEqual(result.n_total, 4)

    def test_all_missing_raises(self):
        rows = [{"value": "NA", "cluster": "a"}, {"value": "", "cluster": "b"}]
        with self.assertRaises(ValueError):
            icc_from_rows(rows, "value", "cluster")


if __name__ == "__main__":
    unittest.main()
