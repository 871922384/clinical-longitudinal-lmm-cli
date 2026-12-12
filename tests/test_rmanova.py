"""Repeated-measures ANOVA tests."""

import unittest

from support import EXAMPLES

from clinical_lmm_cli.data import DataError, read_csv
from clinical_lmm_cli.rmanova import rm_anova_from_long


def _rows():
    _, rows = read_csv(EXAMPLES / "rm_long_synthetic.csv")
    return rows


def _simple_wide():
    rows = []
    # 6 subjects, 3 timepoints, strong subject effect
    offsets = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
    for i, off in enumerate(offsets):
        for j, t in enumerate(("0", "1", "2")):
            rows.append({"subject": f"SYN-T{i}", "time": t,
                         "value": f"{10 + off + 2 * j + 0.1 * i * j:.6f}"})
    return rows


class ExampleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = rm_anova_from_long(_rows(), "subject", "time", "value")

    def test_ss_time(self):
        self.assertAlmostEqual(self.result.ss_time, 635.7570358422511, places=8)

    def test_ss_subject(self):
        self.assertAlmostEqual(self.result.ss_subject, 92.64540101241661, places=8)

    def test_ss_error(self):
        self.assertAlmostEqual(self.result.ss_error, 94.24408362524973, places=8)

    def test_ss_total(self):
        self.assertAlmostEqual(self.result.ss_total, 822.6465204799424, places=8)

    def test_ss_additive(self):
        r = self.result
        self.assertAlmostEqual(r.ss_time + r.ss_subject + r.ss_error, r.ss_total, places=9)

    def test_df(self):
        self.assertEqual(self.result.df_time, 3)
        self.assertEqual(self.result.df_subject, 29)
        self.assertEqual(self.result.df_error, 87)

    def test_f(self):
        self.assertAlmostEqual(self.result.f_stat, 195.62982980170526, places=8)

    def test_p(self):
        self.assertAlmostEqual(self.result.p_value, 1.4845689295449514e-38, delta=1e-48)

    def test_f_definition(self):
        self.assertAlmostEqual(
            self.result.f_stat, self.result.ms_time / self.result.ms_error, places=12
        )

    def test_gg_epsilon(self):
        self.assertAlmostEqual(self.result.epsilon_gg, 0.6160960939015806, places=10)

    def test_hf_epsilon(self):
        self.assertAlmostEqual(self.result.epsilon_hf, 0.6561728533076573, places=10)

    def test_hf_not_below_gg(self):
        self.assertGreaterEqual(self.result.epsilon_hf, self.result.epsilon_gg)

    def test_epsilon_bounds(self):
        self.assertGreaterEqual(self.result.epsilon_gg, 1.0 / 3.0)
        self.assertLessEqual(self.result.epsilon_gg, 1.0)

    def test_adjusted_df(self):
        self.assertAlmostEqual(self.result.df_time_gg, 3 * self.result.epsilon_gg, places=12)
        self.assertAlmostEqual(self.result.df_error_gg, 87 * self.result.epsilon_gg, places=12)

    def test_adjusted_p(self):
        self.assertAlmostEqual(self.result.p_value_gg, 1.1145756367522454e-24, delta=1e-33)
        self.assertAlmostEqual(self.result.p_value_hf, 3.9507314540988454e-26, delta=1e-35)

    def test_adjusted_p_larger_than_unadjusted(self):
        self.assertGreater(self.result.p_value_gg, self.result.p_value)
        self.assertGreater(self.result.p_value_hf, self.result.p_value)

    def test_lower_bound_epsilon(self):
        self.assertAlmostEqual(self.result.epsilon_lb, 1.0 / 3.0, places=12)

    def test_partial_eta(self):
        expected = self.result.ss_time / (self.result.ss_time + self.result.ss_error)
        self.assertAlmostEqual(self.result.partial_eta2, expected, places=14)

    def test_time_summaries(self):
        means = [t.mean for t in self.result.times]
        self.assertAlmostEqual(means[0], 10.14208, places=6)
        self.assertAlmostEqual(means[3], 16.41293, places=5)

    def test_time_summary_sd(self):
        self.assertAlmostEqual(self.result.times[0].sd, 1.0691234612748313, places=8)

    def test_time_summary_ci(self):
        for t in self.result.times:
            self.assertLess(t.ci_low, t.mean)
            self.assertGreater(t.ci_high, t.mean)

    def test_counts(self):
        self.assertEqual(self.result.n_subjects, 30)
        self.assertEqual(self.result.n_timepoints, 4)
        self.assertEqual(self.result.dropped_subjects, 0)

    def test_as_dict(self):
        payload = self.result.as_dict()
        self.assertEqual(len(payload["time_summaries"]), 4)
        self.assertIn("epsilon_gg", payload)


class SmallDesignTests(unittest.TestCase):
    def test_two_timepoints_epsilon_one(self):
        rows = []
        for i in range(8):
            for t in ("a", "b"):
                rows.append({"subject": f"s{i}", "time": t,
                             "value": f"{i * 0.7 + (1 if t == 'b' else 0) + 0.05 * i * (t == 'b'):.6f}"})
        result = rm_anova_from_long(rows, "subject", "time", "value")
        self.assertAlmostEqual(result.epsilon_gg, 1.0, places=12)
        self.assertAlmostEqual(result.epsilon_hf, 1.0, places=12)
        self.assertAlmostEqual(result.df_time_gg, 1.0, places=12)

    def test_heavy_sphericity_violation(self):
        rows = []
        # variance grows sharply over time, which lowers epsilon
        import random
        rng = random.Random(7)
        for i in range(40):
            s = rng.gauss(0, 1)
            for j, t in enumerate(("0", "1", "2", "3")):
                rows.append({"subject": f"s{i:02d}", "time": t,
                             "value": f"{s + rng.gauss(0, 0.2 + 1.5 * j):.6f}"})
        result = rm_anova_from_long(rows, "subject", "time", "value")
        self.assertLess(result.epsilon_gg, 0.9)

    def test_incomplete_subject_dropped(self):
        rows = _simple_wide()
        rows = [r for r in rows if not (r["subject"] == "SYN-T0" and r["time"] == "2")]
        result = rm_anova_from_long(rows, "subject", "time", "value")
        self.assertEqual(result.dropped_subjects, 1)
        self.assertEqual(result.n_subjects, 5)

    def test_duplicate_observation(self):
        rows = _simple_wide()
        rows.append(dict(rows[0]))
        with self.assertRaises(DataError):
            rm_anova_from_long(rows, "subject", "time", "value")

    def test_too_few_timepoints(self):
        rows = [{"subject": "a", "time": "0", "value": "1"},
                {"subject": "b", "time": "0", "value": "2"}]
        with self.assertRaises(DataError):
            rm_anova_from_long(rows, "subject", "time", "value")

    def test_too_few_subjects(self):
        rows = [{"subject": "a", "time": "0", "value": "1"},
                {"subject": "a", "time": "1", "value": "2"}]
        with self.assertRaises(DataError):
            rm_anova_from_long(rows, "subject", "time", "value")

    def test_zero_error_variance(self):
        rows = []
        for i in range(4):
            for j in range(3):
                rows.append({"subject": f"s{i}", "time": str(j), "value": str(i + j)})
        # perfectly additive -> zero within-cell error
        with self.assertRaises(DataError):
            rm_anova_from_long(rows, "subject", "time", "value")

    def test_numeric_time_order(self):
        rows = []
        for i in range(10):
            for t in ("10", "2", "1"):
                rows.append({"subject": f"s{i}", "time": t,
                             "value": f"{i + float(t) + 0.01 * i * float(t):.6f}"})
        result = rm_anova_from_long(rows, "subject", "time", "value")
        self.assertEqual([t.time for t in result.times], ["1", "2", "10"])

    def test_alpha_changes_ci_only(self):
        rows = _simple_wide()
        wide = rm_anova_from_long(rows, "subject", "time", "value", alpha=0.01)
        narrow = rm_anova_from_long(rows, "subject", "time", "value", alpha=0.10)
        self.assertLess(wide.times[0].ci_low, narrow.times[0].ci_low)
        self.assertAlmostEqual(wide.f_stat, narrow.f_stat, places=12)


if __name__ == "__main__":
    unittest.main()
