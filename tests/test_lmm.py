"""Random-intercept LMM tests, including exact R 4.6.1 parity."""

import json
import math
import unittest

from support import EXAMPLES, ROOT

from clinical_lmm_cli.data import DataError, read_csv
from clinical_lmm_cli.formula import build_design, normalise_formula
from clinical_lmm_cli.lmm import fit_lmm

FORMULA = "arm + time + arm:time + baseline"


def _load(name):
    _, rows = read_csv(EXAMPLES / name)
    return rows


def _fit(rows, formula=FORMULA, method="reml", **kwargs):
    design = build_design(rows, "outcome", "cluster", formula=formula)
    result = fit_lmm(design.matrix, design.y, design.clusters, design.names,
                     method=method, **kwargs)
    return design, result


class MainTrialTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = _load("trial_longitudinal_synthetic.csv")
        cls.design, cls.fit = _fit(cls.rows)
        cls.ref = json.loads((ROOT / "docs/r-crosscheck.json").read_text())["lmm_main"]["reml"]

    def test_design_columns(self):
        self.assertEqual(
            self.design.names,
            ["(Intercept)", "armintervention", "time", "armintervention:time", "baseline"],
        )

    def test_factor_levels(self):
        self.assertEqual(self.design.levels["arm"], ["control", "intervention"])

    def test_n_obs(self):
        self.assertEqual(self.fit.n_obs, 1084)
        self.assertEqual(self.fit.n_clusters, 24)

    def test_beta_matches_r(self):
        observed = {c.name: c.estimate for c in self.fit.coefficients}
        for name, beta in zip(self.ref["terms"], self.ref["beta"]):
            self.assertAlmostEqual(observed[name], beta, places=6)

    def test_se_matches_r(self):
        observed = {c.name: c.se for c in self.fit.coefficients}
        for name, se in zip(self.ref["terms"], self.ref["se"]):
            self.assertAlmostEqual(observed[name], se, places=6)

    def test_sigma_u2_matches_r(self):
        self.assertAlmostEqual(self.fit.sigma_u2, self.ref["sigma_u2"], delta=1e-5)

    def test_sigma_e2_matches_r(self):
        self.assertAlmostEqual(self.fit.sigma_e2, self.ref["sigma_e2"], places=6)

    def test_deviance_matches_r(self):
        self.assertAlmostEqual(self.fit.deviance, self.ref["deviance"], places=8)

    def test_aic_matches_r(self):
        self.assertAlmostEqual(self.fit.aic, self.ref["aic"], places=8)

    def test_bic_matches_r(self):
        self.assertAlmostEqual(self.fit.bic, self.ref["bic"], places=8)

    def test_loglik_consistent(self):
        self.assertAlmostEqual(self.fit.loglik, -self.fit.deviance / 2.0, places=12)

    def test_icc_from_variance_components(self):
        self.assertAlmostEqual(
            self.fit.icc, self.fit.sigma_u2 / (self.fit.sigma_u2 + self.fit.sigma_e2), places=13
        )

    def test_lrt_matches_r(self):
        ref = json.loads((ROOT / "docs/r-crosscheck.json").read_text())["lmm_lrt"]
        self.assertAlmostEqual(self.fit.lrt["chi2"], ref["l_ratio"], places=8)

    def test_lrt_mixture_p_is_half_naive(self):
        self.assertAlmostEqual(
            self.fit.lrt["p_value"], 0.5 * self.fit.lrt["p_value_naive"], places=30
        )

    def test_lrt_significant(self):
        self.assertLess(self.fit.lrt["p_value"], 1e-50)

    def test_arm_effect_positive(self):
        self.assertGreater(self.fit.coefficient("armintervention").estimate, 0.0)

    def test_interaction_negative(self):
        self.assertLess(self.fit.coefficient("armintervention:time").estimate, 0.0)

    def test_interaction_significant(self):
        self.assertLess(self.fit.coefficient("armintervention:time").p_value, 1e-20)

    def test_t_equals_estimate_over_se(self):
        for c in self.fit.coefficients:
            self.assertAlmostEqual(c.t_value, c.estimate / c.se, places=12)

    def test_ci_contains_estimate(self):
        for c in self.fit.coefficients:
            self.assertLess(c.ci_low, c.estimate)
            self.assertGreater(c.ci_high, c.estimate)

    def test_ci_width_uses_t(self):
        c = self.fit.coefficient("time")
        half_width = (c.ci_high - c.ci_low) / 2.0
        self.assertGreater(half_width, 1.96 * c.se)

    def test_df_within_bounds(self):
        for c in self.fit.coefficients:
            self.assertGreaterEqual(c.df, 1.0)
            self.assertLessEqual(c.df, self.fit.n_obs - self.fit.n_params + 2)

    def test_time_df_large(self):
        self.assertGreater(self.fit.coefficient("time").df, 500)

    def test_between_cluster_df_smaller(self):
        self.assertLess(
            self.fit.coefficient("armintervention").df,
            self.fit.coefficient("time").df,
        )

    def test_cluster_sizes_sum(self):
        self.assertEqual(sum(self.fit.cluster_sizes), self.fit.n_obs)

    def test_n_params(self):
        self.assertEqual(self.fit.n_params, len(self.design.names) + 2)

    def test_ratio_positive(self):
        self.assertGreater(self.fit.variance_ratio, 0.0)

    def test_as_dict_roundtrip(self):
        payload = self.fit.as_dict()
        self.assertEqual(payload["method"], "reml")
        self.assertEqual(len(payload["fixed_effects"]), 5)
        self.assertIn("sigma_u", payload)

    def test_coefficient_lookup_error(self):
        with self.assertRaises(KeyError):
            self.fit.coefficient("not-a-term")


class MLTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rows = _load("trial_longitudinal_synthetic.csv")
        cls.design, cls.fit = _fit(rows, method="ml")
        cls.ref = json.loads((ROOT / "docs/r-crosscheck.json").read_text())["lmm_main"]["ml"]

    def test_beta_matches_r(self):
        observed = {c.name: c.estimate for c in self.fit.coefficients}
        for name, beta in zip(self.ref["terms"], self.ref["beta"]):
            self.assertAlmostEqual(observed[name], beta, places=6)

    def test_se_matches_r(self):
        observed = {c.name: c.se for c in self.fit.coefficients}
        for name, se in zip(self.ref["terms"], self.ref["se"]):
            self.assertAlmostEqual(observed[name], se, places=6)

    def test_deviance_matches_r(self):
        self.assertAlmostEqual(self.fit.deviance, self.ref["deviance"], places=7)

    def test_aic_bic_match_r(self):
        self.assertAlmostEqual(self.fit.aic, self.ref["aic"], places=7)
        self.assertAlmostEqual(self.fit.bic, self.ref["bic"], places=7)

    def test_sigma_matches_r(self):
        self.assertAlmostEqual(self.fit.sigma_u2, self.ref["sigma_u"] ** 2, delta=2e-5)
        self.assertAlmostEqual(self.fit.sigma_e2, self.ref["sigma_e"] ** 2, places=5)

    def test_ml_bic_uses_log_n(self):
        self.assertAlmostEqual(
            self.fit.bic - self.fit.deviance,
            math.log(self.fit.n_obs) * self.fit.n_params,
            places=9,
        )

    def test_ml_variance_smaller_than_reml(self):
        rows = _load("trial_longitudinal_synthetic.csv")
        _, reml = _fit(rows, method="reml")
        self.assertLess(self.fit.sigma_u2, reml.sigma_u2)


class UnbalancedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rows = _load("trial_unbalanced_synthetic.csv")
        cls.design, cls.fit = _fit(rows)
        cls.ref = json.loads((ROOT / "docs/r-crosscheck.json").read_text())["lmm_unbalanced"]["reml"]

    def test_obs(self):
        self.assertEqual(self.fit.n_obs, 747)
        self.assertEqual(self.fit.n_clusters, 20)

    def test_beta_matches_r(self):
        observed = {c.name: c.estimate for c in self.fit.coefficients}
        for name, beta in zip(self.ref["terms"], self.ref["beta"]):
            self.assertAlmostEqual(observed[name], beta, places=6)

    def test_se_matches_r(self):
        observed = {c.name: c.se for c in self.fit.coefficients}
        for name, se in zip(self.ref["terms"], self.ref["se"]):
            self.assertAlmostEqual(observed[name], se, places=6)

    def test_deviance_matches_r(self):
        self.assertAlmostEqual(self.fit.deviance, self.ref["deviance"], places=7)

    def test_variance_components_match_r(self):
        self.assertAlmostEqual(self.fit.sigma_u2, self.ref["sigma_u2"], delta=1e-5)
        self.assertAlmostEqual(self.fit.sigma_e2, self.ref["sigma_e2"], places=6)

    def test_cluster_sizes_unequal(self):
        self.assertGreater(len(set(self.fit.cluster_sizes)), 1)


class FormulaTests(unittest.TestCase):
    def test_star_expansion(self):
        _, a = _fit(_load("trial_unbalanced_synthetic.csv"), formula="arm*time + baseline")
        _, b = _fit(_load("trial_unbalanced_synthetic.csv"), formula=FORMULA)
        self.assertAlmostEqual(a.deviance, b.deviance, places=10)

    def test_explicit_fixed_matches_formula(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design_a = build_design(rows, "outcome", "cluster", formula=FORMULA)
        design_b = build_design(rows, "outcome", "cluster", fixed="arm,time,arm:time,baseline")
        self.assertEqual(design_a.names, design_b.names)
        fit_a = fit_lmm(design_a.matrix, design_a.y, design_a.clusters, design_a.names)
        fit_b = fit_lmm(design_b.matrix, design_b.y, design_b.clusters, design_b.names)
        self.assertAlmostEqual(fit_a.deviance, fit_b.deviance, places=12)

    def test_no_intercept(self):
        intercept, terms = normalise_formula("0 + arm + time")
        self.assertFalse(intercept)
        self.assertEqual([t.label for t in terms], ["arm", "time"])

    def test_minus_one_intercept(self):
        intercept, _ = normalise_formula("arm + time -1")
        self.assertFalse(intercept)

    def test_intercept_only(self):
        intercept, terms = normalise_formula("1")
        self.assertTrue(intercept)
        self.assertEqual(terms, [])

    def test_duplicate_terms_removed(self):
        _, terms = normalise_formula("arm + arm + time")
        self.assertEqual([t.label for t in terms], ["arm", "time"])

    def test_no_intercept_design(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="0 + time")
        self.assertEqual(design.names, ["time"])

    def test_factor_wrapper(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="factor(time) + arm")
        self.assertIn("time6", design.names)
        self.assertIn("armintervention", design.names)

    def test_categorical_coding_uses_reference(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="arm")
        self.assertEqual(design.names, ["(Intercept)", "armintervention"])
        self.assertEqual(design.levels["arm"], ["control", "intervention"])

    def test_missing_rows_counted(self):
        rows = _load("missing_rows_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="arm + time")
        self.assertEqual(design.dropped, 2)
        self.assertEqual(design.n_obs, len(rows) - 2)

    def test_missing_rows_fit(self):
        rows = _load("missing_rows_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="arm + time")
        result = fit_lmm(design.matrix, design.y, design.clusters, design.names,
                         dropped=design.dropped)
        self.assertEqual(result.dropped, 2)
        self.assertGreater(result.n_obs, 100)

    def test_formula_with_lhs_is_accepted_by_normaliser(self):
        intercept, terms = normalise_formula("outcome ~ arm + time")
        self.assertTrue(intercept)
        self.assertEqual([t.label for t in terms], ["arm", "time"])

    def test_empty_formula(self):
        with self.assertRaises(DataError):
            normalise_formula("  ")

    def test_unknown_column(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        with self.assertRaises(DataError):
            build_design(rows, "outcome", "cluster", formula="arm + nonexistent")

    def test_single_level_factor(self):
        rows = [
            {"y": "1", "g": "a", "x": "1.0", "c": "A"},
            {"y": "2", "g": "a", "x": "2.0", "c": "A"},
            {"y": "3", "g": "b", "x": "3.0", "c": "A"},
            {"y": "4", "g": "b", "x": "4.0", "c": "A"},
        ]
        with self.assertRaises(DataError):
            build_design(rows, "y", "g", formula="c")


class EdgeCaseTests(unittest.TestCase):
    def test_two_clusters(self):
        rows = []
        for i in range(8):
            rows.append({"y": str(1 + i + (i // 4)), "g": "a" if i < 4 else "b",
                         "x": str(i)})
        design = build_design(rows, "y", "g", formula="x")
        result = fit_lmm(design.matrix, design.y, design.clusters, design.names)
        self.assertEqual(result.n_clusters, 2)
        self.assertGreaterEqual(result.coefficient("x").df, 1.0)

    def test_zero_between_cluster_variance_recovers_ols(self):
        rows = []
        for i in range(30):
            for j in range(3):
                x = i + j
                noise = 0.001 * ((i * 7 + j) % 5 - 2)
                rows.append({"y": f"{2.0 + 0.5 * x + noise:.9f}", "g": f"g{i % 10}", "x": str(x)})
        design = build_design(rows, "y", "g", formula="x")
        result = fit_lmm(design.matrix, design.y, design.clusters, design.names)
        self.assertLess(result.sigma_u2, 1e-5)
        self.assertAlmostEqual(result.coefficient("x").estimate, 0.5, places=4)

    def test_method_validation(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="arm")
        with self.assertRaises(DataError):
            fit_lmm(design.matrix, design.y, design.clusters, design.names, method="foo")

    def test_length_mismatch(self):
        with self.assertRaises(DataError):
            fit_lmm([[1.0]], [1.0, 2.0], ["a", "b"], ["x"])

    def test_too_few_rows(self):
        rows = [
            {"y": "1", "g": "a", "x": "0"},
            {"y": "2", "g": "b", "x": "1"},
        ]
        with self.assertRaises(DataError):
            build_design(rows, "y", "g", formula="x")

    def test_intercept_only_matches_mean(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="1")
        result = fit_lmm(design.matrix, design.y, design.clusters, design.names)
        mean = sum(design.y) / len(design.y)
        # GLS with a positive variance component is a precision-weighted mean,
        # so it sits close to, but not exactly on, the raw mean.
        self.assertAlmostEqual(result.coefficient("(Intercept)").estimate, mean, delta=0.25)

    def test_dropped_columns_reported(self):
        rows = []
        pairs = [("A", "P"), ("B", "Q"), ("C", "R")]
        for i in range(18):
            a, b = pairs[i % 3]
            rows.append({"y": str(i % 5 + 1), "g": f"g{i % 3}", "a": a, "b": b})
        design = build_design(rows, "y", "g", formula="a*b")
        self.assertIn("aB:bR", design.dropped_columns)
        self.assertIn("aC:bQ", design.dropped_columns)

    def test_duplicate_term_not_repeated(self):
        rows = _load("trial_unbalanced_synthetic.csv")
        design = build_design(rows, "outcome", "cluster", formula="time + time")
        self.assertEqual(design.names.count("time"), 1)


if __name__ == "__main__":
    unittest.main()
