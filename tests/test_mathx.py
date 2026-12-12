"""Distribution and special-function tests."""

import math
import unittest

from support import ROOT  # noqa: F401  (ensures src is on sys.path)

from clinical_lmm_cli import mathx


class NormalTests(unittest.TestCase):
    def test_cdf_zero(self):
        self.assertAlmostEqual(mathx.norm_cdf(0.0), 0.5, places=15)

    def test_cdf_196(self):
        self.assertAlmostEqual(mathx.norm_cdf(1.959963984540054), 0.975, places=13)

    def test_tail_symmetry(self):
        self.assertAlmostEqual(mathx.norm_cdf(-1.3), 1.0 - mathx.norm_cdf(1.3), places=15)

    def test_ppf_roundtrip(self):
        for p in (0.001, 0.05, 0.5, 0.9, 0.975, 0.999):
            self.assertAlmostEqual(mathx.norm_cdf(mathx.norm_ppf(p)), p, places=12)

    def test_ppf_rejects_boundary(self):
        with self.assertRaises(ValueError):
            mathx.norm_ppf(0.0)
        with self.assertRaises(ValueError):
            mathx.norm_ppf(1.0)


class BetaGammaTests(unittest.TestCase):
    def test_betai_uniform(self):
        self.assertAlmostEqual(mathx.betai(1, 1, 0.37), 0.37, places=14)

    def test_betai_complement(self):
        a, b, x = 3.2, 7.4, 0.41
        self.assertAlmostEqual(mathx.betai(a, b, x) + mathx.betai(b, a, 1 - x), 1.0, places=13)

    def test_betai_edges(self):
        self.assertEqual(mathx.betai(2, 3, 0.0), 0.0)
        self.assertEqual(mathx.betai(2, 3, 1.0), 1.0)

    def test_gammaincc_exponential(self):
        self.assertAlmostEqual(mathx.gammaincc(1.0, 2.0), math.exp(-2.0), places=14)

    def test_chi2_sf_df1_matches_erfc(self):
        x = 3.841458820694124
        self.assertAlmostEqual(mathx.chi2_sf(x, 1.0), math.erfc(math.sqrt(x / 2)), places=15)

    def test_chi2_sf_known(self):
        self.assertAlmostEqual(mathx.chi2_sf(3.841458820694124, 1), 0.05, places=13)

    def test_chi2_sf_df4(self):
        self.assertAlmostEqual(mathx.chi2_sf(9.487729036781154, 4), 0.05, places=12)


class TTests(unittest.TestCase):
    def test_two_sided_p(self):
        self.assertAlmostEqual(mathx.t_sf2(2.0, 10), 0.07338803477074045, places=13)

    def test_p_symmetry(self):
        self.assertAlmostEqual(mathx.t_sf2(2.0, 10), mathx.t_sf2(-2.0, 10), places=15)

    def test_p_zero_is_one(self):
        self.assertAlmostEqual(mathx.t_sf2(0.0, 7), 1.0, places=15)

    def test_quantile_975_10(self):
        self.assertAlmostEqual(mathx.t_quantile(0.975, 10), 2.228138851986274, places=11)

    def test_quantile_975_1(self):
        self.assertAlmostEqual(mathx.t_quantile(0.975, 1), 12.7062047361747, places=10)

    def test_quantile_rejects_low_p(self):
        with self.assertRaises(ValueError):
            mathx.t_quantile(0.4, 10)

    def test_crit_two_sided(self):
        self.assertAlmostEqual(mathx.t_crit_two_sided(0.05, 18), 2.1009220402410386, places=11)

    def test_infinite_t(self):
        self.assertEqual(mathx.t_sf2(math.inf, 10), 0.0)
        self.assertEqual(mathx.t_sf2(-math.inf, 10), 0.0)

    def test_df_must_be_positive(self):
        with self.assertRaises(ValueError):
            mathx.t_sf2(1.0, 0)


class FTests(unittest.TestCase):
    def test_f_sf_known(self):
        self.assertAlmostEqual(
            mathx.f_sf(5.782762728830712, 31, 332), 2.00060104984089e-17, places=27
        )

    def test_f_quantile_upper(self):
        self.assertAlmostEqual(mathx.f_quantile(0.975, 31, 332), 1.600903025632824, places=10)

    def test_f_quantile_lower(self):
        self.assertAlmostEqual(mathx.f_quantile(0.025, 31, 332), 0.5563343498982513, places=10)

    def test_f_quantile_roundtrip(self):
        for p in (0.01, 0.2, 0.5, 0.8, 0.99):
            q = mathx.f_quantile(p, 5, 40)
            self.assertAlmostEqual(1.0 - mathx.f_sf(q, 5, 40), p, places=11)

    def test_f_zero(self):
        self.assertEqual(mathx.f_sf(0.0, 3, 10), 1.0)


class NoncentralTTests(unittest.TestCase):
    def test_central_equivalence(self):
        self.assertAlmostEqual(mathx.nc_t_cdf(1.2, 12, 0.0), 1.0 - mathx.t_sf2(1.2, 12) / 2, places=12)

    def test_known_1(self):
        self.assertAlmostEqual(mathx.nc_t_cdf(1.5, 10, 1.0), 0.669516848215278, places=11)

    def test_known_2(self):
        self.assertAlmostEqual(mathx.nc_t_cdf(-0.5, 4, 2.0), 0.00741740652688461, places=11)

    def test_known_large_df(self):
        self.assertAlmostEqual(mathx.nc_t_cdf(2.5, 398, 3.0), 0.308672551610022, places=10)

    def test_monotone_in_t(self):
        previous = 0.0
        for t in (-2.0, -1.0, 0.0, 1.0, 2.0, 4.0):
            value = mathx.nc_t_cdf(t, 25, 1.5)
            self.assertGreater(value, previous)
            previous = value

    def test_monotone_in_ncp(self):
        values = [mathx.nc_t_cdf(1.0, 30, ncp) for ncp in (0.0, 0.5, 1.0, 2.0)]
        self.assertEqual(values, sorted(values, reverse=True))

    def test_tail_complement(self):
        self.assertAlmostEqual(mathx.nc_t_sf(1.5, 10, 1.0), 1 - 0.669516848215278, places=11)

    def test_power_known(self):
        power = mathx.t_test_power(5.0, 1.713942822850284, 18, 0.05)
        self.assertAlmostEqual(power, 0.787793890425242, places=11)

    def test_power_zero_effect(self):
        self.assertAlmostEqual(mathx.t_test_power(0.0, 1.0, 20, 0.05), 0.05, places=6)

    def test_power_rejects_zero_se(self):
        with self.assertRaises(ValueError):
            mathx.t_test_power(1.0, 0.0, 10, 0.05)

    def test_power_increases_with_effect(self):
        values = [mathx.t_test_power(d, 1.0, 20, 0.05) for d in (1.0, 2.0, 3.0, 4.0)]
        self.assertEqual(values, sorted(values))


class SummaryTests(unittest.TestCase):
    def test_mean_variance(self):
        values = [1.0, 2.0, 3.0, 4.0]
        self.assertAlmostEqual(mathx.mean(values), 2.5, places=15)
        self.assertAlmostEqual(mathx.variance(values), 5.0 / 3.0, places=15)

    def test_sd_single_value(self):
        self.assertEqual(mathx.sd([3.0]), 0.0)

    def test_variance_ddof_guard(self):
        self.assertEqual(mathx.variance([1.0], ddof=1), 0.0)


if __name__ == "__main__":
    unittest.main()
