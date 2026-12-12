"""End-to-end CLI tests (subprocess, JSON and file outputs)."""

import json
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

from support import EXAMPLES, ROOT, run_cli

TRIAL = str(EXAMPLES / "trial_longitudinal_synthetic.csv")
TRIAL_UNBALANCED = str(EXAMPLES / "trial_unbalanced_synthetic.csv")
CROSS = str(EXAMPLES / "cluster_cross_sectional_synthetic.csv")
RM = str(EXAMPLES / "rm_long_synthetic.csv")


class VersionTests(unittest.TestCase):
    def test_version_flag(self):
        proc = run_cli("--version")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("clinical-lmm 1.0.0", proc.stdout)

    def test_no_command_fails(self):
        proc = run_cli()
        self.assertEqual(proc.returncode, 2)

    def test_help(self):
        proc = run_cli("--help")
        self.assertEqual(proc.returncode, 0)
        for command in ("icc", "cluster-power", "lmm", "rm-anova", "plot-trajectory", "plot-icc"):
            self.assertIn(command, proc.stdout)


class EnginesTests(unittest.TestCase):
    def test_json(self):
        proc = run_cli("engines", "--json")
        self.assertEqual(proc.returncode, 0)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["version"], "1.0.0")
        self.assertEqual(payload["runtime_dependencies"], [])
        names = [e["name"] for e in payload["engines"]]
        self.assertEqual(names, ["icc", "cluster-power", "lmm", "rm-anova",
                                 "plot-trajectory", "plot-icc"])

    def test_text(self):
        proc = run_cli("engines")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("0 runtime dependencies", proc.stdout)
        self.assertIn("nlme::lme", proc.stdout)

    def test_every_engine_has_reference(self):
        payload = json.loads(run_cli("engines", "--json").stdout)
        for engine in payload["engines"]:
            self.assertTrue(engine["r_reference"])
            self.assertTrue(engine["inputs"])
            self.assertTrue(engine["outputs"])


class ICCTests(unittest.TestCase):
    def test_json_values(self):
        proc = run_cli("icc", "--input", CROSS, "--value", "value",
                       "--cluster", "cluster", "--json")
        self.assertEqual(proc.returncode, 0)
        payload = json.loads(proc.stdout)
        self.assertAlmostEqual(payload["result"]["icc"], 0.29638033937141983, places=10)
        self.assertEqual(payload["clusters"][0]["cluster"], "SYN-K01")

    def test_text(self):
        proc = run_cli("icc", "--input", CROSS, "--value", "value", "--cluster", "cluster")
        self.assertIn("ICC(1)", proc.stdout)
        self.assertIn("Design effect", proc.stdout)

    def test_r_code(self):
        proc = run_cli("icc", "--input", CROSS, "--value", "value",
                       "--cluster", "cluster", "--r-code")
        self.assertIn("aov(", proc.stdout)
        self.assertIn("qf(", proc.stdout)

    def test_json_includes_r_code(self):
        payload = json.loads(run_cli("icc", "--input", CROSS, "--value", "value",
                                     "--cluster", "cluster", "--r-code", "--json").stdout)
        self.assertIn("MSB", payload["r_code"])

    def test_alpha_changes_ci(self):
        a = json.loads(run_cli("icc", "--input", CROSS, "--value", "value", "--cluster",
                               "cluster", "--alpha", "0.01", "--json").stdout)
        b = json.loads(run_cli("icc", "--input", CROSS, "--value", "value", "--cluster",
                               "cluster", "--alpha", "0.10", "--json").stdout)
        self.assertLess(a["result"]["icc_ci_low"], b["result"]["icc_ci_low"])

    def test_missing_file(self):
        proc = run_cli("icc", "--input", "/nonexistent.csv", "--value", "v", "--cluster", "c")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("not found", proc.stderr)

    def test_missing_column(self):
        proc = run_cli("icc", "--input", CROSS, "--value", "nope", "--cluster", "cluster")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("column", proc.stderr)


class PowerTests(unittest.TestCase):
    def test_continuous_solve(self):
        payload = json.loads(run_cli(
            "cluster-power", "--mean0", "10", "--mean1", "15", "--sd", "12",
            "--m", "20", "--icc", "0.05", "--cv", "0.3", "--json").stdout)
        self.assertEqual(payload["result"]["clusters_per_arm"], 11)
        self.assertAlmostEqual(payload["result"]["power"], 0.8289323553979072, places=6)

    def test_continuous_power(self):
        payload = json.loads(run_cli(
            "cluster-power", "--mean0", "10", "--mean1", "15", "--sd", "12",
            "--m", "20", "--icc", "0.05", "--cv", "0.3",
            "--clusters-per-arm", "10", "--json").stdout)
        self.assertAlmostEqual(payload["result"]["power"], 0.7877938904252423, places=9)

    def test_binary_solve(self):
        payload = json.loads(run_cli(
            "cluster-power", "--endpoint", "binary", "--p0", "0.30", "--p1", "0.45",
            "--m", "25", "--icc", "0.02", "--cv", "0.2", "--json").stdout)
        self.assertEqual(payload["result"]["clusters_per_arm"], 11)

    def test_binary_power(self):
        payload = json.loads(run_cli(
            "cluster-power", "--endpoint", "binary", "--p0", "0.30", "--p1", "0.45",
            "--m", "25", "--icc", "0.02", "--cv", "0.2",
            "--clusters-per-arm", "12", "--json").stdout)
        self.assertAlmostEqual(payload["result"]["power"], 0.8500899687958056, places=9)

    def test_missing_effect_arguments(self):
        proc = run_cli("cluster-power", "--m", "20", "--icc", "0.05")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("--mean0", proc.stderr)

    def test_text_output(self):
        proc = run_cli("cluster-power", "--mean0", "10", "--mean1", "15", "--sd", "12",
                       "--m", "20", "--icc", "0.05")
        self.assertIn("Clusters per arm", proc.stdout)

    def test_r_code(self):
        proc = run_cli("cluster-power", "--mean0", "10", "--mean1", "15", "--sd", "12",
                       "--m", "20", "--icc", "0.05", "--r-code")
        self.assertIn("qt(1 - alpha / 2, df)", proc.stdout)


class LMMTests(unittest.TestCase):
    def test_formula_matches_r(self):
        payload = json.loads(run_cli(
            "lmm", "--input", TRIAL,
            "--formula", "outcome ~ arm + time + arm:time + baseline",
            "--cluster", "cluster", "--json").stdout)
        self.assertAlmostEqual(payload["result"]["deviance"], 6420.171336875897, places=6)
        self.assertAlmostEqual(payload["result"]["sigma_u2"], 10.939926693136, delta=1e-5)

    def test_explicit_fixed_equals_formula(self):
        a = json.loads(run_cli("lmm", "--input", TRIAL, "--formula",
                               "outcome ~ arm + time + arm:time + baseline",
                               "--cluster", "cluster", "--json").stdout)
        b = json.loads(run_cli("lmm", "--input", TRIAL, "--outcome", "outcome",
                               "--fixed", "arm,time,arm:time,baseline",
                               "--cluster", "cluster", "--json").stdout)
        self.assertAlmostEqual(a["result"]["deviance"], b["result"]["deviance"], places=8)

    def test_ml_method(self):
        payload = json.loads(run_cli("lmm", "--input", TRIAL, "--formula",
                                     "outcome ~ arm + time + arm:time + baseline",
                                     "--cluster", "cluster", "--method", "ml",
                                     "--json").stdout)
        self.assertEqual(payload["result"]["method"], "ml")
        self.assertAlmostEqual(payload["result"]["deviance"], 6408.303233778491, places=5)

    def test_unbalanced_dataset(self):
        payload = json.loads(run_cli("lmm", "--input", TRIAL_UNBALANCED, "--formula",
                                     "outcome ~ arm + time + arm:time + baseline",
                                     "--cluster", "cluster", "--json").stdout)
        self.assertEqual(payload["result"]["n_clusters"], 20)
        self.assertAlmostEqual(payload["result"]["deviance"], 4346.566014091041, places=5)

    def test_text_output(self):
        proc = run_cli("lmm", "--input", TRIAL, "--formula",
                       "outcome ~ arm + time + arm:time + baseline",
                       "--cluster", "cluster")
        self.assertIn("Random-intercept linear mixed model", proc.stdout)
        self.assertIn("Satterthwaite", proc.stdout)
        self.assertIn("LRT vs OLS", proc.stdout)

    def test_r_code(self):
        proc = run_cli("lmm", "--input", TRIAL, "--formula",
                       "outcome ~ arm + time + arm:time + baseline",
                       "--cluster", "cluster", "--r-code")
        self.assertIn("library(nlme)", proc.stdout)
        self.assertIn("random = ~ 1 | cluster", proc.stdout)

    def test_missing_outcome(self):
        proc = run_cli("lmm", "--input", TRIAL, "--cluster", "cluster", "--fixed", "arm")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("--outcome", proc.stderr)

    def test_missing_formula(self):
        proc = run_cli("lmm", "--input", TRIAL, "--outcome", "outcome", "--cluster", "cluster")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("--formula", proc.stderr)

    def test_dropped_rows_reported(self):
        payload = json.loads(run_cli("lmm", "--input", str(EXAMPLES / "missing_rows_synthetic.csv"),
                                     "--formula", "outcome ~ arm + time",
                                     "--cluster", "cluster", "--json").stdout)
        self.assertEqual(payload["result"]["dropped_rows"], 2)


class RMAnovaTests(unittest.TestCase):
    def test_json(self):
        payload = json.loads(run_cli("rm-anova", "--input", RM, "--subject", "subject",
                                     "--time", "time", "--value", "value", "--json").stdout)
        self.assertAlmostEqual(payload["result"]["epsilon_gg"], 0.6160960939015806, places=9)
        self.assertAlmostEqual(payload["result"]["f_stat"], 195.62982980170526, places=7)

    def test_text(self):
        proc = run_cli("rm-anova", "--input", RM, "--subject", "subject",
                       "--time", "time", "--value", "value")
        self.assertIn("Greenhouse-Geisser epsilon", proc.stdout)
        self.assertIn("Huynh-Feldt epsilon", proc.stdout)

    def test_r_code(self):
        proc = run_cli("rm-anova", "--input", RM, "--subject", "subject",
                       "--time", "time", "--value", "value", "--r-code")
        self.assertIn("Error(", proc.stdout)
        self.assertIn("epsilon_GG", proc.stdout)

    def test_missing_column(self):
        proc = run_cli("rm-anova", "--input", RM, "--subject", "nope",
                       "--time", "time", "--value", "value")
        self.assertEqual(proc.returncode, 2)


class PlotTests(unittest.TestCase):
    def test_trajectory(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "traj.svg"
            payload = json.loads(run_cli(
                "plot-trajectory", "--input", TRIAL, "--time", "time", "--value", "outcome",
                "--group", "arm", "--out", str(out), "--spaghetti", "--json").stdout)
            self.assertTrue(out.exists())
            self.assertEqual(payload["bytes"], out.stat().st_size)
            ET.fromstring(out.read_text())
            self.assertIn("n=", out.read_text())

    def test_trajectory_without_spaghetti(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "traj.svg"
            run_cli("plot-trajectory", "--input", TRIAL, "--time", "time",
                    "--value", "outcome", "--group", "arm", "--out", str(out))
            self.assertTrue(out.exists())

    def test_plot_icc(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "icc.svg"
            payload = json.loads(run_cli(
                "plot-icc", "--input", CROSS, "--value", "value", "--cluster", "cluster",
                "--out", str(out), "--json").stdout)
            self.assertTrue(out.exists())
            self.assertEqual(payload["clusters"], 32)
            ET.fromstring(out.read_text())

    def test_trajectory_creates_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "nested" / "dir" / "traj.svg"
            proc = run_cli("plot-trajectory", "--input", TRIAL, "--time", "time",
                           "--value", "outcome", "--group", "arm", "--out", str(out))
            self.assertEqual(proc.returncode, 0)
            self.assertTrue(out.exists())

    def test_bad_group_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            proc = run_cli("plot-trajectory", "--input", TRIAL, "--time", "time",
                           "--value", "outcome", "--group", "nope",
                           "--out", str(Path(tmp) / "x.svg"))
            self.assertEqual(proc.returncode, 2)


class DeterminismTests(unittest.TestCase):
    def test_icc_json_stable(self):
        args = ("icc", "--input", CROSS, "--value", "value", "--cluster", "cluster", "--json")
        self.assertEqual(run_cli(*args).stdout, run_cli(*args).stdout)

    def test_lmm_json_stable(self):
        args = ("lmm", "--input", TRIAL, "--formula",
                "outcome ~ arm + time + arm:time + baseline",
                "--cluster", "cluster", "--json")
        self.assertEqual(run_cli(*args).stdout, run_cli(*args).stdout)

    def test_json_float_precision(self):
        payload = json.loads(run_cli("lmm", "--input", TRIAL, "--formula",
                                     "outcome ~ arm + time + arm:time + baseline",
                                     "--cluster", "cluster", "--json").stdout)

        def walk(node):
            if isinstance(node, float):
                self.assertEqual(node, float(f"{node:.12g}"))
            elif isinstance(node, dict):
                for value in node.values():
                    walk(value)
            elif isinstance(node, list):
                for value in node:
                    walk(value)

        walk(payload)

    def test_svg_stable(self):
        with tempfile.TemporaryDirectory() as tmp:
            a = Path(tmp) / "a.svg"
            b = Path(tmp) / "b.svg"
            for out in (a, b):
                run_cli("plot-trajectory", "--input", TRIAL, "--time", "time",
                        "--value", "outcome", "--group", "arm", "--spaghetti",
                        "--out", str(out))
            self.assertEqual(a.read_text(), b.read_text())


if __name__ == "__main__":
    unittest.main()
