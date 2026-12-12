"""Cross-check the Python engines against the committed R 4.6.1 reference."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from support import ROOT

import sys
sys.path.insert(0, str(ROOT / "scripts"))

import compare_r  # noqa: E402


class CommittedReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref, cls.out = compare_r.collect()

    def test_meta(self):
        self.assertIn("R version 4.6.1", self.ref["meta"]["r_version"])
        self.assertTrue(self.ref["meta"]["nlme_version"])

    def test_relative_tolerance(self):
        for block, rows in self.out.items():
            for label, rvalue, pvalue in rows:
                rel = abs(float(rvalue) - float(pvalue)) / max(abs(float(rvalue)), 1e-300)
                self.assertLess(rel, 1e-6, f"{block} {label}: rel={rel:g}")

    def test_fixed_effects_absolute_tolerance(self):
        for label, rvalue, pvalue in self.out["lmm reml"]:
            if label.startswith(("beta", "SE")):
                self.assertAlmostEqual(float(rvalue), float(pvalue), delta=1e-6)

    def test_loglik_absolute_tolerance(self):
        for block in ("lmm reml", "lmm ml", "lmm unbalanced reml"):
            for label, rvalue, pvalue in self.out[block]:
                if "logLik" in label or label in {"AIC", "BIC"}:
                    self.assertAlmostEqual(float(rvalue), float(pvalue), delta=1e-6)

    def test_icc_absolute_tolerance(self):
        for label, rvalue, pvalue in self.out["icc"]:
            self.assertAlmostEqual(float(rvalue), float(pvalue), delta=1e-9)

    def test_rmanova_absolute_tolerance(self):
        for label, rvalue, pvalue in self.out["rm-anova"]:
            self.assertAlmostEqual(float(rvalue), float(pvalue), delta=1e-9)

    def test_power_absolute_tolerance(self):
        for label, rvalue, pvalue in self.out["cluster-power"]:
            self.assertAlmostEqual(float(rvalue), float(pvalue), delta=1e-9)

    def test_lrt_ratio_matches(self):
        fit = compare_r.lmm("examples/trial_longitudinal_synthetic.csv", "reml")
        self.assertAlmostEqual(fit.lrt["chi2"], self.ref["lmm_lrt"]["l_ratio"], places=6)

    def test_documented_table_exists(self):
        text = (ROOT / "docs/r-crosscheck.md").read_text()
        self.assertIn("Largest relative difference", text)
        self.assertIn("nlme", text)


class LiveRTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("Rscript"), "Rscript is not installed")
    def test_live_r_matches_committed_json(self):
        committed = json.loads((ROOT / "docs/r-crosscheck.json").read_text())
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "r.json"
            proc = subprocess.run(
                ["Rscript", str(ROOT / "examples/r_cross_check.R"), str(out)],
                cwd=str(ROOT), capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            fresh = json.loads(out.read_text())
        for key in ("lmm_main", "lmm_unbalanced", "icc", "rmanova", "power"):
            self.assertEqual(json.loads(json.dumps(fresh[key])).keys(),
                             json.loads(json.dumps(committed[key])).keys())
        self.assertAlmostEqual(fresh["icc"]["icc"], committed["icc"]["icc"], places=12)
        self.assertAlmostEqual(fresh["rmanova"]["f_stat"], committed["rmanova"]["f_stat"], places=10)
        self.assertAlmostEqual(fresh["lmm_main"]["reml"]["deviance"],
                               committed["lmm_main"]["reml"]["deviance"], places=8)


if __name__ == "__main__":
    unittest.main()
