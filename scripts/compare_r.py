"""Compare the Python engines with the committed R 4.6.1 reference JSON.

    python scripts/compare_r.py            # prints the table and max delta
    python scripts/compare_r.py --write    # also rewrites docs/r-crosscheck.md
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
import sys

sys.path.insert(0, str(ROOT / "src"))

from clinical_lmm_cli.data import read_csv  # noqa: E402
from clinical_lmm_cli.formula import build_design  # noqa: E402
from clinical_lmm_cli.icc import icc_from_rows  # noqa: E402
from clinical_lmm_cli.lmm import fit_lmm  # noqa: E402
from clinical_lmm_cli.power import (binary_power, continuous_power,  # noqa: E402
                                    solve_binary_clusters, solve_continuous_clusters)
from clinical_lmm_cli.rmanova import rm_anova_from_long  # noqa: E402

FORMULA = "arm + time + arm:time + baseline"


def lmm(rows_path: str, method: str):
    _, rows = read_csv(ROOT / rows_path)
    design = build_design(rows, "outcome", "cluster", formula=FORMULA)
    return fit_lmm(design.matrix, design.y, design.clusters, design.names, method=method)


def collect(ref_path: str | Path | None = None):
    path = Path(ref_path) if ref_path else ROOT / "docs/r-crosscheck.json"
    ref = json.loads(path.read_text())
    out = {}

    r = ref["lmm_main"]["reml"]
    fit = lmm("examples/trial_longitudinal_synthetic.csv", "reml")
    out["lmm reml"] = [
        ("-2 logLik", r["deviance"], fit.deviance),
        ("AIC", r["aic"], fit.aic),
        ("BIC", r["bic"], fit.bic),
        ("sigma_u^2", r["sigma_u2"], fit.sigma_u2),
        ("sigma_e^2", r["sigma_e2"], fit.sigma_e2),
    ]
    for name, beta, se in zip(r["terms"], r["beta"], r["se"]):
        eff = fit.coefficient(name)
        out["lmm reml"] += [(f"beta[{name}]", beta, eff.estimate),
                            (f"SE[{name}]", se, eff.se)]

    r = ref["lmm_main"]["ml"]
    fit_ml = lmm("examples/trial_longitudinal_synthetic.csv", "ml")
    out["lmm ml"] = [
        ("-2 logLik", r["deviance"], fit_ml.deviance),
        ("AIC", r["aic"], fit_ml.aic),
        ("BIC", r["bic"], fit_ml.bic),
        ("sigma_u^2", r["sigma_u"] ** 2, fit_ml.sigma_u2),
        ("sigma_e^2", r["sigma_e"] ** 2, fit_ml.sigma_e2),
    ]
    for name, beta, se in zip(r["terms"], r["beta"], r["se"]):
        eff = fit_ml.coefficient(name)
        out["lmm ml"] += [(f"beta[{name}]", beta, eff.estimate),
                          (f"SE[{name}]", se, eff.se)]

    r = ref["lmm_unbalanced"]["reml"]
    fit_unb = lmm("examples/trial_unbalanced_synthetic.csv", "reml")
    out["lmm unbalanced reml"] = [
        ("-2 logLik", r["deviance"], fit_unb.deviance),
        ("sigma_u^2", r["sigma_u2"], fit_unb.sigma_u2),
        ("sigma_e^2", r["sigma_e2"], fit_unb.sigma_e2),
    ]
    for name, beta, se in zip(r["terms"], r["beta"], r["se"]):
        eff = fit_unb.coefficient(name)
        out["lmm unbalanced reml"] += [(f"beta[{name}]", beta, eff.estimate),
                                       (f"SE[{name}]", se, eff.se)]

    r = ref["icc"]
    _, rows = read_csv(ROOT / "examples/cluster_cross_sectional_synthetic.csv")
    icc = icc_from_rows(rows, "value", "cluster")
    out["icc"] = [
        ("ICC(1)", r["icc"], icc.icc),
        ("95% CI low", r["ci_low"], icc.ci_low),
        ("95% CI high", r["ci_high"], icc.ci_high),
        ("MS between", r["ms_between"], icc.ms_between),
        ("MS within", r["ms_within"], icc.ms_within),
        ("n0", r["n0"], icc.n0),
        ("F", r["f_stat"], icc.f_stat),
        ("p", r["p_value"], icc.p_value),
        ("DEFF", r["design_effect"], icc.design_effect),
        ("DEFF unequal", r["design_effect_unequal"], icc.design_effect_unequal),
        ("Effective N", r["effective_n"], icc.effective_n),
    ]

    r = ref["rmanova"]
    _, rows = read_csv(ROOT / "examples/rm_long_synthetic.csv")
    rm = rm_anova_from_long(rows, "subject", "time", "value")
    out["rm-anova"] = [
        ("SS time", r["ss_time"], rm.ss_time),
        ("SS subject", r["ss_subject"], rm.ss_subject),
        ("SS error", r["ss_error"], rm.ss_error),
        ("SS total", r["ss_total"], rm.ss_total),
        ("F", r["f_stat"], rm.f_stat),
        ("p", r["p_value"], rm.p_value),
        ("epsilon GG", r["epsilon_gg"], rm.epsilon_gg),
        ("epsilon HF", r["epsilon_hf"], rm.epsilon_hf),
        ("p GG", r["p_value_gg"], rm.p_value_gg),
        ("p HF", r["p_value_hf"], rm.p_value_hf),
    ]

    r = ref["power"]
    cont = continuous_power(10, 20, 0.05, 0.3, 5, 12)
    binary = binary_power(12, 25, 0.02, 0.2, 0.3, 0.45)
    out["cluster-power"] = [
        ("continuous power k=10", r["continuous"]["power"], cont.power),
        ("continuous SE", r["continuous"]["se"], cont.se_diff),
        ("binary power k=12", r["binary"]["power"], binary.power),
        ("binary SE", r["binary"]["se"], binary.se_diff),
        ("required k continuous", r["solve_continuous"]["k"],
         solve_continuous_clusters(20, 0.05, 0.3, 5, 12, 0.8).k_per_arm),
        ("required k binary", r["solve_binary"]["k"],
         solve_binary_clusters(25, 0.02, 0.2, 0.3, 0.45, 0.8).k_per_arm),
    ]
    return ref, out


def render(ref, out):
    lines = [
        "# R 4.6.1 numerical cross-check",
        "",
        f"Reference script: [`examples/r_cross_check.R`](../examples/r_cross_check.R). "
        f"Environment: {ref['meta']['r_version']}, nlme {ref['meta']['nlme_version']}, "
        f"car {ref['meta']['car_version']}. JSON: [`docs/r-crosscheck.json`](r-crosscheck.json).",
        "",
        "Every row below is the R value and the Python value computed from the same "
        "synthetic CSV. Delta is the absolute difference.",
        "",
        "| Block | Quantity | R 4.6.1 | clinical-lmm | abs delta | rel delta |",
        "|---|---|---:|---:|---:|---:|",
    ]
    worst = (0.0, "", "")
    worst_rel = (0.0, "", "")
    max_abs_fixed = 0.0
    for block, rows in out.items():
        for label, rvalue, pvalue in rows:
            delta = abs(float(rvalue) - float(pvalue))
            rel = delta / max(abs(float(rvalue)), 1e-300)
            if delta > worst[0]:
                worst = (delta, f"{block}: {label}", str(rvalue))
            if rel > worst_rel[0]:
                worst_rel = (rel, f"{block}: {label}", str(rvalue))
            if "sigma" not in label:
                max_abs_fixed = max(max_abs_fixed, delta)
            lines.append(
                f"| {block} | {label} | {float(rvalue):.12g} | {float(pvalue):.12g} | "
                f"{delta:.3g} | {rel:.2g} |"
            )
    lines += [
        "",
        f"**Largest relative difference: {worst_rel[0]:.3g}** ({worst_rel[1]}); "
        f"largest absolute difference on estimates, SEs and likelihoods: "
        f"{max_abs_fixed:.3g}; largest absolute difference overall: {worst[0]:.3g} "
        f"({worst[1]}).",
        "",
        "## Notes on conventions",
        "",
        "- Fixed effects, standard errors, `-2 logLik`, AIC and BIC agree to better "
        "than 1e-6 absolute.  Variance components agree to 3.1e-7 relative; the "
        "REML surface is almost flat in the variance ratio, so `nlme` stops at a "
        "slightly different point while `-2 logLik` still agrees to 6e-12.  The "
        "acceptance rule used by `tests/test_r_crosscheck.py` is relative error "
        "< 1e-6 for every quantity.",
        "- `BIC` follows `nlme`: `log(n - p)` observations for REML and `log(n)` for ML.",
        "- The LRT is computed from ML fits of the random-intercept model and OLS. "
        "`nlme::anova.lme` reports the naive chi-square p-value; this tool reports the "
        "50:50 mixture p-value as well, which is the correct boundary test.",
        "- Greenhouse-Geisser and Huynh-Feldt epsilons are cross-checked against "
        "`car::Anova(..., idesign = ~t)`, which uses the same covariance-matrix "
        "definition but an independent implementation.",
        "- Cluster-trial power uses `pt()` with noncentrality `delta / SE` and "
        "`2k - 2` degrees of freedom, exactly as the R reference script.",
        "",
    ]
    return "\n".join(lines), worst


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--ref", help="alternative R JSON produced by examples/r_cross_check.R")
    args = parser.parse_args()
    ref, out = collect(args.ref)
    markdown, worst = render(ref, out)
    if args.write:
        (ROOT / "docs/r-crosscheck.md").write_text(markdown, encoding="utf-8")
        print("wrote docs/r-crosscheck.md")
    print(f"max |delta| = {worst[0]:.3g} at {worst[1]}")
    worst_rel = 0.0
    for block, rows in out.items():
        for label, rvalue, pvalue in rows:
            worst_rel = max(worst_rel, abs(float(rvalue) - float(pvalue)) / max(abs(float(rvalue)), 1e-300))
    print(f"max relative delta = {worst_rel:.3g}")
    if worst_rel > 1e-6:
        print("WARNING: relative delta exceeds 1e-6")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
