"""Command-line interface for clinical-lmm."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

from . import __version__, jsonout, rcode, report, svg
from .data import DataError, is_missing, read_csv, require_columns, to_float
from .engines import engines_payload
from .formula import build_design
from .icc import icc_from_rows
from .lmm import fit_lmm
from .power import (binary_power, continuous_power, solve_binary_clusters,
                    solve_continuous_clusters)
from .rmanova import rm_anova_from_long


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clinical-lmm",
        description=(
            "Zero-dependency longitudinal, cluster-trial and repeated-measures "
            "statistics for clinical research (synthetic-data demonstration tool)."
        ),
    )
    parser.add_argument("--version", action="version", version=f"clinical-lmm {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("icc", help="one-way random-effects ICC(1)")
    p.add_argument("--input", required=True)
    p.add_argument("--value", required=True)
    p.add_argument("--cluster", required=True)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--json", action="store_true")
    p.add_argument("--r-code", action="store_true")

    p = sub.add_parser("cluster-power", help="cluster-RCT power / sample size")
    p.add_argument("--endpoint", choices=["continuous", "binary"], default="continuous")
    p.add_argument("--mean0", type=float)
    p.add_argument("--mean1", type=float)
    p.add_argument("--sd", type=float)
    p.add_argument("--p0", type=float)
    p.add_argument("--p1", type=float)
    p.add_argument("--m", type=float, required=True, help="mean cluster size")
    p.add_argument("--icc", type=float, required=True)
    p.add_argument("--cv", type=float, default=0.0, help="CV of cluster size")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--power", type=float, default=0.8, help="target power when solving for clusters")
    p.add_argument("--clusters-per-arm", type=int, help="compute power for this many clusters per arm")
    p.add_argument("--json", action="store_true")
    p.add_argument("--r-code", action="store_true")

    p = sub.add_parser("lmm", help="random-intercept linear mixed model")
    p.add_argument("--input", required=True)
    p.add_argument("--formula", help='e.g. "outcome ~ arm + time + arm:time + baseline"')
    p.add_argument("--outcome")
    p.add_argument("--cluster", required=True)
    p.add_argument("--fixed", help="comma-separated fixed effects when --formula is omitted")
    p.add_argument("--method", choices=["reml", "ml"], default="reml")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--json", action="store_true")
    p.add_argument("--r-code", action="store_true")

    p = sub.add_parser("rm-anova", help="one-way repeated-measures ANOVA")
    p.add_argument("--input", required=True)
    p.add_argument("--subject", required=True)
    p.add_argument("--time", required=True)
    p.add_argument("--value", required=True)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--json", action="store_true")
    p.add_argument("--r-code", action="store_true")

    p = sub.add_parser("plot-trajectory", help="SVG trajectory plot")
    p.add_argument("--input", required=True)
    p.add_argument("--time", required=True)
    p.add_argument("--value", required=True)
    p.add_argument("--group", required=True)
    p.add_argument("--subject", help="draw faint per-subject spaghetti lines")
    p.add_argument("--out", required=True)
    p.add_argument("--title", default="Longitudinal trajectories")
    p.add_argument("--subtitle")
    p.add_argument("--spaghetti", action="store_true")
    p.add_argument("--json", action="store_true")

    p = sub.add_parser("plot-icc", help="SVG caterpillar plot of cluster means")
    p.add_argument("--input", required=True)
    p.add_argument("--value", required=True)
    p.add_argument("--cluster", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--title", default="Cluster means")
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--json", action="store_true")

    p = sub.add_parser("engines", help="list analytical engines")
    p.add_argument("--json", action="store_true")

    return parser


def _fmt_group_series(rows, time_col: str, value_col: str, group_col: str,
                      subject_col: str | None):
    groups: dict[str, dict] = {}
    for row in rows:
        if is_missing(row.get(group_col)) or is_missing(row.get(time_col)):
            continue
        name = row[group_col]
        entry = groups.setdefault(name, {"name": name, "values": {}, "subjects": {}})
        if is_missing(row.get(value_col)):
            continue
        try:
            t = float(row[time_col])
        except ValueError as exc:
            raise DataError(f"time column '{time_col}' must be numeric for plotting") from exc
        v = to_float(row[value_col], value_col)
        entry["values"].setdefault(t, []).append(v)
        if subject_col and not is_missing(row.get(subject_col)):
            entry["subjects"].setdefault(row[subject_col], []).append((t, v))

    from . import mathx

    out = []
    for name, entry in groups.items():
        points = []
        for t in sorted(entry["values"]):
            vals = entry["values"][t]
            n = len(vals)
            mean = sum(vals) / n
            if n > 1:
                sd = mathx.sd(vals)
                se = sd / math.sqrt(n)
                crit = mathx.t_crit_two_sided(0.05, n - 1)
            else:
                sd = se = crit = 0.0
            points.append((t, mean, mean - crit * se, mean + crit * se, float(n)))
        subjects = []
        for sid, pts in entry["subjects"].items():
            subjects.append((sid, sorted(pts)))
        out.append({"name": name, "points": points, "subjects": subjects})
    out.sort(key=lambda g: g["name"])
    if not out:
        raise DataError("no plottable groups")
    return out


def _run(args) -> int:
    if args.command == "engines":
        payload = engines_payload()
        if args.json:
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(f"clinical-lmm {payload['version']}  (Python {payload['python']}, "
                  f"{len(payload['engines'])} engines, 0 runtime dependencies)")
            for engine in payload["engines"]:
                print(f"\n  {engine['name']}")
                print(f"    {engine['summary']}")
                print(f"    R reference: {engine['r_reference']}")
        return 0

    if args.command == "icc":
        fieldnames, rows = read_csv(args.input)
        require_columns(rows, [args.value, args.cluster])
        result = icc_from_rows(rows, args.value, args.cluster, alpha=args.alpha)
        payload = {
            "command": "icc",
            "version": __version__,
            "input": str(Path(args.input)),
            "value": args.value,
            "cluster": args.cluster,
            "result": result.as_dict(),
            "clusters": [
                {
                    "cluster": c.cluster, "n": c.n, "mean": c.mean, "sd": c.sd,
                    "se": c.se, "ci_low": c.ci_low, "ci_high": c.ci_high,
                }
                for c in result.clusters
            ],
        }
        code = rcode.icc_code(args.input, args.value, args.cluster, args.alpha)
        if args.json:
            payload["r_code"] = code
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(report.icc_report(result))
            if args.r_code:
                print("\n# R equivalent\n" + code)
        return 0

    if args.command == "cluster-power":
        if args.m <= 0:
            raise DataError("mean cluster size must be positive")
        if args.endpoint == "continuous":
            if args.mean0 is None or args.mean1 is None or args.sd is None:
                raise DataError("continuous endpoint needs --mean0, --mean1 and --sd")
            delta = args.mean1 - args.mean0
            if args.clusters_per_arm:
                result = continuous_power(args.clusters_per_arm, args.m, args.icc, args.cv,
                                          delta, args.sd, args.alpha)
            else:
                result = solve_continuous_clusters(args.m, args.icc, args.cv, delta,
                                                   args.sd, args.power, args.alpha)
            code = rcode.power_code("continuous", args.m, args.icc, args.cv, args.alpha,
                                    args.power, delta=delta, sd=args.sd)
        else:
            if args.p0 is None or args.p1 is None:
                raise DataError("binary endpoint needs --p0 and --p1")
            if args.clusters_per_arm:
                result = binary_power(args.clusters_per_arm, args.m, args.icc, args.cv,
                                      args.p0, args.p1, args.alpha)
            else:
                result = solve_binary_clusters(args.m, args.icc, args.cv, args.p0, args.p1,
                                               args.power, args.alpha)
            code = rcode.power_code("binary", args.m, args.icc, args.cv, args.alpha,
                                    args.power, p0=args.p0, p1=args.p1)
        payload = {
            "command": "cluster-power",
            "version": __version__,
            "inputs": {
                "endpoint": args.endpoint, "m": args.m, "icc": args.icc, "cv": args.cv,
                "alpha": args.alpha, "mean0": args.mean0, "mean1": args.mean1,
                "sd": args.sd, "p0": args.p0, "p1": args.p1,
                "clusters_per_arm": args.clusters_per_arm, "target_power": args.power,
            },
            "result": result.as_dict(),
        }
        if args.json:
            payload["r_code"] = code
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(report.power_report(result))
            if args.r_code:
                print("\n# R equivalent\n" + code)
        return 0

    if args.command == "lmm":
        _, rows = read_csv(args.input)
        outcome = args.outcome
        formula = args.formula
        if formula and "~" in formula:
            lhs, rhs = formula.split("~", 1)
            if not outcome:
                outcome = lhs.strip()
            formula = rhs.strip()
        r_rhs = formula if formula else " + ".join(
            part.strip() for part in (args.fixed or "").split(",") if part.strip()
        )
        if not outcome:
            raise DataError("provide --outcome or a formula with a left-hand side")
        if not formula and not args.fixed:
            raise DataError("provide --formula or --fixed")
        require_columns(rows, [outcome, args.cluster])
        design = build_design(rows, outcome, args.cluster, formula=formula, fixed=args.fixed)
        result = fit_lmm(
            design.matrix, design.y, design.clusters, design.names,
            method=args.method, alpha=args.alpha,
            dropped=design.dropped, dropped_columns=design.dropped_columns,
        )
        r_formula = f"{outcome} ~ {r_rhs}" if r_rhs else f"{outcome} ~ 1"
        payload = {
            "command": "lmm",
            "version": __version__,
            "input": str(Path(args.input)),
            "formula": r_formula,
            "outcome": outcome,
            "cluster": args.cluster,
            "design_columns": design.names,
            "factor_levels": design.levels,
            "result": result.as_dict(),
        }
        code = rcode.lmm_code(args.input, r_formula, args.cluster, args.method)
        if args.json:
            payload["r_code"] = code
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(report.lmm_report(result))
            if args.r_code:
                print("\n# R equivalent\n" + code)
        return 0

    if args.command == "rm-anova":
        _, rows = read_csv(args.input)
        require_columns(rows, [args.subject, args.time, args.value])
        result = rm_anova_from_long(rows, args.subject, args.time, args.value,
                                    alpha=args.alpha)
        payload = {
            "command": "rm-anova",
            "version": __version__,
            "input": str(Path(args.input)),
            "result": result.as_dict(),
        }
        code = rcode.rmanova_code(args.input, args.subject, args.time, args.value, args.alpha)
        if args.json:
            payload["r_code"] = code
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(report.rmanova_report(result))
            if args.r_code:
                print("\n# R equivalent\n" + code)
        return 0

    if args.command == "plot-trajectory":
        _, rows = read_csv(args.input)
        require_columns(rows, [args.time, args.value, args.group])
        groups = _fmt_group_series(rows, args.time, args.value, args.group,
                                   args.subject if args.spaghetti else None)
        text = svg.trajectory_svg(
            groups, title=args.title, subtitle=args.subtitle,
            spaghetti=bool(args.spaghetti),
        )
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8")
        payload = {
            "command": "plot-trajectory",
            "version": __version__,
            "output": str(out),
            "bytes": len(text.encode("utf-8")),
            "groups": [{"name": g["name"], "points": len(g["points"])} for g in groups],
            "spaghetti": bool(args.spaghetti),
        }
        if args.json:
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(f"Wrote {out} ({payload['bytes']} bytes, {len(groups)} groups)")
        return 0

    if args.command == "plot-icc":
        _, rows = read_csv(args.input)
        require_columns(rows, [args.value, args.cluster])
        result = icc_from_rows(rows, args.value, args.cluster, alpha=args.alpha)
        clusters = [(c.cluster, c.mean, c.ci_low, c.ci_high, c.n) for c in result.clusters]
        grand = sum(c.n * c.mean for c in result.clusters) / result.n_total
        text = svg.icc_forest_svg(
            clusters, grand, result.icc, result.ci_low, result.ci_high,
            result.design_effect_unequal, result.n_total, title=args.title,
        )
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8")
        payload = {
            "command": "plot-icc",
            "version": __version__,
            "output": str(out),
            "bytes": len(text.encode("utf-8")),
            "icc": result.icc,
            "design_effect": result.design_effect_unequal,
            "clusters": result.k,
            "n_total": result.n_total,
        }
        if args.json:
            sys.stdout.write(jsonout.dumps(payload))
        else:
            print(f"Wrote {out} ({payload['bytes']} bytes, {result.k} clusters, "
                  f"ICC {result.icc:.3f})")
        return 0

    raise DataError(f"unknown command: {args.command}")


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        return _run(args)
    except (DataError, ValueError, KeyError) as exc:
        print(f"clinical-lmm: error: {exc}", file=sys.stderr)
        return 2
