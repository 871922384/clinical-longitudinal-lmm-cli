"""Plain-text rendering helpers for the CLI."""

from __future__ import annotations

from .data import format_number, format_p


def kv(pairs, indent: str = "  ") -> str:
    width = max((len(k) for k, _ in pairs), default=0)
    lines = [f"{indent}{k.ljust(width)}  {v}" for k, v in pairs]
    return "\n".join(lines)


def table(headers, rows, align: str | None = None, indent: str = "  ") -> str:
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(str(cell)))
    if align is None:
        align = "l" + "r" * (len(headers) - 1)
    out = []
    header = "  ".join(
        str(h).ljust(widths[i]) if align[i] == "l" else str(h).rjust(widths[i])
        for i, h in enumerate(headers)
    )
    out.append(indent + header)
    out.append(indent + "  ".join("-" * w for w in widths))
    for row in rows:
        out.append(indent + "  ".join(
            str(cell).ljust(widths[i]) if align[i] == "l" else str(cell).rjust(widths[i])
            for i, cell in enumerate(row)
        ))
    return "\n".join(out)


def icc_report(result) -> str:
    head = "Intraclass correlation coefficient ICC(1), one-way random effects"
    pairs = [
        ("ICC(1)", f"{result.icc:.4f}  (95% CI {result.ci_low:.4f} to {result.ci_high:.4f})"),
        ("Clusters k", f"{result.k}"),
        ("Observations N", f"{result.n_total}"),
        ("Mean cluster size", f"{result.mean_cluster_size:.4f}"),
        ("n0 (Searle)", f"{result.n0:.4f}"),
        ("CV cluster size", f"{result.cv_cluster_size:.4f}"),
        ("sigma_between^2", format_number(result.sigma_between2, 6)),
        ("sigma_within^2", format_number(result.sigma_within2, 6)),
        ("F statistic", f"{result.f_stat:.4f}  (df {result.df1}, {result.df2})"),
        ("p value", format_p(result.p_value)),
        ("Design effect", f"{result.design_effect:.4f}"),
        ("DEFF (unequal sizes)", f"{result.design_effect_unequal:.4f}"),
        ("Effective N", f"{result.effective_n:.2f}"),
    ]
    rows = [
        (c.cluster, c.n, format_number(c.mean), format_number(c.sd),
         format_number(c.ci_low), format_number(c.ci_high))
        for c in result.clusters
    ]
    body = table(["Cluster", "n", "Mean", "SD", "95% LL", "95% UL"], rows)
    return "\n".join([head, kv(pairs), "", "Cluster summaries", body])


def power_report(result) -> str:
    target = (
        f"{result.target_power:.3f}" if result.target_power is not None else "solved"
    )
    head = "Cluster-randomised trial " + (
        "sample size" if result.solved_for == "clusters" else "power"
    )
    pairs = [
        ("Endpoint", result.endpoint),
        ("Clusters per arm", f"{result.k_per_arm}"),
        ("Total clusters", f"{2 * result.k_per_arm}"),
        ("Mean cluster size m", f"{result.mean_cluster_size:g}"),
        ("CV of cluster size", f"{result.cv_cluster_size:g}"),
        ("ICC", f"{result.icc:g}"),
        ("Design effect", f"{result.design_effect:.4f}"),
        ("Total N", f"{result.total_n:.1f}"),
        ("Effective N", f"{result.effective_n:.1f}"),
        ("Effect size", f"{result.effect:.6g}"),
        ("SE of difference", f"{result.se_diff:.6g}"),
        ("Noncentrality", f"{result.ncp:.4f}"),
        ("df", f"{result.df}"),
        ("Critical value", f"{result.critical_value:.4f}"),
        ("Power", f"{result.power:.4f}"),
        ("Target power", target),
    ]
    return "\n".join([head, kv(pairs)])


def lmm_report(result, title: str = "Random-intercept linear mixed model") -> str:
    head = f"{title} ({result.method.upper()})"
    pairs = [
        ("Observations", f"{result.n_obs}"),
        ("Clusters", f"{result.n_clusters}"),
        ("sigma_u^2", f"{result.sigma_u2:.6g}"),
        ("sigma_e^2", f"{result.sigma_e2:.6g}"),
        ("ICC", f"{result.icc:.4f}"),
        ("-2 logLik", f"{result.deviance:.4f}"),
        ("AIC", f"{result.aic:.4f}"),
        ("BIC", f"{result.bic:.4f}"),
    ]
    if result.dropped:
        pairs.append(("Rows dropped", f"{result.dropped}"))
    rows = [
        (c.name, format_number(c.estimate, 5), format_number(c.se, 5),
         f"{c.estimate / c.se:.3f}" if c.se else "NA",
         f"{c.df:.2f}", format_number(c.ci_low, 5), format_number(c.ci_high, 5),
         format_p(c.p_value))
        for c in result.coefficients
    ]
    body = table(["Term", "Estimate", "SE", "t", "df", "95% LL", "95% UL", "p"], rows)
    parts = [head, kv(pairs), "", "Fixed effects (Satterthwaite df)", body]
    if result.lrt:
        p_text = format_p(result.lrt["p_value"])
        p_text = f"p {p_text}" if p_text.startswith("<") else f"p = {p_text}"
        parts += [
            "",
            f"LRT vs OLS: chi2(1) = {result.lrt['chi2']:.4f}, "
            f"{p_text} (50:50 mixture)",
        ]
    if result.dropped_columns:
        parts.append("Dropped empty columns: " + ", ".join(result.dropped_columns))
    return "\n".join(parts)


def rmanova_report(result) -> str:
    head = "One-way repeated-measures ANOVA"
    pairs = [
        ("Subjects", f"{result.n_subjects}"),
        ("Timepoints", f"{result.n_timepoints}"),
        ("SS time", format_number(result.ss_time, 6)),
        ("SS subject", format_number(result.ss_subject, 6)),
        ("SS error", format_number(result.ss_error, 6)),
        ("SS total", format_number(result.ss_total, 6)),
        ("F", f"{result.f_stat:.4f}  (df {result.df_time}, {result.df_error})"),
        ("p (unadjusted)", format_p(result.p_value)),
        ("Greenhouse-Geisser epsilon", f"{result.epsilon_gg:.4f}"),
        ("p (GG)", f"{format_p(result.p_value_gg)}  (df {result.df_time_gg:.2f}, {result.df_error_gg:.2f})"),
        ("Huynh-Feldt epsilon", f"{result.epsilon_hf:.4f}"),
        ("p (HF)", f"{format_p(result.p_value_hf)}  (df {result.df_time_hf:.2f}, {result.df_error_hf:.2f})"),
        ("Lower bound epsilon", f"{result.epsilon_lb:.4f}"),
        ("Partial eta^2", f"{result.partial_eta2:.4f}"),
    ]
    if result.dropped_subjects:
        pairs.append(("Subjects dropped", f"{result.dropped_subjects}"))
    rows = [
        (t.time, t.n, format_number(t.mean), format_number(t.sd),
         format_number(t.ci_low), format_number(t.ci_high))
        for t in result.times
    ]
    body = table(["Time", "n", "Mean", "SD", "95% LL", "95% UL"], rows)
    return "\n".join([head, kv(pairs), "", "Per-timepoint summaries", body])
