"""One-way random-effects ICC(1) with exact unbalanced-cluster treatment.

The estimator is the ANOVA moment estimator.  For unequal cluster sizes it
uses Searle's n0:

    n0 = (N - sum(n_i^2) / N) / (k - 1)

which reduces to the common cluster size when the design is balanced.  The
confidence interval is the exact Searle/Smith interval based on the F
distribution, and the design effect follows Kish/Eldridge for unequal
cluster sizes.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from . import mathx
from .data import DataError, is_missing, to_float


@dataclass
class ClusterSummary:
    cluster: str
    n: int
    mean: float
    sd: float
    se: float
    ci_low: float
    ci_high: float


@dataclass
class ICCResult:
    icc: float
    sigma_between2: float
    sigma_within2: float
    total_variance: float
    f_stat: float
    df1: int
    df2: int
    p_value: float
    ci_low: float
    ci_high: float
    alpha: float
    k: int
    n_total: int
    mean_cluster_size: float
    n0: float
    cv_cluster_size: float
    design_effect: float
    design_effect_unequal: float
    effective_n: float
    ms_between: float
    ms_within: float
    ss_between: float
    ss_within: float
    clusters: list[ClusterSummary] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "icc": self.icc,
            "icc_ci_low": self.ci_low,
            "icc_ci_high": self.ci_high,
            "sigma_between2": self.sigma_between2,
            "sigma_within2": self.sigma_within2,
            "total_variance": self.total_variance,
            "f_stat": self.f_stat,
            "df1": self.df1,
            "df2": self.df2,
            "p_value": self.p_value,
            "k_clusters": self.k,
            "n_total": self.n_total,
            "mean_cluster_size": self.mean_cluster_size,
            "n0": self.n0,
            "cv_cluster_size": self.cv_cluster_size,
            "design_effect": self.design_effect,
            "design_effect_unequal": self.design_effect_unequal,
            "effective_n": self.effective_n,
            "ms_between": self.ms_between,
            "ms_within": self.ms_within,
            "ss_between": self.ss_between,
            "ss_within": self.ss_within,
            "alpha": self.alpha,
        }


def _ordered_groups(cluster_values: list[str], values: list[float]) -> dict[str, list[float]]:
    groups: dict[str, list[float]] = {}
    for c, v in zip(cluster_values, values):
        groups.setdefault(c, []).append(v)
    return groups


def one_way_icc(values, clusters, alpha: float = 0.05) -> ICCResult:
    if len(values) != len(clusters):
        raise DataError("values and cluster labels differ in length")
    if len(values) < 2:
        raise DataError("ICC needs at least two observations")
    groups = _ordered_groups([str(c) for c in clusters], [float(v) for v in values])
    k = len(groups)
    if k < 2:
        raise DataError("ICC needs at least two clusters")
    sizes = [len(v) for v in groups.values()]
    n_total = sum(sizes)
    if n_total <= k:
        raise DataError("ICC needs within-cluster replication (N must exceed k)")

    grand = sum(v for vals in groups.values() for v in vals) / n_total
    means = [sum(vals) / len(vals) for vals in groups.values()]
    ss_between = sum(n * (m - grand) ** 2 for n, m in zip(sizes, means))
    ss_within = sum(
        (v - m) ** 2 for vals, m in zip(groups.values(), means) for v in vals
    )
    df1 = k - 1
    df2 = n_total - k
    ms_between = ss_between / df1
    ms_within = ss_within / df2

    n0 = (n_total - sum(n * n for n in sizes) / n_total) / (k - 1)
    denom = ms_between + (n0 - 1.0) * ms_within
    icc = (ms_between - ms_within) / denom if denom > 0 else 0.0
    icc = max(-1.0 / (n0 - 1.0), min(1.0, icc)) if n0 > 1 else 0.0

    f_stat = ms_between / ms_within if ms_within > 0 else math.inf
    p_value = mathx.f_sf(f_stat, df1, df2) if math.isfinite(f_stat) else 0.0

    f_low = mathx.f_quantile(alpha / 2.0, df1, df2)
    f_high = mathx.f_quantile(1.0 - alpha / 2.0, df1, df2)
    ratio_low = f_stat / f_high if f_high > 0 else math.inf
    ratio_high = f_stat / f_low if f_low > 0 else math.inf
    ci_low = (ratio_low - 1.0) / (ratio_low + n0 - 1.0) if math.isfinite(ratio_low) else -1.0
    ci_high = (ratio_high - 1.0) / (ratio_high + n0 - 1.0) if math.isfinite(ratio_high) else 1.0

    sigma_between2 = max(0.0, (ms_between - ms_within) / n0) if n0 > 0 else 0.0
    sigma_within2 = ms_within
    total_variance = sigma_between2 + sigma_within2

    mean_cluster_size = n_total / k
    cv = 0.0
    if k > 1 and mean_cluster_size > 0:
        var_sizes = sum((n - mean_cluster_size) ** 2 for n in sizes) / (k - 1)
        cv = math.sqrt(var_sizes) / mean_cluster_size

    deff = 1.0 + (mean_cluster_size - 1.0) * icc
    deff_unequal = 1.0 + ((1.0 + cv * cv) * mean_cluster_size - 1.0) * icc
    effective_n = n_total / deff if deff > 0 else float(n_total)

    summaries: list[ClusterSummary] = []
    for (name, vals), m in zip(groups.items(), means):
        if len(vals) > 1:
            s = mathx.sd(vals)
            se = s / math.sqrt(len(vals))
            tcrit = mathx.t_crit_two_sided(alpha, len(vals) - 1)
        else:
            s = se = 0.0
            tcrit = 0.0
        summaries.append(
            ClusterSummary(
                cluster=name,
                n=len(vals),
                mean=m,
                sd=s,
                se=se,
                ci_low=m - tcrit * se,
                ci_high=m + tcrit * se,
            )
        )

    return ICCResult(
        icc=icc,
        sigma_between2=sigma_between2,
        sigma_within2=sigma_within2,
        total_variance=total_variance,
        f_stat=f_stat,
        df1=df1,
        df2=df2,
        p_value=p_value,
        ci_low=max(-1.0, min(1.0, ci_low)),
        ci_high=max(-1.0, min(1.0, ci_high)),
        alpha=alpha,
        k=k,
        n_total=n_total,
        mean_cluster_size=mean_cluster_size,
        n0=n0,
        cv_cluster_size=cv,
        design_effect=deff,
        design_effect_unequal=deff_unequal,
        effective_n=effective_n,
        ms_between=ms_between,
        ms_within=ms_within,
        ss_between=ss_between,
        ss_within=ss_within,
        clusters=summaries,
    )


def icc_from_rows(rows, value_col: str, cluster_col: str, alpha: float = 0.05) -> ICCResult:
    values, clusters = [], []
    for row in rows:
        if is_missing(row.get(value_col)) or is_missing(row.get(cluster_col)):
            continue
        values.append(to_float(row[value_col], value_col))
        clusters.append(row[cluster_col])
    if len(values) < 2:
        raise DataError("fewer than two complete (cluster, value) rows")
    return one_way_icc(values, clusters, alpha=alpha)
