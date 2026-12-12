"""Cluster-randomised trial sample size and power.

Follows Eldridge, Ashby & Kerry (2006) for a two-arm parallel cluster trial
with a continuous or binary endpoint.  The variance of the treatment effect
is inflated by the design effect

    DEFF = 1 + ((1 + CV^2) * m - 1) * ICC

where ``m`` is the mean cluster size and ``CV`` the coefficient of variation
of cluster sizes.  Power and the critical value use the t distribution with
``2k - 2`` degrees of freedom, so small numbers of clusters are handled
honestly rather than through a normal approximation.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from . import mathx
from .data import DataError


@dataclass
class PowerResult:
    endpoint: str
    k_per_arm: int
    mean_cluster_size: float
    cv_cluster_size: float
    icc: float
    alpha: float
    power: float
    target_power: float | None
    design_effect: float
    total_n: float
    effective_n: float
    df: int
    ncp: float
    critical_value: float
    effect: float
    se_diff: float
    solved_for: str

    def as_dict(self) -> dict:
        return {
            "endpoint": self.endpoint,
            "clusters_per_arm": self.k_per_arm,
            "total_clusters": 2 * self.k_per_arm,
            "mean_cluster_size": self.mean_cluster_size,
            "cv_cluster_size": self.cv_cluster_size,
            "icc": self.icc,
            "alpha": self.alpha,
            "power": self.power,
            "target_power": self.target_power,
            "design_effect": self.design_effect,
            "total_n": self.total_n,
            "effective_n": self.effective_n,
            "df": self.df,
            "ncp": self.ncp,
            "critical_value": self.critical_value,
            "effect": self.effect,
            "se_diff": self.se_diff,
            "solved_for": self.solved_for,
        }


def design_effect(icc: float, m: float, cv: float = 0.0) -> float:
    if m <= 0:
        raise DataError("mean cluster size must be positive")
    if not -1.0 <= icc <= 1.0:
        raise DataError("ICC must lie between -1 and 1")
    if cv < 0:
        raise DataError("CV of cluster size cannot be negative")
    deff = 1.0 + ((1.0 + cv * cv) * m - 1.0) * icc
    return max(deff, 1e-9)


def _se_continuous(k: int, m: float, icc: float, cv: float, sd: float) -> float:
    deff = design_effect(icc, m, cv)
    return math.sqrt(2.0 * sd * sd / (k * m) * deff)


def _se_binary(k: int, m: float, icc: float, cv: float, p0: float, p1: float) -> float:
    deff = design_effect(icc, m, cv)
    return math.sqrt((p0 * (1.0 - p0) + p1 * (1.0 - p1)) / (k * m) * deff)


def _power_for(k: int, se: float, delta: float, alpha: float) -> float:
    df = 2 * k - 2
    if df <= 0:
        return 0.0
    return mathx.t_test_power(delta, se, df, alpha)


def continuous_power(k: int, m: float, icc: float, cv: float, delta: float,
                     sd: float, alpha: float = 0.05) -> PowerResult:
    if k < 2:
        raise DataError("at least 2 clusters per arm are needed for a t-based power calculation")
    if sd <= 0:
        raise DataError("SD must be positive")
    if delta == 0:
        raise DataError("mean difference cannot be zero")
    se = _se_continuous(k, m, icc, cv, sd)
    power = _power_for(k, se, delta, alpha)
    df = 2 * k - 2
    return PowerResult(
        endpoint="continuous",
        k_per_arm=k,
        mean_cluster_size=m,
        cv_cluster_size=cv,
        icc=icc,
        alpha=alpha,
        power=power,
        target_power=None,
        design_effect=design_effect(icc, m, cv),
        total_n=2.0 * k * m,
        effective_n=2.0 * k * m / design_effect(icc, m, cv),
        df=df,
        ncp=abs(delta) / se,
        critical_value=mathx.t_crit_two_sided(alpha, df),
        effect=delta,
        se_diff=se,
        solved_for="power",
    )


def binary_power(k: int, m: float, icc: float, cv: float, p0: float, p1: float,
                 alpha: float = 0.05) -> PowerResult:
    if k < 2:
        raise DataError("at least 2 clusters per arm are needed for a t-based power calculation")
    for name, p in (("p0", p0), ("p1", p1)):
        if not 0.0 < p < 1.0:
            raise DataError(f"{name} must lie strictly between 0 and 1")
    if p0 == p1:
        raise DataError("the two proportions cannot be identical")
    se = _se_binary(k, m, icc, cv, p0, p1)
    delta = p1 - p0
    power = _power_for(k, se, delta, alpha)
    df = 2 * k - 2
    deff = design_effect(icc, m, cv)
    return PowerResult(
        endpoint="binary",
        k_per_arm=k,
        mean_cluster_size=m,
        cv_cluster_size=cv,
        icc=icc,
        alpha=alpha,
        power=power,
        target_power=None,
        design_effect=deff,
        total_n=2.0 * k * m,
        effective_n=2.0 * k * m / deff,
        df=df,
        ncp=abs(delta) / se,
        critical_value=mathx.t_crit_two_sided(alpha, df),
        effect=delta,
        se_diff=se,
        solved_for="power",
    )


def _solve_k(power_fn, target: float, alpha: float) -> int:
    if not 0.0 < target < 1.0:
        raise DataError("target power must lie between 0 and 1")
    hi = 2
    while power_fn(hi) < target:
        hi *= 2
        if hi > 100000:
            raise DataError("target power is not reachable within 100000 clusters per arm")
    lo = 2
    while lo < hi:
        mid = (lo + hi) // 2
        if power_fn(mid) >= target:
            hi = mid
        else:
            lo = mid + 1
    return lo


def solve_continuous_clusters(m: float, icc: float, cv: float, delta: float, sd: float,
                              power: float = 0.8, alpha: float = 0.05) -> PowerResult:
    if sd <= 0:
        raise DataError("SD must be positive")
    if delta == 0:
        raise DataError("mean difference cannot be zero")
    k = _solve_k(lambda kk: _power_for(kk, _se_continuous(kk, m, icc, cv, sd), delta, alpha),
                 power, alpha)
    result = continuous_power(k, m, icc, cv, delta, sd, alpha)
    result.target_power = power
    result.solved_for = "clusters"
    return result


def solve_binary_clusters(m: float, icc: float, cv: float, p0: float, p1: float,
                          power: float = 0.8, alpha: float = 0.05) -> PowerResult:
    k = _solve_k(lambda kk: _power_for(kk, _se_binary(kk, m, icc, cv, p0, p1), p1 - p0, alpha),
                 power, alpha)
    result = binary_power(k, m, icc, cv, p0, p1, alpha)
    result.target_power = power
    result.solved_for = "clusters"
    return result
