"""One-way within-subject repeated-measures ANOVA with sphericity corrections."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from . import mathx
from .data import DataError, is_missing, to_float


@dataclass
class TimeSummary:
    time: str
    n: int
    mean: float
    sd: float
    se: float
    ci_low: float
    ci_high: float


@dataclass
class RMAnovaResult:
    ss_time: float
    ss_subject: float
    ss_error: float
    ss_total: float
    df_time: int
    df_subject: int
    df_error: int
    ms_time: float
    ms_error: float
    f_stat: float
    p_value: float
    epsilon_gg: float
    epsilon_hf: float
    epsilon_lb: float
    df_time_gg: float
    df_error_gg: float
    p_value_gg: float
    df_time_hf: float
    df_error_hf: float
    p_value_hf: float
    n_subjects: int
    n_timepoints: int
    dropped_subjects: int
    alpha: float
    partial_eta2: float
    times: list[TimeSummary] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "ss_time": self.ss_time,
            "ss_subject": self.ss_subject,
            "ss_error": self.ss_error,
            "ss_total": self.ss_total,
            "df_time": self.df_time,
            "df_subject": self.df_subject,
            "df_error": self.df_error,
            "ms_time": self.ms_time,
            "ms_error": self.ms_error,
            "f_stat": self.f_stat,
            "p_value": self.p_value,
            "epsilon_gg": self.epsilon_gg,
            "epsilon_hf": self.epsilon_hf,
            "epsilon_lb": self.epsilon_lb,
            "df_time_gg": self.df_time_gg,
            "df_error_gg": self.df_error_gg,
            "p_value_gg": self.p_value_gg,
            "df_time_hf": self.df_time_hf,
            "df_error_hf": self.df_error_hf,
            "p_value_hf": self.p_value_hf,
            "n_subjects": self.n_subjects,
            "n_timepoints": self.n_timepoints,
            "dropped_subjects": self.dropped_subjects,
            "partial_eta2": self.partial_eta2,
            "alpha": self.alpha,
            "time_summaries": [
                {
                    "time": t.time,
                    "n": t.n,
                    "mean": t.mean,
                    "sd": t.sd,
                    "se": t.se,
                    "ci_low": t.ci_low,
                    "ci_high": t.ci_high,
                }
                for t in self.times
            ],
        }


def _sequence(values: list[str]) -> list[str]:
    try:
        return sorted(values, key=lambda v: float(v))
    except ValueError:
        return sorted(values)


def rm_anova_from_long(rows, subject_col: str, time_col: str, value_col: str,
                       alpha: float = 0.05) -> RMAnovaResult:
    cells: dict[tuple[str, str], float] = {}
    subjects = []
    times = []
    for row in rows:
        if (is_missing(row.get(subject_col)) or is_missing(row.get(time_col))
                or is_missing(row.get(value_col))):
            continue
        subj = row[subject_col]
        time = row[time_col]
        val = to_float(row[value_col], value_col)
        if subj not in subjects:
            subjects.append(subj)
        if time not in times:
            times.append(time)
        key = (subj, time)
        if key in cells:
            raise DataError(
                f"duplicate observation for subject {subj!r} at time {time!r}"
            )
        cells[key] = val

    times = _sequence(times)
    if len(times) < 2:
        raise DataError("repeated-measures ANOVA needs at least two timepoints")

    complete_subjects = [s for s in subjects if all((s, t) in cells for t in times)]
    dropped = len(subjects) - len(complete_subjects)
    subjects = complete_subjects
    if len(subjects) < 2:
        raise DataError("fewer than two subjects with complete data")

    n = len(subjects)
    t_count = len(times)
    matrix = [[cells[(s, t)] for t in times] for s in subjects]

    grand = sum(v for row in matrix for v in row) / (n * t_count)
    time_means = [sum(row[j] for row in matrix) / n for j in range(t_count)]
    subject_means = [sum(row) / t_count for row in matrix]

    ss_time = n * sum((m - grand) ** 2 for m in time_means)
    ss_subject = t_count * sum((m - grand) ** 2 for m in subject_means)
    ss_total = sum((v - grand) ** 2 for row in matrix for v in row)
    ss_error = ss_total - ss_time - ss_subject
    if ss_error < 0 and ss_error > -1e-9:
        ss_error = 0.0
    if ss_error <= 0:
        raise DataError("within-subject error variance is zero; cannot compute F")

    df_time = t_count - 1
    df_subject = n - 1
    df_error = df_time * df_subject
    ms_time = ss_time / df_time
    ms_error = ss_error / df_error
    f_stat = ms_time / ms_error
    p_value = mathx.f_sf(f_stat, df_time, df_error)

    # covariance matrix across timepoints
    cov = [[0.0] * t_count for _ in range(t_count)]
    for j in range(t_count):
        for l in range(j, t_count):
            s = sum(
                (matrix[i][j] - time_means[j]) * (matrix[i][l] - time_means[l])
                for i in range(n)
            ) / (n - 1)
            cov[j][l] = s
            cov[l][j] = s

    row_means = [sum(cov[j]) / t_count for j in range(t_count)]
    grand_cov = sum(sum(row) for row in cov) / (t_count * t_count)

    # tr(C S C) with C = I - J/t
    tr_csc = sum(cov[j][j] for j in range(t_count)) - t_count * grand_cov
    tr_csc2 = 0.0
    for j in range(t_count):
        for l in range(t_count):
            csc_jl = cov[j][l] - row_means[l] - row_means[j] + grand_cov
            tr_csc2 += csc_jl * csc_jl
    # tr((CSC)^2) = sum_jl CSC_jl * CSC_lj = sum_jl CSC_jl^2 (symmetric)
    epsilon_gg = (tr_csc ** 2) / (df_time * tr_csc2) if tr_csc2 > 0 else 1.0
    epsilon_gg = max(1.0 / df_time, min(1.0, epsilon_gg))

    epsilon_hf = (
        (n * df_time * epsilon_gg - 2.0)
        / (df_time * (n - 1.0 - df_time * epsilon_gg))
        if df_time * (n - 1.0 - df_time * epsilon_gg) != 0
        else 1.0
    )
    epsilon_hf = max(epsilon_gg, min(1.0, epsilon_hf))

    df_time_gg = df_time * epsilon_gg
    df_error_gg = df_error * epsilon_gg
    df_time_hf = df_time * epsilon_hf
    df_error_hf = df_error * epsilon_hf

    summaries = []
    for j, label in enumerate(times):
        vals = [matrix[i][j] for i in range(n)]
        m = time_means[j]
        s = mathx.sd(vals)
        se = s / math.sqrt(n)
        tcrit = mathx.t_crit_two_sided(alpha, n - 1)
        summaries.append(
            TimeSummary(
                time=label,
                n=n,
                mean=m,
                sd=s,
                se=se,
                ci_low=m - tcrit * se,
                ci_high=m + tcrit * se,
            )
        )

    return RMAnovaResult(
        ss_time=ss_time,
        ss_subject=ss_subject,
        ss_error=ss_error,
        ss_total=ss_total,
        df_time=df_time,
        df_subject=df_subject,
        df_error=df_error,
        ms_time=ms_time,
        ms_error=ms_error,
        f_stat=f_stat,
        p_value=p_value,
        epsilon_gg=epsilon_gg,
        epsilon_hf=epsilon_hf,
        epsilon_lb=1.0 / df_time,
        df_time_gg=df_time_gg,
        df_error_gg=df_error_gg,
        p_value_gg=mathx.f_sf(f_stat, df_time_gg, df_error_gg),
        df_time_hf=df_time_hf,
        df_error_hf=df_error_hf,
        p_value_hf=mathx.f_sf(f_stat, df_time_hf, df_error_hf),
        n_subjects=n,
        n_timepoints=t_count,
        dropped_subjects=dropped,
        alpha=alpha,
        partial_eta2=ss_time / (ss_time + ss_error) if (ss_time + ss_error) > 0 else 0.0,
        times=summaries,
    )
