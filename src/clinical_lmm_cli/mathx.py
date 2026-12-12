"""Special functions and distributions used by the clinical LMM toolkit.

Everything here is pure Python.  The implementations are standard
continued-fraction / series expansions (Numerical Recipes) and a
Gauss-Legendre-quality adaptive Simpson rule for the noncentral t
distribution.  Accuracy is around 1e-13 for the central distributions and
about 1e-10 for the noncentral t, which is far tighter than anything a trial
sample-size decision needs.
"""

from __future__ import annotations

import math

_EPS = 3.0e-16
_FPMIN = 1.0e-300
_MAXIT = 400

_LN2 = math.log(2.0)
_SQRT2 = math.sqrt(2.0)


def norm_cdf(x: float) -> float:
    """Standard normal CDF."""
    return 0.5 * math.erfc(-x / _SQRT2)


def norm_ppf(p: float) -> float:
    """Standard normal quantile (bisection; ~1e-15 relative)."""
    if not 0.0 < p < 1.0:
        raise ValueError("p must be strictly between 0 and 1")
    lo, hi = -40.0, 40.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if norm_cdf(mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _betacf(a: float, b: float, x: float) -> float:
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < _FPMIN:
        d = _FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, _MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < _FPMIN:
            d = _FPMIN
        c = 1.0 + aa / c
        if abs(c) < _FPMIN:
            c = _FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < _FPMIN:
            d = _FPMIN
        c = 1.0 + aa / c
        if abs(c) < _FPMIN:
            c = _FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < _EPS:
            break
    return h


def betai(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    ln_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log1p(-x)
    )
    bt = math.exp(ln_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _gser(a: float, x: float) -> float:
    ap = a
    total = 1.0 / a
    delta = total
    for _ in range(_MAXIT):
        ap += 1.0
        delta *= x / ap
        total += delta
        if abs(delta) < abs(total) * _EPS:
            break
    return total * math.exp(-x + a * math.log(x) - math.lgamma(a))


def _gcf(a: float, x: float) -> float:
    b = x + 1.0 - a
    c = 1.0 / _FPMIN
    d = 1.0 / b
    h = d
    for i in range(1, _MAXIT + 1):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < _FPMIN:
            d = _FPMIN
        c = b + an / c
        if abs(c) < _FPMIN:
            c = _FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < _EPS:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def gammaincc(a: float, x: float) -> float:
    """Regularised upper incomplete gamma Q(a, x)."""
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        return max(0.0, min(1.0, 1.0 - _gser(a, x)))
    return max(0.0, min(1.0, _gcf(a, x)))


def chi2_sf(x: float, df: float) -> float:
    """Upper tail of the chi-square distribution."""
    if x <= 0.0:
        return 1.0
    if df == 1.0:
        return math.erfc(math.sqrt(x / 2.0))
    return gammaincc(df / 2.0, x / 2.0)


def t_sf2(t: float, df: float) -> float:
    """Two-sided p-value for a t statistic."""
    if df <= 0:
        raise ValueError("df must be positive")
    if not math.isfinite(t):
        return 0.0
    x = df / (df + t * t)
    return betai(df / 2.0, 0.5, x)


def f_sf(f: float, df1: float, df2: float) -> float:
    """Upper tail of the F distribution."""
    if f <= 0.0:
        return 1.0
    x = df2 / (df2 + df1 * f)
    return betai(df2 / 2.0, df1 / 2.0, x)


def _bisect_quantile(cdf, p: float, lo: float = 0.0, hi: float | None = None) -> float:
    if hi is None:
        hi = 1.0
        while cdf(hi) < p:
            hi *= 2.0
            if hi > 1.0e12:
                raise ValueError("quantile search did not bracket the target")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if cdf(mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def f_quantile(p: float, df1: float, df2: float) -> float:
    """F quantile (inverse CDF)."""
    if not 0.0 < p < 1.0:
        raise ValueError("p must be strictly between 0 and 1")
    return _bisect_quantile(lambda v: 1.0 - f_sf(v, df1, df2), p)


def t_quantile(p: float, df: float) -> float:
    """t quantile for p > 0.5, i.e. the familiar t_{p, df}."""
    if not 0.5 < p < 1.0:
        raise ValueError("p must be between 0.5 and 1")
    # two-sided tail = 2 * (1 - p)
    target = 2.0 * (1.0 - p)
    return _bisect_quantile(lambda v: 1.0 - t_sf2(v, df), 1.0 - target)


def t_crit_two_sided(alpha: float, df: float) -> float:
    return t_quantile(1.0 - alpha / 2.0, df)


def _nc_t_integrand(w: float, t: float, df: float, ncp: float) -> float:
    if w <= 0.0:
        return 0.0
    log_density = (
        (1.0 - df / 2.0) * _LN2
        - math.lgamma(df / 2.0)
        + (df - 1.0) * math.log(w)
        - 0.5 * w * w
    )
    return norm_cdf(t * w / math.sqrt(df) - ncp) * math.exp(log_density)


def _simpson(f, a: float, b: float, fa: float, fm: float, fb: float) -> float:
    return (b - a) / 6.0 * (fa + 4.0 * fm + fb)


def _adaptive_simpson(f, a: float, b: float, fa: float, fm: float, fb: float,
                      whole: float, eps: float, depth: int) -> float:
    m = 0.5 * (a + b)
    lm = 0.5 * (a + m)
    rm = 0.5 * (m + b)
    flm = f(lm)
    frm = f(rm)
    left = _simpson(f, a, m, fa, flm, fm)
    right = _simpson(f, m, b, fm, frm, fb)
    delta = left + right - whole
    if depth <= 0 or abs(delta) <= 15.0 * eps:
        return left + right + delta / 15.0
    return (
        _adaptive_simpson(f, a, m, fa, flm, fm, left, eps / 2.0, depth - 1)
        + _adaptive_simpson(f, m, b, fm, frm, fb, right, eps / 2.0, depth - 1)
    )


def nc_t_cdf(t: float, df: float, ncp: float) -> float:
    """CDF of the noncentral t distribution.

    ``T = (Z + ncp) / sqrt(V / df)`` with ``V ~ chi2(df)``.  The integral over
    the chi distribution is evaluated with adaptive Simpson after the
    substitution ``V = W^2`` (which removes the boundary singularity for
    df >= 1).
    """
    if df <= 0:
        raise ValueError("df must be positive")
    if not math.isfinite(t):
        return 0.0 if t < 0 else 1.0
    if df < 1.0:
        df = 1.0
    if abs(ncp) < 1e-14:
        # central t
        return 1.0 - 0.5 * t_sf2(t, df) if t > 0 else 0.5 * t_sf2(t, df)
    span = math.sqrt(df + 12.0 * math.sqrt(2.0 * df) + 120.0)
    f = lambda w: _nc_t_integrand(w, t, df, ncp)  # noqa: E731
    # split at the mode neighbourhood to help the adaptive rule
    points = [0.0, span * 0.25, span * 0.5, span * 0.75, span]
    total = 0.0
    for a, b in zip(points[:-1], points[1:]):
        fa = f(a)
        fb = f(b)
        fm = f(0.5 * (a + b))
        whole = _simpson(f, a, b, fa, fm, fb)
        total += _adaptive_simpson(f, a, b, fa, fm, fb, whole, 1e-13, 40)
    return max(0.0, min(1.0, total))


def nc_t_sf(t: float, df: float, ncp: float) -> float:
    return 1.0 - nc_t_cdf(t, df, ncp)


def t_test_power(delta: float, se: float, df: float, alpha: float) -> float:
    """Two-sided t-test power for standardised effect delta / se."""
    if se <= 0:
        raise ValueError("se must be positive")
    if df <= 0:
        return 0.0
    crit = t_crit_two_sided(alpha, df)
    ncp = abs(delta) / se
    return nc_t_cdf(-crit, df, ncp) + (1.0 - nc_t_cdf(crit, df, ncp))


def mean(values):
    return sum(values) / len(values)


def variance(values, ddof: int = 1):
    n = len(values)
    if n - ddof <= 0:
        return 0.0
    mu = mean(values)
    return sum((v - mu) ** 2 for v in values) / (n - ddof)


def sd(values, ddof: int = 1):
    return math.sqrt(max(0.0, variance(values, ddof)))
