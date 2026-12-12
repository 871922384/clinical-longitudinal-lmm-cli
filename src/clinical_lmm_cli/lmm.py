"""Random-intercept linear mixed model by exact profiled ML / REML.

Model
-----
    y_ij = x_ij' beta + u_i + e_ij
    u_i ~ N(0, sigma_u^2),  e_ij ~ N(0, sigma_e^2)

For a random intercept the cluster covariance is
``V_i = sigma_e^2 I + sigma_u^2 J``.  Writing ``r = sigma_u^2 / sigma_e^2``
and ``A_i = I + r J`` gives ``V_i = sigma_e^2 A_i`` with the Sherman-Morrison
inverse ``A_i^-1 = I - r / (1 + n_i r) J``.  The fixed effects are profiled
out analytically and the remaining one-dimensional profile likelihood in
``r`` is maximised with a grid start followed by Brent's method.  Each
likelihood evaluation is O(N), so unbalanced longitudinal data are handled
exactly.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from . import mathx
from .data import DataError

_LOG_2PI = math.log(2.0 * math.pi)


@dataclass
class FixedEffect:
    name: str
    estimate: float
    se: float
    t_value: float
    df: float
    p_value: float
    ci_low: float
    ci_high: float

    def as_dict(self) -> dict:
        return {
            "name": self.name,
            "estimate": self.estimate,
            "se": self.se,
            "t": self.t_value,
            "df": self.df,
            "p_value": self.p_value,
            "ci_low": self.ci_low,
            "ci_high": self.ci_high,
        }


@dataclass
class LMMResult:
    method: str
    alpha: float
    coefficients: list[FixedEffect]
    sigma_u2: float
    sigma_e2: float
    icc: float
    deviance: float
    loglik: float
    aic: float
    bic: float
    n_obs: int
    n_clusters: int
    n_params: int
    variance_ratio: float
    lrt: dict = field(default_factory=dict)
    dropped: int = 0
    dropped_columns: list[str] = field(default_factory=list)
    cluster_sizes: list[int] = field(default_factory=list)

    def coefficient(self, name: str) -> FixedEffect:
        for c in self.coefficients:
            if c.name == name:
                return c
        raise KeyError(name)

    def as_dict(self) -> dict:
        return {
            "method": self.method,
            "alpha": self.alpha,
            "n_obs": self.n_obs,
            "n_clusters": self.n_clusters,
            "n_params": self.n_params,
            "sigma_u2": self.sigma_u2,
            "sigma_e2": self.sigma_e2,
            "sigma_u": math.sqrt(self.sigma_u2),
            "sigma_e": math.sqrt(self.sigma_e2),
            "icc": self.icc,
            "loglik": self.loglik,
            "deviance": self.deviance,
            "aic": self.aic,
            "bic": self.bic,
            "variance_ratio": self.variance_ratio,
            "lrt": self.lrt,
            "dropped_rows": self.dropped,
            "dropped_columns": self.dropped_columns,
            "cluster_sizes": self.cluster_sizes,
            "fixed_effects": [c.as_dict() for c in self.coefficients],
        }


def _solve(a: list[list[float]], b: list[float]) -> list[float]:
    """Gaussian elimination with partial pivoting (small p)."""
    n = len(a)
    m = [row[:] for row in a]
    x = b[:]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(m[r][col]))
        if abs(m[pivot][col]) < 1e-13:
            raise DataError(
                "design matrix is singular; remove collinear terms or a redundant factor level"
            )
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            x[col], x[pivot] = x[pivot], x[col]
        inv = 1.0 / m[col][col]
        for r in range(col + 1, n):
            factor = m[r][col] * inv
            if factor == 0.0:
                continue
            for c in range(col, n):
                m[r][c] -= factor * m[col][c]
            x[r] -= factor * x[col]
    out = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = x[r] - sum(m[r][c] * out[c] for c in range(r + 1, n))
        out[r] = s / m[r][r]
    return out


def _inverse(a: list[list[float]]) -> list[list[float]]:
    n = len(a)
    columns = []
    for j in range(n):
        e = [0.0] * n
        e[j] = 1.0
        columns.append(_solve(a, e))
    return [[columns[j][i] for j in range(n)] for i in range(n)]


class _Prepared:
    def __init__(self, X, y, clusters):
        self.p = len(X[0])
        self.n = len(y)
        order: dict[str, list[int]] = {}
        for idx, c in enumerate(clusters):
            order.setdefault(c, []).append(idx)
        self.cluster_rows = list(order.values())
        self.k = len(self.cluster_rows)
        self.sizes = [len(rows) for rows in self.cluster_rows]
        p = self.p
        self.sxx = []
        self.sxy = []
        self.syy = []
        self.sx = []
        self.sy = []
        for rows in self.cluster_rows:
            sxx = [[0.0] * p for _ in range(p)]
            sxy = [0.0] * p
            sx = [0.0] * p
            sy = 0.0
            syy = 0.0
            for r in rows:
                xr = X[r]
                yr = y[r]
                for i in range(p):
                    xi = xr[i]
                    sx[i] += xi
                    sxy[i] += xi * yr
                    row = sxx[i]
                    for j in range(p):
                        row[j] += xi * xr[j]
                sy += yr
                syy += yr * yr
            self.sxx.append(sxx)
            self.sxy.append(sxy)
            self.sx.append(sx)
            self.sy.append(sy)
            self.syy.append(syy)
        self.X = X
        self.y = y

    def _c(self, r: float, i: int) -> float:
        return r / (1.0 + self.sizes[i] * r)

    def moments(self, r: float):
        p = self.p
        a = [[0.0] * p for _ in range(p)]
        b = [0.0] * p
        syy = 0.0
        for i, rows in enumerate(self.cluster_rows):
            c = self._c(r, i)
            sx = self.sx[i]
            for j in range(p):
                sj = sx[j]
                if sj == 0.0:
                    continue
                row = a[j]
                for l in range(p):
                    row[l] -= c * sj * sx[l]
                b[j] -= c * sj * self.sy[i]
            for j in range(p):
                for l in range(p):
                    a[j][l] += self.sxx[i][j][l]
            for j in range(p):
                b[j] += self.sxy[i][j]
            syy += self.syy[i] - c * self.sy[i] * self.sy[i]
        return a, b, syy

    def logdet(self, r: float) -> float:
        if r <= 0.0:
            return 0.0
        return sum(math.log1p(n * r) for n in self.sizes)


def _profile(prep: _Prepared, r: float, method: str):
    a, b, syy = prep.moments(r)
    p = prep.p
    beta = _solve(a, b)
    rss = syy - sum(beta[j] * b[j] for j in range(p))
    rss = max(rss, 1e-300)
    n = prep.n
    logdet = prep.logdet(r)
    if method == "ml":
        sigma_e2 = rss / n
        dev = n * _LOG_2PI + n * math.log(sigma_e2) + logdet + n
    else:
        sigma_e2 = rss / (n - p)
        sign, logdet_a = _logdet_sym(a)
        if sign <= 0:
            return None
        dev = (
            (n - p) * (_LOG_2PI + math.log(sigma_e2) + 1.0)
            + logdet
            + logdet_a
        )
    return {
        "r": r,
        "beta": beta,
        "rss": rss,
        "sigma_e2": sigma_e2,
        "sigma_u2": r * sigma_e2,
        "deviance": dev,
        "a": a,
        "logdet": logdet,
    }


def _logdet_sym(a: list[list[float]]) -> tuple[int, float]:
    n = len(a)
    m = [row[:] for row in a]
    logdet = 0.0
    sign = 1
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(m[r][col]))
        if abs(m[pivot][col]) < 1e-300:
            return 0, -math.inf
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            sign = -sign
        piv = m[col][col]
        if piv < 0:
            sign = -sign
        logdet += math.log(abs(piv))
        inv = 1.0 / piv
        for r in range(col + 1, n):
            factor = m[r][col] * inv
            if factor == 0.0:
                continue
            for c in range(col, n):
                m[r][c] -= factor * m[col][c]
    return sign, logdet


def _brent_min(f, lo: float, hi: float, tol: float = 1e-10, max_iter: int = 200) -> float:
    golden = 0.3819660112501051
    a, b = lo, hi
    x = w = v = a + golden * (b - a)
    fx = fw = fv = f(x)
    d = e = 0.0
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        tol1 = tol * abs(x) + 1e-12
        tol2 = 2.0 * tol1
        if abs(x - mid) <= tol2 - 0.5 * (b - a):
            break
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            etemp = e
            e = d
            if abs(p) < abs(0.5 * q * etemp) and p > q * (a - x) and p < q * (b - x):
                d = p / q
                u = x + d
                if u - a < tol2 or b - u < tol2:
                    d = tol1 if mid - x >= 0 else -tol1
            else:
                e = b - x if x < mid else a - x
                d = golden * e
        else:
            e = b - x if x < mid else a - x
            d = golden * e
        u = x + d if abs(d) >= tol1 else x + (tol1 if d >= 0 else -tol1)
        fu = f(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, w = w, u
                fv, fw = fw, fu
            elif fu <= fv or v == x or v == w:
                v = u
                fv = fu
    return x


def _optimise(target) -> float:
    grid = [-20.0 + 0.25 * i for i in range(int((10.0 + 20.0) / 0.25) + 1)]
    best_u, best_val = grid[0], math.inf
    for u in grid:
        val = target(u)
        if val < best_val:
            best_val, best_u = val, u
    lo = max(-20.0, best_u - 0.5)
    hi = min(10.0, best_u + 0.5)
    u_opt = _brent_min(target, lo, hi)
    if target(lo) <= target(u_opt) and lo <= -20.0 + 1e-12:
        u_opt = -40.0
    return u_opt


def fit_lmm(X: list[list[float]], y: list[float], clusters: list[str], names: list[str],
            method: str = "reml", alpha: float = 0.05, compute_lrt: bool = True,
            dropped: int = 0, dropped_columns: list[str] | None = None) -> LMMResult:
    if method not in {"ml", "reml"}:
        raise DataError("method must be 'ml' or 'reml'")
    if len(X) != len(y) or len(X) != len(clusters):
        raise DataError("design, outcome and cluster arrays differ in length")
    prep = _Prepared(X, y, clusters)
    if prep.p >= prep.n - prep.k:
        raise DataError("model has too many parameters for the number of observations")

    def deviance_at(r: float) -> float:
        prof = _profile(prep, r, method)
        return math.inf if prof is None else prof["deviance"]

    def target(u: float) -> float:
        return deviance_at(math.exp(u))

    u_opt = _optimise(target)
    r_opt = 0.0 if u_opt <= -30.0 else math.exp(u_opt)
    fit = _profile(prep, r_opt, method)
    if fit is None:
        raise DataError("failed to evaluate the profile likelihood at the optimum")

    beta = fit["beta"]
    sigma_e2 = fit["sigma_e2"]
    sigma_u2 = fit["sigma_u2"]
    a = fit["a"]
    a_inv = _inverse(a)
    n = prep.n
    p = prep.p
    k = prep.k

    # Satterthwaite degrees of freedom for each fixed effect.
    w_vectors = []
    for j in range(p):
        u = [a_inv[j][l] for l in range(p)]
        tvec = [sum(row[l] * u[l] for l in range(p)) for row in X]
        su = [sum(prep.sx[i][l] * u[l] for l in range(p)) for i in range(k)]
        w = [0.0] * n
        for i, rows in enumerate(prep.cluster_rows):
            c = prep._c(r_opt, i)
            corr = c * su[i]
            for row in rows:
                w[row] = tvec[row] - corr
        w_vectors.append(w)

    tcrit_cache: dict[float, float] = {}
    coefficients = []
    for j, name in enumerate(names):
        var = sigma_e2 * a_inv[j][j]
        se = math.sqrt(max(var, 0.0))
        w = w_vectors[j]
        g_u = 0.0
        for i, rows in enumerate(prep.cluster_rows):
            s = 0.0
            for row in rows:
                s += w[row]
            g_u += s * s
        g_e = sum(v * v for v in w)
        denom = 0.0
        if k > 1 and sigma_u2 > 0:
            denom += (sigma_u2 ** 2) * (g_u ** 2) / (k - 1)
        if n > p:
            denom += (sigma_e2 ** 2) * (g_e ** 2) / (n - p)
        if denom > 0 and var > 0:
            df = (var ** 2) / denom
        else:
            df = float(n - p)
        df = max(1.0, min(df, float(n - p)))
        df_key = round(df, 10)
        if df_key not in tcrit_cache:
            tcrit_cache[df_key] = mathx.t_crit_two_sided(alpha, df)
        tcrit = tcrit_cache[df_key]
        est = beta[j]
        tval = est / se if se > 0 else 0.0
        pval = mathx.t_sf2(tval, df) if se > 0 else 0.0
        coefficients.append(
            FixedEffect(
                name=name,
                estimate=est,
                se=se,
                t_value=tval,
                df=df,
                p_value=pval,
                ci_low=est - tcrit * se,
                ci_high=est + tcrit * se,
            )
        )

    dev = fit["deviance"]
    n_params = p + 2
    loglik = -0.5 * dev
    aic = dev + 2.0 * n_params
    bic_n = n - p if method == "reml" else n
    bic = dev + math.log(bic_n) * n_params

    lrt = {}
    if compute_lrt:
        ml = _profile(prep, 0.0, "ml")
        if ml is None:
            raise DataError("OLS comparison fit failed")
        u_ml = _optimise(lambda u: (lambda prof: math.inf if prof is None else prof["deviance"])(
            _profile(prep, math.exp(u), "ml")))
        r_ml = 0.0 if u_ml <= -30.0 else math.exp(u_ml)
        ml_fit = _profile(prep, r_ml, "ml")
        stat = ml["deviance"] - ml_fit["deviance"]
        stat = max(0.0, stat)
        lrt = {
            "chi2": stat,
            "df": 1,
            "p_value": 0.5 * mathx.chi2_sf(stat, 1.0),
            "p_value_naive": mathx.chi2_sf(stat, 1.0),
            "test": "LRT random-intercept LMM vs OLS (ML), 50:50 chi-square mixture",
        }

    return LMMResult(
        method=method,
        alpha=alpha,
        coefficients=coefficients,
        sigma_u2=sigma_u2,
        sigma_e2=sigma_e2,
        icc=sigma_u2 / (sigma_u2 + sigma_e2) if (sigma_u2 + sigma_e2) > 0 else 0.0,
        deviance=dev,
        loglik=loglik,
        aic=aic,
        bic=bic,
        n_obs=n,
        n_clusters=k,
        n_params=n_params,
        variance_ratio=r_opt,
        lrt=lrt,
        dropped=dropped,
        dropped_columns=list(dropped_columns or []),
        cluster_sizes=prep.sizes,
    )
