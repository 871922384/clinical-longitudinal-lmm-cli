"""R-style model formula parsing and design-matrix construction.

Supported syntax on the right-hand side:

* ``a + b`` main effects
* ``a:b`` interaction
* ``a*b`` all main effects and interactions of the factors listed
* ``1`` / ``0`` / ``-1`` intercept control
* ``factor(x)`` or ``C(x)`` to force a numeric-looking column to be categorical

Numeric columns enter as one column.  Categorical columns are dummy coded
against the first level in sorted order, matching R's default factor
contrasts.  Interaction columns are the elementwise product of the component
columns and are named R-style, e.g. ``armIntervention:time``.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass, field

from .data import DataError, column_is_numeric, is_missing, to_float

_WRAPPER_RE = re.compile(r"^(?:factor|C)\((.+)\)$")


@dataclass
class Term:
    factors: tuple[str, ...]

    @property
    def label(self) -> str:
        return ":".join(self.factors)


@dataclass
class Design:
    y: list[float]
    rows: list[dict[str, str]]
    clusters: list[str]
    names: list[str]
    matrix: list[list[float]]
    levels: dict[str, list[str]] = field(default_factory=dict)
    dropped_columns: list[str] = field(default_factory=list)
    dropped: int = 0
    n_obs: int = 0
    n_clusters: int = 0


def normalise_formula(formula: str) -> tuple[bool, list[Term]]:
    if "~" in formula:
        pos = formula.index("~")
        formula = formula[pos + 1:]
    expr = formula.replace(" ", "")
    if not expr:
        raise DataError("empty model formula")
    trailing_no_intercept = expr.endswith("-1") and not expr.endswith(":-1")
    pieces = [p for p in expr.split("+") if p]
    if not pieces:
        raise DataError("empty model formula")
    if trailing_no_intercept:
        expr = expr[:-2].rstrip("+")
    intercept = not trailing_no_intercept
    terms: list[Term] = []
    seen: set[tuple[str, ...]] = set()

    def add(term: Term) -> None:
        if term.factors and term.factors not in seen:
            seen.add(term.factors)
            terms.append(term)

    for piece in pieces:
        if piece in {"1"}:
            intercept = True
            continue
        if piece in {"0", "-1"}:
            intercept = False
            continue
        if piece.startswith("-"):
            raise DataError(f"unsupported formula term: {piece}")
        parts = [p for group in piece.split("*") for p in group.split(":") if p]
        if not parts:
            raise DataError(f"invalid formula term: {piece}")
        for size in range(1, len(parts) + 1):
            for combo in itertools.combinations(parts, size):
                factors = []
                for raw in combo:
                    match = _WRAPPER_RE.match(raw)
                    name = match.group(1) if match else raw
                    if not name:
                        raise DataError(f"invalid factor in term: {piece}")
                    factors.append(name)
                add(Term(tuple(factors)))
    if not terms and not intercept:
        raise DataError("formula contains no model terms")
    return intercept, terms


def _base_encoding(rows, column: str, force_categorical: bool):
    numeric = (not force_categorical) and column_is_numeric(rows, column)
    if numeric:
        return {"kind": "numeric", "columns": [column], "levels": [column]}
    values = sorted({row.get(column, "") for row in rows if not is_missing(row.get(column))})
    if len(values) < 2:
        raise DataError(
            f"categorical column '{column}' needs at least two observed levels"
        )
    level_columns = values[1:]
    return {
        "kind": "categorical",
        "columns": [f"{column}{level}" for level in level_columns],
        "levels": values,
    }


def _cell(row, column: str, encoding) -> list[float] | None:
    raw = row.get(column)
    if is_missing(raw):
        return None
    if encoding["kind"] == "numeric":
        return [to_float(raw, column)]
    if raw not in encoding["levels"]:
        raise DataError(f"unexpected level {raw!r} in column '{column}'")
    ref = encoding["levels"][0]
    return [1.0 if raw == level else 0.0 for level in encoding["levels"][1:]] if raw != ref else [0.0] * (len(encoding["levels"]) - 1)


def build_design(rows, y_col: str, cluster_col: str, formula: str | None = None,
                 fixed: str | None = None) -> Design:
    intercept, terms = normalise_formula(formula if formula else " + ".join(
        [t for t in (fixed or "").split(",") if t.strip()]
    ))
    if not terms and not intercept:
        raise DataError("no fixed effects were requested")

    base_columns: list[str] = []
    forced: set[str] = set()
    for term in terms:
        for factor in term.factors:
            if factor not in base_columns:
                base_columns.append(factor)
    # honour factor()/C() wrappers anywhere in the formula
    raw = (formula or "").replace(" ", "")
    for token in re.findall(r"(?:factor|C)\(([^()]+)\)", raw):
        forced.add(token)

    encodings = {c: _base_encoding(rows, c, c in forced) for c in base_columns}
    levels = {c: e["levels"] for c, e in encodings.items() if e["kind"] == "categorical"}
    terms = [Term(tuple(c for c in t.factors)) for t in terms]

    columns: list[str] = []
    if intercept:
        columns.append("(Intercept)")
    for term in terms:
        enc_list = [encodings[f] for f in term.factors]
        combos = list(itertools.product(*[range(len(e["columns"])) for e in enc_list]))
        for combo in combos:
            labels = [enc["columns"][idx] for enc, idx in zip(enc_list, combo)]
            columns.append(":".join(labels))

    # A categorical main effect with no dummy columns (single level) yields
    # nothing; the earlier validation prevents most of that.
    y, clusters, kept, matrix = [], [], [], []
    dropped = 0
    for row in rows:
        if is_missing(row.get(y_col)) or is_missing(row.get(cluster_col)):
            dropped += 1
            continue
        cells = [_cell(row, c, encodings[c]) for c in base_columns]
        if any(cell is None for cell in cells):
            dropped += 1
            continue
        values_by_base = dict(zip(base_columns, cells))
        vector = []
        if intercept:
            vector.append(1.0)
        for term in terms:
            enc_list = [encodings[f] for f in term.factors]
            combos = list(itertools.product(*[range(len(e["columns"])) for e in enc_list]))
            for combo in combos:
                value = 1.0
                for factor, enc, idx in zip(term.factors, enc_list, combo):
                    value *= values_by_base[factor][idx]
                vector.append(value)
        y.append(to_float(row[y_col], y_col))
        clusters.append(row[cluster_col])
        kept.append(row)
        matrix.append(vector)

    if len(y) < len(base_columns) + 2:
        raise DataError("too few complete rows for the requested model")
    if len(set(clusters)) < 2:
        raise DataError("the cluster column needs at least two clusters")

    # drop all-zero columns (possible when a factor combination never occurs)
    keep_idx = []
    dropped_columns = []
    for j, name in enumerate(columns):
        if any(abs(row[j]) > 0 for row in matrix):
            keep_idx.append(j)
        else:
            dropped_columns.append(name)
    if len(keep_idx) != len(columns):
        columns = [columns[j] for j in keep_idx]
        matrix = [[row[j] for j in keep_idx] for row in matrix]
    if not columns:
        raise DataError("design matrix has no columns")

    return Design(
        y=y,
        rows=kept,
        clusters=clusters,
        names=columns,
        matrix=matrix,
        levels=levels,
        dropped_columns=dropped_columns,
        dropped=dropped,
        n_obs=len(y),
        n_clusters=len(set(clusters)),
    )
