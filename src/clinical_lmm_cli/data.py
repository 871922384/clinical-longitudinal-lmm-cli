"""CSV reading and numeric coercion helpers."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Iterable

_MISSING = {"", "na", "nan", "null", "none", "."}


class DataError(ValueError):
    """Raised when an input table cannot be used for the requested analysis."""


def read_csv(path: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    path = Path(path)
    if not path.exists():
        raise DataError(f"input file not found: {path}")
    with path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            raise DataError(f"input file has no header row: {path}")
        fieldnames = [name.strip() for name in reader.fieldnames]
        rows = []
        for raw in reader:
            cleaned = {}
            for key, value in raw.items():
                if key is None:
                    continue
                cleaned[key.strip()] = (value or "").strip()
            rows.append(cleaned)
    if not rows:
        raise DataError(f"input file has no data rows: {path}")
    return fieldnames, rows


def is_missing(value: str | None) -> bool:
    return value is None or str(value).strip().lower() in _MISSING


def to_float(value: str, column: str) -> float:
    if is_missing(value):
        raise DataError(f"missing value in column '{column}'")
    try:
        out = float(value)
    except ValueError as exc:
        raise DataError(f"non-numeric value {value!r} in column '{column}'") from exc
    if not math.isfinite(out):
        raise DataError(f"non-finite value {value!r} in column '{column}'")
    return out


def numeric_series(rows: Iterable[dict[str, str]], column: str) -> list[float]:
    values = []
    for row in rows:
        if is_missing(row.get(column)):
            raise DataError(f"missing value in column '{column}'")
        values.append(to_float(row[column], column))
    return values


def column_is_numeric(rows: list[dict[str, str]], column: str) -> bool:
    seen = False
    for row in rows:
        value = row.get(column)
        if is_missing(value):
            continue
        seen = True
        try:
            float(value)  # type: ignore[arg-type]
        except ValueError:
            return False
    return seen


def require_columns(rows: list[dict[str, str]], columns: Iterable[str]) -> None:
    if not rows:
        raise DataError("no data rows")
    available = set(rows[0].keys())
    missing = [c for c in columns if c not in available]
    if missing:
        raise DataError(
            "column(s) not found: " + ", ".join(missing)
            + "; available: " + ", ".join(sorted(available))
        )


def format_number(value: float, digits: int = 4) -> str:
    if value is None or not math.isfinite(value):
        return "NA"
    if value != 0.0 and (abs(value) < 1e-4 or abs(value) >= 1e6):
        return f"{value:.{digits - 1}e}"
    return f"{value:.{digits}f}"


def format_p(value: float) -> str:
    if not math.isfinite(value):
        return "NA"
    if value < 0.001:
        return "< 0.001"
    return f"{value:.3f}"
