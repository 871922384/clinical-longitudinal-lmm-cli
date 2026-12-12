"""JSON helpers: deterministic float quantisation and safe dumping."""

from __future__ import annotations

import json
import math


def quantise(value, sig: int = 12):
    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        if value == 0.0:
            return 0.0
        return float(f"{value:.{sig}g}")
    if isinstance(value, dict):
        return {str(k): quantise(v, sig) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [quantise(v, sig) for v in value]
    return value


def dumps(obj, sig: int = 12) -> str:
    return json.dumps(quantise(obj, sig), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
