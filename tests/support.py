"""Shared helpers for the unittest suite."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
EXAMPLES = ROOT / "examples"
sys.path.insert(0, str(SRC))


def run_cli(*args: str, env: dict | None = None) -> subprocess.CompletedProcess:
    full_env = os.environ.copy()
    full_env["PYTHONPATH"] = str(SRC) + os.pathsep + full_env.get("PYTHONPATH", "")
    cmd = [sys.executable, "-m", "clinical_lmm_cli", *args]
    return subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True,
                          env=full_env if env is None else {**full_env, **env})


def run_cli_json(*args: str) -> dict:
    proc = run_cli(*args, "--json")
    if proc.returncode != 0:
        raise AssertionError(f"CLI failed ({proc.returncode}): {proc.stderr}")
    return json.loads(proc.stdout)


def balanced_cluster_data() -> tuple[list[float], list[str]]:
    """Small balanced one-way layout with a known ANOVA table."""
    clusters = []
    values = []
    offsets = [-1.5, 0.0, 1.5, 3.0]
    reps = [2.0, 3.0, 4.0, 5.0]
    for ci, (offset, rep) in enumerate(zip(offsets, reps)):
        for r in range(3):
            clusters.append(f"SYN-B{ci}")
            values.append(10.0 + offset + 0.5 * r)
    return values, clusters


def icc_reference() -> dict:
    return json.loads((ROOT / "docs/r-crosscheck.json").read_text())
