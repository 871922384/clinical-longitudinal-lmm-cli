"""Generate the synthetic example datasets (100% fabricated, no PHI).

Run from the repository root:

    python scripts/make_synthetic_data.py

The random seed is fixed, so re-running the script reproduces the committed
CSVs byte for byte.
"""

from __future__ import annotations

import csv
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def gauss(rng: random.Random, mean: float = 0.0, sd: float = 1.0) -> float:
    return rng.gauss(mean, sd)


def write(name: str, header: list[str], rows: list[list]) -> None:
    path = EXAMPLES / name
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print(f"wrote {path.relative_to(ROOT)} ({len(rows)} rows)")


def trial_longitudinal() -> None:
    rng = random.Random(20261212)
    header = [
        "cluster", "subject", "arm", "time", "baseline", "age", "sex", "outcome",
    ]
    rows = []
    subject_no = 0
    for cluster_no in range(1, 25):
        arm = "control" if cluster_no <= 12 else "intervention"
        n_subjects = rng.choice([8, 9, 10, 11, 12, 12, 13, 14])
        u = gauss(rng, 0.0, 3.0)
        for _ in range(n_subjects):
            subject_no += 1
            subject = f"SYN-S{subject_no:04d}"
            baseline = gauss(rng, 50.0, 9.0)
            age = min(79.0, max(22.0, gauss(rng, 57.0, 10.5)))
            sex = "female" if rng.random() < 0.52 else "male"
            for time in (0.0, 3.0, 6.0, 12.0):
                treatment = 1.0 if arm == "intervention" else 0.0
                mean = (
                    42.0
                    + 5.0 * treatment
                    + 1.15 * time
                    - 0.85 * treatment * time
                    + 0.24 * (baseline - 50.0)
                    + 0.11 * (age - 57.0)
                    + 1.4 * (1.0 if sex == "female" else 0.0)
                )
                outcome = mean + u + gauss(rng, 0.0, 4.2)
                rows.append([
                    f"SYN-C{cluster_no:02d}", subject, arm, f"{time:g}",
                    f"{baseline:.3f}", f"{age:.2f}", sex, f"{outcome:.4f}",
                ])
    write("trial_longitudinal_synthetic.csv", header, rows)


def trial_unbalanced() -> None:
    """Same design as the main trial but with deterministic subject dropout."""
    rng = random.Random(20261216)
    header = ["cluster", "subject", "arm", "time", "baseline", "outcome"]
    rows = []
    subject_no = 0
    for cluster_no in range(1, 21):
        arm = "control" if cluster_no <= 10 else "intervention"
        n_subjects = rng.choice([7, 9, 10, 11, 12, 15])
        u = gauss(rng, 0.0, 2.6)
        for _ in range(n_subjects):
            subject_no += 1
            subject = f"SYN-U{subject_no:04d}"
            baseline = gauss(rng, 48.0, 8.0)
            drop = rng.random()
            observed = [0.0, 3.0, 6.0, 12.0]
            if drop < 0.12:
                observed = observed[:2]
            elif drop < 0.25:
                observed = observed[:3]
            for time in observed:
                treatment = 1.0 if arm == "intervention" else 0.0
                mean = (41.0 + 4.2 * treatment + 1.0 * time - 0.7 * treatment * time
                        + 0.22 * (baseline - 48.0))
                rows.append([
                    f"SYN-U{cluster_no:02d}", subject, arm, f"{time:g}",
                    f"{baseline:.3f}", f"{mean + u + gauss(rng, 0.0, 4.0):.4f}",
                ])
    write("trial_unbalanced_synthetic.csv", header, rows)


def cluster_cross_sectional() -> None:
    rng = random.Random(20261213)
    header = ["cluster", "participant", "arm", "sex", "value"]
    rows = []
    pid = 0
    for cluster_no in range(1, 33):
        arm = "control" if cluster_no <= 16 else "intervention"
        n = rng.choice([6, 8, 9, 10, 11, 12, 14, 16, 18])
        u = gauss(rng, 0.0, 0.55)
        shift = 0.0 if arm == "control" else 0.35
        for _ in range(n):
            pid += 1
            sex = "female" if rng.random() < 0.5 else "male"
            value = 5.2 + shift + u + 0.18 * (1.0 if sex == "female" else 0.0) + gauss(rng, 0.0, 1.0)
            rows.append([
                f"SYN-K{cluster_no:02d}", f"SYN-P{pid:04d}", arm, sex, f"{value:.4f}",
            ])
    write("cluster_cross_sectional_synthetic.csv", header, rows)


def repeated_measures() -> None:
    rng = random.Random(20261214)
    header = ["subject", "time", "value", "group"]
    rows = []
    for subject_no in range(1, 31):
        subject = f"SYN-R{subject_no:03d}"
        group = "control" if subject_no <= 15 else "intervention"
        s = gauss(rng, 0.0, 0.9)
        for time in (0.0, 1.0, 2.0, 4.0):
            base = 10.0 + 2.1 * time - 0.22 * time * time
            if group == "intervention":
                base += 0.8 * time
            rows.append([subject, f"{time:g}", f"{base + s + gauss(rng, 0.0, 0.7):.4f}", group])
    write("rm_long_synthetic.csv", header, rows)


def missing_rows() -> None:
    rng = random.Random(20261215)
    header = ["cluster", "subject", "arm", "time", "outcome"]
    rows = []
    for cluster_no in range(1, 9):
        arm = "control" if cluster_no <= 4 else "intervention"
        u = gauss(rng, 0.0, 2.0)
        for subject_no in range(1, 7):
            for time in (0.0, 6.0, 12.0):
                value = 30.0 + 3.0 * (arm == "intervention") + 1.1 * time + u + gauss(rng, 0.0, 2.0)
                text = f"{value:.3f}"
                if cluster_no == 2 and subject_no == 3 and time == 6.0:
                    text = ""
                if cluster_no == 5 and subject_no == 1 and time == 0.0:
                    text = "NA"
                rows.append([f"SYN-M{cluster_no:02d}", f"SYN-MS{subject_no:02d}", arm,
                             f"{time:g}", text])
    write("missing_rows_synthetic.csv", header, rows)


def main() -> None:
    EXAMPLES.mkdir(exist_ok=True)
    trial_longitudinal()
    trial_unbalanced()
    cluster_cross_sectional()
    repeated_measures()
    missing_rows()


if __name__ == "__main__":
    main()
