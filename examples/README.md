# Synthetic example data

`data_scope: synthetic_demo_only`

Every row in this directory is fabricated with a fixed random seed by
[`scripts/make_synthetic_data.py`](../scripts/make_synthetic_data.py). The
files contain no patient data, no hospital records, and no values derived from
any real study. Identifiers are deliberately prefixed with `SYN-` so a stray
file cannot be mistaken for real data.

| File | Rows | Structure | Used by |
|---|---:|---|---|
| `trial_longitudinal_synthetic.csv` | 1084 | 24 clusters x 4 timepoints, balanced follow-up | `lmm`, `plot-trajectory` |
| `trial_unbalanced_synthetic.csv` | 747 | 20 clusters, subject dropout, unbalanced rows | `lmm` |
| `cluster_cross_sectional_synthetic.csv` | 364 | 32 clusters of size 6-18, one measurement | `icc`, `plot-icc` |
| `rm_long_synthetic.csv` | 120 | 30 subjects x 4 timepoints, complete | `rm-anova` |
| `missing_rows_synthetic.csv` | 144 | 8 clusters with two blank outcomes | missing-data handling |

Columns:

- `cluster` — cluster identifier (`SYN-C01`, `SYN-U01`, `SYN-K01`, `SYN-M01`).
- `subject` — participant within cluster (`SYN-S0001`, `SYN-U0001`, `SYN-R001`).
- `arm` — `control` or `intervention`.
- `time` — numeric follow-up time in months (or a visit index for the RM data).
- `baseline`, `age`, `sex` — baseline covariates.
- `outcome` / `value` — the analysed measurement.

Regenerate with:

```bash
python scripts/make_synthetic_data.py
```

The generator is deterministic, so a regeneration must leave `git status`
clean. These files are for demonstrating the software, not for making
clinical decisions.
