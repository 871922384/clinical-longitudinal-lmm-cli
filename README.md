# clinical-longitudinal-lmm-cli

[![CI](https://github.com/871922384/clinical-longitudinal-lmm-cli/actions/workflows/ci.yml/badge.svg)](https://github.com/871922384/clinical-longitudinal-lmm-cli/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Runtime dependencies](https://img.shields.io/badge/runtime%20dependencies-0-brightgreen)](pyproject.toml)
[![R](https://img.shields.io/badge/R-4.6.1-276DC3)](examples/r_cross_check.R)

**Zero-dependency Python library and CLI for longitudinal repeated-measures data,
cluster-randomised trials, and random-intercept linear mixed models.**
One command fits the model, prints the table, and draws a publication SVG.
Every number is checked against R 4.6.1 (`nlme`, `car`, base R) — not against
a remembered textbook formula.

<img src="gallery/trajectory_demo.svg" alt="Synthetic longitudinal trajectories with 95% CI and subject spaghetti lines" width="860">

*`clinical-lmm plot-trajectory` on synthetic data; the SVG is committed and
rebuilt byte-for-byte by CI.*

---

## Why this exists

Repeated measurements on the same person, and patients inside the same clinic,
are not independent. Analysing them as independent observations shrinks the
standard error, narrows the confidence interval, and turns a null trial into a
"significant" one. The corrections are well known but easy to get subtly wrong:
`n0` for unequal cluster sizes, the exact F interval for ICC(1), the
Eldridge design effect when cluster sizes vary, the difference between ML and
REML, and the Greenhouse-Geisser/Huynh-Feldt epsilons.

This repository puts those corrections in one small, auditable package:

- **`icc`** — ICC(1) with Searle's unbalanced `n0`, exact 95% CI, DEFF, effective N;
- **`cluster-power`** — cluster-trial power and cluster counts, continuous or binary;
- **`lmm`** — random-intercept LMM by exact profiled ML/REML, Satterthwaite df, LRT vs OLS;
- **`rm-anova`** — within-subject ANOVA with GG and HF sphericity corrections;
- **`plot-trajectory` / `plot-icc`** — deterministic SVG, no plotting library;
- **`--json` / `--r-code`** — agent-friendly output and the equivalent R script.

It is a statistics tool for researchers and coding agents, not a medical
device. It does not provide medical advice, and every example dataset here is
fabricated (`SYN-` identifiers).

## Install

Python 3.10 or newer. There is nothing else to install.

```bash
pip install git+https://github.com/871922384/clinical-longitudinal-lmm-cli.git
```

Verify:

```bash
clinical-lmm --version
# clinical-lmm 1.0.0
```

## Quick start

```bash
# ICC(1) for 32 clusters of size 6-18
clinical-lmm icc --input examples/cluster_cross_sectional_synthetic.csv \
  --value value --cluster cluster

# Required clusters per arm for a 5-point difference, SD 12, m = 20, ICC = 0.05, CV = 0.3
clinical-lmm cluster-power --mean0 10 --mean1 15 --sd 12 \
  --m 20 --icc 0.05 --cv 0.3

# Random-intercept LMM with a group x time interaction
clinical-lmm lmm --input examples/trial_longitudinal_synthetic.csv \
  --formula "outcome ~ arm + time + arm:time + baseline" --cluster cluster

# Repeated-measures ANOVA with sphericity corrections
clinical-lmm rm-anova --input examples/rm_long_synthetic.csv \
  --subject subject --time time --value value

# SVG figures
clinical-lmm plot-trajectory --input examples/trial_longitudinal_synthetic.csv \
  --time time --value outcome --group arm --subject subject \
  --spaghetti --out trajectory.svg
clinical-lmm plot-icc --input examples/cluster_cross_sectional_synthetic.csv \
  --value value --cluster cluster --out clusters.svg

# Reproducible R code and machine-readable output
clinical-lmm lmm --input examples/trial_longitudinal_synthetic.csv \
  --formula "outcome ~ arm + time + arm:time + baseline" \
  --cluster cluster --r-code --json
```

### What the output looks like

```
Random-intercept linear mixed model (REML)
  Observations  1084
  Clusters      24
  sigma_u^2     10.9399
  sigma_e^2     20.2299
  ICC           0.3510
  -2 logLik     6420.1713
  AIC           6434.1713
  BIC           6469.0579

Fixed effects (Satterthwaite df)
  Term                  Estimate       SE        t       df    95% LL    95% UL        p
  (Intercept)           29.66236  1.25916   23.557    68.42  27.15003  32.17469  < 0.001
  armintervention        4.71769  1.41600    3.332    27.80   1.81623   7.61915    0.002
  time                   1.16631  0.04362   26.737  1079.00   1.08072   1.25190  < 0.001
  armintervention:time  -0.84541  0.06158  -13.729  1079.00  -0.96623  -0.72458  < 0.001
  baseline               0.26485  0.01556   17.018  1079.00   0.23432   0.29539  < 0.001

LRT vs OLS: chi2(1) = 362.1997, p = < 0.001 (50:50 mixture)
```

## What is computed

With `N` observations in `k` clusters of sizes `n_i`, and `n0` Searle's
effective cluster size:

```
n0   = (N - sum(n_i^2) / N) / (k - 1)
ICC  = (MSB - MSW) / (MSB + (n0 - 1) MSW)
CI   = (F / F_hi - 1) / (F / F_hi + n0 - 1),  (F / F_lo - 1) / (F / F_lo + n0 - 1)
DEFF = 1 + (m_bar - 1) ICC
DEFF_unequal = 1 + ((1 + CV^2) m_bar - 1) ICC
N_eff = N / DEFF
```

The confidence interval is the exact Searle/Smith interval. `DEFF_unequal` is
the Kish/Eldridge expression used for unequal cluster sizes.

### Cluster-trial power

For a mean difference `delta` with SD `sigma`, `k` clusters per arm and mean
cluster size `m`:

```
DEFF   = 1 + ((1 + CV^2) m - 1) ICC
SE     = sqrt(2 sigma^2 / (k m) * DEFF)
T      ~ t(df = 2k - 2, ncp = delta / SE)
power  = P(T < -t_crit) + P(T > t_crit)
```

Binary endpoints replace the variance with `p0(1-p0) + p1(1-p1)`. Solving for
`k` is an integer search that recomputes the t critical value at each candidate,
so small cluster counts are not over-stated. This matches Eldridge, Ashby &
Kerry (2006) and the classical `clusterPower` formula.

### Random-intercept LMM

```
y_ij = x_ij' beta + u_i + e_ij
u_i ~ N(0, sigma_u^2),  e_ij ~ N(0, sigma_e^2)
V_i  = sigma_e^2 I + sigma_u^2 J
```

With `r = sigma_u^2 / sigma_e^2`, `A_i = I + r J` and the Sherman-Morrison
inverse `A_i^-1 = I - r/(1 + n_i r) J`. The fixed effects are profiled out
analytically, leaving a one-dimensional profile likelihood in `r` that is
maximised with a grid start plus Brent's method. Every likelihood evaluation is
O(N), so unbalanced follow-up is handled exactly:

```
beta  = (sum X_i' A_i^-1 X_i)^-1 (sum X_i' A_i^-1 y_i)
SE_j  = sqrt(sigma_e^2 [A^-1]_jj)
AIC   = -2 logLik + 2(p + 2)
BIC   = -2 logLik + log(n_eff)(p + 2)
```

`n_eff` is `n - p` for REML and `n` for ML, matching `nlme`. Standard errors use
the GLS covariance; the t tests use a Satterthwaite approximation with the REML
degrees of freedom for the variance components. The LRT against OLS is computed
from ML fits and reported with both the naive chi-square p-value and the correct
50:50 mixture p-value.

### Repeated-measures ANOVA

```
SS_time    = n sum_j (ybar_.j - ybar..)^2
SS_subject = t sum_i (ybar_i. - ybar..)^2
SS_error   = SS_total - SS_time - SS_subject
F          = (SS_time/(t-1)) / (SS_error/((t-1)(n-1)))
eps_GG     = tr(CSC)^2 / ((t-1) tr((CSC)^2)),   C = I - J/t
eps_HF     = min(1, (n(t-1)eps_GG - 2) / ((t-1)(n - 1 - (t-1)eps_GG)))
```

Adjusted p-values use `F` with `eps*(t-1)` and `eps*(t-1)(n-1)` degrees of
freedom. Subjects without a complete set of timepoints are dropped and counted.

## Formula syntax

`--formula` accepts R-style right-hand sides (a left-hand side is allowed and
its variable becomes the outcome):

| Syntax | Meaning |
|---|---|
| `arm + time + baseline` | main effects |
| `arm*time` | `arm + time + arm:time` |
| `arm:time` | interaction only |
| `0 + ...` or `... + -1` | drop the intercept |
| `factor(time)` / `C(time)` | force a numeric column to be categorical |

Categorical columns are dummy coded against the sorted first level, and columns
are named R-style (`armintervention`, `armintervention:time`). Missing values in
any used column drop that row and are reported as `dropped_rows`.

## R 4.6.1 cross-check

`docs/r-crosscheck.json` is produced by `examples/r_cross_check.R` with R 4.6.1,
`nlme`, `car`, and `jsonlite`. `scripts/compare_r.py` recomputes every quantity
from the Python engines and compares them.

| Block | Quantity | R 4.6.1 | clinical-lmm | abs delta |
|---|---|---:|---:|---:|
| lmm reml | -2 logLik | 6420.1713368759 | 6420.1713368759 | 6e-12 |
| lmm reml | beta[armintervention] | 4.71769108590724 | 4.71769108590724 | 1e-14 |
| lmm reml | SE[armintervention] | 1.41599759180349 | 1.41599739070648 | 2e-07 |
| lmm ml | -2 logLik | 6408.30323377849 | 6408.30323377848 | 1e-14 |
| lmm unbalanced reml | -2 logLik | 4346.56601409104 | 4346.56601409104 | 1e-12 |
| icc | ICC(1) | 0.29638033937142 | 0.29638033937142 | 7e-16 |
| icc | DEFF unequal | 4.26952113211491 | 4.26952113211490 | 7e-15 |
| rm-anova | epsilon GG | 0.616096093901581 | 0.616096093901581 | 6e-16 |
| rm-anova | epsilon HF | 0.656172853307657 | 0.656172853307658 | 6e-16 |
| cluster-power | power (k=10) | 0.78779389042524 | 0.78779389042509 | 2e-13 |

The largest relative difference across the whole table is **3.1e-7**; every
fixed effect, standard error and likelihood agrees to better than 1e-6
absolute. Variance components can differ in the 7th significant digit because
the REML surface is almost flat there: `-2 logLik` still agrees to 6e-12.
Full table and conventions: [`docs/r-crosscheck.md`](docs/r-crosscheck.md).

```bash
Rscript examples/r_cross_check.R docs/r-crosscheck.json
python scripts/compare_r.py --write
```

## Output formats and determinism

- `--json` emits a stable, quantised document (12 significant digits, non-finite
  values become `null`). The same input produces byte-identical output on
  Linux and macOS.
- `--r-code` prints the `nlme::lme`, `lme4::lmer`, base-R ANOVA, ICC, and
  `clusterPower` equivalent scripts, using the exact formula and data path.
- SVG coordinates are rounded to two decimals and element order is fixed;
  `scripts/build_gallery.py` reproduces `gallery/` byte for byte.

## Validation

```bash
python -m unittest discover -s tests -v    # 295 tests
python scripts/compare_r.py                # live R comparison
python scripts/build_gallery.py            # rebuild committed figures
```

The suite covers distribution accuracy, unbalanced clusters, ML/REML parity,
formula parsing, missing data, SVG XML validity, CLI behaviour, and the
compliance gate.

## Data and compliance

- All example data are synthetic (`data_scope: synthetic_demo_only`) and were
  generated with a fixed seed by `scripts/make_synthetic_data.py`.
- No patient records, no hospital identifiers, no re-identification risk.
- No journal ranking claims, no citation-database manipulation, and no
  bypassing of access restrictions.
- The tool reports statistics only; interpretation and clinical decisions
  remain with the investigator.

## Related tools

- [jikeyan-research-mcp](https://github.com/871922384/jikeyan-research-mcp) — literature and metadata MCP server.
- [clinical-prediction-model-calibration-cli](https://github.com/871922384/clinical-prediction-model-calibration-cli) — calibration and decision curves.
- [clinical-biostatistics-r-templates](https://github.com/871922384/clinical-biostatistics-r-templates) — runnable R analysis templates.

More tools and the Mesh literature index: [jikeyan.cn/en/tools](https://jikeyan.cn/en/tools/),
[global.jikeyan.cn/en/mesh](https://global.jikeyan.cn/en/mesh/), and
[jikeyan.cn/download](https://jikeyan.cn/download/).

## License

MIT. See [LICENSE](LICENSE).
