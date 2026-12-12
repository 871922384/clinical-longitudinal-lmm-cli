"""Capability metadata printed by ``clinical-lmm engines``."""

from __future__ import annotations

from . import __version__

ENGINES = [
    {
        "name": "icc",
        "summary": "One-way random-effects ICC(1), exact unequal-cluster n0, Searle/Smith CI, DEFF and effective N",
        "inputs": ["value", "cluster"],
        "outputs": [
            "icc", "icc_ci_low", "icc_ci_high", "sigma_between2", "sigma_within2",
            "f_stat", "df1", "df2", "p_value", "design_effect",
            "design_effect_unequal", "effective_n",
        ],
        "r_reference": "aov() + Searle/Smith F interval",
    },
    {
        "name": "cluster-power",
        "summary": "Cluster-RCT power and cluster counts for continuous and binary endpoints (Eldridge 2006, t df 2k-2)",
        "inputs": ["icc", "mean cluster size", "CV", "effect size", "alpha", "power"],
        "outputs": ["clusters_per_arm", "power", "design_effect", "total_n", "effective_n", "df"],
        "r_reference": "base R pt() with noncentral t; clusterPower::cpa.design compatible formula",
    },
    {
        "name": "lmm",
        "summary": "Random-intercept LMM by exact profiled ML/REML with Sherman-Morrison block inverses",
        "inputs": ["outcome", "cluster", "formula or fixed effects"],
        "outputs": ["fixed effects", "SE", "t", "Satterthwaite df", "p", "CI", "sigma_u2", "sigma_e2", "ICC", "-2 logLik", "AIC", "BIC", "LRT vs OLS"],
        "r_reference": "nlme::lme(random = ~ 1 | cluster)",
    },
    {
        "name": "rm-anova",
        "summary": "One-way within-subject repeated-measures ANOVA with GG and HF sphericity corrections",
        "inputs": ["subject", "time", "value"],
        "outputs": ["SS", "F", "df", "p", "epsilon_GG", "epsilon_HF", "adjusted p", "per-timepoint summaries"],
        "r_reference": "aov(value ~ time + Error(subject)) and manual epsilon",
    },
    {
        "name": "plot-trajectory",
        "summary": "Publication SVG of group mean trajectories, 95% CI bars, optional spaghetti lines and per-point n",
        "inputs": ["time", "value", "group", "optional subject"],
        "outputs": ["SVG"],
        "r_reference": "ggplot2 equivalent documented in README",
    },
    {
        "name": "plot-icc",
        "summary": "Caterpillar SVG of cluster means with grand mean, ICC and DEFF annotation",
        "inputs": ["value", "cluster"],
        "outputs": ["SVG"],
        "r_reference": "lattice::dotplot equivalent",
    },
]


def engines_payload() -> dict:
    return {
        "name": "clinical-lmm",
        "version": __version__,
        "python": ">=3.10",
        "runtime_dependencies": [],
        "engines": ENGINES,
    }
