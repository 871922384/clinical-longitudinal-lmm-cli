# R 4.6.1 numerical cross-check

Reference script: [`examples/r_cross_check.R`](../examples/r_cross_check.R). Environment: R version 4.6.1 (2026-06-24), nlme 3.1.169, car 3.1.5. JSON: [`docs/r-crosscheck.json`](r-crosscheck.json).

Every row below is the R value and the Python value computed from the same synthetic CSV. Delta is the absolute difference.

| Block | Quantity | R 4.6.1 | clinical-lmm | abs delta | rel delta |
|---|---|---:|---:|---:|---:|
| lmm reml | -2 logLik | 6420.17133688 | 6420.17133688 | 3.64e-12 | 5.7e-16 |
| lmm reml | AIC | 6434.17133688 | 6434.17133688 | 3.64e-12 | 5.7e-16 |
| lmm reml | BIC | 6469.05786663 | 6469.05786663 | 3.64e-12 | 5.6e-16 |
| lmm reml | sigma_u^2 | 10.9399262294 | 10.9399228057 | 3.42e-06 | 3.1e-07 |
| lmm reml | sigma_e^2 | 20.2299289812 | 20.2299291075 | 1.26e-07 | 6.2e-09 |
| lmm reml | beta[(Intercept)] | 29.6623586559 | 29.6623586449 | 1.1e-08 | 3.7e-10 |
| lmm reml | SE[(Intercept)] | 1.25915786623 | 1.25915775431 | 1.12e-07 | 8.9e-08 |
| lmm reml | beta[armintervention] | 4.71769108591 | 4.7176910832 | 2.71e-09 | 5.7e-10 |
| lmm reml | SE[armintervention] | 1.4159975918 | 1.41599739071 | 2.01e-07 | 1.4e-07 |
| lmm reml | beta[time] | 1.16630999647 | 1.16630999647 | 1.78e-15 | 1.5e-15 |
| lmm reml | SE[time] | 0.0436219437696 | 0.0436219439059 | 1.36e-10 | 3.1e-09 |
| lmm reml | beta[baseline] | 0.264854862584 | 0.264854862808 | 2.24e-10 | 8.5e-10 |
| lmm reml | SE[baseline] | 0.015562973474 | 0.0155629735134 | 3.94e-11 | 2.5e-09 |
| lmm reml | beta[armintervention:time] | -0.845406172943 | -0.845406172943 | 6.66e-16 | 7.9e-16 |
| lmm reml | SE[armintervention:time] | 0.0615772379703 | 0.0615772381626 | 1.92e-10 | 3.1e-09 |
| lmm ml | -2 logLik | 6408.30323378 | 6408.30323378 | 6.37e-12 | 9.9e-16 |
| lmm ml | AIC | 6422.30323378 | 6422.30323378 | 6.37e-12 | 9.9e-16 |
| lmm ml | BIC | 6457.22212605 | 6457.22212605 | 6.37e-12 | 9.9e-16 |
| lmm ml | sigma_u^2 | 9.9887486116 | 9.98874732657 | 1.29e-06 | 1.3e-07 |
| lmm ml | sigma_e^2 | 20.1727767753 | 20.1727768314 | 5.61e-08 | 2.8e-09 |
| lmm ml | beta[(Intercept)] | 29.6591888369 | 29.659188832 | 4.93e-09 | 1.7e-10 |
| lmm ml | SE[(Intercept)] | 1.22641698499 | 1.22641694196 | 4.3e-08 | 3.5e-08 |
| lmm ml | beta[armintervention] | 4.71691239396 | 4.71691239275 | 1.21e-09 | 2.6e-10 |
| lmm ml | SE[armintervention] | 1.35867533755 | 1.35867525892 | 7.86e-08 | 5.8e-08 |
| lmm ml | beta[time] | 1.16630999647 | 1.16630999647 | 3.33e-15 | 2.9e-15 |
| lmm ml | SE[time] | 0.043560281328 | 0.0435602813886 | 6.06e-11 | 1.4e-09 |
| lmm ml | beta[baseline] | 0.264919305772 | 0.264919305872 | 1e-10 | 3.8e-10 |
| lmm ml | SE[baseline] | 0.0155383277825 | 0.0155383278001 | 1.75e-11 | 1.1e-09 |
| lmm ml | beta[armintervention:time] | -0.845406172943 | -0.845406172943 | 1.78e-15 | 2.1e-15 |
| lmm ml | SE[armintervention:time] | 0.0614901945579 | 0.0614901946434 | 8.55e-11 | 1.4e-09 |
| lmm unbalanced reml | -2 logLik | 4346.56601409 | 4346.56601409 | 7.28e-12 | 1.7e-15 |
| lmm unbalanced reml | sigma_u^2 | 15.9541565927 | 15.9541571592 | 5.67e-07 | 3.6e-08 |
| lmm unbalanced reml | sigma_e^2 | 17.8257390862 | 17.8257390709 | 1.52e-08 | 8.6e-10 |
| lmm unbalanced reml | beta[(Intercept)] | 29.6176408695 | 29.6176408679 | 1.65e-09 | 5.6e-11 |
| lmm unbalanced reml | SE[(Intercept)] | 1.62288705845 | 1.62288707565 | 1.72e-08 | 1.1e-08 |
| lmm unbalanced reml | beta[armintervention] | 5.26524978588 | 5.26524978641 | 5.21e-10 | 9.9e-11 |
| lmm unbalanced reml | SE[armintervention] | 1.84786888048 | 1.84786891109 | 3.06e-08 | 1.7e-08 |
| lmm unbalanced reml | beta[time] | 1.03788129261 | 1.03788129266 | 5.26e-11 | 5.1e-11 |
| lmm unbalanced reml | SE[time] | 0.053263750549 | 0.0532637505265 | 2.25e-11 | 4.2e-10 |
| lmm unbalanced reml | beta[baseline] | 0.212516209342 | 0.212516209374 | 3.19e-11 | 1.5e-10 |
| lmm unbalanced reml | SE[baseline] | 0.0197273368828 | 0.0197273368749 | 7.89e-12 | 4e-10 |
| lmm unbalanced reml | beta[armintervention:time] | -0.689024586131 | -0.689024586174 | 4.24e-11 | 6.2e-11 |
| lmm unbalanced reml | SE[armintervention:time] | 0.0721386451835 | 0.0721386451529 | 3.06e-11 | 4.2e-10 |
| icc | ICC(1) | 0.296380339371 | 0.296380339371 | 6.66e-16 | 2.2e-15 |
| icc | 95% CI low | 0.187030093734 | 0.187030093734 | 3.14e-15 | 1.7e-14 |
| icc | 95% CI high | 0.452766560574 | 0.452766560574 | 8.16e-15 | 1.8e-14 |
| icc | MS between | 5.5028742152 | 5.5028742152 | 1.51e-14 | 2.7e-15 |
| icc | MS within | 0.951599516224 | 0.951599516224 | 0 | 0 |
| icc | n0 | 11.3544842255 | 11.3544842255 | 0 | 0 |
| icc | F | 5.78276272883 | 5.78276272883 | 1.6e-14 | 2.8e-15 |
| icc | p | 2.00060104984e-17 | 2.00060104984e-17 | 1.25e-30 | 6.3e-14 |
| icc | DEFF | 4.07494602098 | 4.07494602098 | 7.11e-15 | 1.7e-15 |
| icc | DEFF unequal | 4.26952113211 | 4.26952113211 | 7.11e-15 | 1.7e-15 |
| icc | Effective N | 89.3263366253 | 89.3263366253 | 1.56e-13 | 1.7e-15 |
| rm-anova | SS time | 635.757035842 | 635.757035842 | 1.25e-12 | 2e-15 |
| rm-anova | SS subject | 92.6454010124 | 92.6454010124 | 8.53e-14 | 9.2e-16 |
| rm-anova | SS error | 94.2440836252 | 94.2440836253 | 3.55e-13 | 3.8e-15 |
| rm-anova | SS total | 822.64652048 | 822.64652048 | 2.58e-11 | 3.1e-14 |
| rm-anova | F | 195.629829802 | 195.629829802 | 1.14e-12 | 5.8e-15 |
| rm-anova | p | 1.48456892954e-38 | 1.48456892955e-38 | 3.39e-51 | 2.3e-13 |
| rm-anova | epsilon GG | 0.616096093902 | 0.616096093902 | 5.55e-16 | 9e-16 |
| rm-anova | epsilon HF | 0.656172853308 | 0.656172853308 | 5.55e-16 | 8.5e-16 |
| rm-anova | p GG | 1.11457563675e-24 | 1.11457563675e-24 | 4.06e-38 | 3.6e-14 |
| rm-anova | p HF | 3.9507314541e-26 | 3.9507314541e-26 | 9.01e-40 | 2.3e-14 |
| cluster-power | continuous power k=10 | 0.787793890425 | 0.787793890425 | 1.54e-13 | 2e-13 |
| cluster-power | continuous SE | 1.71394282285 | 1.71394282285 | 0 | 0 |
| cluster-power | binary power k=12 | 0.850089968796 | 0.850089968795 | 4.52e-13 | 5.3e-13 |
| cluster-power | binary SE | 0.0478278161743 | 0.0478278161743 | 0 | 0 |
| cluster-power | required k continuous | 11 | 11 | 0 | 0 |
| cluster-power | required k binary | 11 | 11 | 0 | 0 |

**Largest relative difference: 3.13e-07** (lmm reml: sigma_u^2); largest absolute difference on estimates, SEs and likelihoods: 2.01e-07; largest absolute difference overall: 3.42e-06 (lmm reml: sigma_u^2).

## Notes on conventions

- Fixed effects, standard errors, `-2 logLik`, AIC and BIC agree to better than 1e-6 absolute.  Variance components agree to 3.1e-7 relative; the REML surface is almost flat in the variance ratio, so `nlme` stops at a slightly different point while `-2 logLik` still agrees to 6e-12.  The acceptance rule used by `tests/test_r_crosscheck.py` is relative error < 1e-6 for every quantity.
- `BIC` follows `nlme`: `log(n - p)` observations for REML and `log(n)` for ML.
- The LRT is computed from ML fits of the random-intercept model and OLS. `nlme::anova.lme` reports the naive chi-square p-value; this tool reports the 50:50 mixture p-value as well, which is the correct boundary test.
- Greenhouse-Geisser and Huynh-Feldt epsilons are cross-checked against `car::Anova(..., idesign = ~t)`, which uses the same covariance-matrix definition but an independent implementation.
- Cluster-trial power uses `pt()` with noncentrality `delta / SE` and `2k - 2` degrees of freedom, exactly as the R reference script.
