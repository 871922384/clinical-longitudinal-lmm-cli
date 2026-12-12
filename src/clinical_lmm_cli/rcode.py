"""Reproducible R snippets printed by --r-code."""

from __future__ import annotations


def _q(text: str) -> str:
    return '"' + str(text).replace("\\", "\\\\").replace('"', '\\"') + '"'


def icc_code(path: str, value: str, cluster: str, alpha: float = 0.05) -> str:
    return f"""# Equivalent analysis with base R 4.6.1
d <- read.csv({_q(path)})
d${value} <- as.numeric(d${value})
k <- length(unique(d${cluster}))
n_i <- as.numeric(table(d${cluster}))
N <- nrow(d)
m <- mean(n_i)
n0 <- (N - sum(n_i^2) / N) / (k - 1)
fit <- aov({value} ~ factor({cluster}), data = d)
tab <- anova(fit)
MSB <- tab["factor({cluster})", "Mean Sq"]
MSW <- tab["Residuals", "Mean Sq"]
icc <- (MSB - MSW) / (MSB + (n0 - 1) * MSW)
Fval <- MSB / MSW
Flo <- qf({alpha} / 2, k - 1, N - k)
Fhi <- qf(1 - {alpha} / 2, k - 1, N - k)
ci <- c((Fval / Fhi - 1) / (Fval / Fhi + n0 - 1),
        (Fval / Flo - 1) / (Fval / Flo + n0 - 1))
deff <- 1 + (m - 1) * icc
deff_cv <- 1 + ((1 + var(n_i) / m^2) * m - 1) * icc
cat("ICC", icc, "CI", ci, "F", Fval, "p", pf(Fval, k - 1, N - k, lower.tail = FALSE),
    "DEFF", deff, "DEFF_CV", deff_cv, "N_eff", N / deff, "\\n")
"""


def lmm_code(path: str, formula: str, cluster: str, method: str = "reml") -> str:
    r_method = "REML" if method == "reml" else "ML"
    lower = method.lower()
    return f"""# Equivalent fit with nlme (R 4.6.1 recommended package)
library(nlme)
d <- read.csv({_q(path)})
m1 <- lme({formula}, random = ~ 1 | {cluster}, data = d, method = {_q(r_method)})
summary(m1)
VarCorr(m1)
logLik(m1)
AIC(m1)
BIC(m1)
# Likelihood-ratio test against OLS; anova.lme refits both models by ML:
m0 <- gls({formula}, data = d, method = {_q(r_method)})
anova(m0, m1)
# lme4 equivalent:
# library(lme4)
# m2 <- lmer({formula} + (1 | {cluster}), data = d, REML = {"TRUE" if lower == "reml" else "FALSE"})
"""


def power_code(endpoint: str, m: float, icc: float, cv: float, alpha: float,
               power: float, delta: float | None = None, sd: float | None = None,
               p0: float | None = None, p1: float | None = None) -> str:
    if endpoint == "continuous":
        effect_line = f"delta <- {delta}\nsd <- {sd}"
        se_line = "se <- sqrt(2 * sd^2 / (k * m) * deff)"
    else:
        effect_line = f"p0 <- {p0}\np1 <- {p1}\ndelta <- p1 - p0"
        se_line = "se <- sqrt((p0 * (1 - p0) + p1 * (1 - p1)) / (k * m) * deff)"
    return f"""# Eldridge, Ashby & Kerry (2006) cluster-trial power, base R 4.6.1
m <- {m}
icc <- {icc}
cv <- {cv}
alpha <- {alpha}
target <- {power}
{effect_line}
deff <- 1 + ((1 + cv^2) * m - 1) * icc
power_at <- function(k) {{
  df <- 2 * k - 2
  {se_line}
  crit <- qt(1 - alpha / 2, df)
  ncp <- abs(delta) / se
  pt(-crit, df, ncp) + pt(crit, df, ncp, lower.tail = FALSE)
}}
k <- 2
while (power_at(k) < target) k <- k + 1
cat("clusters per arm", k, "power", power_at(k), "DEFF", deff, "\\n")
"""


def rmanova_code(path: str, subject: str, time: str, value: str,
                 alpha: float = 0.05) -> str:
    return f"""# Equivalent repeated-measures ANOVA with base R 4.6.1
d <- read.csv({_q(path)})
d${subject} <- factor(d${subject})
d${time} <- factor(d${time}, levels = sort(unique(d${time})))
fit <- aov({value} ~ d${time} + Error(d${subject}), data = d)
summary(fit)
wide <- reshape(d[, c({_q(subject)}, {_q(time)}, {_q(value)})],
                idvar = {_q(subject)}, timevar = {_q(time)}, direction = "wide")
S <- cov(wide[, -1], use = "complete.obs")
p <- ncol(S)
C <- diag(p) - matrix(1 / p, p, p)
eig <- eigen(C %*% S %*% C, symmetric = TRUE)$values
eps <- sum(eig)^2 / ((p - 1) * sum(eig^2))
n <- nrow(wide)
eps_hf <- min(1, (n * (p - 1) * eps - 2) / ((p - 1) * (n - 1 - (p - 1) * eps)))
cat("epsilon_GG", eps, "epsilon_HF", eps_hf, "\\n")
"""
