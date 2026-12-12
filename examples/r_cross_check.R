#!/usr/bin/env Rscript
# Reference numbers for clinical-lmm, computed with R 4.6.1 and nlme/car.
#
#   Rscript examples/r_cross_check.R docs/r-crosscheck.json
#
# The script only reads the synthetic CSVs in examples/ and writes JSON.

suppressPackageStartupMessages({
  library(nlme)
  library(car)
})

args <- commandArgs(trailingOnly = TRUE)
out_path <- if (length(args) >= 1) args[1] else "docs/r-crosscheck.json"
if (!file.exists("examples/trial_longitudinal_synthetic.csv")) {
  stop("run this script from the repository root")
}

num <- function(x) as.numeric(unname(x))

fit_block <- function(formula, data, cluster = "cluster") {
  reml <- lme(formula, random = as.formula(paste("~ 1 |", cluster)),
              data = data, method = "REML")
  ml <- update(reml, method = "ML")
  ratio <- as.matrix(reml$modelStruct$reStruct[[1]])[1, 1]
  s2 <- reml$sigma^2
  ratio_ml <- as.matrix(ml$modelStruct$reStruct[[1]])[1, 1]
  s2_ml <- ml$sigma^2
  list(
    reml = list(
      terms = names(fixef(reml)),
      beta = num(fixef(reml)),
      se = sqrt(diag(vcov(reml))),
      sigma_u = sqrt(ratio * s2),
      sigma_e = sqrt(s2),
      sigma_u2 = ratio * s2,
      sigma_e2 = s2,
      loglik = num(logLik(reml)),
      deviance = -2 * num(logLik(reml)),
      aic = num(AIC(reml)),
      bic = num(BIC(reml)),
      n = nobs(reml),
      n_clusters = length(unique(data[[cluster]]))
    ),
    ml = list(
      terms = names(fixef(ml)),
      beta = num(fixef(ml)),
      se = sqrt(diag(vcov(ml))),
      sigma_u = sqrt(ratio_ml * s2_ml),
      sigma_e = sqrt(s2_ml),
      sigma_u2 = ratio_ml * s2_ml,
      sigma_e2 = s2_ml,
      loglik = num(logLik(ml)),
      deviance = -2 * num(logLik(ml)),
      aic = num(AIC(ml)),
      bic = num(BIC(ml))
    )
  )
}

trial <- read.csv("examples/trial_longitudinal_synthetic.csv", stringsAsFactors = FALSE)
trial$arm <- factor(trial$arm, levels = c("control", "intervention"))
trial$cluster <- factor(trial$cluster)
main_formula <- outcome ~ arm + time + arm:time + baseline
main <- fit_block(main_formula, trial)

gls_ml <- gls(main_formula, data = trial, method = "ML")
ml_fit <- lme(main_formula, random = ~ 1 | cluster, data = trial, method = "ML")
lrt_tab <- anova(gls_ml, ml_fit)

unbalanced <- read.csv("examples/trial_unbalanced_synthetic.csv", stringsAsFactors = FALSE)
unbalanced$arm <- factor(unbalanced$arm, levels = c("control", "intervention"))
unbalanced$cluster <- factor(unbalanced$cluster)
unb <- fit_block(outcome ~ arm + time + arm:time + baseline, unbalanced)

# ---- ICC(1) ----------------------------------------------------------------
icc_data <- read.csv("examples/cluster_cross_sectional_synthetic.csv", stringsAsFactors = FALSE)
icc_data$cluster <- factor(icc_data$cluster)
k <- nlevels(icc_data$cluster)
n_i <- as.numeric(table(icc_data$cluster))
N <- nrow(icc_data)
m_bar <- mean(n_i)
n0 <- (N - sum(n_i^2) / N) / (k - 1)
aov_fit <- aov(value ~ cluster, data = icc_data)
tab <- anova(aov_fit)
MSB <- tab["cluster", "Mean Sq"]
MSW <- tab["Residuals", "Mean Sq"]
icc <- (MSB - MSW) / (MSB + (n0 - 1) * MSW)
Fval <- MSB / MSW
df1 <- k - 1
df2 <- N - k
Flo <- qf(0.025, df1, df2)
Fhi <- qf(0.975, df1, df2)
icc_block <- list(
  k = k,
  n = N,
  ms_between = MSB,
  ms_within = MSW,
  ss_between = tab["cluster", "Sum Sq"],
  ss_within = tab["Residuals", "Sum Sq"],
  n0 = n0,
  mean_cluster_size = m_bar,
  cv_cluster_size = sd(n_i) / m_bar,
  icc = icc,
  ci_low = (Fval / Fhi - 1) / (Fval / Fhi + n0 - 1),
  ci_high = (Fval / Flo - 1) / (Fval / Flo + n0 - 1),
  f_stat = Fval,
  df1 = df1,
  df2 = df2,
  p_value = pf(Fval, df1, df2, lower.tail = FALSE),
  sigma_between2 = (MSB - MSW) / n0,
  sigma_within2 = MSW,
  design_effect = 1 + (m_bar - 1) * icc,
  design_effect_unequal = 1 + ((1 + var(n_i) / m_bar^2) * m_bar - 1) * icc,
  effective_n = N / (1 + (m_bar - 1) * icc)
)

# ---- repeated-measures ANOVA ----------------------------------------------
rm_data <- read.csv("examples/rm_long_synthetic.csv", stringsAsFactors = FALSE)
rm_data$subject <- factor(rm_data$subject)
rm_data$time <- factor(as.numeric(rm_data$time))
rm_fit <- aov(value ~ time + Error(subject), data = rm_data)
rm_sum <- summary(rm_fit)
within <- rm_sum[[2]][[1]]
between <- rm_sum[[1]][[1]]
wide <- reshape(rm_data[, c("subject", "time", "value")],
                idvar = "subject", timevar = "time", direction = "wide")
wide <- wide[order(as.numeric(gsub("SYN-R", "", wide$subject))), ]
wide_mat <- as.matrix(wide[, -1])
car_fit <- Anova(lm(wide_mat ~ 1), idata = data.frame(t = factor(levels(rm_data$time))),
                 idesign = ~t, type = 3)
car_sum <- summary(car_fit)
rm_block <- list(
  n_subjects = nlevels(rm_data$subject),
  n_timepoints = nlevels(rm_data$time),
  ss_time = within["time", "Sum Sq"],
  ss_error = within["Residuals", "Sum Sq"],
  ss_subject = between["Residuals", "Sum Sq"],
  ss_total = sum(wide_mat^2) - sum(wide_mat)^2 / length(wide_mat),
  df_time = within["time", "Df"],
  df_error = within["Residuals", "Df"],
  f_stat = within["time", "F value"],
  p_value = within["time", "Pr(>F)"],
  epsilon_gg = car_sum$pval.adjustments["t", "GG eps"],
  epsilon_hf = car_sum$pval.adjustments["t", "HF eps"],
  p_value_gg = car_sum$pval.adjustments["t", "Pr(>F[GG])"],
  p_value_hf = car_sum$pval.adjustments["t", "Pr(>F[HF])"],
  time_means = as.numeric(tapply(rm_data$value, rm_data$time, mean)),
  time_sds = as.numeric(tapply(rm_data$value, rm_data$time, sd))
)

# ---- cluster power ---------------------------------------------------------
power_at <- function(k, m, icc, cv, delta, sd = NA, p0 = NA, p1 = NA, alpha = 0.05) {
  deff <- 1 + ((1 + cv^2) * m - 1) * icc
  df <- 2 * k - 2
  if (is.na(sd)) {
    se <- sqrt((p0 * (1 - p0) + p1 * (1 - p1)) / (k * m) * deff)
  } else {
    se <- sqrt(2 * sd^2 / (k * m) * deff)
  }
  crit <- qt(1 - alpha / 2, df)
  ncp <- abs(delta) / se
  list(power = pt(-crit, df, ncp) + pt(crit, df, ncp, lower.tail = FALSE),
       se = se, deff = deff, crit = crit, ncp = ncp, df = df)
}
solve_k <- function(m, icc, cv, delta, sd = NA, p0 = NA, p1 = NA, target = 0.8) {
  k <- 2
  repeat {
    p <- power_at(k, m, icc, cv, delta, sd, p0, p1)
    if (p$power >= target) break
    k <- k + 1
  }
  c(k = k, power = p$power)
}
pc <- power_at(10, 20, 0.05, 0.3, 5, sd = 12)
pb <- power_at(12, 25, 0.02, 0.2, 0.15, p0 = 0.30, p1 = 0.45)
sc <- solve_k(20, 0.05, 0.3, 5, sd = 12)
sb <- solve_k(25, 0.02, 0.2, 0.15, p0 = 0.30, p1 = 0.45)
power_block <- list(
  continuous = list(k = 10, m = 20, icc = 0.05, cv = 0.3, delta = 5, sd = 12,
                    power = pc$power, se = pc$se, deff = pc$deff,
                    crit = pc$crit, ncp = pc$ncp, df = pc$df),
  binary = list(k = 12, m = 25, icc = 0.02, cv = 0.2, p0 = 0.30, p1 = 0.45,
                power = pb$power, se = pb$se, deff = pb$deff,
                crit = pb$crit, ncp = pb$ncp, df = pb$df),
  solve_continuous = list(k = unname(sc["k"]), power = unname(sc["power"])),
  solve_binary = list(k = unname(sb["k"]), power = unname(sb["power"]))
)

result <- list(
  meta = list(
    r_version = R.version.string,
    nlme_version = as.character(packageVersion("nlme")),
    car_version = as.character(packageVersion("car")),
    date = format(Sys.Date())
  ),
  lmm_main = main,
  lmm_unbalanced = unb,
  lmm_lrt = list(
    l_ratio = lrt_tab["ml_fit", "L.Ratio"],
    p_value = lrt_tab["ml_fit", "p-value"],
    df = 1
  ),
  icc = icc_block,
  rmanova = rm_block,
  power = power_block
)

jsonlite::write_json(result, out_path, auto_unbox = TRUE, digits = 17, pretty = TRUE)
cat("wrote", out_path, "\n")
