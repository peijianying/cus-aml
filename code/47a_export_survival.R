#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# 47a_export_survival.R — extract KM curves + at-risk table for Fig 4 plotting in Python
suppressPackageStartupMessages({ library(survival); library(data.table) })

DIR <- "/home/shpc_100809/paper/imeta/result/naldini"
sr  <- readRDS(file.path(DIR, "survival_results.rds"))

# ---- KM curve points (step format) by group ----
fit <- sr$km_fit
gnames <- names(fit$strata)
cuts <- cumsum(fit$strata)
starts <- c(1, head(cuts, -1) + 1)
km_dt <- rbindlist(lapply(seq_along(gnames), function(i) {
  idx <- starts[i]:cuts[i]
  data.table(
    group = sub("cus_group=", "", gnames[i]),
    time  = c(0, fit$time[idx]),
    surv  = c(1, fit$surv[idx]),
    lower = c(1, fit$lower[idx]),
    upper = c(1, fit$upper[idx]),
    n.risk = c(fit$n[i], fit$n.risk[idx]),
    n.event = c(0, fit$n.event[idx]),
    n.censor = c(0, fit$n.censor[idx])
  )
}))
fwrite(km_dt, file.path(DIR, "km_curve_points.csv"))

# ---- at-risk table at fixed timepoints (every 6mo, 0..2700d ~7.5yr) ----
risk_times <- seq(0, 2700, by = 365)  # yearly
at_risk <- rbindlist(lapply(seq_along(gnames), function(i) {
  g <- sub("cus_group=", "", gnames[i])
  idx <- starts[i]:cuts[i]
  tt <- c(0, fit$time[idx]); nr <- c(fit$n[i], fit$n.risk[idx])
  rk <- sapply(risk_times, function(rt) {
    j <- max(which(tt <= rt))
    if (length(j) == 0) NA else nr[j]
  })
  data.table(group = g, time = risk_times, n_at_risk = rk)
}))
fwrite(at_risk, file.path(DIR, "km_at_risk_table.csv"))

# ---- Cox univariate (mean_score) ----
cx <- summary(sr$cx_cus)
uni_dt <- data.table(
  variable = rownames(cx$conf.int),
  HR = cx$conf.int[,"exp(coef)"],
  lower = cx$conf.int[,"lower .95"],
  upper = cx$conf.int[,"upper .95"],
  pvalue = cx$coefficients[,"Pr(>|z|)"]
)
fwrite(uni_dt, file.path(DIR, "cox_univariate.csv"))

# log-rank
cat("[KM log-rank chisq]:", sr$log_rank$chisq, "\n")
cat("[KM log-rank p]    :", sr$log_rank$pvalue, "\n")
cat("[Univ HR mean_score]:", uni_dt$HR, "p=", uni_dt$pvalue, "\n")
cat("[done]\n")
