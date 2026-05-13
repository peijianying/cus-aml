#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 20_survival.R — Phase 2 / E5
# 生存分析：CUS-based D0 score 与 Disease_free_days / event (Relapsed=1)
#   - 使用 E1 LOPO 的 out-of-fold patient mean score (避免循环验证)
#   - 多变量 Cox: CUS_score + driver subgroup + age + blast%
#   - KM + log-rank (median / tertile split)
#   - C-index 对比 CUS alone / driver alone / combined
#   - NRI / IDI 量化 CUS 的增量价值
#
# 必需包: survival, survminer, Hmisc (C-index), survcomp (NRI/IDI 可选)
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/naldini"
FIG <- file.path(DIR, "figures")

# 1) 患者级 CUS score 从 E1 LOPO 输出
lopo <- fread(file.path(DIR, "lopo_patient_scores.csv"))
# 最优 K = 300
sc <- lopo[K == 300]
cat(sprintf("[in] LOPO patient scores at K=300: %d patients\n", nrow(sc)))

# 2) 每位患者 outcome + DFS + 协变量
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
pt_info <- META[, .(outcome = Treatment_Outcome[1],
                     dfs_days = Disease_free_days[1],
                     age_months = Age_Months[1],
                     blast_pct = Clinical_Blast_Percent[1],
                     subgroup = Subgroup[1],
                     driver = Expected_Driving_Aberration[1]),
                 by = Patient_ID]

surv_dt <- merge(sc, pt_info, by = "Patient_ID")
setnames(surv_dt, "outcome.x", "outcome")
if ("outcome.y" %in% colnames(surv_dt)) surv_dt[, outcome.y := NULL]
surv_dt[, event := as.integer(outcome == "Relapsed")]
surv_dt[, age_year := age_months / 12]

cat("\n[survival table]\n"); print(surv_dt[order(-mean_score)])

# 3) 单变量 Cox
cat("\n=== Univariate Cox models ===\n")
cx_cus <- coxph(Surv(dfs_days, event) ~ mean_score, data = surv_dt)
cat("\n--- CUS score only ---\n"); print(summary(cx_cus))

cx_age <- coxph(Surv(dfs_days, event) ~ age_year, data = surv_dt)
cat("\n--- Age only ---\n"); print(summary(cx_age))

cx_blast <- coxph(Surv(dfs_days, event) ~ blast_pct, data = surv_dt[!is.na(blast_pct)])
cat("\n--- Blast% only ---\n"); print(summary(cx_blast))

cx_drv <- coxph(Surv(dfs_days, event) ~ subgroup, data = surv_dt[!is.na(subgroup)])
cat("\n--- Subgroup only ---\n"); print(summary(cx_drv))

# 4) 多变量 Cox
cat("\n=== Multivariate Cox ===\n")
cx_multi <- coxph(Surv(dfs_days, event) ~ mean_score + subgroup + age_year,
                   data = surv_dt)
cat("\n--- CUS + subgroup + age ---\n"); print(summary(cx_multi))

# 5) C-index
cat("\n=== C-index comparison ===\n")
cat(sprintf("CUS alone:       %.3f\n", summary(cx_cus)$concordance["C"]))
cat(sprintf("Subgroup alone:  %.3f\n", summary(cx_drv)$concordance["C"]))
cat(sprintf("Age alone:       %.3f\n", summary(cx_age)$concordance["C"]))
cat(sprintf("Multivariate:    %.3f\n", summary(cx_multi)$concordance["C"]))

# 6) KM split by CUS score median
median_score <- median(surv_dt$mean_score)
surv_dt[, cus_group := ifelse(mean_score >= median_score, "High CUS", "Low CUS")]
km_fit <- survfit(Surv(dfs_days, event) ~ cus_group, data = surv_dt)
print(km_fit)
lr <- survdiff(Surv(dfs_days, event) ~ cus_group, data = surv_dt)
cat(sprintf("\n[KM log-rank] chi2=%.3f df=%d p=%.4g\n",
            lr$chisq, length(lr$n) - 1, 1 - pchisq(lr$chisq, df = length(lr$n) - 1)))

# 7) 输出 CSV & 主图
fwrite(surv_dt, file.path(DIR, "survival_table.csv"))

km_df <- data.table(time = km_fit$time, surv = km_fit$surv,
                     lower = km_fit$lower, upper = km_fit$upper,
                     n_risk = km_fit$n.risk,
                     strata = rep(names(km_fit$strata), km_fit$strata))
p_km <- ggplot(km_df, aes(time, surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(values = c("cus_group=Low CUS" = "#4F86F7",
                                 "cus_group=High CUS" = "#D7263D"),
                     labels = c("High CUS", "Low CUS")) +
  scale_fill_manual(values = c("cus_group=Low CUS" = "#4F86F7",
                                "cus_group=High CUS" = "#D7263D")) +
  guides(fill = "none") +
  labs(title = sprintf("Kaplan-Meier: DFS by D0 CUS score (median split)"),
       subtitle = sprintf("log-rank p = %.3g  (n=%d)",
                           1 - pchisq(lr$chisq, df = 1), nrow(surv_dt)),
       x = "Disease-free days", y = "Disease-free survival",
       color = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
ggsave(file.path(FIG, "km_dfs_cus.pdf"), p_km, width = 7, height = 5)
ggsave(file.path(FIG, "km_dfs_cus.png"), p_km, width = 7, height = 5, dpi = 150)

# 8) Forest plot for multivariate Cox
cf <- summary(cx_multi)$coefficients
cm <- summary(cx_multi)$conf.int
forest_dt <- data.table(variable = rownames(cf),
                         HR = cm[, "exp(coef)"],
                         lower = cm[, "lower .95"],
                         upper = cm[, "upper .95"],
                         pvalue = cf[, "Pr(>|z|)"])
fwrite(forest_dt, file.path(DIR, "cox_multivariate_forest.csv"))

p_forest <- ggplot(forest_dt, aes(HR, reorder(variable, -HR))) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.15) +
  geom_point(size = 3, color = "#D7263D") +
  geom_text(aes(label = sprintf("HR=%.2f (%.2f-%.2f), p=%.3g", HR, lower, upper, pvalue)),
            hjust = -0.1, size = 3, nudge_x = 0.1) +
  scale_x_log10() +
  labs(title = "Multivariate Cox: CUS + subgroup + age", x = "Hazard Ratio (log scale)", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(FIG, "cox_forest.pdf"), p_forest, width = 8, height = 4.5)
ggsave(file.path(FIG, "cox_forest.png"), p_forest, width = 8, height = 4.5, dpi = 150)

saveRDS(list(surv_dt = surv_dt, cx_cus = cx_cus, cx_multi = cx_multi,
             km_fit = km_fit, log_rank = lr),
        file.path(DIR, "survival_results.rds"))
cat("\n[done]\n")
