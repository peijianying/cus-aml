#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 21_drift_naldini_full.R — Phase 1 / E4
# 重做 drift 分析：用保留全部 Remission malig 的 CUS 矩阵
#   - 对每个有 D0 malig 的患者，计算 Remission/Relapse 期 malig 细胞
#     到 D0 malig 质心的平均距离
#   - 分 outcome 组（Relapsed vs Censored）比较 Remission drift
#   - 假说 A (原): Censored 残留 drift 大 > Relapsed 残留 drift 小
#   - 假说 B (新): Relapsed 残留保留 D0 克隆 → drift 小于 Censored
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix)
  library(ggplot2); library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/naldini_drift"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$full_cell))

cat(sprintf("[in] CUS %d x %d\n", nrow(CUS), ncol(CUS)))
cat("\n[counts by timepoint × label × outcome]\n")
print(META[, .N, by = .(Patient_Sample, Malignant, Treatment_Outcome)][order(Patient_Sample, Malignant)])

# 对每位 D0 malig ≥30 的患者做 drift
dx_pt_cnt <- META[Patient_Sample == "Diagnosis" & Malignant == "Malignant", .N, by = Patient_ID]
valid_pts <- dx_pt_cnt[N >= 30, Patient_ID]
cat(sprintf("\n[valid patients for drift]: %d\n", length(valid_pts)))

drift_rows <- list()
for (pid in valid_pts) {
  pm <- META[Patient_ID == pid]
  d0_cells <- pm[Patient_Sample == "Diagnosis" & Malignant == "Malignant", full_cell]
  if (length(d0_cells) < 10) next
  d0_centroid <- rowMeans(CUS[, d0_cells, drop = FALSE])
  for (grp in c("Remission", "Relapse")) {
    cells <- pm[Patient_Sample == grp & Malignant == "Malignant", full_cell]
    if (length(cells) < 3) next
    sub <- CUS[, cells, drop = FALSE]
    d <- sqrt(colSums((sub - d0_centroid)^2))
    drift_rows[[length(drift_rows) + 1]] <- data.table(
      Patient_ID = pid, Patient_Sample = grp,
      n = length(cells),
      mean_dist = mean(d), median_dist = median(d), sd_dist = sd(d),
      outcome = pm$Treatment_Outcome[1]
    )
  }
}
drift_dt <- rbindlist(drift_rows)
fwrite(drift_dt, file.path(DIR, "drift_full.csv"))
cat(sprintf("\n[drift rows] %d\n", nrow(drift_dt)))
print(drift_dt)

# Remission drift by outcome
rem <- drift_dt[Patient_Sample == "Remission"]
cat(sprintf("\n[Remission drift: %d patients (%d Relapsed + %d Censored)]\n",
            nrow(rem), sum(rem$outcome == "Relapsed"), sum(rem$outcome == "Censored")))

if (nrow(rem) >= 4 && uniqueN(rem$outcome) == 2) {
  tt_r <- wilcox.test(mean_dist ~ outcome, data = rem)
  cat(sprintf("[Wilcoxon] Remission drift Relapsed vs Censored: p=%.4g\n", tt_r$p.value))
  cat(sprintf("  Relapsed mean drift: %.2f (n=%d)\n",
              mean(rem[outcome == "Relapsed", mean_dist]), sum(rem$outcome == "Relapsed")))
  cat(sprintf("  Censored mean drift: %.2f (n=%d)\n",
              mean(rem[outcome == "Censored", mean_dist]), sum(rem$outcome == "Censored")))
}

# Relapse drift (only Relapsed pts)
rel <- drift_dt[Patient_Sample == "Relapse"]
cat(sprintf("\n[Relapse drift: %d Relapsed patients]\n", nrow(rel)))
if (nrow(rel) > 0) {
  cat(sprintf("  mean drift: %.2f  (range %.2f - %.2f)\n",
              mean(rel$mean_dist), min(rel$mean_dist), max(rel$mean_dist)))
}

# 可视化
# (A) Remission drift by outcome boxplot
p1 <- ggplot(rem, aes(outcome, mean_dist, color = outcome)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(size = n), width = 0.15, alpha = 0.8) +
  geom_text(aes(label = Patient_ID), hjust = -0.2, size = 3) +
  scale_color_manual(values = c("Censored" = "#4F86F7", "Relapsed" = "#D7263D")) +
  labs(title = "Remission-phase malignant drift to D0 centroid",
       subtitle = sprintf("Wilcoxon p = %.3g  (n_rel=%d, n_cen=%d)",
                           if (nrow(rem) >= 4 && uniqueN(rem$outcome) == 2) tt_r$p.value else NA,
                           sum(rem$outcome == "Relapsed"),
                           sum(rem$outcome == "Censored")),
       x = NULL, y = "Mean Euclidean distance to D0") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(FIG, "remission_drift_by_outcome.pdf"), p1, width = 7, height = 5)
ggsave(file.path(FIG, "remission_drift_by_outcome.png"), p1, width = 7, height = 5, dpi = 150)

# (B) Remission vs Relapse drift per patient (Relapsed only)
rel_pts <- intersect(rem[outcome == "Relapsed", Patient_ID], rel$Patient_ID)
if (length(rel_pts) >= 3) {
  compare <- merge(
    rem[Patient_ID %in% rel_pts, .(Patient_ID, rem_drift = mean_dist, n_rem = n)],
    rel[Patient_ID %in% rel_pts, .(Patient_ID, rel_drift = mean_dist, n_rel = n)],
    by = "Patient_ID"
  )
  tt_paired <- wilcox.test(compare$rem_drift, compare$rel_drift, paired = TRUE)
  cat(sprintf("\n[Paired Wilcoxon] Remission vs Relapse drift (Relapsed pts): p=%.4g (n=%d)\n",
              tt_paired$p.value, nrow(compare)))

  long <- melt(compare, id.vars = "Patient_ID",
                measure.vars = c("rem_drift", "rel_drift"),
                variable.name = "phase", value.name = "drift")
  long[, phase := factor(phase, levels = c("rem_drift", "rel_drift"),
                          labels = c("Remission", "Relapse"))]
  p2 <- ggplot(long, aes(phase, drift, group = Patient_ID)) +
    geom_line(alpha = 0.5, color = "grey50") +
    geom_point(aes(color = phase), size = 2.5) +
    scale_color_manual(values = c(Remission = "#F39C12", Relapse = "#D7263D")) +
    labs(title = "Paired drift: Remission vs Relapse (Relapsed patients)",
         subtitle = sprintf("Paired Wilcoxon p = %.3g (n=%d)",
                             tt_paired$p.value, nrow(compare)),
         x = NULL, y = "Mean drift to D0") +
    theme_minimal(base_size = 12) + theme(legend.position = "none")
  ggsave(file.path(FIG, "rem_vs_rel_drift_paired.pdf"), p2, width = 6, height = 5)
  ggsave(file.path(FIG, "rem_vs_rel_drift_paired.png"), p2, width = 6, height = 5, dpi = 150)
}

saveRDS(list(drift_dt = drift_dt, rem_test = if(exists("tt_r")) tt_r else NULL),
        file.path(DIR, "drift_full_results.rds"))
cat("\n[done]\n")
