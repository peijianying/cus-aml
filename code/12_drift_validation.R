#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 12_drift_validation.R
# 路径 B-A: 在 11 位 AML 患者纵向数据上验证 §2.2 的反直觉规律
#   "完全缓解患者残留 malignant 漂移大；部分响应/耐药患者残留漂移小"
#
# 设计：
#   - 排除 D0 没有 malignant 标签的 4 位患者 (AML314/371/722B/997)
#   - 保留 7 位有效: AML328/329/420B/475/556/707B/870
#   - 为每位患者计算：
#       * malignant_clearance: 1 - mean(末期 malig%) / D0 malig%
#       * mean_drift: 末期 malig 细胞到 D0 centroid 的平均距离
#   - 检验 clearance vs drift 的 spearman 相关
#   - 还要对比 malignant drift 和 normal cells drift（应仅 malig 漂移）
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(uwot)
  library(ggplot2); library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260512)

DIR <- "/home/shpc_100809/paper/imeta/result/longitudinal_full"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
cat(sprintf("[in] CUS %d x %d\n", nrow(CUS), ncol(CUS)))

META[, tp_num := as.integer(gsub("^D","", timepoint))]
META[timepoint == "normal", tp_num := -1L]
META[timepoint == "D0", tp_num := 0L]

# 排除 D0 无 malignant 的患者
d0_malig_count <- META[label == "malignant" & timepoint == "D0", .N, by = patient]
valid_pts <- d0_malig_count[N >= 20, patient]
cat("[valid patients with >=20 D0 malig cells]: ", paste(valid_pts, collapse = ", "), "\n")

# ============================================================
# 1) malignant clearance (临床响应代理)
# ============================================================
clearance_dt <- META[patient %in% valid_pts,
  .(n_total = .N, n_malig = sum(label == "malignant"), frac_malig = mean(label == "malignant")),
  by = .(patient, timepoint, tp_num)]
setorder(clearance_dt, patient, tp_num)

# 每患者最末时间点 vs D0
per_pt_clearance <- clearance_dt[, .(
  d0_malig_frac    = frac_malig[tp_num == 0],
  late_tp          = max(tp_num),
  late_malig_frac  = frac_malig[which.max(tp_num)],
  late_malig_n     = n_malig[which.max(tp_num)]
), by = patient]
per_pt_clearance[, clearance_ratio := 1 - late_malig_frac / d0_malig_frac]
fwrite(per_pt_clearance, file.path(DIR, "per_pt_clearance.csv"))
cat("\n[clearance per patient]\n"); print(per_pt_clearance)

# ============================================================
# 2) per-patient drift（malignant only）
#   对每个 follow-up 时间点 -> D0 centroid 距离
# ============================================================
drift_results <- list()

for (p in valid_pts) {
  pm <- META[patient == p]
  d0_cells <- pm[timepoint == "D0" & label == "malignant", Cell]
  if (length(d0_cells) < 10) next
  d0_centroid <- rowMeans(CUS[, d0_cells, drop = FALSE])

  # 同患者内部对照：D0 normal 细胞作为"baseline drift level"
  d0_norm_cells <- pm[timepoint == "D0" & label == "normal", Cell]
  baseline_drift <- if (length(d0_norm_cells) >= 3) {
    sub <- CUS[, d0_norm_cells, drop = FALSE]
    mean(sqrt(colSums((sub - d0_centroid)^2)))
  } else NA_real_

  for (tp in unique(pm$timepoint)) {
    if (tp == "D0") next
    cells_m <- pm[timepoint == tp & label == "malignant", Cell]
    cells_n <- pm[timepoint == tp & label == "normal",    Cell]
    if (length(cells_m) >= 3) {
      sub <- CUS[, cells_m, drop = FALSE]
      d_m <- sqrt(colSums((sub - d0_centroid)^2))
      drift_results[[length(drift_results) + 1]] <- data.table(
        patient = p, timepoint = tp, tp_num = as.integer(gsub("^D","", tp)),
        label = "malignant", n = length(cells_m),
        mean_dist = mean(d_m), median_dist = median(d_m),
        baseline = baseline_drift
      )
    }
    if (length(cells_n) >= 3) {
      sub <- CUS[, cells_n, drop = FALSE]
      d_n <- sqrt(colSums((sub - d0_centroid)^2))
      drift_results[[length(drift_results) + 1]] <- data.table(
        patient = p, timepoint = tp, tp_num = as.integer(gsub("^D","", tp)),
        label = "normal", n = length(cells_n),
        mean_dist = mean(d_n), median_dist = median(d_n),
        baseline = baseline_drift
      )
    }
  }
}
drift_dt <- rbindlist(drift_results)
fwrite(drift_dt, file.path(DIR, "drift_by_patient_timepoint.csv"))

# 对每个患者取末期 malig drift（与 clearance 对应）
late_drift <- drift_dt[label == "malignant", .SD[which.max(tp_num)], by = patient]
late_drift <- merge(late_drift, per_pt_clearance, by = "patient")
fwrite(late_drift, file.path(DIR, "late_drift_vs_clearance.csv"))
cat("\n[late drift vs clearance]\n"); print(late_drift)

# ============================================================
# 3) Spearman 相关：clearance vs drift
# ============================================================
ok <- late_drift[!is.na(mean_dist) & n >= 3]
if (nrow(ok) >= 4) {
  rr <- cor.test(ok$clearance_ratio, ok$mean_dist, method = "spearman")
  cat(sprintf("\n[Spearman] clearance vs malig drift: rho=%.3f  p=%.4g  n=%d\n",
              rr$estimate, rr$p.value, nrow(ok)))
} else {
  cat("\n[Spearman] not enough valid patients (need >=4)\n")
}

# 同样测 vs baseline-corrected drift
ok[, drift_corr := mean_dist - baseline]
if (nrow(ok) >= 4 && sum(!is.na(ok$drift_corr)) >= 4) {
  rr2 <- cor.test(ok$clearance_ratio, ok$drift_corr, method = "spearman")
  cat(sprintf("[Spearman] clearance vs baseline-corrected drift: rho=%.3f  p=%.4g\n",
              rr2$estimate, rr2$p.value))
}

# ============================================================
# 4) 关键可视化
# ============================================================
# (a) clearance × drift 散点
p1 <- ggplot(late_drift, aes(clearance_ratio, mean_dist)) +
  geom_point(aes(size = n, color = patient)) +
  geom_text(aes(label = paste0(patient,"(n=",n,")")), hjust = -0.1, size = 3) +
  geom_smooth(method = "lm", se = TRUE, color = "grey40", linewidth = 0.5) +
  scale_size_continuous(range = c(2, 8)) +
  labs(title = "Late-timepoint malignant drift vs clinical clearance",
       subtitle = sprintf("Spearman rho = %.3f", ifelse(exists("rr"), as.numeric(rr$estimate), NA)),
       x = "Malignant clearance ratio (1 - late%/D0%)",
       y = "Mean Euclidean distance to D0 centroid") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "right")
ggsave(file.path(FIG, "drift_vs_clearance.pdf"), p1, width = 9, height = 5.5)
ggsave(file.path(FIG, "drift_vs_clearance.png"), p1, width = 9, height = 5.5, dpi = 150)

# (b) per-patient drift trajectory
drift_dt[, response_class := ifelse(patient == "AML328", "poor (residual)", "complete/partial")]
p2 <- ggplot(drift_dt[label == "malignant" & n >= 3], aes(tp_num, mean_dist, color = patient)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = n)) +
  geom_hline(aes(yintercept = baseline), data = drift_dt[, .(baseline = unique(baseline)), by = patient][!is.na(baseline)],
             linetype = 2, color = "grey60") +
  facet_wrap(~ patient, scales = "free_y", nrow = 2) +
  scale_size_continuous(range = c(1.5, 5)) +
  labs(title = "Per-patient malignant drift trajectory",
       subtitle = "dashed line = baseline drift among D0 normal cells of the same patient",
       x = "Day after diagnosis", y = "Mean distance to D0 malig centroid") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")
ggsave(file.path(FIG, "drift_trajectory.pdf"), p2, width = 13, height = 6)
ggsave(file.path(FIG, "drift_trajectory.png"), p2, width = 13, height = 6, dpi = 150)

# (c) 清理 vs 漂移的极简版本（按响应分组 boxplot）
late_drift[, response_class := ifelse(patient == "AML328", "poor (residual)", "complete/partial")]
p3 <- ggplot(late_drift, aes(response_class, mean_dist, color = response_class)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(size = n), width = 0.15, alpha = 0.8) +
  geom_text(aes(label = patient), hjust = -0.2, size = 3) +
  scale_color_manual(values = c("complete/partial" = "#4F86F7", "poor (residual)" = "#D7263D")) +
  labs(title = "Late-timepoint malig drift by response class",
       x = NULL, y = "Mean distance to D0 centroid") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(FIG, "drift_by_response.pdf"), p3, width = 6, height = 5)
ggsave(file.path(FIG, "drift_by_response.png"), p3, width = 6, height = 5, dpi = 150)

# (d) clearance vs drift 用样本大小过滤后的 clean 版本
ok2 <- late_drift[n >= 5]
if (nrow(ok2) >= 4) {
  rr_clean <- cor.test(ok2$clearance_ratio, ok2$mean_dist, method = "spearman")
  cat(sprintf("\n[Spearman, n>=5 only] clearance vs drift: rho=%.3f  p=%.4g  n=%d\n",
              rr_clean$estimate, rr_clean$p.value, nrow(ok2)))
  fwrite(ok2, file.path(DIR, "late_drift_vs_clearance_n5plus.csv"))
}

saveRDS(list(clearance = per_pt_clearance, drift = drift_dt,
             late_drift = late_drift, valid_pts = valid_pts),
        file.path(DIR, "drift_validation_results.rds"))

cat("\n[done]\n")
