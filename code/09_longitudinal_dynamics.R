#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 09_longitudinal_dynamics.R
# 纵向 CUS 动态分析 —— 核心问题：
#   Q1. CUS 是否能捕捉"响应"（malignant 比例下降）的动态？
#   Q2. 残存 malignant 细胞的 CUS 谱系是否偏离 D0？（是"残留原克隆"还是"耐药新状态"）
#   Q3. AML328（ven/aza, 响应差）与其他 3 例（标准化疗, 完全缓解）是否有
#       D0 CUS 可区分的特征？（预测响应的先兆）
#   Q4. UMAP 上 post-treatment malignant 细胞是和 D0 扎堆还是漂移？
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(uwot)
  library(ggplot2)
  library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

set.seed(20260512)
DIR <- "/home/shpc_100809/paper/imeta/result/longitudinal"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
EXPR <- readRDS(file.path(DIR, "expr_matched.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$Cell))
cat(sprintf("[in] CUS=%d x %d\n", nrow(CUS), ncol(CUS)))

# 时间点排序
META[, tp_num := as.integer(gsub("^D","", timepoint))]
META[timepoint == "normal", tp_num := -1L]
META[timepoint == "D0", tp_num := 0L]

# 患者层治疗信息 (response 标签; treatment 列 07 已经加了)
RESP <- data.table(
  patient = c("AML328","AML420B","AML556","AML707B"),
  response = c("poor (residual)","complete","complete","complete")
)
META <- merge(META, RESP, by = "patient", all.x = TRUE)

# ===========================================
# Q1: malignant 比例 × 时间点（折线）
# ===========================================
frac_dt <- META[patient != "healthy_BM",
  .(n_total = .N, n_malig = sum(label == "malignant"), frac_malig = mean(label == "malignant")),
  by = .(patient, timepoint, tp_num, treatment, response)]
setorder(frac_dt, patient, tp_num)
fwrite(frac_dt, file.path(DIR, "malignant_fraction_by_time.csv"))
cat("\n[Q1 malignant fraction over time]\n"); print(frac_dt)

p_q1 <- ggplot(frac_dt, aes(tp_num, frac_malig, color = response, group = patient)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  geom_text(aes(label = patient), data = frac_dt[, .SD[which.max(tp_num)], by = patient],
            hjust = -0.1, size = 3, show.legend = FALSE) +
  scale_color_manual(values = c("complete" = "#4F86F7", "poor (residual)" = "#D7263D")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(title = "Malignant cell fraction over treatment time",
       x = "Day after diagnosis", y = "Malignant %", color = "Clinical response") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
ggsave(file.path(FIG, "malig_fraction_time.pdf"), p_q1, width = 8, height = 5)
ggsave(file.path(FIG, "malig_fraction_time.png"), p_q1, width = 8, height = 5, dpi = 150)

# ===========================================
# Q2 + Q4: UMAP — 看 post-treatment malignant 是否漂移
# ===========================================
cat("\n[UMAP on all cells]\n")
set.seed(20260512)
um <- uwot::umap(t(CUS), n_neighbors = 30, min_dist = 0.3, metric = "cosine",
                 n_threads = 8, verbose = FALSE)
dt_um <- data.table(META, UMAP1 = um[,1], UMAP2 = um[,2])

# 按 treatment time 着色（仅 malignant）
malig_um <- dt_um[label == "malignant" & patient != "healthy_BM"]
p_q2a <- ggplot(dt_um, aes(UMAP1, UMAP2)) +
  geom_point(data = dt_um[label == "normal"], color = "grey80", size = 0.3, alpha = 0.4) +
  geom_point(data = malig_um, aes(color = timepoint), size = 0.7, alpha = 0.8) +
  facet_wrap(~ patient, nrow = 1) +
  labs(title = "CUS UMAP per patient — malignant cells colored by timepoint",
       subtitle = "grey = normal cells (all timepoints pooled)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
ggsave(file.path(FIG, "umap_per_patient.pdf"), p_q2a, width = 14, height = 4.5)
ggsave(file.path(FIG, "umap_per_patient.png"), p_q2a, width = 14, height = 4.5, dpi = 150)

# Q2 量化：per-patient centroid drift
cat("\n[Q2 centroid drift of malignant cells relative to D0]\n")
centroid_drift <- function(cus_mat, meta) {
  mal_meta <- meta[label == "malignant"]
  if (!"D0" %in% mal_meta$timepoint) return(NULL)
  d0_cells <- mal_meta[timepoint == "D0", Cell]
  d0_centroid <- rowMeans(cus_mat[, d0_cells, drop = FALSE])
  tp_list <- unique(mal_meta$timepoint)
  out <- lapply(tp_list, function(tp) {
    cells <- mal_meta[timepoint == tp, Cell]
    if (length(cells) < 3) return(data.table(timepoint = tp, n = length(cells),
                                               mean_dist = NA_real_, median_dist = NA_real_))
    sub <- cus_mat[, cells, drop = FALSE]
    # 每细胞到 D0 centroid 的欧氏距离
    d <- sqrt(colSums((sub - d0_centroid)^2))
    data.table(timepoint = tp, n = length(cells), mean_dist = mean(d), median_dist = median(d))
  })
  rbindlist(out)
}

drift_list <- list()
for (p in unique(META[patient != "healthy_BM", patient])) {
  sub_meta <- META[patient == p]
  cus_p <- CUS[, sub_meta$Cell]
  dr <- centroid_drift(cus_p, sub_meta)
  if (!is.null(dr)) { dr[, patient := p]; drift_list[[p]] <- dr }
}
drift_dt <- rbindlist(drift_list)
drift_dt[, tp_num := as.integer(gsub("^D","", timepoint))]
drift_dt[timepoint == "D0", tp_num := 0L]
drift_dt <- merge(drift_dt, RESP, by = "patient")
setorder(drift_dt, patient, tp_num)
fwrite(drift_dt, file.path(DIR, "malig_centroid_drift.csv"))
print(drift_dt)

p_q2b <- ggplot(drift_dt[!is.na(mean_dist)], aes(tp_num, mean_dist, color = response, group = patient)) +
  geom_line(linewidth = 0.9) +
  geom_point(aes(size = n)) +
  geom_text(aes(label = patient), data = drift_dt[!is.na(mean_dist), .SD[which.max(tp_num)], by = patient],
            hjust = -0.1, size = 3, show.legend = FALSE) +
  scale_color_manual(values = c("complete" = "#4F86F7", "poor (residual)" = "#D7263D")) +
  scale_size_continuous(range = c(1, 6), breaks = c(1, 10, 50, 200)) +
  labs(title = "CUS drift of malignant cells from diagnosis (D0) centroid",
       x = "Day after diagnosis", y = "Mean Euclidean distance to D0 centroid",
       color = "Response", size = "n malig cells") +
  theme_minimal(base_size = 12) + theme(legend.position = "right")
ggsave(file.path(FIG, "malig_centroid_drift.pdf"), p_q2b, width = 8, height = 5)
ggsave(file.path(FIG, "malig_centroid_drift.png"), p_q2b, width = 8, height = 5, dpi = 150)

# ===========================================
# Q3: AML328 vs others — D0 CUS 可否区分响应组？
# ===========================================
# 按 response 比较 D0 malignant 细胞的 CUS 整体差异
d0_malig <- META[timepoint == "D0" & label == "malignant"]
d0_cells <- d0_malig$Cell
d0_cus <- CUS[, d0_cells]
d0_meta <- META[match(d0_cells, Cell)]

# t 检验 each break: AML328 (poor) vs others (complete)
y_resp <- as.integer(d0_meta$response == "poor (residual)")
cat(sprintf("\n[Q3 D0 malignant cells: poor=%d, complete=%d]\n", sum(y_resp == 1), sum(y_resp == 0)))

diff_response <- function(X, y) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  m1 <- rowMeans(X[, i1]); m0 <- rowMeans(X[, i0])
  v1 <- apply(X[, i1], 1, var); v0 <- apply(X[, i0], 1, var)
  n1 <- length(i1); n0 <- length(i0)
  se <- sqrt(v1/n1 + v0/n0 + 1e-12)
  tstat <- (m1 - m0) / se
  df <- (v1/n1 + v0/n0)^2 / ((v1/n1)^2/(n1-1) + (v0/n0)^2/(n0-1) + 1e-12)
  p <- 2 * pt(-abs(tstat), df = df)
  sd_pool <- sqrt((v1*(n1-1) + v0*(n0-1)) / (n1+n0-2))
  d <- (m1 - m0) / (sd_pool + 1e-12)
  data.table(break_id = rownames(X), cohens_d = d, p = p, padj = p.adjust(p, "BH"))
}
diff_resp <- diff_response(d0_cus, y_resp)
diff_resp <- diff_resp[order(padj, -abs(cohens_d))]
fwrite(diff_resp, file.path(DIR, "d0_diff_cus_poor_vs_complete.csv"))

# 用 chr19 PRTN3/ELANE 区段 + 全体 sig breaks 算一个简易响应评分
sig_resp <- diff_resp[padj < 0.05 & abs(cohens_d) > 0.5]
cat(sprintf("\n  breaks diff D0-poor vs D0-complete (padj<0.05, |d|>0.5): %d\n", nrow(sig_resp)))
cat("\n  top 10:\n"); print(diff_resp[1:10])

# 用 D0 signature 给后续时间点 malignant 细胞打分（poor-like 打高分）
sig_up_poor <- diff_resp[padj < 0.05 & cohens_d > 0.5, break_id]
sig_dn_poor <- diff_resp[padj < 0.05 & cohens_d < -0.5, break_id]
cat(sprintf("  up-in-poor breaks: %d ; up-in-complete breaks: %d\n",
            length(sig_up_poor), length(sig_dn_poor)))

poor_score <- function(cus_mat) {
  up_m <- if (length(sig_up_poor) > 0) colMeans(cus_mat[sig_up_poor, , drop = FALSE]) else 0
  dn_m <- if (length(sig_dn_poor) > 0) colMeans(cus_mat[sig_dn_poor, , drop = FALSE]) else 0
  up_m - dn_m
}

META[, poor_score := poor_score(CUS[, Cell])]
score_by_group <- META[patient != "healthy_BM",
  .(mean_score = mean(poor_score), median_score = median(poor_score), n = .N),
  by = .(patient, timepoint, tp_num, label, response)][order(patient, tp_num, label)]
fwrite(score_by_group, file.path(DIR, "poor_response_score_by_group.csv"))
cat("\n[poor-response CUS score over time]\n"); print(score_by_group)

# 可视化：score × 时间，按患者分面
sc_plot <- META[patient != "healthy_BM" & label == "malignant"]
p_q3 <- ggplot(sc_plot, aes(tp_num, poor_score, color = response)) +
  geom_jitter(width = 0.3, size = 0.8, alpha = 0.6) +
  stat_summary(aes(group = patient), fun = median, geom = "line", linewidth = 0.9) +
  stat_summary(aes(group = patient), fun = median, geom = "point", size = 2.5) +
  scale_color_manual(values = c("complete" = "#4F86F7", "poor (residual)" = "#D7263D")) +
  facet_wrap(~ patient, nrow = 1) +
  labs(title = "Poor-response CUS score in malignant cells over time",
       subtitle = "Score derived from D0 CUS differential between AML328 and 3 std-induction patients",
       x = "Day after diagnosis", y = "Poor-response score") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
ggsave(file.path(FIG, "poor_score_time.pdf"), p_q3, width = 12, height = 4.5)
ggsave(file.path(FIG, "poor_score_time.png"), p_q3, width = 12, height = 4.5, dpi = 150)

# ===========================================
# 保存 objects
# ===========================================
saveRDS(list(umap = um, drift = drift_dt, diff_resp = diff_resp,
             frac = frac_dt, score = score_by_group),
        file.path(DIR, "dynamics_results.rds"))

cat("\n[done]\n")
