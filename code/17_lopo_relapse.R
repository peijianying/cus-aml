#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 17_lopo_relapse.R — Phase 1 / E1
# Leave-One-Patient-Out 严格重评估 D0 Relapse signature
#   - 避免 16_naldini_analysis.R 中"特征选择用全部细胞再做患者检验"的信息泄露
#   - 27 轮外层循环，每轮留 1 患者；内层用剩下 26 位做 Welch t + BH → top-K
#   - 用 K ∈ {10, 30, 100, 300} 分别评估，看最优 K
#   - 输出：每患者 out-of-fold score + 患者级 ROC-AUC + Wilcoxon p
#
# 输入: result/naldini/cus_matrix.rds (3356 × 23309)
#       result/naldini/cus_meta.rds  (DT w/ Treatment_Outcome, Patient_Sample, Malignant)
# 输出: result/naldini/lopo_scores.csv
#       result/naldini/lopo_auc_by_K.csv
#       result/naldini/figures/lopo_roc.pdf / lopo_score_boxplot.pdf
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(Matrix)
  library(pROC); library(ggplot2)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/naldini"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$full_cell))

# 仅 Diagnosis 期的 malignant 细胞
dx <- META[Patient_Sample == "Diagnosis" & Malignant == "Malignant"]
cat(sprintf("[in] Dx malig cells = %d across %d patients\n",
            nrow(dx), uniqueN(dx$Patient_ID)))

# 患者级 outcome（每人一行）
pt_tbl <- dx[, .(outcome = Treatment_Outcome[1], n_cells = .N), by = Patient_ID]
cat("\n[outcome per patient]\n"); print(pt_tbl[order(outcome)])

# diff_t：Welch t + BH
diff_t <- function(X, y) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  if (length(i1) < 3 || length(i0) < 3) return(NULL)
  m1 <- rowMeans(X[, i1]); m0 <- rowMeans(X[, i0])
  v1 <- apply(X[, i1], 1, var); v0 <- apply(X[, i0], 1, var)
  n1 <- length(i1); n0 <- length(i0)
  se <- sqrt(v1/n1 + v0/n0 + 1e-12)
  tstat <- (m1 - m0) / se
  df <- (v1/n1 + v0/n0)^2 / ((v1/n1)^2/(n1-1) + (v0/n0)^2/(n0-1) + 1e-12)
  p <- 2 * pt(-abs(tstat), df = df)
  sd_pool <- sqrt((v1*(n1-1) + v0*(n0-1)) / (n1+n0-2))
  d <- (m1 - m0) / (sd_pool + 1e-12)
  data.table(feat = rownames(X), cohens_d = d, padj = p.adjust(p, "BH"))
}

# LOPO 主循环
patients <- unique(dx$Patient_ID)
K_list <- c(10, 30, 100, 300)

# 存储 per-K per-patient 分数
oof_scores <- list()

cat("\n[LOPO running]\n")
t0 <- Sys.time()
for (i in seq_along(patients)) {
  heldout <- patients[i]
  train_cells <- dx[Patient_ID != heldout, full_cell]
  test_cells  <- dx[Patient_ID == heldout, full_cell]
  y_train <- as.integer(dx[Patient_ID != heldout, Treatment_Outcome] == "Relapsed")
  if (length(unique(y_train)) < 2) next  # 只保留组都存在的 fold

  dd <- diff_t(CUS[, train_cells], y_train)
  if (is.null(dd)) next
  dd[, abs_d := abs(cohens_d)]
  dd <- dd[order(padj, -abs_d)]

  for (K in K_list) {
    top <- dd[1:K, feat]
    # 方向权重：up-in-relapsed (+) vs up-in-censored (-)
    weights <- sign(dd[feat %in% top, cohens_d])
    names(weights) <- dd[feat %in% top, feat]

    test_mat <- CUS[top, test_cells, drop = FALSE]
    # score = 每细胞加权求和
    cell_scores <- colSums(test_mat * weights[rownames(test_mat)])
    oof_scores[[length(oof_scores) + 1]] <- data.table(
      Patient_ID = heldout,
      full_cell = test_cells,
      K = K,
      cell_score = cell_scores,
      outcome = dx[Patient_ID == heldout, Treatment_Outcome[1]]
    )
  }
  if (i %% 5 == 0) cat(sprintf("  [%d/%d] patients done (%.1f min)\n",
                                i, length(patients),
                                as.numeric(difftime(Sys.time(), t0, units="mins"))))
}
cat(sprintf("[LOPO done in %.1f min]\n",
            as.numeric(difftime(Sys.time(), t0, units="mins"))))

oof_dt <- rbindlist(oof_scores)
fwrite(oof_dt, file.path(DIR, "lopo_cell_scores.csv"))

# 患者级聚合
pt_lvl <- oof_dt[, .(mean_score = mean(cell_score), n_cells = .N,
                      outcome = outcome[1]),
                  by = .(Patient_ID, K)]
fwrite(pt_lvl, file.path(DIR, "lopo_patient_scores.csv"))

# AUC by K
auc_by_K <- data.table()
for (k in K_list) {
  sub <- pt_lvl[K == k]
  if (uniqueN(sub$outcome) < 2) next
  y <- as.integer(sub$outcome == "Relapsed")
  roc_obj <- pROC::roc(y, sub$mean_score, quiet = TRUE, direction = "<")
  auc_v <- as.numeric(pROC::auc(roc_obj))
  wt <- wilcox.test(mean_score ~ outcome, data = sub)
  auc_by_K <- rbind(auc_by_K, data.table(
    K = k, n_patients = nrow(sub),
    n_relapsed = sum(sub$outcome == "Relapsed"),
    n_censored = sum(sub$outcome == "Censored"),
    AUC = auc_v, wilcox_p = wt$p.value
  ))
}
fwrite(auc_by_K, file.path(DIR, "lopo_auc_by_K.csv"))
cat("\n[LOPO results]\n"); print(auc_by_K)

# 选最优 K 生成图
best_K <- auc_by_K[which.max(AUC), K]
cat(sprintf("\n[best K = %d (AUC=%.3f)]\n", best_K, auc_by_K[K == best_K, AUC]))

best_pt <- pt_lvl[K == best_K]
cat("\n[per-patient scores at best K]\n"); print(best_pt[order(outcome, mean_score)])

# ROC (best K)
best_roc <- pROC::roc(as.integer(best_pt$outcome == "Relapsed"), best_pt$mean_score,
                       quiet = TRUE, direction = "<")
roc_dt <- data.table(fpr = 1 - best_roc$specificities,
                     tpr = best_roc$sensitivities,
                     label = sprintf("LOPO K=%d (AUC=%.3f, p=%.3g)",
                                     best_K,
                                     as.numeric(pROC::auc(best_roc)),
                                     auc_by_K[K == best_K, wilcox_p]))
p_roc <- ggplot(roc_dt, aes(fpr, tpr)) +
  geom_line(color = "#D7263D", linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  labs(title = roc_dt$label[1],
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_minimal(base_size = 12)
ggsave(file.path(FIG, "lopo_roc.pdf"), p_roc, width = 6, height = 5)
ggsave(file.path(FIG, "lopo_roc.png"), p_roc, width = 6, height = 5, dpi = 150)

# Boxplot: score by outcome
p_box <- ggplot(best_pt, aes(outcome, mean_score, color = outcome)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.8) +
  geom_text(aes(label = Patient_ID), hjust = -0.2, size = 3) +
  scale_color_manual(values = c("Censored" = "#4F86F7", "Relapsed" = "#D7263D")) +
  labs(title = sprintf("LOPO D0 CUS score by outcome (K=%d)", best_K),
       subtitle = sprintf("Wilcoxon p=%.3g (n_rel=%d, n_cen=%d)",
                          auc_by_K[K == best_K, wilcox_p],
                          auc_by_K[K == best_K, n_relapsed],
                          auc_by_K[K == best_K, n_censored]),
       x = NULL, y = "LOPO out-of-fold CUS score") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(FIG, "lopo_score_boxplot.pdf"), p_box, width = 6.5, height = 5.5)
ggsave(file.path(FIG, "lopo_score_boxplot.png"), p_box, width = 6.5, height = 5.5, dpi = 150)

# AUC by K bar
p_k <- ggplot(auc_by_K, aes(factor(K), AUC)) +
  geom_col(fill = "#4F86F7") +
  geom_text(aes(label = sprintf("AUC=%.3f\np=%.3g", AUC, wilcox_p)), vjust = -0.3, size = 3.5) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(title = "LOPO AUC across top-K choices",
       x = "K (top diff-CUS features)", y = "Patient-level AUC") +
  theme_minimal(base_size = 12)
ggsave(file.path(FIG, "lopo_auc_by_K.pdf"), p_k, width = 6, height = 4.5)
ggsave(file.path(FIG, "lopo_auc_by_K.png"), p_k, width = 6, height = 4.5, dpi = 150)

saveRDS(list(oof_dt = oof_dt, pt_lvl = pt_lvl, auc_by_K = auc_by_K, best_K = best_K),
        file.path(DIR, "lopo_results.rds"))
cat("\n[done]\n")
