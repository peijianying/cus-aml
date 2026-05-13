#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 16_naldini_analysis.R
# 路径 B-3: Naldini cohort (28 儿童 AML) 上做 3 核心验证
#
# 核心 1: 诊断期 D0 CUS signature — Relapsed(n=25) vs Censored(n=3) 的判别力
# 核心 2: drift 假说外部检验 — Remission 期残存 malig 的漂移 ~ 后续 relapse?
# 核心 3: AML 内部 malignant vs normal 的 CUS 分类 (复测 van Galen 的 0.91 天花板)
#
# 关键: patient-level split（避免同一患者细胞跨 train/test）
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(uwot)
  library(xgboost); library(pROC); library(ggplot2); library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/naldini"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
cat(sprintf("[in] CUS %d x %d\n", nrow(CUS), ncol(CUS)))
cat("\n[outcome distribution]\n")
print(META[, .N, by = .(Patient_Sample, Treatment_Outcome, Malignant)])

# =====================================================
# 核心 3 先行：AML 内部 CUS 天花板复测
# （在诊断期 malignant vs normal, patient-level CV）
# =====================================================
dx <- META[Patient_Sample == "Diagnosis"]
dx_cells <- dx$full_cell
X_dx <- CUS[, dx_cells]
y_dx <- as.integer(dx$Malignant == "Malignant")
pt_dx <- dx$Patient_ID
cat(sprintf("\n[Dx] %d cells (%d malig / %d normal) across %d patients\n",
            ncol(X_dx), sum(y_dx == 1), sum(y_dx == 0), uniqueN(pt_dx)))

# 5-fold CV at patient level
patients <- unique(pt_dx)
set.seed(20260513)
pt_fold <- setNames(sample(rep(1:5, length.out = length(patients))), patients)
folds_cell <- pt_fold[as.character(pt_dx)]

diff_t <- function(X, y) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  if (length(i1) < 3 || length(i0) < 3) return(data.table(feat = rownames(X), cohens_d = 0, padj = 1))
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

run_cv_pt <- function(X, y, folds_cell, topK = 300, name = "") {
  preds <- rep(NA_real_, length(y))
  for (f in 1:5) {
    tr <- which(folds_cell != f); te <- which(folds_cell == f)
    if (length(te) == 0) next
    dd <- diff_t(X[, tr], y[tr])
    dd[, abs_d := abs(cohens_d)]
    feat <- dd[order(padj, -abs_d)][1:topK, feat]
    bst <- xgb.train(
      params = list(objective = "binary:logistic", eval_metric = "auc",
                    max_depth = 6, eta = 0.1, nthread = 8,
                    subsample = 0.8, colsample_bytree = 0.8),
      data = xgb.DMatrix(t(X[feat, tr]), label = y[tr]), nrounds = 200, verbose = 0
    )
    preds[te] <- predict(bst, xgb.DMatrix(t(X[feat, te])))
  }
  r <- pROC::roc(y, preds, quiet = TRUE)
  pc <- as.integer(preds >= 0.5)
  tp <- sum(pc == 1 & y == 1); fp <- sum(pc == 1 & y == 0)
  tn <- sum(pc == 0 & y == 0); fn <- sum(pc == 0 & y == 1)
  list(name = name, AUC = as.numeric(pROC::auc(r)),
       Sens = tp/(tp+fn), Spec = tn/(tn+fp), Acc = (tp+tn)/length(y),
       y = y, preds = preds)
}

cat("\n========== 核心 3: CUS AML-internal (Diagnosis) patient-level 5-fold ==========\n")
res3 <- run_cv_pt(X_dx, y_dx, folds_cell, topK = 300, name = "Naldini Dx patient-CV")
cat(sprintf("[CV] AUC=%.4f  Sens=%.4f  Spec=%.4f  Acc=%.4f\n",
            res3$AUC, res3$Sens, res3$Spec, res3$Acc))

# =====================================================
# 核心 1: Relapsed vs Censored D0 signature
# =====================================================
dx_malig <- dx[Malignant == "Malignant"]
# 3 Censored: PAULDS PAULSL PAUURD
dx_malig[, outcome_bin := as.integer(Treatment_Outcome == "Relapsed")]
cat(sprintf("\n========== 核心 1: D0 malig — Relapsed vs Censored ==========\n"))
cat(sprintf("  Relapsed patients: %d (cells=%d)\n",
            uniqueN(dx_malig[outcome_bin == 1, Patient_ID]),
            sum(dx_malig$outcome_bin == 1)))
cat(sprintf("  Censored patients: %d (cells=%d)\n",
            uniqueN(dx_malig[outcome_bin == 0, Patient_ID]),
            sum(dx_malig$outcome_bin == 0)))

# 由于 Censored 只有 3 例，做 patient-level Leave-one-out 的 CV 无法泛化
# 方案: 先做 descriptive — 整体 D0 malig 全样本 t 检验 + 可视化
X_dx_malig <- CUS[, dx_malig$full_cell]
diff_out <- diff_t(X_dx_malig, dx_malig$outcome_bin)
diff_out <- diff_out[order(padj, -abs(cohens_d))]
fwrite(diff_out, file.path(DIR, "d0_diff_cus_relapsed_vs_censored.csv"))
sig_n <- sum(diff_out$padj < 0.05 & abs(diff_out$cohens_d) > 0.5)
cat(sprintf("\n  [D0 diff] breaks with padj<0.05 & |d|>0.5: %d\n", sig_n))
cat("  top 5:\n"); print(diff_out[1:5])

# 用 D0 signature 打 relapse 分数 (up-in-relapsed - up-in-censored)
up_rel <- diff_out[padj < 0.05 & cohens_d > 0.5, feat]
up_cen <- diff_out[padj < 0.05 & cohens_d < -0.5, feat]
cat(sprintf("  up-in-relapsed breaks: %d; up-in-censored breaks: %d\n",
            length(up_rel), length(up_cen)))

relapse_score <- function(X) {
  a <- if (length(up_rel) > 0) colMeans(X[up_rel, , drop = FALSE]) else 0
  b <- if (length(up_cen) > 0) colMeans(X[up_cen, , drop = FALSE]) else 0
  a - b
}
META[, relapse_score := relapse_score(CUS[, full_cell])]
sc_pt <- META[, .(mean_score = mean(relapse_score), n = .N),
              by = .(Patient_ID, Patient_Sample, Malignant, Treatment_Outcome)]
fwrite(sc_pt, file.path(DIR, "relapse_score_by_group.csv"))

# 对 Dx malignant 细胞, 每患者的平均分 vs outcome
pt_level_dx <- META[Patient_Sample == "Diagnosis" & Malignant == "Malignant",
  .(mean_score = mean(relapse_score), n_cells = .N, outcome = Treatment_Outcome[1]),
  by = Patient_ID]
fwrite(pt_level_dx, file.path(DIR, "d0_patient_mean_relapse_score.csv"))
cat("\n[D0 patient-mean relapse score]\n"); print(pt_level_dx[order(outcome, mean_score)])

if (uniqueN(pt_level_dx$outcome) == 2) {
  tt <- wilcox.test(mean_score ~ outcome, data = pt_level_dx)
  cat(sprintf("\n[Patient-level Wilcoxon] D0 mean score: Relapsed vs Censored  p = %.4g  (n_rel=%d, n_cen=%d)\n",
              tt$p.value,
              sum(pt_level_dx$outcome == "Relapsed"), sum(pt_level_dx$outcome == "Censored")))
}

# =====================================================
# 核心 2: drift 假说外部检验
# 对每位有 dx + remission 的患者, 看 remission 期 malig 漂移
# =====================================================
cat("\n========== 核心 2: drift 假说外部检验 ==========\n")
# 仅保留有 dx malig >= 30 的患者
dx_counts <- META[Patient_Sample == "Diagnosis" & Malignant == "Malignant", .N, by = Patient_ID]
valid_pts <- dx_counts[N >= 30, Patient_ID]
cat(sprintf("  valid patients (dx malig >=30): %d\n", length(valid_pts)))

drift_results <- list()
for (p in valid_pts) {
  pm <- META[Patient_ID == p]
  dx_cells <- pm[Patient_Sample == "Diagnosis" & Malignant == "Malignant", full_cell]
  if (length(dx_cells) < 10) next
  d0_centroid <- rowMeans(CUS[, dx_cells, drop = FALSE])
  # remission 期 malig (MRD 细胞)
  rem_malig <- pm[Patient_Sample == "Remission" & Malignant == "Malignant", full_cell]
  rel_malig <- pm[Patient_Sample == "Relapse" & Malignant == "Malignant", full_cell]
  for (grp in c("Remission", "Relapse")) {
    cells <- pm[Patient_Sample == grp & Malignant == "Malignant", full_cell]
    if (length(cells) >= 3) {
      sub <- CUS[, cells, drop = FALSE]
      d <- sqrt(colSums((sub - d0_centroid)^2))
      drift_results[[length(drift_results) + 1]] <- data.table(
        Patient_ID = p, Patient_Sample = grp,
        n = length(cells), mean_dist = mean(d), median_dist = median(d),
        outcome = pm$Treatment_Outcome[1]
      )
    }
  }
}
drift_dt <- rbindlist(drift_results)
fwrite(drift_dt, file.path(DIR, "drift_per_patient.csv"))
cat("\n[drift per patient]\n"); print(drift_dt)

# remission 期漂移 vs outcome
rem_drift <- drift_dt[Patient_Sample == "Remission"]
if (nrow(rem_drift) >= 3 && uniqueN(rem_drift$outcome) >= 2) {
  ttr <- wilcox.test(mean_dist ~ outcome, data = rem_drift)
  cat(sprintf("\n[remission drift by outcome] Wilcoxon p = %.4g  (n_rel=%d, n_cen=%d)\n",
              ttr$p.value,
              sum(rem_drift$outcome == "Relapsed"), sum(rem_drift$outcome == "Censored")))
} else {
  cat("\n[remission drift] not enough groups for comparison\n")
  cat(sprintf("  rows=%d, unique outcomes=%d\n", nrow(rem_drift), uniqueN(rem_drift$outcome)))
}

# relapse 期漂移（对 Relapsed 患者，D0 vs relapse-time）
rel_drift <- drift_dt[Patient_Sample == "Relapse"]
cat(sprintf("\n[relapse drift] mean = %.2f (n=%d patients)\n", mean(rel_drift$mean_dist), nrow(rel_drift)))

# =====================================================
# 可视化
# =====================================================
# 1) D0 patient-level score Relapsed vs Censored
p1 <- ggplot(pt_level_dx, aes(outcome, mean_score, color = outcome)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.8) +
  scale_color_manual(values = c("Censored" = "#4F86F7", "Relapsed" = "#D7263D")) +
  labs(title = "D0 CUS-based relapse score per patient",
       x = NULL, y = "Mean D0 malignant relapse score") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(FIG, "d0_score_per_patient.pdf"), p1, width = 5.5, height = 5)
ggsave(file.path(FIG, "d0_score_per_patient.png"), p1, width = 5.5, height = 5, dpi = 150)

# 2) remission 期 drift 按 outcome
if (nrow(rem_drift) >= 3) {
  p2 <- ggplot(rem_drift, aes(outcome, mean_dist, color = outcome)) +
    geom_boxplot(outlier.shape = NA, width = 0.5) +
    geom_jitter(aes(size = n), width = 0.15, alpha = 0.8) +
    geom_text(aes(label = Patient_ID), hjust = -0.2, size = 3) +
    scale_color_manual(values = c("Censored" = "#4F86F7", "Relapsed" = "#D7263D")) +
    labs(title = "Remission-phase malig drift to D0 centroid",
         x = NULL, y = "Mean distance") +
    theme_minimal(base_size = 12) + theme(legend.position = "none")
  ggsave(file.path(FIG, "remission_drift_by_outcome.pdf"), p2, width = 6, height = 5)
  ggsave(file.path(FIG, "remission_drift_by_outcome.png"), p2, width = 6, height = 5, dpi = 150)
}

# 3) ROC for 核心 3
ro3 <- pROC::roc(res3$y, res3$preds, quiet = TRUE)
roc_dt <- data.table(fpr = 1 - ro3$specificities, tpr = ro3$sensitivities,
                     label = sprintf("Naldini Dx patient-CV (AUC=%.3f)", res3$AUC))
p3 <- ggplot(roc_dt, aes(fpr, tpr)) + geom_line(color = "#D7263D", linewidth = 0.9) +
  geom_abline(linetype = 2, color = "grey60") +
  labs(title = paste0(roc_dt$label[1]),
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_minimal(base_size = 12)
ggsave(file.path(FIG, "naldini_dx_auc.pdf"), p3, width = 6, height = 5)
ggsave(file.path(FIG, "naldini_dx_auc.png"), p3, width = 6, height = 5, dpi = 150)

saveRDS(list(res3 = res3, diff_out = diff_out, pt_level_dx = pt_level_dx,
             drift_dt = drift_dt, sc_pt = sc_pt),
        file.path(DIR, "naldini_results.rds"))
cat("\n[done]\n")
