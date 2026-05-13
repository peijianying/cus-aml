#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 06_multiview_fusion.R
# 目标：评估 CUS + 表达 HVG 多视图融合能否突破各自单视图天花板
# 任务: Task B (AML 内同源 malignant vs normal, n=909)
#
# 四组对比（所有特征选择都在 CV fold 内做，避免泄露）:
#   1) CUS-only      : top 300 差异 CUS
#   2) HVG-only      : top 300 差异 HVG（fold 内 t 检验排序）
#   3) Early fusion  : concat 300 CUS + 300 HVG -> 600 维一起喂 XGBoost
#   4) Late  fusion  : 两个独立 XGBoost, 概率取均值（也试加权）
#
# 评估指标: AUC / Sens / Spec / Acc + McNemar 检验 (融合 vs HVG-only 是否显著)
# 额外: HVG vs CUS 特征重要性、按细胞类型的混淆矩阵
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(xgboost)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

set.seed(20260512)
RES_DIR  <- "/home/shpc_100809/paper/imeta/result"
PLOT_DIR <- file.path(RES_DIR, "figures")

CUS  <- readRDS(file.path(RES_DIR, "cus_matrix.rds"))      # 3356 x 1506
EXPR <- readRDS(file.path(RES_DIR, "expr_matched.rds"))    # 27899 x 1506
META <- readRDS(file.path(RES_DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$Cell), identical(colnames(EXPR), META$Cell))

# log-norm 表达
expr_logn <- log1p(sweep(as.matrix(EXPR), 2, Matrix::colSums(EXPR), "/") * 1e4)

# AML mask
mask_aml <- META$group == "AML_D0"
CUS_a  <- CUS[, mask_aml]
EXPR_a <- expr_logn[, mask_aml]
META_a <- META[mask_aml]
y_a    <- as.integer(META_a$label == "malignant")
N      <- length(y_a)
cat(sprintf("[in] AML-only: %d cells (%d malig / %d norm), CUS=%d, expr=%d\n",
            N, sum(y_a == 1), sum(y_a == 0), nrow(CUS_a), nrow(EXPR_a)))

# ---------- 公共工具 ----------
diff_t <- function(X, y) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  m1 <- rowMeans(X[, i1]); m0 <- rowMeans(X[, i0])
  v1 <- apply(X[, i1], 1, var); v0 <- apply(X[, i0], 1, var)
  n1 <- length(i1); n0 <- length(i0)
  se <- sqrt(v1 / n1 + v0 / n0)
  tstat <- (m1 - m0) / se
  df <- (v1 / n1 + v0 / n0)^2 / ((v1 / n1)^2 / (n1 - 1) + (v0 / n0)^2 / (n0 - 1))
  p <- 2 * pt(-abs(tstat), df = df)
  sd_pool <- sqrt((v1 * (n1 - 1) + v0 * (n0 - 1)) / (n1 + n0 - 2))
  d <- (m1 - m0) / sd_pool
  data.table(feat = rownames(X), cohens_d = d, padj = p.adjust(p, "BH"))
}
select_topK <- function(X_train, y_train, K = 300) {
  d <- diff_t(X_train, y_train)
  d[, abs_d := abs(cohens_d)]
  d[order(padj, -abs_d)][1:K, feat]
}
train_xgb <- function(Xtr, ytr, nrounds = 200) {
  xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "auc",
                  max_depth = 6, eta = 0.1, nthread = 8,
                  subsample = 0.8, colsample_bytree = 0.8),
    data = xgb.DMatrix(Xtr, label = ytr), nrounds = nrounds, verbose = 0
  )
}

# ---------- 主流程: 4 模型同步 5 折 CV ----------
set.seed(20260512)
folds <- sample(rep(1:5, length.out = N))
pred_mat <- matrix(NA_real_, nrow = N, ncol = 4,
                   dimnames = list(NULL, c("CUS_only", "HVG_only", "Early", "Late")))
# 记录每折 HVG / CUS 选中的特征及重要性
fold_records <- list()

for (f in 1:5) {
  tr <- which(folds != f); te <- which(folds == f)
  cat(sprintf("\n[fold %d] train=%d test=%d\n", f, length(tr), length(te)))

  # ===== 特征选择: CUS top 300 =====
  feat_cus <- select_topK(CUS_a[, tr],  y_a[tr], 300)
  # ===== 特征选择: HVG top 300 (按差异强度而不是 HVG, 等价于直接 diff t) =====
  # 实际上 panCTC 的原方法是 HVG-then-diff，这里直接 diff （等价 + 更聚焦判别力）
  feat_hvg <- select_topK(EXPR_a[, tr], y_a[tr], 300)

  fold_records[[f]] <- list(cus = feat_cus, hvg = feat_hvg)

  # ===== 1) CUS only =====
  bst_cus <- train_xgb(t(CUS_a[feat_cus, tr]), y_a[tr])
  pred_mat[te, "CUS_only"] <- predict(bst_cus, xgb.DMatrix(t(CUS_a[feat_cus, te])))

  # ===== 2) HVG only =====
  bst_hvg <- train_xgb(t(EXPR_a[feat_hvg, tr]), y_a[tr])
  pred_mat[te, "HVG_only"] <- predict(bst_hvg, xgb.DMatrix(t(EXPR_a[feat_hvg, te])))

  # ===== 3) Early fusion: concat =====
  X_concat_tr <- cbind(t(CUS_a[feat_cus, tr]), t(EXPR_a[feat_hvg, tr]))
  X_concat_te <- cbind(t(CUS_a[feat_cus, te]), t(EXPR_a[feat_hvg, te]))
  colnames(X_concat_tr) <- c(paste0("CUS_", feat_cus), paste0("HVG_", feat_hvg))
  colnames(X_concat_te) <- colnames(X_concat_tr)
  bst_early <- train_xgb(X_concat_tr, y_a[tr])
  pred_mat[te, "Early"] <- predict(bst_early, xgb.DMatrix(X_concat_te))

  # ===== 4) Late fusion: 平均 prob =====
  pred_mat[te, "Late"] <- (pred_mat[te, "CUS_only"] + pred_mat[te, "HVG_only"]) / 2

  # 记录早融合的特征重要性
  imp <- xgb.importance(model = bst_early)
  imp$source <- ifelse(grepl("^CUS_", imp$Feature), "CUS", "HVG")
  fold_records[[f]]$importance_early <- imp
}

# ---------- 指标汇总 ----------
metric_one <- function(y, p, name) {
  r <- pROC::roc(y, p, quiet = TRUE)
  pc <- as.integer(p >= 0.5)
  tp <- sum(pc == 1 & y == 1); fp <- sum(pc == 1 & y == 0)
  tn <- sum(pc == 0 & y == 0); fn <- sum(pc == 0 & y == 1)
  list(name = name, AUC = as.numeric(pROC::auc(r)),
       Sens = tp / (tp + fn), Spec = tn / (tn + fp),
       Acc = (tp + tn) / length(y), y = y, p = p)
}
res_list <- list(
  CUS_only = metric_one(y_a, pred_mat[, "CUS_only"], "CUS only (300)"),
  HVG_only = metric_one(y_a, pred_mat[, "HVG_only"], "HVG only (300)"),
  Early    = metric_one(y_a, pred_mat[, "Early"],    "Early fusion (CUS+HVG concat 600)"),
  Late     = metric_one(y_a, pred_mat[, "Late"],     "Late fusion (CUS+HVG avg prob)")
)
summary_dt <- rbindlist(lapply(res_list, function(r) {
  data.table(model = r$name, AUC = r$AUC, Sens = r$Sens, Spec = r$Spec, Acc = r$Acc)
}))
fwrite(summary_dt, file.path(RES_DIR, "fusion_summary.csv"))
cat("\n[summary]\n"); print(summary_dt)

# ---------- McNemar 检验: Early 和 Late 是否显著优于 HVG-only？ ----------
pc_hvg   <- as.integer(pred_mat[, "HVG_only"] >= 0.5)
pc_early <- as.integer(pred_mat[, "Early"]    >= 0.5)
pc_late  <- as.integer(pred_mat[, "Late"]     >= 0.5)
y_correct <- function(pc) pc == y_a

mcnemar_compare <- function(pc_a, pc_b, lbl) {
  a <- y_correct(pc_a); b <- y_correct(pc_b)
  tbl <- table(a, b)
  tt  <- tryCatch(mcnemar.test(tbl, correct = TRUE), error = function(e) NULL)
  cat(sprintf("\n[McNemar] %s\n", lbl))
  print(tbl)
  if (!is.null(tt)) cat(sprintf("  chi2=%.3f  p=%.4g\n", tt$statistic, tt$p.value))
}
mcnemar_compare(pc_early, pc_hvg, "Early fusion vs HVG-only")
mcnemar_compare(pc_late,  pc_hvg, "Late  fusion vs HVG-only")

# ---------- 特征重要性来源比例 ----------
imp_all <- rbindlist(lapply(fold_records, `[[`, "importance_early"))
src_share <- imp_all[, .(total_gain = sum(Gain), n = .N), by = source]
src_share[, gain_pct := total_gain / sum(total_gain) * 100]
cat("\n[Early fusion: feature importance by source]\n")
print(src_share[order(-total_gain)])

# 前 30 重要特征里 CUS 占多少
imp_avg <- imp_all[, .(Gain = sum(Gain)), by = .(Feature, source)][order(-Gain)]
top30 <- imp_avg[1:30]
cat("\n[Top 30 features in early fusion]\n")
print(top30)
fwrite(imp_avg, file.path(RES_DIR, "fusion_feature_importance.csv"))

# ---------- 误判分析: 假阳性主要发生在哪类正常细胞？ ----------
fp_dt <- data.table(
  Cell = META_a$Cell,
  celltype = META_a$CellType,
  y_true = y_a,
  pred_hvg   = pc_hvg,
  pred_early = pc_early,
  pred_late  = pc_late
)
fp_summary <- fp_dt[y_true == 0,
  .(n_total = .N,
    fp_hvg   = sum(pred_hvg   == 1),
    fp_early = sum(pred_early == 1),
    fp_late  = sum(pred_late  == 1)),
  by = celltype][order(-n_total)]
fp_summary[, c("fpr_hvg","fpr_early","fpr_late") := .(fp_hvg/n_total, fp_early/n_total, fp_late/n_total)]
fwrite(fp_summary, file.path(RES_DIR, "fusion_fp_by_celltype.csv"))
cat("\n[False positive rate by celltype, in normal cells]\n")
print(fp_summary)

# ---------- 可视化 ----------
roc_df <- function(r) {
  ro <- pROC::roc(r$y, r$p, quiet = TRUE)
  data.table(fpr = 1 - ro$specificities, tpr = ro$sensitivities,
             label = sprintf("%s (AUC=%.3f)", r$name, as.numeric(pROC::auc(ro))))
}
rocs <- rbindlist(lapply(res_list, roc_df))
p_roc <- ggplot(rocs, aes(fpr, tpr, color = label)) +
  geom_line(linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  labs(title = "Multi-view fusion ROC (Task B AML-only)",
       x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = c(0.6, 0.25))
ggsave(file.path(PLOT_DIR, "roc_fusion.pdf"), p_roc, width = 7.5, height = 6)
ggsave(file.path(PLOT_DIR, "roc_fusion.png"), p_roc, width = 7.5, height = 6, dpi = 150)

# 性能条形对比
mlt <- melt(summary_dt, id.vars = "model", variable.name = "metric", value.name = "value")
mlt[, model := factor(model, levels = summary_dt$model)]
mlt[, metric := factor(metric, levels = c("AUC","Sens","Spec","Acc"))]
p_bar <- ggplot(mlt, aes(model, value, fill = model)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", value)), vjust = -0.2, size = 3) +
  facet_wrap(~metric, scales = "free_y") +
  coord_cartesian(ylim = c(0.5, 1)) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none") +
  labs(title = "Performance comparison (Task B)", x = NULL, y = NULL)
ggsave(file.path(PLOT_DIR, "fusion_bar.pdf"), p_bar, width = 9, height = 6)
ggsave(file.path(PLOT_DIR, "fusion_bar.png"), p_bar, width = 9, height = 6, dpi = 150)

# 特征重要性来源饼/条
p_src <- ggplot(src_share, aes("", gain_pct, fill = source)) +
  geom_col(width = 1) +
  coord_polar(theta = "y") +
  geom_text(aes(label = sprintf("%s\n%.1f%%", source, gain_pct)),
            position = position_stack(vjust = 0.5)) +
  scale_fill_manual(values = c(CUS = "#4F86F7", HVG = "#D7263D")) +
  labs(title = "Early-fusion XGBoost feature importance: CUS vs HVG",
       fill = NULL, x = NULL, y = NULL) +
  theme_void(base_size = 11)
ggsave(file.path(PLOT_DIR, "fusion_imp_source.pdf"), p_src, width = 5.5, height = 5)
ggsave(file.path(PLOT_DIR, "fusion_imp_source.png"), p_src, width = 5.5, height = 5, dpi = 150)

# 各 celltype 假阳性率
fp_long <- melt(fp_summary, id.vars = c("celltype","n_total"),
                measure.vars = c("fpr_hvg","fpr_early","fpr_late"),
                variable.name = "model", value.name = "fpr")
fp_long[, model := factor(model, levels = c("fpr_hvg","fpr_early","fpr_late"),
                          labels = c("HVG only","Early fusion","Late fusion"))]
p_fp <- ggplot(fp_long, aes(reorder(celltype, -n_total), fpr, fill = model)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("HVG only" = "#4F86F7",
                               "Early fusion" = "#D7263D",
                               "Late fusion" = "#27AE60")) +
  labs(title = "False-positive rate per cell type (normal cells only)",
       x = NULL, y = "FPR", fill = NULL,
       caption = "n on x-axis: total normal cells per type") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(PLOT_DIR, "fusion_fpr_celltype.pdf"), p_fp, width = 10, height = 5)
ggsave(file.path(PLOT_DIR, "fusion_fpr_celltype.png"), p_fp, width = 10, height = 5, dpi = 150)

saveRDS(list(pred_mat = pred_mat, res_list = res_list,
             fold_records = fold_records, fp_dt = fp_dt),
        file.path(RES_DIR, "fusion_results.rds"))
cat("\n[done]\n")
