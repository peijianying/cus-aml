#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 03_eval_separability.R
# 核心可行性评估：
#   1) CUS UMAP vs 原始表达 UMAP（按 malignant/normal、celltype、sample 着色）
#   2) 5 折交叉验证 (XGBoost) on CUS vs 原始表达
#         - 二分类: malignant vs normal (核心任务)
#         - 同源识别: AML 内 malignant vs AML 内 normal (剔除 healthy BM, 最难)
#   3) 报告：sensitivity / specificity / AUC
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(uwot)
  library(xgboost)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

set.seed(20260512)
RES_DIR <- "/home/shpc_100809/paper/imeta/result"
PLOT_DIR <- file.path(RES_DIR, "figures")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(RES_DIR, "cus_matrix.rds"))      # breaks x cells
EXPR <- readRDS(file.path(RES_DIR, "expr_matched.rds"))    # genes x cells
META <- readRDS(file.path(RES_DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$Cell))
stopifnot(identical(colnames(EXPR), META$Cell))

cat(sprintf("[in] CUS = %d x %d, EXPR = %d x %d\n", nrow(CUS), ncol(CUS), nrow(EXPR), ncol(EXPR)))
cat("[label]\n"); print(META[, .N, by = .(group, label)])

# ----------- 标准化原始表达：log-norm + 选 HVG（取方差最高 2000 基因）---------
expr_logn <- log1p(sweep(as.matrix(EXPR), 2, Matrix::colSums(EXPR), "/") * 1e4)
gene_var <- apply(expr_logn, 1, var)
hvg <- names(sort(gene_var, decreasing = TRUE))[1:2000]
expr_hvg <- expr_logn[hvg, ]
cat(sprintf("[expr] using top 2000 HVG\n"))

# ----------- UMAP -----------
run_umap <- function(mat, n_neighbors = 30) {
  uwot::umap(t(mat), n_neighbors = n_neighbors, min_dist = 0.3, metric = "cosine",
             n_threads = 8, verbose = FALSE)
}
cat("[umap] running CUS UMAP ...\n")
umap_cus <- run_umap(CUS)
cat("[umap] running EXPR UMAP ...\n")
umap_expr <- run_umap(expr_hvg)

dt_plot <- data.table(
  UMAP1_cus = umap_cus[, 1], UMAP2_cus = umap_cus[, 2],
  UMAP1_expr = umap_expr[, 1], UMAP2_expr = umap_expr[, 2],
  label = META$label, celltype = META$CellType,
  group = META$group, sample = META$sample
)

# 收紧 cell type 标签（去掉 -like 后缀以便和 BM 对应）
dt_plot[, celltype_short := gsub("-like$", "", celltype)]

p_theme <- theme_minimal(base_size = 11) + theme(
  panel.grid.minor = element_blank(),
  legend.position = "bottom",
  plot.title = element_text(face = "bold")
)

# 颜色
clr_label <- c("malignant" = "#D7263D", "normal" = "#4F86F7")

p1 <- ggplot(dt_plot, aes(UMAP1_cus, UMAP2_cus, color = label)) +
  geom_point(size = 0.6, alpha = 0.7) +
  scale_color_manual(values = clr_label) +
  labs(title = "CUS UMAP — malignant vs normal", x = "UMAP1", y = "UMAP2") +
  p_theme

p2 <- ggplot(dt_plot, aes(UMAP1_expr, UMAP2_expr, color = label)) +
  geom_point(size = 0.6, alpha = 0.7) +
  scale_color_manual(values = clr_label) +
  labs(title = "Expression UMAP — malignant vs normal", x = "UMAP1", y = "UMAP2") +
  p_theme

p3 <- ggplot(dt_plot, aes(UMAP1_cus, UMAP2_cus, color = celltype_short)) +
  geom_point(size = 0.6, alpha = 0.7) +
  guides(color = guide_legend(override.aes = list(size = 2.5), nrow = 3)) +
  labs(title = "CUS UMAP — cell types", x = "UMAP1", y = "UMAP2") +
  p_theme

p4 <- ggplot(dt_plot, aes(UMAP1_expr, UMAP2_expr, color = celltype_short)) +
  geom_point(size = 0.6, alpha = 0.7) +
  guides(color = guide_legend(override.aes = list(size = 2.5), nrow = 3)) +
  labs(title = "Expression UMAP — cell types", x = "UMAP1", y = "UMAP2") +
  p_theme

p5 <- ggplot(dt_plot, aes(UMAP1_cus, UMAP2_cus, color = sample)) +
  geom_point(size = 0.6, alpha = 0.7) +
  labs(title = "CUS UMAP — sample (batch check)", x = "UMAP1", y = "UMAP2") +
  p_theme

p6 <- ggplot(dt_plot, aes(UMAP1_expr, UMAP2_expr, color = sample)) +
  geom_point(size = 0.6, alpha = 0.7) +
  labs(title = "Expression UMAP — sample", x = "UMAP1", y = "UMAP2") +
  p_theme

combo <- (p1 | p2) / (p3 | p4) / (p5 | p6)
ggsave(file.path(PLOT_DIR, "umap_cus_vs_expr.pdf"), combo, width = 13, height = 13)
ggsave(file.path(PLOT_DIR, "umap_cus_vs_expr.png"), combo, width = 13, height = 13, dpi = 150)
cat(sprintf("[fig] saved %s\n", file.path(PLOT_DIR, "umap_cus_vs_expr.pdf")))

# ----------- 5-fold CV with XGBoost -----------
run_cv <- function(X, y, k = 5, nrounds = 200, name = "") {
  # X: features x cells -> 转置成 cells x features
  X <- t(as.matrix(X))
  N <- nrow(X)
  folds <- sample(rep(1:k, length.out = N))
  yb <- as.integer(y == "malignant")
  preds <- numeric(N)
  preds[] <- NA_real_
  for (f in 1:k) {
    idx_train <- which(folds != f)
    idx_test  <- which(folds == f)
    dtr <- xgb.DMatrix(X[idx_train, ], label = yb[idx_train])
    dte <- xgb.DMatrix(X[idx_test, ],  label = yb[idx_test])
    bst <- xgb.train(
      params = list(objective = "binary:logistic", eval_metric = "auc",
                    max_depth = 6, eta = 0.1, nthread = 8,
                    subsample = 0.8, colsample_bytree = 0.8),
      data = dtr, nrounds = nrounds, verbose = 0
    )
    preds[idx_test] <- predict(bst, dte)
  }
  roc_obj <- pROC::roc(yb, preds, quiet = TRUE)
  auc <- as.numeric(pROC::auc(roc_obj))
  pred_class <- as.integer(preds >= 0.5)
  tp <- sum(pred_class == 1 & yb == 1); fp <- sum(pred_class == 1 & yb == 0)
  tn <- sum(pred_class == 0 & yb == 0); fn <- sum(pred_class == 0 & yb == 1)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp); acc <- (tp + tn) / N
  cat(sprintf("[CV][%s] N=%d  AUC=%.4f  Sens=%.4f  Spec=%.4f  Acc=%.4f\n",
              name, N, auc, sens, spec, acc))
  list(name = name, N = N, auc = auc, sens = sens, spec = spec, acc = acc, preds = preds, y = yb)
}

cat("\n========== Task A: malignant vs normal (all cells) ==========\n")
resA_cus  <- run_cv(CUS,      META$label, name = "CUS  / all")
resA_expr <- run_cv(expr_hvg, META$label, name = "EXPR / all")

# 同源任务: 仅在 AML 患者样本内做（malignant vs AML-internal normal immune）
mask_aml <- META$group == "AML_D0"
cat(sprintf("\n========== Task B: AML-internal malignant vs normal (n=%d) ==========\n", sum(mask_aml)))
resB_cus  <- run_cv(CUS[, mask_aml],      META$label[mask_aml], name = "CUS  / AML-only")
resB_expr <- run_cv(expr_hvg[, mask_aml], META$label[mask_aml], name = "EXPR / AML-only")

# ----------- 汇总输出 -----------
summary_dt <- data.table(
  task = c("malignant_vs_normal_all", "malignant_vs_normal_all",
           "malignant_vs_normal_AMLonly", "malignant_vs_normal_AMLonly"),
  feature = c("CUS", "Expression(HVG)", "CUS", "Expression(HVG)"),
  N = c(resA_cus$N, resA_expr$N, resB_cus$N, resB_expr$N),
  AUC  = c(resA_cus$auc,  resA_expr$auc,  resB_cus$auc,  resB_expr$auc),
  Sens = c(resA_cus$sens, resA_expr$sens, resB_cus$sens, resB_expr$sens),
  Spec = c(resA_cus$spec, resA_expr$spec, resB_cus$spec, resB_expr$spec),
  Acc  = c(resA_cus$acc,  resA_expr$acc,  resB_cus$acc,  resB_expr$acc)
)
fwrite(summary_dt, file.path(RES_DIR, "cv_summary.csv"))
cat("\n[summary]\n"); print(summary_dt)
saveRDS(list(A_cus = resA_cus, A_expr = resA_expr, B_cus = resB_cus, B_expr = resB_expr),
        file.path(RES_DIR, "cv_results.rds"))

# ----------- ROC 比较图 -----------
roc_df <- function(res, label) {
  r <- pROC::roc(res$y, res$preds, quiet = TRUE)
  data.table(fpr = 1 - r$specificities, tpr = r$sensitivities, model = label,
             auc = as.numeric(pROC::auc(r)))
}
rocs <- rbindlist(list(
  roc_df(resA_cus,  "All cells: CUS"),
  roc_df(resA_expr, "All cells: Expression"),
  roc_df(resB_cus,  "AML-only: CUS"),
  roc_df(resB_expr, "AML-only: Expression")
))
rocs[, model := factor(model, levels = c("All cells: CUS", "All cells: Expression",
                                         "AML-only: CUS", "AML-only: Expression"))]
auc_label <- rocs[, .(auc = unique(auc)), by = model][, label := sprintf("%s (AUC=%.3f)", model, auc)]
rocs <- merge(rocs, auc_label[, .(model, label)], by = "model")

p_roc <- ggplot(rocs, aes(fpr, tpr, color = label)) +
  geom_line(linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  labs(title = "ROC — CUS vs Expression",
       x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = c(0.65, 0.25))
ggsave(file.path(PLOT_DIR, "roc_compare.pdf"), p_roc, width = 6, height = 6)
ggsave(file.path(PLOT_DIR, "roc_compare.png"), p_roc, width = 6, height = 6, dpi = 150)
cat(sprintf("[fig] saved %s\n", file.path(PLOT_DIR, "roc_compare.pdf")))

cat("\n[done]\n")
