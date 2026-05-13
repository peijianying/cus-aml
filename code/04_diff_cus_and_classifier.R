#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 04_diff_cus_and_classifier.R
# 目标：在 AML 内部（仅 malignant vs normal 同源细胞）做差异 CUS 分析，
# 找出真正区分恶性 myeloid 与正常 myeloid/immune 的 break 段，
# 用差异特征重训专用分类器，看特异性能否拉起来。
#
# 关键设计：
#   - 特征选择必须在 CV fold 内做！否则 AUC/Sens/Spec 会因信息泄露被高估
#   - 三个对照：全部 3356 breaks / top-K 差异 breaks / 随机 K breaks
#   - 评估指标：AUC、Sens、Spec、Acc；特别盯 Spec（Task B 的痛点）
#   - 差异方法：Wilcoxon 秩和 + BH 校正 + 效应量（组间 mean 差 / pooled sd）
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

CUS  <- readRDS(file.path(RES_DIR, "cus_matrix.rds"))   # breaks x cells
META <- readRDS(file.path(RES_DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$Cell))

# 仅 AML 患者样本（同源场景）
mask_aml <- META$group == "AML_D0"
CUS_aml  <- CUS[, mask_aml]
META_aml <- META[mask_aml]
yb_aml   <- as.integer(META_aml$label == "malignant")
cat(sprintf("[in] AML-only: %d breaks x %d cells (%d malig / %d norm)\n",
            nrow(CUS_aml), ncol(CUS_aml), sum(yb_aml == 1), sum(yb_aml == 0)))

# -------- 差异 CUS 函数（在任意训练子集上 run）--------
diff_cus <- function(X, y) {
  # X: breaks x cells, y: 0/1
  idx1 <- which(y == 1); idx0 <- which(y == 0)
  # vectorised wilcoxon via matrixTests? 我们自己写一个——用 t 检验快 + 辅以 rank-based 风味
  # 为速度在这里用 Welch t（3356 breaks x ~700 cells 做 Wilcoxon 也不慢，但 t 够用）
  m1 <- rowMeans(X[, idx1, drop = FALSE])
  m0 <- rowMeans(X[, idx0, drop = FALSE])
  v1 <- apply(X[, idx1, drop = FALSE], 1, var)
  v0 <- apply(X[, idx0, drop = FALSE], 1, var)
  n1 <- length(idx1); n0 <- length(idx0)
  se <- sqrt(v1 / n1 + v0 / n0)
  tstat <- (m1 - m0) / se
  # Welch-Satterthwaite df
  df <- (v1 / n1 + v0 / n0)^2 / ((v1 / n1)^2 / (n1 - 1) + (v0 / n0)^2 / (n0 - 1))
  p <- 2 * pt(-abs(tstat), df = df)
  # Cohen's d
  sd_pool <- sqrt((v1 * (n1 - 1) + v0 * (n0 - 1)) / (n1 + n0 - 2))
  d <- (m1 - m0) / sd_pool
  padj <- p.adjust(p, method = "BH")
  data.table(
    break_id = rownames(X),
    mean_malig = m1, mean_norm = m0,
    log2FC_like = m1 - m0,  # CUS 已经是 -log10(p)，差值就是尺度上的差异
    cohens_d = d,
    t = tstat, p = p, padj = padj
  )
}

# -------- CV w/ inner feature selection --------
run_cv_feat <- function(X, y, k = 5, method = c("all", "topK_diff", "randomK"),
                        topK = 300, name = "") {
  method <- match.arg(method)
  N <- ncol(X)
  folds <- sample(rep(1:k, length.out = N))
  preds <- rep(NA_real_, N)
  sel_records <- list()

  for (f in 1:k) {
    idx_tr <- which(folds != f)
    idx_te <- which(folds == f)
    if (method == "all") {
      feat <- rownames(X)
    } else if (method == "topK_diff") {
      d <- diff_cus(X[, idx_tr, drop = FALSE], y[idx_tr])
      d[, abs_d := abs(cohens_d)]
      feat <- d[order(padj, -abs_d)][1:topK, break_id]
      sel_records[[f]] <- d[break_id %in% feat][order(padj)]
    } else {
      feat <- sample(rownames(X), topK)
    }
    Xtr <- t(X[feat, idx_tr, drop = FALSE])
    Xte <- t(X[feat, idx_te, drop = FALSE])
    dtr <- xgb.DMatrix(Xtr, label = y[idx_tr])
    dte <- xgb.DMatrix(Xte, label = y[idx_te])
    bst <- xgb.train(
      params = list(objective = "binary:logistic", eval_metric = "auc",
                    max_depth = 6, eta = 0.1, nthread = 8,
                    subsample = 0.8, colsample_bytree = 0.8),
      data = dtr, nrounds = 200, verbose = 0
    )
    preds[idx_te] <- predict(bst, dte)
  }
  # 指标
  r <- pROC::roc(y, preds, quiet = TRUE)
  auc <- as.numeric(pROC::auc(r))
  pc <- as.integer(preds >= 0.5)
  tp <- sum(pc == 1 & y == 1); fp <- sum(pc == 1 & y == 0)
  tn <- sum(pc == 0 & y == 0); fn <- sum(pc == 0 & y == 1)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp); acc <- (tp + tn) / N
  cat(sprintf("[CV][%s] N=%d feat=%s  AUC=%.4f  Sens=%.4f  Spec=%.4f  Acc=%.4f\n",
              name, N, ifelse(method == "all", nrow(X), topK), auc, sens, spec, acc))
  list(name = name, method = method, topK = topK, N = N,
       auc = auc, sens = sens, spec = spec, acc = acc,
       y = y, preds = preds, sel_records = sel_records)
}

# -------- 全样本差异分析（用于最终展示/染色体定位，不用于 CV 分类） --------
cat("\n>>> global differential CUS (AML malignant vs AML normal)\n")
diff_global <- diff_cus(CUS_aml, yb_aml)
diff_global <- diff_global[order(padj, -abs(cohens_d))]
fwrite(diff_global, file.path(RES_DIR, "diff_cus_aml.csv"))
cat(sprintf("  breaks with padj<0.05: %d\n", sum(diff_global$padj < 0.05)))
cat(sprintf("  breaks with padj<0.01 & |d|>0.5: %d\n",
            sum(diff_global$padj < 0.01 & abs(diff_global$cohens_d) > 0.5)))

# -------- CV 三组对比 --------
cat("\n========== Task B: AML-internal, three feature-selection strategies ==========\n")
resAll  <- run_cv_feat(CUS_aml, yb_aml, method = "all",      name = "CUS all (3356)")
resTop  <- run_cv_feat(CUS_aml, yb_aml, method = "topK_diff", topK = 300, name = "CUS top300 diff")
resRand <- run_cv_feat(CUS_aml, yb_aml, method = "randomK",   topK = 300, name = "CUS random300")
# 再跑一个小 K (100) 看是否过紧
resTop100 <- run_cv_feat(CUS_aml, yb_aml, method = "topK_diff", topK = 100, name = "CUS top100 diff")
resTop600 <- run_cv_feat(CUS_aml, yb_aml, method = "topK_diff", topK = 600, name = "CUS top600 diff")

summary_dt <- rbindlist(lapply(list(resAll, resTop100, resTop, resTop600, resRand), function(r) {
  data.table(setting = r$name, feat_count = ifelse(r$method == "all", nrow(CUS_aml), r$topK),
             AUC = r$auc, Sens = r$sens, Spec = r$spec, Acc = r$acc)
}))
fwrite(summary_dt, file.path(RES_DIR, "cv_diffcus_summary.csv"))
cat("\n[summary]\n"); print(summary_dt)

# -------- 染色体定位：top 30 breaks --------
# breakN 是第 N 个滑窗（按 33575 基因排列），每窗 10 基因
# 我们把 breaks 映射回基因名
load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda")
AllGeneSet_s <- AllGeneSet[order(as.numeric(AllGeneSet$abspos)), ]
win_size <- 10
n_genes <- nrow(AllGeneSet_s)
# 复用 panCTC 逻辑: breks <- c(seq(1, as.integer(n/bins-1)*bins, bins), n)
breks <- c(seq(1, as.integer(n_genes / win_size - 1) * win_size, win_size), n_genes)
# break i 覆盖基因 [breks[i], breks[i+1]]
stopifnot(length(breks) - 1 == nrow(CUS_aml))  # 3356

annotate_break <- function(i) {
  g_idx <- breks[i]:breks[i + 1]
  g_sub <- AllGeneSet_s[g_idx, ]
  list(chrom = paste0("chr", g_sub$chromosome_name[1]),
       start_pos = min(g_sub$start_position),
       end_pos   = max(g_sub$end_position),
       gene_symbols = paste(g_sub$hgnc_symbol, collapse = ","))
}

diff_global[, idx := as.integer(sub("breaks", "", break_id))]
top30 <- diff_global[padj < 0.05][1:30]
top30[, c("chrom", "start_pos", "end_pos", "genes") := {
  res <- lapply(idx, annotate_break)
  list(
    sapply(res, `[[`, "chrom"),
    sapply(res, `[[`, "start_pos"),
    sapply(res, `[[`, "end_pos"),
    sapply(res, `[[`, "gene_symbols")
  )
}]
fwrite(top30, file.path(RES_DIR, "top30_diff_breaks_annotated.csv"))
cat("\n[top 10 differential breaks]\n")
print(top30[1:10, .(break_id, chrom, start_pos, end_pos, cohens_d, padj, genes)])

# -------- 可视化 --------
# 火山图
diff_global[, sig := fifelse(padj < 0.01 & abs(cohens_d) > 0.5, "sig", "ns")]
vol <- ggplot(diff_global, aes(cohens_d, -log10(padj + 1e-300), color = sig)) +
  geom_point(size = 0.6, alpha = 0.6) +
  scale_color_manual(values = c(sig = "#D7263D", ns = "grey70")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = 2, color = "grey40") +
  geom_hline(yintercept = -log10(0.01), linetype = 2, color = "grey40") +
  labs(title = "Differential CUS: AML malignant vs AML normal",
       x = "Cohen's d (malig - norm)",
       y = "-log10(adjusted p)", color = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(PLOT_DIR, "volcano_diff_cus.pdf"), vol, width = 6.5, height = 5)
ggsave(file.path(PLOT_DIR, "volcano_diff_cus.png"), vol, width = 6.5, height = 5, dpi = 150)

# 染色体分布 (sig breaks)
sig_breaks <- diff_global[padj < 0.01 & abs(cohens_d) > 0.5]
sig_breaks[, idx := as.integer(sub("breaks", "", break_id))]
sig_breaks[, chrom := sapply(idx, function(i) {
  paste0("chr", AllGeneSet_s$chromosome_name[breks[i]])
})]
chrom_order <- c(paste0("chr", 1:22), "chrX", "chrY", "chrMT")
sig_breaks[, chrom := factor(chrom, levels = chrom_order)]
chr_plot <- ggplot(sig_breaks[!is.na(chrom)], aes(chrom, fill = cohens_d > 0)) +
  geom_bar() +
  scale_fill_manual(values = c(`TRUE` = "#D7263D", `FALSE` = "#4F86F7"),
                    labels = c(`TRUE` = "up in malignant", `FALSE` = "down in malignant"),
                    name = NULL) +
  labs(title = "Significant differential CUS segments across chromosomes",
       x = NULL, y = "# sig breaks") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                                         legend.position = "top")
ggsave(file.path(PLOT_DIR, "chrom_distribution_sig_breaks.pdf"), chr_plot, width = 8, height = 4.5)
ggsave(file.path(PLOT_DIR, "chrom_distribution_sig_breaks.png"), chr_plot, width = 8, height = 4.5, dpi = 150)

# ROC 对比 (3 setting)
roc_df <- function(r, lab) {
  ro <- pROC::roc(r$y, r$preds, quiet = TRUE)
  data.table(fpr = 1 - ro$specificities, tpr = ro$sensitivities,
             label = sprintf("%s (AUC=%.3f)", lab, as.numeric(pROC::auc(ro))))
}
rocs <- rbindlist(list(
  roc_df(resAll,  "CUS all (3356)"),
  roc_df(resTop100, "CUS top100 diff"),
  roc_df(resTop,  "CUS top300 diff"),
  roc_df(resTop600, "CUS top600 diff"),
  roc_df(resRand, "CUS random300")
))
p_roc <- ggplot(rocs, aes(fpr, tpr, color = label)) +
  geom_line(linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  labs(title = "ROC: AML-only malignant vs normal (differential CUS strategies)",
       x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = c(0.65, 0.22))
ggsave(file.path(PLOT_DIR, "roc_diffcus_aml_only.pdf"), p_roc, width = 7, height = 6)
ggsave(file.path(PLOT_DIR, "roc_diffcus_aml_only.png"), p_roc, width = 7, height = 6, dpi = 150)

saveRDS(list(all = resAll, top100 = resTop100, top300 = resTop,
             top600 = resTop600, random = resRand),
        file.path(RES_DIR, "cv_diffcus_results.rds"))
cat("\n[done]\n")
