#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 05_cus_winsize_sweep.R
# 目标：验证"缩窗能放出关键单基因信号"假说
#   - 用同一个 1506 细胞子集（即 02 输出过滤后的细胞），分别跑 win=3,5,10 的 CUS
#   - 每个 CUS 做：
#       (a) Task B (AML 内同源) 5-fold CV w/ XGBoost
#       (b) PRTN3 / FBXW7 所在 break 的差异强度（Cohen's d、padj）
#   - 输出对比表
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(xgboost)
  library(pROC)
  library(ggplot2)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
source("/home/shpc_100809/paper/imeta/code/cus_utils.R")

set.seed(20260512)
RES_DIR  <- "/home/shpc_100809/paper/imeta/result"
PLOT_DIR <- file.path(RES_DIR, "figures")

# 取 02 已过滤后的 1506 细胞，对应表达矩阵（来自 expr_matched.rds）
EXPR <- readRDS(file.path(RES_DIR, "expr_matched.rds"))   # genes x 1506
META <- readRDS(file.path(RES_DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(EXPR), META$Cell))
cat(sprintf("[in] %d genes x %d cells\n", nrow(EXPR), ncol(EXPR)))

# AML mask（与 02/03 一致）
mask_aml <- META$group == "AML_D0"

# ---------- 跑 win=3 和 win=5 的 CUS ----------
cus_win <- list()
cus_win[["10"]] <- readRDS(file.path(RES_DIR, "cus_matrix.rds"))

for (w in c(3, 5)) {
  cache <- file.path(RES_DIR, sprintf("cus_matrix_win%d.rds", w))
  if (file.exists(cache)) {
    cat(sprintf("[cache] loading win=%d from %s\n", w, cache))
    cus_win[[as.character(w)]] <- readRDS(cache)
  } else {
    cat(sprintf("\n========== Computing CUS win=%d ==========\n", w))
    cus_win[[as.character(w)]] <- Count2CUS_local(EXPR, win.size = w,
                                                   n_cores = max(1L, parallel::detectCores() - 4),
                                                   mc_draws = 500)
    saveRDS(cus_win[[as.character(w)]], cache)
  }
}

for (w in names(cus_win)) {
  cat(sprintf("[shape] win=%s : %d breaks x %d cells\n",
              w, nrow(cus_win[[w]]), ncol(cus_win[[w]])))
}

# ---------- 工具函数 ----------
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
  data.table(break_id = rownames(X), cohens_d = d, p = p, padj = p.adjust(p, "BH"))
}

run_cv_5f <- function(X, y, method = "all", topK = 300, name = "") {
  N <- ncol(X)
  folds <- sample(rep(1:5, length.out = N))
  preds <- rep(NA_real_, N)
  for (f in 1:5) {
    tr <- which(folds != f); te <- which(folds == f)
    if (method == "all") {
      feat <- rownames(X)
    } else {
      d <- diff_t(X[, tr], y[tr])
      d[, abs_d := abs(cohens_d)]
      feat <- d[order(padj, -abs_d)][1:topK, break_id]
    }
    bst <- xgb.train(
      params = list(objective = "binary:logistic", eval_metric = "auc",
                    max_depth = 6, eta = 0.1, nthread = 8,
                    subsample = 0.8, colsample_bytree = 0.8),
      data = xgb.DMatrix(t(X[feat, tr]), label = y[tr]),
      nrounds = 200, verbose = 0
    )
    preds[te] <- predict(bst, xgb.DMatrix(t(X[feat, te])))
  }
  r <- pROC::roc(y, preds, quiet = TRUE)
  pc <- as.integer(preds >= 0.5)
  tp <- sum(pc == 1 & y == 1); fp <- sum(pc == 1 & y == 0)
  tn <- sum(pc == 0 & y == 0); fn <- sum(pc == 0 & y == 1)
  list(name = name,
       AUC = as.numeric(pROC::auc(r)),
       Sens = tp / (tp + fn), Spec = tn / (tn + fp),
       Acc = (tp + tn) / N, y = y, preds = preds)
}

# ---------- 评估每种 win ----------
load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda")
AllGeneSet_s <- AllGeneSet[order(as.numeric(AllGeneSet$abspos)), ]
n_genes <- nrow(AllGeneSet_s)

# 给定 win.size，breaks[i] 覆盖的基因索引
break_to_genes <- function(i, win.size, n = n_genes) {
  breks <- c(seq(1, as.integer(n / win.size - 1) * win.size, win.size), n)
  AllGeneSet_s$hgnc_symbol[breks[i]:breks[i + 1]]
}
# 给定基因名，找它落在哪个 break
gene_to_break <- function(gene, win.size, n = n_genes) {
  idx <- which(AllGeneSet_s$hgnc_symbol == gene)
  if (length(idx) == 0) return(NA_integer_)
  breks <- c(seq(1, as.integer(n / win.size - 1) * win.size, win.size), n)
  findInterval(idx[1], breks)
}

probe_genes <- c("PRTN3", "ELANE", "AZU1", "CFD", "FBXW7", "EDNRA", "MPO", "CD33", "HOXA9", "MEIS1")

summary_list <- list()
gene_diff_list <- list()

for (w in c("3", "5", "10")) {
  cat(sprintf("\n========== EVAL win=%s ==========\n", w))
  X <- cus_win[[w]]
  # 对齐细胞: 不同 win 因 UP.DR 过滤可能剔除略不同的细胞，取交集
  common <- intersect(colnames(X), META$Cell)
  X <- X[, common]
  meta_sub <- META[match(common, Cell)]
  amlmask <- meta_sub$group == "AML_D0"
  Xa <- X[, amlmask]
  ya <- as.integer(meta_sub$label[amlmask] == "malignant")
  cat(sprintf("  AML-only: %d breaks x %d cells (%d malig/%d norm)\n",
              nrow(Xa), ncol(Xa), sum(ya == 1), sum(ya == 0)))

  set.seed(20260512)
  rA <- run_cv_5f(Xa, ya, method = "all", name = sprintf("win%s all", w))
  set.seed(20260512)
  rT <- run_cv_5f(Xa, ya, method = "topK_diff", topK = 300, name = sprintf("win%s top300", w))
  cat(sprintf("  [CV][%s] AUC=%.4f Sens=%.4f Spec=%.4f Acc=%.4f\n",
              rA$name, rA$AUC, rA$Sens, rA$Spec, rA$Acc))
  cat(sprintf("  [CV][%s] AUC=%.4f Sens=%.4f Spec=%.4f Acc=%.4f\n",
              rT$name, rT$AUC, rT$Sens, rT$Spec, rT$Acc))
  summary_list[[w]] <- rbind(
    data.table(win = w, setting = "all", AUC = rA$AUC, Sens = rA$Sens, Spec = rA$Spec, Acc = rA$Acc),
    data.table(win = w, setting = "top300", AUC = rT$AUC, Sens = rT$Sens, Spec = rT$Spec, Acc = rT$Acc)
  )

  # 关键基因所在 break 的差异强度
  diff_all <- diff_t(Xa, ya)
  for (g in probe_genes) {
    bi <- gene_to_break(g, as.integer(w))
    if (is.na(bi) || bi > nrow(Xa)) next
    bid <- paste0("breaks", bi)
    rec <- diff_all[break_id == bid]
    if (nrow(rec) == 0) next
    win_genes <- break_to_genes(bi, as.integer(w))
    gene_diff_list[[length(gene_diff_list) + 1]] <- data.table(
      win = w, probe_gene = g, break_id = bid,
      win_size_genes = length(win_genes),
      cohens_d = rec$cohens_d, padj = rec$padj,
      neighbors = paste(setdiff(win_genes, g), collapse = ",")
    )
  }
}

summary_dt <- rbindlist(summary_list)
fwrite(summary_dt, file.path(RES_DIR, "cv_winsize_summary.csv"))
cat("\n[summary CV]\n"); print(summary_dt)

gene_dt <- rbindlist(gene_diff_list)
fwrite(gene_dt, file.path(RES_DIR, "key_genes_diff_by_winsize.csv"))
cat("\n[key gene differential strength across win]\n")
print(gene_dt[order(probe_gene, win)])

# ---------- 可视化 ----------
# Spec vs win 折线
plot_dt <- copy(summary_dt)
plot_dt[, win := factor(win, levels = c("3", "5", "10"))]
plot_dt[, setting := factor(setting, levels = c("all", "top300"))]

p1 <- ggplot(plot_dt, aes(win, Spec, color = setting, group = setting)) +
  geom_line(linewidth = 0.9) + geom_point(size = 3) +
  scale_color_manual(values = c(all = "#4F86F7", top300 = "#D7263D")) +
  labs(title = "Specificity vs CUS window size (AML-only Task B)",
       x = "Window size (genes per CUS break)", y = "Specificity") +
  theme_minimal(base_size = 12)

p2 <- ggplot(plot_dt, aes(win, AUC, color = setting, group = setting)) +
  geom_line(linewidth = 0.9) + geom_point(size = 3) +
  scale_color_manual(values = c(all = "#4F86F7", top300 = "#D7263D")) +
  labs(title = "AUC vs CUS window size", x = "Window size", y = "AUC") +
  theme_minimal(base_size = 12)

library(patchwork)
ggsave(file.path(PLOT_DIR, "winsize_sweep_perf.pdf"), (p1 | p2),
       width = 11, height = 4.5)
ggsave(file.path(PLOT_DIR, "winsize_sweep_perf.png"), (p1 | p2),
       width = 11, height = 4.5, dpi = 150)

# 关键基因 cohens_d vs win
gd2 <- copy(gene_dt)
gd2[, win := factor(win, levels = c("3", "5", "10"))]
p3 <- ggplot(gd2, aes(win, cohens_d, group = probe_gene, color = probe_gene)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.5) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  labs(title = "Key AML gene's CUS break effect size across window sizes",
       x = "Window size", y = "Cohen's d (malig - norm)", color = "Probe gene") +
  theme_minimal(base_size = 11)
ggsave(file.path(PLOT_DIR, "key_genes_winsize.pdf"), p3, width = 7.5, height = 5)
ggsave(file.path(PLOT_DIR, "key_genes_winsize.png"), p3, width = 7.5, height = 5, dpi = 150)

cat("\n[done]\n")
