#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 19_cnv_orthogonal.R — Phase 1 / E3
# Known_CNVs 作为 Malignant 标签的正交验证 + 染色体富集 sanity check
#   - Naldini 提供的 Known_CNVs ∈ {None, monosomy7, trisomy8, trisomy21,
#     CBL_del, Unknown} 是基于 SNV/CNV 推断的"独立金标准"
#   - 4 个 CNV 类别独立做 binary classifier (CNV-positive vs None-with-Normal-label)
#   - 关键 sanity check：每 CNV 的 top differential breaks 是否在对应染色体上富集
#     (trisomy8 → chr8 应富集，monosomy7 → chr7，trisomy21 → chr21, CBL_del → chr11p)
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(Matrix)
  library(xgboost); library(pROC); library(ggplot2); library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/naldini"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# 全部 metadata 不需要 — cus_meta.rds 已含 Known_CNVs
CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)
stopifnot(identical(colnames(CUS), META$full_cell))

cat(sprintf("[in] CUS %d x %d, meta columns including Known_CNVs: %s\n",
            nrow(CUS), ncol(CUS), "Known_CNVs" %in% colnames(META)))

# 加载 AllGeneSet 做 break 染色体映射
load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda")
AllGeneSet_s <- AllGeneSet[order(as.numeric(AllGeneSet$abspos)), ]
n_genes <- nrow(AllGeneSet_s)
win.size <- 10
breks_idx <- c(seq(1, as.integer(n_genes / win.size - 1) * win.size, win.size), n_genes)
break_chrom <- function(i) AllGeneSet_s$chromosome_name[breks_idx[i]]
all_chr <- sapply(seq_len(nrow(CUS)), break_chrom)
chr_summary <- table(all_chr)
cat("\n[breaks per chromosome]\n"); print(chr_summary)

# 把 Known_CNVs 加进 META（已存在，直接用）
cat("\n[Known_CNVs in CUS-aligned subset]\n")
print(META[, .N, by = Known_CNVs])

# diff_t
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

# patient-level 3-fold CV
run_cv_pt <- function(X, y, pts, topK = 300) {
  pt_uniq <- unique(pts)
  if (length(pt_uniq) < 3) return(NULL)
  set.seed(20260513)
  pt_fold <- setNames(sample(rep(1:3, length.out = length(pt_uniq))), pt_uniq)
  folds <- pt_fold[as.character(pts)]
  preds <- rep(NA_real_, length(y))
  for (f in 1:3) {
    tr <- which(folds != f); te <- which(folds == f)
    if (length(unique(y[tr])) < 2 || length(unique(y[te])) < 2) next
    dd <- diff_t(X[, tr], y[tr])
    if (is.null(dd)) next
    dd[, abs_d := abs(cohens_d)]
    feat <- dd[order(padj, -abs_d)][1:min(topK, nrow(dd)), feat]
    bst <- xgb.train(
      params = list(objective = "binary:logistic", eval_metric = "auc",
                    max_depth = 6, eta = 0.1, nthread = 8,
                    subsample = 0.8, colsample_bytree = 0.8),
      data = xgb.DMatrix(t(X[feat, tr]), label = y[tr]),
      nrounds = 200, verbose = 0
    )
    preds[te] <- predict(bst, xgb.DMatrix(t(X[feat, te])))
  }
  valid <- !is.na(preds)
  if (sum(valid) < 10) return(NULL)
  r <- pROC::roc(y[valid], preds[valid], quiet = TRUE, direction = "<")
  list(AUC = as.numeric(pROC::auc(r)), n_valid = sum(valid))
}

# 染色体富集检验：top breaks 在指定染色体上富集
# 用 hypergeometric test: 全部 3356 breaks 中 chr X 占 m，top-K 中 chr X 占 k
chrom_enrich <- function(top_breaks, target_chr, all_chr_vec) {
  K <- length(top_breaks)
  N <- length(all_chr_vec)
  m <- sum(all_chr_vec == target_chr)
  top_chr <- all_chr_vec[as.integer(sub("breaks", "", top_breaks))]
  k <- sum(top_chr == target_chr, na.rm = TRUE)
  # P(X >= k) under hypergeometric(N, m, K)
  p <- phyper(k - 1, m, N - m, K, lower.tail = FALSE)
  list(K = K, k_observed = k, k_expected = K * m / N,
       OR = (k / K) / (m / N), p = p)
}

# 4 个 CNV 类别 — 用 chr 字符串映射
cnv_targets <- list(
  trisomy8  = list(target_chr = "8",  expect_dir = "+"),  # 增益 → CUS up
  monosomy7 = list(target_chr = "7",  expect_dir = "-"),  # 缺失 → CUS down
  trisomy21 = list(target_chr = "21", expect_dir = "+"),
  CBL_del   = list(target_chr = "11", expect_dir = "-")   # CBL 在 11q23
)

# 对每个 CNV: 正类 = 该 CNV positive cells, 负类 = None 类的 normal cells
results_cv <- list(); enrich_dt <- list(); top_break_list <- list()

for (cnv in names(cnv_targets)) {
  pos_cells <- META[Known_CNVs == cnv, full_cell]
  neg_cells <- META[Known_CNVs == "None" & Malignant == "Normal", full_cell]
  cat(sprintf("\n== %s: %d positive, %d negative cells ==\n", cnv, length(pos_cells), length(neg_cells)))
  if (length(pos_cells) < 30 || length(neg_cells) < 30) {
    cat("  skip (n<30)\n"); next
  }
  # 抽样负类与正类等比（保留全部正类，正类:负类 = 1:1 cap 1500）
  set.seed(20260513)
  n_pos <- min(length(pos_cells), 1500)
  n_neg <- min(length(neg_cells), n_pos)
  sub_pos <- sample(pos_cells, n_pos)
  sub_neg <- sample(neg_cells, n_neg)
  cells <- c(sub_pos, sub_neg)
  Xs <- CUS[, cells]
  ys <- c(rep(1L, n_pos), rep(0L, n_neg))
  pts <- META[match(cells, full_cell), Patient_ID]

  cv <- run_cv_pt(Xs, ys, pts, topK = 300)
  if (is.null(cv)) { cat("  skip CV\n"); next }
  cat(sprintf("  CV AUC = %.4f (n=%d)\n", cv$AUC, cv$n_valid))

  # 全样本 diff，找 top breaks
  dd <- diff_t(Xs, ys)
  dd[, abs_d := abs(cohens_d)]
  dd_sorted <- dd[order(padj, -abs_d)]

  # 富集检验：top-100 breaks 在目标染色体的富集
  tgt <- cnv_targets[[cnv]]$target_chr
  top100 <- dd_sorted[1:100, feat]
  enr <- chrom_enrich(top100, tgt, all_chr)
  cat(sprintf("  chr%s enrichment in top-100: observed=%d expected=%.1f OR=%.2f p=%.3g\n",
              tgt, enr$k_observed, enr$k_expected, enr$OR, enr$p))

  results_cv[[cnv]] <- data.table(CNV = cnv, target_chr = tgt,
                                   AUC = cv$AUC, n_pos = n_pos, n_neg = n_neg)
  enrich_dt[[cnv]] <- data.table(CNV = cnv, target_chr = tgt,
                                  k_observed = enr$k_observed,
                                  k_expected = enr$k_expected,
                                  OR = enr$OR, hypergeo_p = enr$p)
  top_break_list[[cnv]] <- dd_sorted[1:30][, CNV := cnv][, target_chr := tgt][,
                                  break_chrom := all_chr[as.integer(sub("breaks", "", feat))]]
}

cv_summary <- rbindlist(results_cv)
fwrite(cv_summary, file.path(DIR, "cnv_orthogonal_cv.csv"))
cat("\n[CV summary]\n"); print(cv_summary)

enrich_summary <- rbindlist(enrich_dt)
fwrite(enrich_summary, file.path(DIR, "cnv_chrom_enrichment.csv"))
cat("\n[chromosome enrichment]\n"); print(enrich_summary)

top_all <- rbindlist(top_break_list)
fwrite(top_all, file.path(DIR, "cnv_top_breaks.csv"))

# 可视化
# (A) AUC bar
p1 <- ggplot(cv_summary, aes(reorder(CNV, AUC), AUC)) +
  geom_col(fill = "#4F86F7", width = 0.7) +
  geom_text(aes(label = sprintf("AUC=%.3f\nchr%s\nn=%d/%d", AUC, target_chr, n_pos, n_neg)),
            vjust = -0.2, size = 3) +
  coord_cartesian(ylim = c(0.5, 1.05)) +
  labs(title = "CUS 区分 CNV-positive vs Normal (patient-level CV)",
       x = NULL, y = "AUC") +
  theme_minimal(base_size = 12)

# (B) chromosome enrichment bar with OR
p2 <- ggplot(enrich_summary, aes(reorder(CNV, OR), OR)) +
  geom_col(fill = "#D7263D", width = 0.7) +
  geom_text(aes(label = sprintf("OR=%.2f\np=%.2g\n(%d/%.1f→chr%s)",
                                 OR, hypergeo_p, as.integer(k_observed), k_expected, target_chr)),
            vjust = -0.2, size = 3) +
  geom_hline(yintercept = 1, linetype = 2, color = "grey50") +
  labs(title = "Top-100 CUS breaks 在目标染色体的富集",
       x = NULL, y = "Odds ratio (>1 = enriched)") +
  theme_minimal(base_size = 12)

ggsave(file.path(FIG, "cnv_orthogonal.pdf"), p1 | p2, width = 12, height = 5)
ggsave(file.path(FIG, "cnv_orthogonal.png"), p1 | p2, width = 12, height = 5, dpi = 150)

# (C) 染色体分布详细图：每个 CNV 的 top-100 breaks 在所有染色体的分布
all_chrs_breaks <- data.table(break_id = paste0("breaks", 1:length(all_chr)),
                               chrom = all_chr)
plot_chrom_dist <- function(cnv, top_breaks_df) {
  top <- top_breaks_df[CNV == cnv]
  bg <- all_chrs_breaks
  bg_dist <- bg[, .(N = .N), by = chrom][, type := "Background"]
  top_dist <- top[, .(N = .N), by = break_chrom][, chrom := break_chrom][, type := "Top-30"]
  bind <- rbind(bg_dist[, .(chrom, N, type)], top_dist[, .(chrom, N, type)])
  bind[, prop := N / sum(N), by = type]
  bind[, chrom := factor(chrom, levels = c(as.character(1:22), "X","Y","MT"))]

  ggplot(bind, aes(chrom, prop, fill = type)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = c(Background = "grey70", `Top-30` = "#D7263D")) +
    labs(title = sprintf("%s — chromosome distribution of top-30 breaks",
                          cnv),
         x = "Chromosome", y = "Proportion of breaks") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "top")
}

plots <- lapply(names(cnv_targets), function(c) plot_chrom_dist(c, top_all))
ggsave(file.path(FIG, "cnv_chrom_distribution.pdf"),
       (plots[[1]] | plots[[2]]) / (plots[[3]] | plots[[4]]),
       width = 14, height = 8)
ggsave(file.path(FIG, "cnv_chrom_distribution.png"),
       (plots[[1]] | plots[[2]]) / (plots[[3]] | plots[[4]]),
       width = 14, height = 8, dpi = 150)

saveRDS(list(cv = cv_summary, enrich = enrich_summary, top_breaks = top_all),
        file.path(DIR, "cnv_orthogonal_results.rds"))
cat("\n[done]\n")
