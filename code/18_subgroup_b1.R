#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 18_subgroup_b1.R — Phase 1 / E2
# 按驱动突变亚组分解 B1 (AUC 0.967) 的分类能力
#   - 检验: AUC 是否依赖特定分子亚型
#   - 组内 <5 患者改 LOOCV, ≥5 做 3-fold patient-CV
#
# 输入: naldini CUS matrix + cus_meta
# 输出: subgroup AUC bar + per-subgroup top-break
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(Matrix)
  library(xgboost); library(pROC); library(ggplot2)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/naldini"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS  <- readRDS(file.path(DIR, "cus_matrix.rds"))
META <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META)

dx <- META[Patient_Sample == "Diagnosis"]
dx_cells <- dx$full_cell
X <- CUS[, dx_cells]
y <- as.integer(dx$Malignant == "Malignant")
pt <- dx$Patient_ID
subgroup <- dx$Subgroup
cat(sprintf("[in] Dx %d cells, subgroups:\n", length(y)))
print(table(subgroup, dx$Malignant))

# 5 个 Subgroup: RUNX, KMT2A, CBFB, FLT, Other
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

# 组内 patient-level CV
run_cv_sub <- function(X, y, pt_vec, topK = 300) {
  patients_in <- unique(pt_vec)
  n_pt <- length(patients_in)
  if (n_pt < 2) return(NULL)
  # <5 做 LOOCV, ≥5 做 3-fold
  nfold <- if (n_pt < 5) n_pt else 3
  set.seed(20260513)
  pt_fold <- setNames(sample(rep(1:nfold, length.out = n_pt)), patients_in)
  folds <- pt_fold[as.character(pt_vec)]

  preds <- rep(NA_real_, length(y))
  for (f in 1:nfold) {
    tr <- which(folds != f); te <- which(folds == f)
    if (length(te) == 0 || length(unique(y[tr])) < 2 || length(unique(y[te])) < 2) {
      # 若测试集单一标签则跳过（无法算 AUC）
      next
    }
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
  if (sum(valid) < 10 || length(unique(y[valid])) < 2) return(NULL)
  r <- pROC::roc(y[valid], preds[valid], quiet = TRUE, direction = "<")
  pc <- as.integer(preds >= 0.5)
  tp <- sum(pc[valid] == 1 & y[valid] == 1); fp <- sum(pc[valid] == 1 & y[valid] == 0)
  tn <- sum(pc[valid] == 0 & y[valid] == 0); fn <- sum(pc[valid] == 0 & y[valid] == 1)
  list(AUC = as.numeric(pROC::auc(r)),
       Sens = tp/(tp+fn), Spec = tn/(tn+fp), Acc = (tp+tn)/sum(valid),
       n_valid = sum(valid), nfold = nfold)
}

# 每个 Subgroup 独立跑
sg_list <- unique(subgroup)
sg_list <- sg_list[!is.na(sg_list)]
cat(sprintf("\n[subgroups to test]: %s\n", paste(sg_list, collapse=", ")))

results <- list()
for (sg in sg_list) {
  mask <- subgroup == sg
  Xs <- X[, mask]
  ys <- y[mask]; pts <- pt[mask]
  n_pt <- uniqueN(pts)
  cat(sprintf("\n== %s: %d cells, %d patients, %d malig/%d normal ==\n",
              sg, sum(mask), n_pt, sum(ys == 1), sum(ys == 0)))
  if (length(unique(ys)) < 2) { cat("  skip (single class)\n"); next }
  if (n_pt < 2) { cat("  skip (<2 patients)\n"); next }

  res <- run_cv_sub(Xs, ys, pts, topK = 300)
  if (is.null(res)) { cat("  skip (CV failed)\n"); next }

  # 组内 top breaks
  full_diff <- diff_t(Xs, ys)
  full_diff <- full_diff[order(padj, -abs(cohens_d))]
  full_diff[, Subgroup := sg]
  results[[sg]] <- list(AUC = res$AUC, Sens = res$Sens, Spec = res$Spec,
                        Acc = res$Acc, n_patients = n_pt,
                        n_cells = sum(mask), nfold = res$nfold,
                        top_breaks = head(full_diff, 30))
  cat(sprintf("  AUC=%.3f  Sens=%.3f  Spec=%.3f  Acc=%.3f  (fold=%d)\n",
              res$AUC, res$Sens, res$Spec, res$Acc, res$nfold))
}

summary_dt <- rbindlist(lapply(names(results), function(sg) {
  r <- results[[sg]]
  data.table(Subgroup = sg, n_cells = r$n_cells, n_patients = r$n_patients,
             nfold = r$nfold, AUC = r$AUC, Sens = r$Sens, Spec = r$Spec, Acc = r$Acc)
}))
fwrite(summary_dt, file.path(DIR, "subgroup_b1_summary.csv"))
cat("\n[subgroup B1 summary]\n"); print(summary_dt)

all_top <- rbindlist(lapply(results, `[[`, "top_breaks"))
fwrite(all_top, file.path(DIR, "subgroup_b1_top_breaks.csv"))

# 条形图
p <- ggplot(summary_dt, aes(reorder(Subgroup, AUC), AUC, fill = Subgroup)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("AUC=%.3f\nn_pt=%d  cells=%d", AUC, n_patients, n_cells)),
            vjust = -0.2, size = 3.2) +
  geom_hline(yintercept = 0.967, linetype = 2, color = "grey40") +
  annotate("text", x = 0.8, y = 0.975, label = "全队列 AUC 0.967", size = 3, color = "grey40") +
  coord_cartesian(ylim = c(0.4, 1.05)) +
  labs(title = "B1 分类能力按驱动突变亚组分解",
       x = NULL, y = "Patient-level CV AUC") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 15, hjust = 1))
ggsave(file.path(FIG, "subgroup_b1_auc.pdf"), p, width = 7.5, height = 5)
ggsave(file.path(FIG, "subgroup_b1_auc.png"), p, width = 7.5, height = 5, dpi = 150)

saveRDS(results, file.path(DIR, "subgroup_b1_results.rds"))
cat("\n[done]\n")
