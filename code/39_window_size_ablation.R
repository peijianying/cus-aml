#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 39_window_size_ablation.R
# Recompute CUS with win.size in {5, 20, 50} on Naldini Dx 8309 cells
# Then run patient-CV XGBoost with same fold seed as E12 to compare AUC
# Baseline (win=10, AUC 0.9676) is taken from E12 results without recomputation.
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(xgboost)
})
source("/home/shpc_100809/paper/imeta/code/cus_utils.R")

ROOT  <- "/home/shpc_100809/paper/imeta"
ABL   <- file.path(ROOT, "result/naldini/winsize")
dir.create(ABL, recursive = TRUE, showWarnings = FALSE)

cat("=== Loading inputs ===\n")
expr <- readRDS(file.path(ROOT, "data/naldini/expr_matrix.rds"))
meta <- readRDS(file.path(ROOT, "result/naldini/cus_meta.rds"))
setDT(meta)
dx <- meta[Patient_Sample == "Diagnosis"]
present <- intersect(dx$full_cell, colnames(expr))
expr_dx <- expr[, present, drop=FALSE]
dx <- dx[full_cell %in% present]
setkey(dx, full_cell)
dx <- dx[colnames(expr_dx)]
cat("[in] expr_dx", nrow(expr_dx), "x", ncol(expr_dx), "  meta rows:", nrow(dx), "\n")

# patient-fold (与 E12 一致：sklearn GroupKFold 不能直接复刻，用相同 seed 做 5 折随机分组)
# 注意：E12 用 sklearn.GroupKFold 的非随机分割。这里我们用相同 seed
# 做 patient 级 5 折，保证 win-ablation 内部 4 个 win 之间一致即可（baseline win=10
# 用 E12 已存的 AUC 0.9676 对照参考；ablation 内三 win 互比是主要目的）。
set.seed(20260516)
patients <- unique(dx$Patient_ID)
pt_fold <- setNames(sample(rep(1:5, length.out=length(patients))), patients)
folds <- pt_fold[as.character(dx$Patient_ID)]
y <- as.integer(dx$Malignant == "Malignant")
cat("[fold] sizes:", table(folds), "  malig =", sum(y), "/", length(y), "\n")

cv_xgb <- function(X, y, folds, ndim_top = 300) {
  preds <- rep(NA_real_, length(y))
  for (f in 1:5) {
    tr <- which(folds != f); te <- which(folds == f)
    Xtr <- X[, tr, drop=FALSE]; Xte <- X[, te, drop=FALSE]
    ytr <- y[tr]; yte <- y[te]
    # fold-internal Welch t top-K
    i1 <- which(ytr==1); i0 <- which(ytr==0)
    m1 <- rowMeans(Xtr[, i1, drop=FALSE]); m0 <- rowMeans(Xtr[, i0, drop=FALSE])
    v1 <- apply(Xtr[, i1, drop=FALSE], 1, var)
    v0 <- apply(Xtr[, i0, drop=FALSE], 1, var)
    n1 <- length(i1); n0 <- length(i0)
    tstat <- (m1 - m0) / sqrt(v1/n1 + v0/n0 + 1e-12)
    K <- min(ndim_top, nrow(Xtr))
    top <- order(abs(tstat), decreasing=TRUE)[1:K]
    Xtr_t <- t(Xtr[top, , drop=FALSE])  # cells x K
    Xte_t <- t(Xte[top, , drop=FALSE])
    dtr <- xgb.DMatrix(Xtr_t, label=ytr)
    dte <- xgb.DMatrix(Xte_t)
    bst <- xgb.train(list(max_depth=6, eta=0.1, subsample=0.8, colsample_bytree=0.8,
                          objective="binary:logistic", eval_metric="auc",
                          verbosity=0, nthread=20, tree_method="hist"),
                     dtr, nrounds=200)
    preds[te] <- predict(bst, dte)
  }
  preds
}

auc_calc <- function(y, p) {
  df <- data.frame(y=y, p=p)
  pos <- df$p[df$y==1]; neg <- df$p[df$y==0]
  if (length(pos)==0 || length(neg)==0) return(NA_real_)
  # Mann-Whitney form
  r <- rank(c(pos, neg))
  n1 <- length(pos); n0 <- length(neg)
  U <- sum(r[1:n1]) - n1*(n1+1)/2
  U / (n1 * n0)
}

# Run 3 window sizes
results <- list()
for (W in c(5, 20, 50)) {
  cat(sprintf("\n=== Computing CUS with win.size = %d ===\n", W))
  t0 <- Sys.time()
  CUS_w <- Count2CUS_local(expr_dx, win.size = W,
                           n_cores = 32, mc_draws = 500)
  cat(sprintf("  CUS dim: %d x %d (%.1f min)\n",
              nrow(CUS_w), ncol(CUS_w),
              as.numeric(difftime(Sys.time(), t0, units="mins"))))
  saveRDS(CUS_w, file.path(ABL, sprintf("cus_win%d.rds", W)))

  # 对齐到 dx
  shared <- intersect(colnames(CUS_w), dx$full_cell)
  CUS_w2 <- CUS_w[, shared, drop=FALSE]
  meta_w <- dx[full_cell %in% shared]
  setkey(meta_w, full_cell)
  meta_w <- meta_w[colnames(CUS_w2)]
  y_w <- as.integer(meta_w$Malignant == "Malignant")
  folds_w <- pt_fold[as.character(meta_w$Patient_ID)]

  cat("  → patient-CV XGBoost\n")
  preds <- cv_xgb(CUS_w2, y_w, folds_w, ndim_top = 300)
  auc <- auc_calc(y_w, preds)
  cat(sprintf("  win=%d  AUC = %.4f  (n=%d, breaks=%d)\n",
              W, auc, length(y_w), nrow(CUS_w2)))
  results[[as.character(W)]] <- list(
    win = W, n_breaks = nrow(CUS_w2), n_cells = length(y_w),
    auc = auc,
    elapsed_min = as.numeric(difftime(Sys.time(), t0, units="mins"))
  )
  fwrite(data.table(full_cell = colnames(CUS_w2), y = y_w, pred = preds,
                    fold = folds_w),
         file.path(ABL, sprintf("preds_win%d.csv", W)))
}

# Summary
df_sum <- rbindlist(lapply(results, as.data.table), fill=TRUE)
# baseline (win=10) AUC 来自 E12，作为参考行加进表
df_sum <- rbind(df_sum,
                data.table(win=10, n_breaks=3356, n_cells=8309, auc=0.9676,
                           elapsed_min=NA_real_),
                fill=TRUE)
setorder(df_sum, win)
fwrite(df_sum, file.path(ABL, "winsize_ablation_summary.csv"))
cat("\n=== SUMMARY ===\n")
print(df_sum)
cat(sprintf("\n[done] %s\n", Sys.time()))
