#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 02_compute_cus.R
# 计算 CUS 矩阵（忠实复刻 panCTC Count2CUS.R 的算法）
#   - 输入: 01 脚本产生的 expr_matrix.rds + meta.rds
#   - 输出: result/cus_matrix.rds + result/cus_meta.rds
#
# 关键改造：
#   panCTC 原脚本依赖 copykat::annotateGenes.hg20 给基因加染色体坐标；
#   该包需要 igraph 等一长串重依赖，而 AllGeneSet.rda 已含 33575 个基因
#   的 hgnc_symbol + 染色体坐标。这里直接用 AllGeneSet 做注释。
# ============================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(dlm)
  library(MCMCpack)
  library(parallel)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(purrr)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

`%not_in%` <- purrr::negate(`%in%`)

# --------- 载入 panCTC 作者提供的基因坐标 ----------
load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda")

cat(sprintf("[info] AllGeneSet: %d genes\n", nrow(AllGeneSet)))

# 替代 copykat::annotateGenes.hg20
# 输入 rawmat (基因 x 细胞，行名是 SYMBOL)，返回一个列有 abspos/chromosome_name/...的 data.frame，后面 8: 是细胞
annotateGenes_local <- function(mat, all_gene = AllGeneSet) {
  df <- as.data.frame(all_gene)  # cols: abspos chromosome_name start_position end_position ensembl_gene_id hgnc_symbol band
  # 要求输出 head 7 列 + 若干细胞列 (总列数 - 7 = 细胞数)
  # 取基因交集
  shared <- intersect(df$hgnc_symbol, rownames(mat))
  df <- df[df$hgnc_symbol %in% shared, , drop = FALSE]
  # 去重基因 (一些 symbol 可能重复)
  df <- df[!duplicated(df$hgnc_symbol), , drop = FALSE]
  # 对齐矩阵
  sub_mat <- mat[df$hgnc_symbol, , drop = FALSE]
  out <- cbind(df, as.matrix(sub_mat))
  rownames(out) <- NULL
  out
}

# ------------------ 直接复制 panCTC 的 CUS.MCMC ----------------
CUS_MCMC <- function(fttmat, bins = 10, mc = 1000, verbose = TRUE) {
  norm.mat.sm <- fttmat
  # 每列归一到 [0, 0.01]
  for (m in 1:ncol(norm.mat.sm)) {
    rg <- range(norm.mat.sm[, m])
    norm.mat.sm[, m] <- 0.01 * (norm.mat.sm[, m] - rg[1]) / (rg[2] - rg[1] + 1e-12)
  }
  n <- nrow(norm.mat.sm)
  breks <- c(seq(1, as.integer(n / bins - 1) * bins, bins), n)
  CON <- matrix(0, nrow = length(breks) - 1, ncol = ncol(norm.mat.sm))
  pb_step <- max(1L, floor(ncol(norm.mat.sm) / 20))

  for (c in seq_len(ncol(norm.mat.sm))) {
    qu1 <- summary(norm.mat.sm[, c])[2]  # 1st quartile = baseline
    qu1_seq <- rep(qu1, bins)
    a2 <- mean(qu1_seq)
    set.seed(20221010)
    posterior2 <- MCpoissongamma(qu1_seq, a2, 1, mc = mc)

    for (i in 1:(length(breks) - 1)) {
      cell <- norm.mat.sm[breks[i]:breks[i + 1], c]
      a1 <- max(mean(cell), mean(qu1_seq))
      set.seed(20221010)
      posterior1 <- MCpoissongamma(cell, a1, 1, mc = mc)
      t_test_g <- t.test(posterior1, posterior2, alternative = "g")
      CON[i, c] <- round(-log10(t_test_g$p.value), 2)
    }

    if (verbose && c %% pb_step == 0) {
      cat(sprintf("  [MCMC] cell %d / %d (%.1f%%)\n", c, ncol(norm.mat.sm), 100 * c / ncol(norm.mat.sm)))
    }
  }
  colnames(CON) <- colnames(norm.mat.sm)
  CON
}

# ------------------ Count2CUS 主函数（精简版） ------------------
Count2CUS_local <- function(rawmat, all_gene = AllGeneSet,
                             win.size = 10, ngene.chr = 5,
                             LOW.DR = 0.01, UP.DR = 0.1,
                             n_cores = NULL, mc_draws = 500) {
  t0 <- Sys.time()
  set.seed(1234)

  cat(sprintf(">>> step 1: filter cells/genes (input: %d x %d)\n", nrow(rawmat), ncol(rawmat)))
  # 过滤: 基因数过少的细胞
  genes_per_cell <- Matrix::colSums(rawmat > 0)
  keep_c <- genes_per_cell >= 200
  if (sum(!keep_c) > 0) {
    rawmat <- rawmat[, keep_c, drop = FALSE]
    cat(sprintf("  filtered %d cells with <200 genes; remaining %d\n", sum(!keep_c), ncol(rawmat)))
  }
  # 过滤低表达基因
  der <- Matrix::rowSums(rawmat > 0) / ncol(rawmat)
  rawmat <- rawmat[der > LOW.DR, , drop = FALSE]
  cat(sprintf("  genes passing >LOW.DR: %d\n", nrow(rawmat)))

  cat(">>> step 2: annotate gene coordinates (AllGeneSet)\n")
  anno.mat <- annotateGenes_local(as.matrix(rawmat), all_gene = all_gene)
  anno.mat <- anno.mat[order(as.numeric(anno.mat$abspos), decreasing = FALSE), ]
  cat(sprintf("  annotated %d genes; %d cells\n", nrow(anno.mat), ncol(anno.mat) - 7))

  # 二次过滤：每染色体至少 ngene.chr 个基因
  ToRemov <- NULL
  for (i in 8:ncol(anno.mat)) {
    cell <- cbind(anno.mat$chromosome_name, anno.mat[, i])
    cell <- cell[cell[, 2] != 0, , drop = FALSE]
    if (length(as.numeric(cell)) < 5) {
      ToRemov <- c(ToRemov, colnames(anno.mat)[i])
    } else if (length(rle(cell[, 1])$length) < length(unique(anno.mat$chromosome_name)) ||
               min(rle(cell[, 1])$length) < ngene.chr) {
      ToRemov <- c(ToRemov, colnames(anno.mat)[i])
    }
  }
  if (length(ToRemov) >= ncol(anno.mat) - 7) stop("all cells filtered out at step 2")
  if (length(ToRemov) > 0) {
    anno.mat <- anno.mat[, !(colnames(anno.mat) %in% ToRemov)]
    cat(sprintf("  filtered %d cells with <%d genes/chr; remaining %d\n", length(ToRemov), ngene.chr, ncol(anno.mat) - 7))
  }

  cat(">>> step 3: align to AllGeneSet (fill missing with 0)\n")
  anno.mat_M <- as.matrix(anno.mat[, 8:ncol(anno.mat), drop = FALSE])
  rownames(anno.mat_M) <- anno.mat$abspos
  shared_pos <- intersect(rownames(anno.mat_M), all_gene$abspos)
  anno.mat_M <- anno.mat_M[rownames(anno.mat_M) %in% shared_pos, , drop = FALSE]

  M0 <- matrix(0, nrow = nrow(all_gene), ncol = ncol(anno.mat_M),
               dimnames = list(all_gene$abspos, colnames(anno.mat_M)))
  M0[rownames(anno.mat_M), ] <- anno.mat_M
  anno.mat <- cbind(all_gene, M0)

  rawmat3 <- data.matrix(anno.mat[, 8:ncol(anno.mat)])
  rownames(rawmat3) <- anno.mat$hgnc_symbol

  # freeman-tukey 变换 + 去中心化
  norm.mat <- log(sqrt(rawmat3) + sqrt(rawmat3 + 1))
  norm.mat <- apply(norm.mat, 2, function(x) x - mean(x))
  cat(sprintf("  after alignment: %d genes x %d cells\n", nrow(norm.mat), ncol(norm.mat)))

  cat(">>> step 4: dlm smoothing along chromosome\n")
  dlm_sm <- function(c) {
    model <- dlm::dlmModPoly(order = 1, dV = 0.16, dW = 0.001)
    x <- dlm::dlmSmooth(norm.mat[, c], model)$s
    x <- x[2:length(x)]
    x - mean(x)
  }
  if (is.null(n_cores)) n_cores <- max(1L, parallel::detectCores() - 2)
  cat(sprintf("  using %d cores\n", n_cores))
  smooth_list <- parallel::mclapply(seq_len(ncol(norm.mat)), dlm_sm, mc.cores = n_cores)
  norm.mat.smooth <- do.call(cbind, smooth_list)
  colnames(norm.mat.smooth) <- colnames(norm.mat)
  rownames(norm.mat.smooth) <- rownames(norm.mat)

  # UP.DR 再次过滤
  DR2 <- apply(rawmat3, 1, function(x) sum(x > 0)) / ncol(rawmat3)
  anno.mat2 <- anno.mat[DR2 >= UP.DR, ]
  cat(sprintf("  %d genes passing >UP.DR\n", nrow(anno.mat2)))
  ToRemov3 <- NULL
  for (i in 8:ncol(anno.mat2)) {
    cell <- cbind(anno.mat2$chromosome_name, anno.mat2[, i])
    cell <- cell[cell[, 2] != 0, , drop = FALSE]
    if (length(as.numeric(cell)) < 5) {
      ToRemov3 <- c(ToRemov3, colnames(anno.mat2)[i])
    } else if (length(rle(cell[, 1])$length) < length(unique(anno.mat2$chromosome_name)) ||
               min(rle(cell[, 1])$length) < ngene.chr) {
      ToRemov3 <- c(ToRemov3, colnames(anno.mat2)[i])
    }
  }
  if (length(ToRemov3) > 0) {
    norm.mat.smooth <- norm.mat.smooth[, !(colnames(norm.mat.smooth) %in% ToRemov3)]
    cat(sprintf("  filtered %d cells at UP.DR step; remaining %d\n", length(ToRemov3), ncol(norm.mat.smooth)))
  }

  cat(">>> step 5: MCMC segmentation (this is the slow step)\n")
  # 为了并行：按细胞切分
  run_batch <- function(idx) {
    CUS_MCMC(norm.mat.smooth[, idx, drop = FALSE], bins = win.size, mc = mc_draws, verbose = FALSE)
  }
  batches <- split(seq_len(ncol(norm.mat.smooth)),
                   cut(seq_len(ncol(norm.mat.smooth)), n_cores, labels = FALSE))
  cat(sprintf("  splitting into %d parallel batches\n", length(batches)))
  t_mc0 <- Sys.time()
  CUS_parts <- parallel::mclapply(batches, run_batch, mc.cores = n_cores)
  CUS <- do.call(cbind, CUS_parts)
  rownames(CUS) <- paste0("breaks", 1:nrow(CUS))
  # 修正列顺序
  CUS <- CUS[, colnames(norm.mat.smooth), drop = FALSE]
  cat(sprintf("  MCMC done in %.1f min\n", as.numeric(difftime(Sys.time(), t_mc0, units = "mins"))))

  cat(sprintf(">>> total time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(CUS = CUS, cells_kept = colnames(CUS))
}

# =============== 运行 ===============
EXPR  <- readRDS("/home/shpc_100809/paper/imeta/data/subset/expr_matrix.rds")
META  <- readRDS("/home/shpc_100809/paper/imeta/data/subset/meta.rds")

# 子采样: 预实验用 ~2000 细胞平衡（保留原来均衡结构）
set.seed(20260512)
target_n <- 2000
library(data.table)
setDT(META)
frac <- target_n / nrow(META)
ids <- META[, .SD[sample(.N, max(1, ceiling(.N * frac)))], by = .(group, label)]$Cell
cat(sprintf("[subsample] using %d cells for CUS feasibility test\n", length(ids)))
EXPR_sub <- EXPR[, ids]
META_sub <- META[match(ids, META$Cell)]

OUT_DIR <- "/home/shpc_100809/paper/imeta/result"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

res <- Count2CUS_local(EXPR_sub, win.size = 10, mc_draws = 500, n_cores = max(1L, parallel::detectCores() - 4))

# 对齐 meta
META_final <- META_sub[match(colnames(res$CUS), META_sub$Cell)]

saveRDS(res$CUS,    file.path(OUT_DIR, "cus_matrix.rds"))
saveRDS(META_final, file.path(OUT_DIR, "cus_meta.rds"))
saveRDS(EXPR_sub[, colnames(res$CUS)], file.path(OUT_DIR, "expr_matched.rds"))

cat(sprintf("\n[done] CUS matrix: %d breaks x %d cells  =>  %s\n",
            nrow(res$CUS), ncol(res$CUS), file.path(OUT_DIR, "cus_matrix.rds")))
