#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# cus_utils.R — 函数工具集（从 02 抽离）
#   - annotateGenes_local(): 用 AllGeneSet 给基因加染色体坐标
#   - CUS_MCMC():          panCTC 原版 MCMC 滑窗段检验
#   - Count2CUS_local():   主流程，参数化 win.size
# ============================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(dlm)
  library(MCMCpack)
  library(parallel)
})

load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda", envir = .GlobalEnv)

annotateGenes_local <- function(mat, all_gene = AllGeneSet) {
  df <- as.data.frame(all_gene)
  shared <- intersect(df$hgnc_symbol, rownames(mat))
  df <- df[df$hgnc_symbol %in% shared, , drop = FALSE]
  df <- df[!duplicated(df$hgnc_symbol), , drop = FALSE]
  sub_mat <- mat[df$hgnc_symbol, , drop = FALSE]
  out <- cbind(df, as.matrix(sub_mat))
  rownames(out) <- NULL
  out
}

CUS_MCMC <- function(fttmat, bins = 10, mc = 500) {
  norm.mat.sm <- fttmat
  for (m in 1:ncol(norm.mat.sm)) {
    rg <- range(norm.mat.sm[, m])
    norm.mat.sm[, m] <- 0.01 * (norm.mat.sm[, m] - rg[1]) / (rg[2] - rg[1] + 1e-12)
  }
  n <- nrow(norm.mat.sm)
  breks <- c(seq(1, as.integer(n / bins - 1) * bins, bins), n)
  CON <- matrix(0, nrow = length(breks) - 1, ncol = ncol(norm.mat.sm))
  for (c in seq_len(ncol(norm.mat.sm))) {
    qu1 <- summary(norm.mat.sm[, c])[2]
    qu1_seq <- rep(qu1, bins)
    a2 <- mean(qu1_seq)
    set.seed(20221010)
    posterior2 <- MCpoissongamma(qu1_seq, a2, 1, mc = mc)
    for (i in 1:(length(breks) - 1)) {
      cell <- norm.mat.sm[breks[i]:breks[i + 1], c]
      a1 <- max(mean(cell), mean(qu1_seq))
      set.seed(20221010)
      posterior1 <- MCpoissongamma(cell, a1, 1, mc = mc)
      tg <- t.test(posterior1, posterior2, alternative = "g")
      CON[i, c] <- round(-log10(tg$p.value), 2)
    }
  }
  colnames(CON) <- colnames(norm.mat.sm)
  CON
}

Count2CUS_local <- function(rawmat, all_gene = AllGeneSet, win.size = 10,
                            ngene.chr = 5, LOW.DR = 0.01, UP.DR = 0.1,
                            n_cores = NULL, mc_draws = 500) {
  t0 <- Sys.time()
  set.seed(1234)
  cat(sprintf("\n>>> Count2CUS_local: input %d genes x %d cells, win=%d\n",
              nrow(rawmat), ncol(rawmat), win.size))

  genes_per_cell <- Matrix::colSums(rawmat > 0)
  keep_c <- genes_per_cell >= 200
  if (sum(!keep_c) > 0) rawmat <- rawmat[, keep_c, drop = FALSE]
  der <- Matrix::rowSums(rawmat > 0) / ncol(rawmat)
  rawmat <- rawmat[der > LOW.DR, , drop = FALSE]
  cat(sprintf("  after step1 filter: %d genes x %d cells\n", nrow(rawmat), ncol(rawmat)))

  anno.mat <- annotateGenes_local(as.matrix(rawmat), all_gene = all_gene)
  anno.mat <- anno.mat[order(as.numeric(anno.mat$abspos)), ]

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
  if (length(ToRemov) > 0) anno.mat <- anno.mat[, !(colnames(anno.mat) %in% ToRemov)]
  cat(sprintf("  after LOW.DR step: %d cells\n", ncol(anno.mat) - 7))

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

  norm.mat <- log(sqrt(rawmat3) + sqrt(rawmat3 + 1))
  norm.mat <- apply(norm.mat, 2, function(x) x - mean(x))

  if (is.null(n_cores)) n_cores <- max(1L, parallel::detectCores() - 4)
  cat(sprintf("  using %d cores\n", n_cores))
  dlm_sm <- function(c) {
    model <- dlm::dlmModPoly(order = 1, dV = 0.16, dW = 0.001)
    x <- dlm::dlmSmooth(norm.mat[, c], model)$s
    x <- x[2:length(x)]
    x - mean(x)
  }
  smooth_list <- parallel::mclapply(seq_len(ncol(norm.mat)), dlm_sm, mc.cores = n_cores)
  norm.mat.smooth <- do.call(cbind, smooth_list)
  colnames(norm.mat.smooth) <- colnames(norm.mat)
  rownames(norm.mat.smooth) <- rownames(norm.mat)

  DR2 <- apply(rawmat3, 1, function(x) sum(x > 0)) / ncol(rawmat3)
  anno.mat2 <- anno.mat[DR2 >= UP.DR, ]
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
  if (length(ToRemov3) > 0)
    norm.mat.smooth <- norm.mat.smooth[, !(colnames(norm.mat.smooth) %in% ToRemov3)]
  cat(sprintf("  after UP.DR step: %d cells; running MCMC ...\n", ncol(norm.mat.smooth)))

  run_batch <- function(idx) CUS_MCMC(norm.mat.smooth[, idx, drop = FALSE], bins = win.size, mc = mc_draws)
  batches <- split(seq_len(ncol(norm.mat.smooth)),
                   cut(seq_len(ncol(norm.mat.smooth)), n_cores, labels = FALSE))
  t_mc0 <- Sys.time()
  CUS_parts <- parallel::mclapply(batches, run_batch, mc.cores = n_cores)
  CUS <- do.call(cbind, CUS_parts)
  rownames(CUS) <- paste0("breaks", 1:nrow(CUS))
  CUS <- CUS[, colnames(norm.mat.smooth), drop = FALSE]
  cat(sprintf("  MCMC done in %.1f min; total %.1f min\n",
              as.numeric(difftime(Sys.time(), t_mc0, units = "mins")),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  CUS
}
