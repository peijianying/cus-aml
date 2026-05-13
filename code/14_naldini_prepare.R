#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 14_naldini_prepare.R
# 准备 Naldini cohort 子集 for CUS 计算
#   每 sample 350 cells (按 malig/normal 比例分配，但保 normal 占 ≥30%)
#   合并所有 75 samples
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DATA <- "/home/shpc_100809/paper/imeta/data/GSE235063"
OUT  <- "/home/shpc_100809/paper/imeta/data/naldini"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

ALL_META <- readRDS(file.path(OUT, "full_cell_metadata.rds"))
setDT(ALL_META)

# 子采样: 每 sample 350，按 label 比例分配
set.seed(20260513)
sample_cells <- function(dt, n_max = 350) {
  if (nrow(dt) <= n_max) return(dt)
  malig <- dt[Malignant == "Malignant"]
  normal <- dt[Malignant == "Normal"]
  # 至少 30% normal，但不超过 normal 总数
  n_norm  <- min(nrow(normal), max(round(n_max * 0.3), round(n_max * nrow(normal) / nrow(dt))))
  n_malig <- min(nrow(malig), n_max - n_norm)
  rbindlist(list(
    malig[sample(.N, n_malig)],
    normal[sample(.N, n_norm)]
  ))
}
selected <- ALL_META[, sample_cells(.SD, 350), by = source_file]
cat(sprintf("[subset] selected = %d cells from %d samples\n", nrow(selected), uniqueN(selected$source_file)))
cat("\n[per timepoint]\n")
print(selected[, .N, by = .(Patient_Sample, Malignant)])

# 加载每个 sample 的稀疏矩阵, 只保留选中的 cells
load_mtx <- function(sf) {
  prefix <- file.path(DATA, paste0(sf, "_processed"))
  bc <- fread(paste0(prefix, "_barcodes.tsv.gz"), header = FALSE)$V1
  ge <- fread(paste0(prefix, "_genes.tsv.gz"), header = FALSE)
  mat <- Matrix::readMM(paste0(prefix, "_matrix.mtx.gz"))
  # 大多数 mtx 是 genes × cells (10X 风格), 验证维度
  if (length(bc) == ncol(mat)) {
    rownames(mat) <- if (ncol(ge) >= 2) ge$V2 else ge$V1
    colnames(mat) <- bc
  } else if (length(bc) == nrow(mat)) {
    mat <- t(mat)
    rownames(mat) <- if (ncol(ge) >= 2) ge$V2 else ge$V1
    colnames(mat) <- bc
  } else stop("dim mismatch in ", sf)
  mat
}

# 收集 union 基因
cat("\n[loading matrices]\n")
mat_list <- list()
selected_per_sample <- split(selected, selected$source_file)
for (sf in names(selected_per_sample)) {
  m <- load_mtx(sf)
  cells_keep <- intersect(colnames(m), selected_per_sample[[sf]]$Cell_Barcode)
  if (length(cells_keep) == 0) {
    cat(sprintf("  [warn] %s: no overlap; skipping\n", sf)); next
  }
  m_sub <- m[, cells_keep, drop = FALSE]
  # rename cells with sample prefix to avoid duplicate barcodes
  colnames(m_sub) <- paste0(sf, "_", cells_keep)
  mat_list[[sf]] <- m_sub
  if (length(mat_list) %% 10 == 0) cat(sprintf("  loaded %d / %d\n", length(mat_list), length(selected_per_sample)))
}

all_genes <- Reduce(union, lapply(mat_list, rownames))
cat(sprintf("\n[merge] union genes = %d\n", length(all_genes)))
align_mat <- function(m) {
  out <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(m), sparse = TRUE,
                        dimnames = list(all_genes, colnames(m)))
  out[rownames(m), ] <- m; out
}
mat_all <- do.call(cbind, lapply(mat_list, align_mat))
cat(sprintf("[merge] full matrix: %d genes x %d cells\n", nrow(mat_all), ncol(mat_all)))

# 同步 meta（用 prefix 后的 barcode 作主键）
selected[, full_cell := paste0(source_file, "_", Cell_Barcode)]
meta_aligned <- selected[match(colnames(mat_all), full_cell)]
stopifnot(identical(colnames(mat_all), meta_aligned$full_cell))

saveRDS(mat_all, file.path(OUT, "expr_matrix.rds"))
saveRDS(meta_aligned, file.path(OUT, "meta.rds"))
cat(sprintf("\n[done] saved expr_matrix and meta (%d cells)\n", ncol(mat_all)))
