#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 14b_naldini_prepare_drift.R — Phase 1 / E4 prep
# 重做 Naldini 子采样: 保留全部 Remission 期 malignant cells
#   - 原 14_naldini_prepare.R 每 sample 限 350 cells, 把 Remission malig
#     压到 1-3 个 → drift 假说无法评估
#   - 这版: Remission 期 malignant 全保留 (~178 个);
#           其它时间点 (Diagnosis/Relapse) 仍 350/sample
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DATA <- "/home/shpc_100809/paper/imeta/data/GSE235063"
OUT  <- "/home/shpc_100809/paper/imeta/data/naldini_drift"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

ALL_META <- readRDS("/home/shpc_100809/paper/imeta/data/naldini/full_cell_metadata.rds")
setDT(ALL_META)

# 子采样规则：
#   Remission + Malignant: 全保留
#   Remission + Normal:    最多 350 / sample
#   Diagnosis / Relapse: 同 14_naldini_prepare.R, 350 / sample, malig 优先
sample_cells <- function(dt, n_max = 350) {
  if (unique(dt$Patient_Sample)[1] == "Remission") {
    malig <- dt[Malignant == "Malignant"]
    normal <- dt[Malignant == "Normal"]
    n_norm <- min(nrow(normal), n_max)
    rbindlist(list(malig, normal[sample(.N, n_norm)]))
  } else {
    if (nrow(dt) <= n_max) return(dt)
    malig <- dt[Malignant == "Malignant"]
    normal <- dt[Malignant == "Normal"]
    n_norm  <- min(nrow(normal), max(round(n_max * 0.3), round(n_max * nrow(normal) / nrow(dt))))
    n_malig <- min(nrow(malig), n_max - n_norm)
    rbindlist(list(malig[sample(.N, n_malig)], normal[sample(.N, n_norm)]))
  }
}
selected <- ALL_META[, sample_cells(.SD, 350), by = source_file]
cat(sprintf("[subset] selected = %d cells from %d samples\n",
            nrow(selected), uniqueN(selected$source_file)))
cat("\n[per timepoint × label]\n")
print(selected[, .N, by = .(Patient_Sample, Malignant)][order(Patient_Sample, Malignant)])

# 加载矩阵
load_mtx <- function(sf) {
  prefix <- file.path(DATA, paste0(sf, "_processed"))
  bc <- fread(paste0(prefix, "_barcodes.tsv.gz"), header = FALSE)$V1
  ge <- fread(paste0(prefix, "_genes.tsv.gz"), header = FALSE)
  mat <- Matrix::readMM(paste0(prefix, "_matrix.mtx.gz"))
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

cat("\n[loading matrices]\n")
mat_list <- list()
selected_per_sample <- split(selected, selected$source_file)
for (sf in names(selected_per_sample)) {
  m <- load_mtx(sf)
  cells_keep <- intersect(colnames(m), selected_per_sample[[sf]]$Cell_Barcode)
  if (length(cells_keep) == 0) next
  m_sub <- m[, cells_keep, drop = FALSE]
  colnames(m_sub) <- paste0(sf, "_", cells_keep)
  mat_list[[sf]] <- m_sub
  if (length(mat_list) %% 10 == 0) cat(sprintf("  %d/%d\n", length(mat_list), length(selected_per_sample)))
}

all_genes <- Reduce(union, lapply(mat_list, rownames))
align_mat <- function(m) {
  out <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(m), sparse = TRUE,
                        dimnames = list(all_genes, colnames(m)))
  out[rownames(m), ] <- m; out
}
mat_all <- do.call(cbind, lapply(mat_list, align_mat))
selected[, full_cell := paste0(source_file, "_", Cell_Barcode)]
meta_aligned <- selected[match(colnames(mat_all), full_cell)]
stopifnot(identical(colnames(mat_all), meta_aligned$full_cell))

cat(sprintf("\n[merge] %d genes x %d cells\n", nrow(mat_all), ncol(mat_all)))
saveRDS(mat_all, file.path(OUT, "expr_matrix.rds"))
saveRDS(meta_aligned, file.path(OUT, "meta.rds"))
cat(sprintf("[done] saved to %s\n", OUT))
