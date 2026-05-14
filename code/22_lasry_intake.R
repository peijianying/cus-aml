#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 22_lasry_intake.R — Phase 3 / E6 Step 1
# Lasry 2023 (GSE185381) 数据 intake
#   - 63 个 10X 样本, 每样本 1 份 metadata + matrix + barcodes + features
#   - metadata 含 malignant / CNV_pos / ap_aml_age / inflammation_group / occupancy_score
#   - 子采样 + 对齐基因 + 存储
# 分成人/儿童子集，分别处理
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DATA <- "/home/shpc_100809/paper/imeta/data/GSE185381_extracted"
OUT  <- "/home/shpc_100809/paper/imeta/data/lasry"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

meta_files <- list.files(DATA, pattern="_metadata.csv.gz$", full.names=TRUE)
cat(sprintf("[in] %d metadata files\n", length(meta_files)))

# 1) 合并所有 metadata
all_meta <- rbindlist(lapply(meta_files, function(f) {
  x <- fread(f)
  sid <- sub(".*/(GSM[0-9]+_[^/]+?)_metadata.*", "\\1", f)
  x[, source_file := sid]
  x
}), fill=TRUE)
cat(sprintf("[merge] total cells = %d\n", nrow(all_meta)))
cat("\n[by age group × malignant]\n")
print(all_meta[, .N, by=.(ap_aml_age, malignant)])
cat("\n[by age × inflammation_group]\n")
print(all_meta[, .N, by=.(ap_aml_age, inflammation_group)])
cat("\n[samples (patient) per group]\n")
print(all_meta[, .(n_cells = .N, patients = uniqueN(samples)),
               by = ap_aml_age])

# 2) 子采样
# 目标: 每 source_file (library) 最多 400 cells, 保留 malig/normal 比例
sample_cells <- function(dt, n_max = 400) {
  if (nrow(dt) <= n_max) return(dt)
  malig <- dt[malignant == "malignant"]
  normal <- dt[malignant != "malignant"]
  n_m <- min(nrow(malig), ceiling(n_max * nrow(malig) / nrow(dt)))
  n_n <- min(nrow(normal), n_max - n_m)
  rbindlist(list(malig[sample(.N, n_m)], normal[sample(.N, n_n)]))
}
selected <- all_meta[, sample_cells(.SD, 400), by=source_file]
cat(sprintf("\n[subset] %d cells\n", nrow(selected)))
cat("\n[by age × malignant]\n")
print(selected[, .N, by=.(ap_aml_age, malignant)])

# 3) 加载矩阵
load_mtx <- function(sf) {
  prefix <- file.path(DATA, sf)
  bc <- fread(paste0(prefix, "_barcodes.tsv.gz"), header=FALSE)$V1
  # 去掉 -N 后缀以匹配 metadata
  bc_stripped <- sub("-[0-9]+$", "", bc)
  ge <- fread(paste0(prefix, "_features.tsv.gz"), header=FALSE)
  mat <- Matrix::readMM(paste0(prefix, "_matrix.mtx.gz"))
  # 确定方向：matrix 通常是 features x cells (10X 标准)
  if (length(bc) == ncol(mat) && nrow(ge) == nrow(mat)) {
    rownames(mat) <- ge$V2
    colnames(mat) <- bc_stripped
  } else if (length(bc) == nrow(mat) && nrow(ge) == ncol(mat)) {
    mat <- t(mat); rownames(mat) <- ge$V2; colnames(mat) <- bc_stripped
  } else stop("dim mismatch ", sf, ": mat=", nrow(mat), "x", ncol(mat), ", bc=", length(bc), ", ge=", nrow(ge))
  # 只留 Gene Expression
  gene_idx <- which(ge$V3 == "Gene Expression")
  mat <- mat[gene_idx, , drop=FALSE]
  # 处理 gene symbol 重复 - 取第一个
  if (anyDuplicated(rownames(mat)) > 0) {
    keep <- !duplicated(rownames(mat))
    mat <- mat[keep, , drop=FALSE]
  }
  mat
}

# Lasry 的 cell id 是 "sample:barcode" 格式, match 用 barcode 前缀
# 实际要看 selected$cell 到底是什么
cat("\n[example cell ids]\n")
print(head(selected$cell, 5))

# cell 形如 "2019-07-01-count-1:AAACCCAAGACTCTTG"
# barcode 从 ":" 之后
selected[, bc := sub(".*:", "", cell)]

cat("\n[loading matrices]\n")
mat_list <- list()
per_sf <- split(selected, selected$source_file)
for (sf in names(per_sf)) {
  m <- tryCatch(load_mtx(sf), error=function(e) { cat("  err", sf, ":", e$message, "\n"); NULL })
  if (is.null(m)) next
  wanted <- per_sf[[sf]]$bc
  cells_keep <- intersect(colnames(m), wanted)
  if (length(cells_keep) == 0) {
    cat(sprintf("  [warn] %s: no overlap (mat has %d, wanted %d)\n", sf, ncol(m), length(wanted)))
    next
  }
  m_sub <- m[, cells_keep, drop=FALSE]
  colnames(m_sub) <- paste0(sf, "_", cells_keep)
  mat_list[[sf]] <- m_sub
  if (length(mat_list) %% 10 == 0) cat(sprintf("  %d/%d\n", length(mat_list), length(per_sf)))
}

all_genes <- Reduce(union, lapply(mat_list, rownames))
cat(sprintf("\n[merge] union genes = %d\n", length(all_genes)))
align_mat <- function(m) {
  out <- Matrix::Matrix(0, nrow=length(all_genes), ncol=ncol(m), sparse=TRUE,
                        dimnames=list(all_genes, colnames(m)))
  out[rownames(m), ] <- m; out
}
mat_all <- do.call(cbind, lapply(mat_list, align_mat))
selected[, full_cell := paste0(source_file, "_", bc)]
meta_aligned <- selected[match(colnames(mat_all), full_cell)]
stopifnot(identical(colnames(mat_all), meta_aligned$full_cell))

cat(sprintf("[final] %d genes x %d cells\n", nrow(mat_all), ncol(mat_all)))
saveRDS(mat_all, file.path(OUT, "expr_matrix.rds"))
saveRDS(meta_aligned, file.path(OUT, "meta.rds"))
saveRDS(all_meta, file.path(OUT, "full_cell_metadata.rds"))
cat(sprintf("[done] saved to %s\n", OUT))
