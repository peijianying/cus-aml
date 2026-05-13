#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 01_prepare_subset.R
# 从 GSE116256 中选出平衡的小子集用于 CUS 可行性预实验：
#   - 3 个 D0 AML 样本（肿瘤负荷高、细胞多）
#   - 2 个健康 BM 对照
#   - 合并后按 malignant/normal 抽样到每组 ~1500 细胞
# 输出：
#   data/subset/expr_matrix.rds      基因 x 细胞 count 矩阵
#   data/subset/meta.rds             细胞元信息（含 label/celltype/sample）
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

set.seed(20260512)

DATA_DIR <- "/home/shpc_100809/paper/imeta/data/GSE116256"
OUT_DIR  <- "/home/shpc_100809/paper/imeta/data/subset"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 选样本：细胞数较多的 D0 AML + 健康 BM（足量即可）
AML_SAMPLES <- c("AML556-D0", "AML707B-D0", "AML921A-D0")
BM_SAMPLES  <- c("BM4", "BM5-34p")
ALL_SAMPLES <- c(AML_SAMPLES, BM_SAMPLES)

load_sample <- function(sname) {
  dem_file  <- list.files(DATA_DIR, pattern = paste0("_", sname, "\\.dem\\.txt\\.gz$"), full.names = TRUE)
  anno_file <- list.files(DATA_DIR, pattern = paste0("_", sname, "\\.anno\\.txt\\.gz$"), full.names = TRUE)
  stopifnot(length(dem_file) == 1, length(anno_file) == 1)
  cat(sprintf("[load] %s\n", sname))

  anno <- fread(anno_file)
  # 部分 BM 样本没有 PredictionRefined 列？检查一下
  if (!"PredictionRefined" %in% colnames(anno)) {
    # BM 都是 normal
    anno[, PredictionRefined := "normal"]
  }
  anno[, sample := sname]
  anno[, group := ifelse(grepl("^BM", sname), "healthy_BM", "AML_D0")]

  dem <- fread(dem_file)
  gene_col <- colnames(dem)[1]
  genes <- dem[[gene_col]]
  mat <- as.matrix(dem[, -1, with = FALSE])
  rownames(mat) <- genes
  # 交集
  keep <- intersect(colnames(mat), anno$Cell)
  mat  <- mat[, keep, drop = FALSE]
  anno <- anno[match(keep, anno$Cell)]
  list(mat = mat, anno = anno)
}

lst <- lapply(ALL_SAMPLES, load_sample)

# 对齐基因（取并集，缺失补零）
all_genes <- Reduce(union, lapply(lst, function(x) rownames(x$mat)))
cat(sprintf("\n[merge] union genes = %d\n", length(all_genes)))

align_mat <- function(m) {
  out <- matrix(0L, nrow = length(all_genes), ncol = ncol(m),
                dimnames = list(all_genes, colnames(m)))
  out[rownames(m), ] <- m
  out
}
mats <- lapply(lst, function(x) align_mat(x$mat))
mat_all <- do.call(cbind, mats)
meta_all <- rbindlist(lapply(lst, `[[`, "anno"), fill = TRUE)
stopifnot(identical(colnames(mat_all), meta_all$Cell))

cat(sprintf("[merge] total cells = %d, genes = %d\n", ncol(mat_all), nrow(mat_all)))

# 简化标签
meta_all[, label := ifelse(PredictionRefined == "malignant", "malignant", "normal")]
cat("\n[label distribution]\n")
print(meta_all[, .N, by = .(group, label)])
cat("\n[celltype distribution, top 15]\n")
print(meta_all[, .N, by = .(group, CellType)][order(-N)][1:15])

# 抽样：每组 label 最多 1500 细胞，保持原占比
# AML_D0: 保留全部 malignant 与 全部 normal；若超 1500 则按 label 下采样
set.seed(20260512)
balance_sample <- function(dt, n_per_label = 1500) {
  dt[, .SD[sample(.N, min(.N, n_per_label))], by = label]
}

aml_dt <- meta_all[group == "AML_D0"]
bm_dt  <- meta_all[group == "healthy_BM"]

aml_sub <- balance_sample(aml_dt, 1500)
bm_sub  <- balance_sample(bm_dt,  1500)

meta_sub <- rbindlist(list(aml_sub, bm_sub), use.names = TRUE, fill = TRUE)
mat_sub  <- mat_all[, meta_sub$Cell]

cat(sprintf("\n[subset] cells = %d\n", ncol(mat_sub)))
print(meta_sub[, .N, by = .(group, label)])

# 把 Matrix 转稀疏矩阵节省 I/O
mat_sub_sp <- as(as(mat_sub, "CsparseMatrix"), "dgCMatrix")

saveRDS(mat_sub_sp, file.path(OUT_DIR, "expr_matrix.rds"))
saveRDS(meta_sub,   file.path(OUT_DIR, "meta.rds"))

cat("\n[done] saved to: ", OUT_DIR, "\n")
