#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 07_prepare_longitudinal.R
# 目标：准备 4 位患者的纵向样本，用于研究 CUS 能否捕捉治疗响应动态
#
# 选样逻辑：
#   - AML328: D0/D29/D113/D171   (ven/aza, 长期随访)
#   - AML707B: D0/D18/D41/D97/D113 (标准诱导，时间点最密)
#   - AML556:  D0/D15/D31         (标准诱导, 早中期)
#   - AML420B: D0/D14/D35         (标准诱导, 早中期)
#   - BM4/BM5 作为"非肿瘤底色"参考
#
# 子采样：每时间点最多 500 细胞（保留 malignant/normal 比例）
# 输出：
#   data/longitudinal/expr_matrix.rds
#   data/longitudinal/meta.rds
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

set.seed(20260512)

DATA_DIR <- "/home/shpc_100809/paper/imeta/data/GSE116256"
OUT_DIR  <- "/home/shpc_100809/paper/imeta/data/longitudinal"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# 样本定义
LONGITUDINAL_SAMPLES <- list(
  AML328  = c(D0 = "AML328-D0",  D29 = "AML328-D29",  D113 = "AML328-D113", D171 = "AML328-D171"),
  AML707B = c(D0 = "AML707B-D0", D18 = "AML707B-D18", D41  = "AML707B-D41", D97  = "AML707B-D97", D113 = "AML707B-D113"),
  AML556  = c(D0 = "AML556-D0",  D15 = "AML556-D15",  D31  = "AML556-D31"),
  AML420B = c(D0 = "AML420B-D0", D14 = "AML420B-D14", D35  = "AML420B-D35")
)
TREATMENT <- c(AML328 = "ven_aza", AML707B = "std_induction",
               AML556 = "std_induction", AML420B = "std_induction")
BM_SAMPLES <- c("BM4", "BM5-34p")

all_samples <- c(unlist(LONGITUDINAL_SAMPLES), BM_SAMPLES)
cat("[samples] total=", length(all_samples), "\n")

load_sample <- function(sname) {
  dem_file  <- list.files(DATA_DIR, pattern = paste0("_", sname, "\\.dem\\.txt\\.gz$"), full.names = TRUE)
  anno_file <- list.files(DATA_DIR, pattern = paste0("_", sname, "\\.anno\\.txt\\.gz$"), full.names = TRUE)
  stopifnot(length(dem_file) == 1, length(anno_file) == 1)
  cat(sprintf("  [load] %s\n", sname))

  anno <- fread(anno_file)
  if (!"PredictionRefined" %in% colnames(anno)) anno[, PredictionRefined := "normal"]
  anno[, sample := sname]
  # 推断患者 ID 与时间点
  if (grepl("^BM", sname)) {
    anno[, patient := "healthy_BM"]; anno[, timepoint := "normal"]
  } else {
    parts <- strsplit(sname, "-", fixed = TRUE)[[1]]
    anno[, patient := parts[1]]
    anno[, timepoint := ifelse(length(parts) >= 2, parts[2], "D0")]
  }

  dem <- fread(dem_file)
  genes <- dem[[1]]
  mat <- as.matrix(dem[, -1, with = FALSE])
  rownames(mat) <- genes
  keep <- intersect(colnames(mat), anno$Cell)
  mat <- mat[, keep, drop = FALSE]
  anno <- anno[match(keep, anno$Cell)]
  list(mat = mat, anno = anno)
}

lst <- lapply(all_samples, load_sample)

# 并集基因对齐
all_genes <- Reduce(union, lapply(lst, function(x) rownames(x$mat)))
cat(sprintf("\n[merge] union genes = %d\n", length(all_genes)))
align_mat <- function(m) {
  out <- matrix(0L, nrow = length(all_genes), ncol = ncol(m),
                dimnames = list(all_genes, colnames(m)))
  out[rownames(m), ] <- m; out
}
mat_all <- do.call(cbind, lapply(lst, function(x) align_mat(x$mat)))
meta_all <- rbindlist(lapply(lst, `[[`, "anno"), fill = TRUE)
stopifnot(identical(colnames(mat_all), meta_all$Cell))

meta_all[, label := ifelse(PredictionRefined == "malignant", "malignant", "normal")]
# 给治疗信息
meta_all[, treatment := ifelse(patient %in% names(TREATMENT), TREATMENT[patient], "none")]

cat(sprintf("[merge] total cells = %d\n", ncol(mat_all)))
cat("\n[cells per sample × label]\n")
print(meta_all[, .N, by = .(patient, timepoint, sample, label)][order(patient, timepoint)])

# 子采样：每时间点最多 500，保持 label 比例
set.seed(20260512)
balance_sample <- function(dt, n_per_sample = 500) {
  if (nrow(dt) <= n_per_sample) return(dt)
  # 按 label 占比分配
  props <- dt[, .N, by = label]
  props[, take := pmin(N, ceiling(n_per_sample * N / sum(N)))]
  # 若总和超限则均匀裁
  while (sum(props$take) > n_per_sample) {
    i <- which.max(props$take); props$take[i] <- props$take[i] - 1
  }
  out <- lapply(seq_len(nrow(props)), function(i) {
    sub <- dt[label == props$label[i]]
    sub[sample(.N, props$take[i])]
  })
  rbindlist(out)
}
meta_sub <- meta_all[, balance_sample(.SD, 500), by = sample]
mat_sub  <- mat_all[, meta_sub$Cell]

cat(sprintf("\n[subset] total cells = %d\n", ncol(mat_sub)))
cat("\n[subset distribution]\n")
print(meta_sub[, .N, by = .(patient, timepoint, label)][order(patient, timepoint)])

saveRDS(as(as(mat_sub, "CsparseMatrix"), "dgCMatrix"), file.path(OUT_DIR, "expr_matrix.rds"))
saveRDS(meta_sub, file.path(OUT_DIR, "meta.rds"))
cat(sprintf("\n[done] saved to: %s\n", OUT_DIR))
