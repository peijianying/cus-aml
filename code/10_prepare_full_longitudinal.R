#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 10_prepare_full_longitudinal.R
# 扩展到全部 11 位有 D0 + follow-up 的 AML 患者 (+ 2 BM 对照)
#
# 关键不同于 07：
#   - 纳入 AML314/329/371/475/722B/870/997
#   - 每时间点子采样上限 400（控制总量 <13000）
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260512)

DATA_DIR <- "/home/shpc_100809/paper/imeta/data/GSE116256"
OUT_DIR  <- "/home/shpc_100809/paper/imeta/data/longitudinal_full"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

LONGITUDINAL_SAMPLES <- list(
  AML328  = c("AML328-D0",  "AML328-D29",  "AML328-D113", "AML328-D171"),
  AML707B = c("AML707B-D0", "AML707B-D18", "AML707B-D41", "AML707B-D97", "AML707B-D113"),
  AML556  = c("AML556-D0",  "AML556-D15",  "AML556-D31"),
  AML420B = c("AML420B-D0", "AML420B-D14", "AML420B-D35"),
  # --- new ---
  AML314  = c("AML314-D0",  "AML314-D31"),
  AML329  = c("AML329-D0",  "AML329-D20",  "AML329-D37"),
  AML371  = c("AML371-D0",  "AML371-D34"),
  AML475  = c("AML475-D0",  "AML475-D29"),
  AML722B = c("AML722B-D0", "AML722B-D49"),
  AML870  = c("AML870-D0",  "AML870-D14"),
  AML997  = c("AML997-D0",  "AML997-D35")
)
# 治疗信息: 除 AML328 用 ven/aza 外, 其余均为标准诱导
TX <- c(AML328 = "ven_aza")  # default 其他 std_induction
BM_SAMPLES <- c("BM4", "BM5-34p")

all_samples <- c(unlist(LONGITUDINAL_SAMPLES), BM_SAMPLES)
cat("[samples] total =", length(all_samples), "\n")

load_sample <- function(sname) {
  dem_file  <- list.files(DATA_DIR, pattern = paste0("_", sname, "\\.dem\\.txt\\.gz$"), full.names = TRUE)
  anno_file <- list.files(DATA_DIR, pattern = paste0("_", sname, "\\.anno\\.txt\\.gz$"), full.names = TRUE)
  stopifnot(length(dem_file) == 1, length(anno_file) == 1)
  cat(sprintf("  [load] %s\n", sname))

  anno <- fread(anno_file)
  if (!"PredictionRefined" %in% colnames(anno)) anno[, PredictionRefined := "normal"]
  anno[, sample := sname]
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
meta_all[, treatment := ifelse(patient %in% names(TX), TX[patient],
                                ifelse(patient == "healthy_BM", "none", "std_induction"))]

cat(sprintf("[merge] total cells = %d\n", ncol(mat_all)))
cat("\n[by sample × label]\n")
print(meta_all[, .N, by = .(patient, timepoint, sample, label)][order(patient, timepoint)])

# 子采样：每 sample 最多 400 细胞，按 label 比例
set.seed(20260512)
balance_sample <- function(dt, n_max = 400) {
  if (nrow(dt) <= n_max) return(dt)
  props <- dt[, .N, by = label]
  props[, take := pmin(N, ceiling(n_max * N / sum(N)))]
  while (sum(props$take) > n_max) {
    i <- which.max(props$take); props$take[i] <- props$take[i] - 1
  }
  rbindlist(lapply(seq_len(nrow(props)), function(i) {
    sub <- dt[label == props$label[i]]
    sub[sample(.N, props$take[i])]
  }))
}
meta_sub <- meta_all[, balance_sample(.SD, 400), by = sample]
mat_sub  <- mat_all[, meta_sub$Cell]

cat(sprintf("\n[subset] total cells = %d\n", ncol(mat_sub)))
cat("\n[subset distribution]\n")
print(meta_sub[, .N, by = .(patient, timepoint, label)][order(patient, timepoint)])

saveRDS(as(as(mat_sub, "CsparseMatrix"), "dgCMatrix"), file.path(OUT_DIR, "expr_matrix.rds"))
saveRDS(meta_sub, file.path(OUT_DIR, "meta.rds"))
cat(sprintf("\n[done] saved to: %s\n", OUT_DIR))
