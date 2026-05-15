#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 26_export_naldini_dx_h5ad.R — Phase 4 / E12 Step 1
# 导出 Naldini Diagnosis 期 8309 cells 的 raw counts + meta
# 输出格式：MatrixMarket (.mtx) + 基因/细胞表 + meta.csv
# 后续由 Python 读入合并为 .h5ad（避免 R 端 zellkonverter/anndata 兼容问题）
# ============================================================
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

OUTDIR <- "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

cat("[load] expr_matrix + meta\n")
expr <- readRDS("/home/shpc_100809/paper/imeta/data/naldini/expr_matrix.rds")
meta <- readRDS("/home/shpc_100809/paper/imeta/result/naldini/cus_meta.rds")
setDT(meta)

dx <- meta[Patient_Sample == "Diagnosis"]
cat(sprintf("[dx] %d cells\n", nrow(dx)))

# 取 expr 中存在的 cells（cus_meta 经过 CUS subsample，应全在 expr 内）
present <- intersect(dx$full_cell, colnames(expr))
cat(sprintf("[match] %d / %d Dx cells in expr\n", length(present), nrow(dx)))
dx <- dx[full_cell %in% present]
expr_dx <- expr[, dx$full_cell]
cat(sprintf("[expr_dx] %d genes x %d cells\n", nrow(expr_dx), ncol(expr_dx)))

# 输出 MatrixMarket
writeMM(expr_dx, file.path(OUTDIR, "naldini_dx_counts.mtx"))
fwrite(data.table(gene = rownames(expr_dx)), file.path(OUTDIR, "naldini_dx_genes.tsv"),
       sep = "\t", col.names = FALSE)
fwrite(data.table(cell = colnames(expr_dx)), file.path(OUTDIR, "naldini_dx_cells.tsv"),
       sep = "\t", col.names = FALSE)

# meta：保留分类与 patient-CV 必需列
meta_out <- dx[, .(full_cell, Patient_ID, Malignant, Classified_Celltype,
                    Expected_Driving_Aberration, nCount_RNA, nFeature_RNA)]
fwrite(meta_out, file.path(OUTDIR, "naldini_dx_meta.csv"))

cat("[done] outputs in", OUTDIR, "\n")
