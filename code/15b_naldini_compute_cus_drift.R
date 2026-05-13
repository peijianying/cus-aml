#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# 15b_naldini_compute_cus_drift.R — CUS on drift-reserved subset
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
source("/home/shpc_100809/paper/imeta/code/cus_utils.R")

DAT <- "/home/shpc_100809/paper/imeta/data/naldini_drift"
OUT <- "/home/shpc_100809/paper/imeta/result/naldini_drift"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

EXPR <- readRDS(file.path(DAT, "expr_matrix.rds"))
META <- readRDS(file.path(DAT, "meta.rds"))
setDT(META)
cat(sprintf("[in] %d genes x %d cells\n", nrow(EXPR), ncol(EXPR)))

CUS <- Count2CUS_local(EXPR, win.size = 10,
                       n_cores = max(1L, parallel::detectCores() - 4),
                       mc_draws = 500)

META_final <- META[match(colnames(CUS), full_cell)]
saveRDS(CUS, file.path(OUT, "cus_matrix.rds"))
saveRDS(META_final, file.path(OUT, "cus_meta.rds"))
cat(sprintf("\n[done] CUS = %d x %d\n", nrow(CUS), ncol(CUS)))
