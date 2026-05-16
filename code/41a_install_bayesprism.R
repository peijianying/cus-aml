#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# 41a_install_bayesprism.R - 装 BayesPrism + Seurat 依赖
# 后台 nohup 跑

# 先尝试直接走 GitHub install (panCTC 仓库可能依赖)
options(timeout = 600)
Sys.setenv(http_proxy="http://172.16.0.255:3333",
           https_proxy="http://172.16.0.255:3333",
           all_proxy="socks5://172.16.0.255:3333")

# 用 BiocManager
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager", repos="https://cloud.r-project.org",
                   Ncpus=8)

# Seurat 装比较慢，且我们其实不一定要 Seurat（用 single-cell counts → bulk decon 即可）
# 跳过 Seurat
need <- c("snowfall", "NMF")
for (p in need) {
  if (!requireNamespace(p, quietly=TRUE)) {
    cat(sprintf("\n[install] %s\n", p))
    tryCatch(BiocManager::install(p, ask=FALSE, update=FALSE),
             error=function(e) cat("  ERR:", conditionMessage(e), "\n"))
  }
}

# BayesPrism github
if (!requireNamespace("BayesPrism", quietly=TRUE)) {
  cat("\n[install] BayesPrism from GitHub\n")
  if (!requireNamespace("remotes", quietly=TRUE))
    install.packages("remotes", repos="https://cloud.r-project.org", Ncpus=8)
  tryCatch(remotes::install_github("Danko-Lab/BayesPrism/BayesPrism",
                                    upgrade="never", quiet=FALSE),
           error=function(e) cat("  ERR:", conditionMessage(e), "\n"))
}

cat("\n=== check ===\n")
for (p in c("BiocManager","snowfall","NMF","BayesPrism")) {
  cat(p, ":", requireNamespace(p, quietly=TRUE), "\n")
}
