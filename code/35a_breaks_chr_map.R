#!/usr/bin/env Rscript
# 导出 breaks1..3356 → chromosome 完整映射
suppressPackageStartupMessages({library(data.table)})
load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda")
AllGeneSet_s <- AllGeneSet[order(as.numeric(AllGeneSet$abspos)), ]
n_genes <- nrow(AllGeneSet_s)
win.size <- 10
breks_idx <- c(seq(1, as.integer(n_genes / win.size - 1) * win.size, win.size), n_genes)

# Map each break i -> chromosome of breks_idx[i]; also genes covered by window i
break_info <- data.table(
  break_idx = seq_along(breks_idx),
  break_id  = paste0("breaks", seq_along(breks_idx)),
  start_gene_idx = breks_idx,
  chromosome = AllGeneSet_s$chromosome_name[breks_idx],
  start_gene = AllGeneSet_s$hgnc_symbol[breks_idx]
)
# 加 window 内 10 gene 列表
gene_list <- function(i) {
  s <- breks_idx[i]; e <- min(s + win.size - 1, n_genes)
  paste(AllGeneSet_s$hgnc_symbol[s:e], collapse = ",")
}
break_info[, genes_in_window := sapply(break_idx, gene_list)]

fwrite(break_info, "/home/shpc_100809/paper/imeta/result/naldini/benchmark/breaks_chr_map.csv")
cat("[done]", nrow(break_info), "breaks ->", uniqueN(break_info$chromosome), "chromosomes\n")
print(table(break_info$chromosome))
