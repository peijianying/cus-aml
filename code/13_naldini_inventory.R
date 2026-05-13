#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 13_naldini_inventory.R
# 整合 GSE235063 的 75 样本 metadata，做全景
# ============================================================
suppressPackageStartupMessages({ library(data.table) })
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")

DATA <- "/home/shpc_100809/paper/imeta/data/GSE235063"
OUT  <- "/home/shpc_100809/paper/imeta/data/naldini"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

meta_files <- list.files(DATA, pattern = "processed_metadata\\.tsv\\.gz$", full.names = TRUE)
cat(sprintf("[in] %d metadata files\n", length(meta_files)))

all_meta <- rbindlist(lapply(meta_files, function(f) {
  x <- fread(f)
  # sample_id 从文件名推出
  sid <- sub(".*/(GSM[0-9]+_[^_]+_[^_]+)_processed_metadata.*", "\\1", f)
  x[, source_file := sid]
  x
}), fill = TRUE)

cat(sprintf("[merge] total cells = %d\n", nrow(all_meta)))
cat("\n[column names]\n"); print(colnames(all_meta))

# 患者 × 时间点 × outcome
smp <- all_meta[, .(
  n_cells = .N,
  n_malig = sum(Malignant == "Malignant", na.rm = TRUE),
  n_norm  = sum(Malignant == "Normal", na.rm = TRUE),
  tissue  = Biopsy_Origin[1],
  driver  = Expected_Driving_Aberration[1],
  subgroup = Subgroup[1],
  outcome = Treatment_Outcome[1]
), by = .(Patient_ID, Patient_Sample, Library_ID)]
setorder(smp, Patient_ID, Patient_Sample)
fwrite(smp, file.path(OUT, "sample_inventory.csv"))
cat("\n[full inventory]\n"); print(smp)

# 每位患者覆盖哪些时间点
tp_coverage <- dcast(smp, Patient_ID + outcome + driver + subgroup ~ Patient_Sample,
                     value.var = "n_cells", fun.aggregate = sum, fill = 0L)
fwrite(tp_coverage, file.path(OUT, "tp_coverage.csv"))
cat("\n[coverage per patient]\n"); print(tp_coverage)

# outcome 分布
cat("\n[outcome overall]\n")
print(all_meta[, .N, by = Treatment_Outcome])
cat("\n[driver distribution]\n")
print(all_meta[Patient_Sample == "Diagnosis", .(cells = .N, patients = length(unique(Patient_ID))),
                by = Expected_Driving_Aberration][order(-patients)])

# 保存全 meta
saveRDS(all_meta, file.path(OUT, "full_cell_metadata.rds"))
cat(sprintf("\n[done] saved to %s\n", OUT))
