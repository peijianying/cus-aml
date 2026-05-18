#!/usr/bin/env Rscript
# 52a_export_cohort_counts.R — one-shot exporter that reads RDS and writes
# CSV cohort counts that 52_audit_numbers.py consumes.  Re-run only when
# result/naldini/cus_meta.rds changes.
suppressMessages(library(data.table))
m <- readRDS("/home/shpc_100809/paper/imeta/result/naldini/cus_meta.rds")
dx <- m[m$Patient_Sample == "Diagnosis", ]
pt <- unique(dx[, c("Patient_ID","Treatment_Outcome")])
out <- data.frame(
  metric = c("naldini_full_cells","naldini_full_patients",
             "naldini_dx_cells","naldini_dx_patients",
             "naldini_dx_relapsed","naldini_dx_censored"),
  value  = c(nrow(m), length(unique(m$Patient_ID)),
             nrow(dx), length(unique(dx$Patient_ID)),
             sum(pt$Treatment_Outcome=="Relapsed"),
             sum(pt$Treatment_Outcome=="Censored"))
)
fwrite(out, "/home/shpc_100809/paper/imeta/result/naldini/cohort_counts.csv")
print(out)
cat("\n[saved] result/naldini/cohort_counts.csv\n")
