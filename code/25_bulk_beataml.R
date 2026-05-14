#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 25_bulk_beataml.R — Phase 3 / E7
# BeatAML 2.0 bulk RNA-seq 生存外推
#
# 流程：
#   1) 从 Naldini CUS top-300 diff breaks 映射回基因列表 (用 AllGeneSet)
#   2) 对 BeatAML 671 样本的 bulk RPKM 计算 "bulk-CUS-score"
#       (gene-set average z-score; simplest singscore-like proxy)
#   3) 用 OS_STATUS / OS_MONTHS 做 KM (median split) + log-rank
#   4) 多变量 Cox 调 ELN2017 + AGE + IS_RELAPSE
#   5) 同时报 CUS-score vs ELN 单独的 C-index, NRI/IDI 见 E8
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260514)

DIR <- "/home/shpc_100809/paper/imeta/result/beataml"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ====================================================
# 1) Naldini D0 signature: top 300 diff breaks → genes
# ====================================================
load("/home/shpc_100809/paper/imeta/code/panCTC/R_src/data/AllGeneSet.rda")
AllGeneSet_s <- AllGeneSet[order(as.numeric(AllGeneSet$abspos)), ]
n_genes <- nrow(AllGeneSet_s)
win.size <- 10
breks <- c(seq(1, as.integer(n_genes/win.size - 1)*win.size, win.size), n_genes)

break_to_genes <- function(bid) {
  i <- as.integer(sub("breaks", "", bid))
  AllGeneSet_s$hgnc_symbol[breks[i]:breks[i+1]]
}

# Naldini 诊断期 malig vs normal 的 fold-内 diff，取 top-300（用全队列）
CUS_N  <- readRDS("/home/shpc_100809/paper/imeta/result/naldini/cus_matrix.rds")
META_N <- readRDS("/home/shpc_100809/paper/imeta/result/naldini/cus_meta.rds")
setDT(META_N)
dx <- META_N[Patient_Sample == "Diagnosis"]
X <- CUS_N[, dx$full_cell]
y <- as.integer(dx$Malignant == "Malignant")

diff_t <- function(X, y) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  m1 <- rowMeans(X[, i1]); m0 <- rowMeans(X[, i0])
  v1 <- apply(X[, i1], 1, var); v0 <- apply(X[, i0], 1, var)
  n1 <- length(i1); n0 <- length(i0)
  se <- sqrt(v1/n1 + v0/n0 + 1e-12)
  tstat <- (m1 - m0) / se
  df <- (v1/n1 + v0/n0)^2 / ((v1/n1)^2/(n1-1) + (v0/n0)^2/(n0-1) + 1e-12)
  p <- 2 * pt(-abs(tstat), df = df)
  sd_pool <- sqrt((v1*(n1-1) + v0*(n0-1)) / (n1+n0-2))
  d <- (m1 - m0) / (sd_pool + 1e-12)
  data.table(feat = rownames(X), cohens_d = d, padj = p.adjust(p, "BH"))
}
dd <- diff_t(X, y)[order(padj, -abs(cohens_d))]
top300 <- dd[1:300]
cat(sprintf("[Naldini] top-300 diff breaks identified\n"))

# 拆 up-in-malig (positive d) vs down-in-malig (negative d)
up_breaks <- top300[cohens_d > 0, feat]
dn_breaks <- top300[cohens_d < 0, feat]
cat(sprintf("  up-in-malig breaks: %d ; down-in-malig breaks: %d\n",
            length(up_breaks), length(dn_breaks)))

up_genes <- unique(unlist(lapply(up_breaks, break_to_genes)))
dn_genes <- unique(unlist(lapply(dn_breaks, break_to_genes)))
cat(sprintf("  up gene set: %d ; down gene set: %d\n",
            length(up_genes), length(dn_genes)))
fwrite(data.table(direction = c(rep("up", length(up_genes)), rep("down", length(dn_genes))),
                   gene = c(up_genes, dn_genes)),
       file.path(DIR, "naldini_top300_genesets.csv"))

# ====================================================
# 2) BeatAML bulk RPKM → CUS score
# ====================================================
cat("\n[loading BeatAML RPKM...]\n")
rpkm <- fread("/home/shpc_100809/paper/imeta/data/beataml/data_mrna_seq_rpkm.txt")
genes <- rpkm$Hugo_Symbol
rpkm_mat <- as.matrix(rpkm[, -1, with = FALSE])
rownames(rpkm_mat) <- genes
cat(sprintf("[bulk] %d genes x %d samples\n", nrow(rpkm_mat), ncol(rpkm_mat)))

# log2(rpkm + 1) + z-score across samples per gene
logr <- log2(rpkm_mat + 1)
z <- t(scale(t(logr)))  # 每个基因跨样本标准化
z[is.na(z)] <- 0

up_in <- intersect(up_genes, rownames(z))
dn_in <- intersect(dn_genes, rownames(z))
cat(sprintf("  up genes mapped in bulk: %d / %d\n", length(up_in), length(up_genes)))
cat(sprintf("  down genes mapped in bulk: %d / %d\n", length(dn_in), length(dn_genes)))

cus_score <- colMeans(z[up_in, , drop = FALSE]) - colMeans(z[dn_in, , drop = FALSE])
score_dt <- data.table(SAMPLE_ID = colnames(z), cus_score = cus_score)
fwrite(score_dt, file.path(DIR, "beataml_cus_score.csv"))
cat(sprintf("\n[score] computed for %d bulk samples\n", nrow(score_dt)))
cat(sprintf("  range: [%.3f, %.3f]\n", min(cus_score), max(cus_score)))

# ====================================================
# 3) Merge with clinical
# ====================================================
clin_pt <- fread("/home/shpc_100809/paper/imeta/data/beataml/data_clinical_patient.txt", skip = 4)
clin_sp <- fread("/home/shpc_100809/paper/imeta/data/beataml/data_clinical_sample.txt", skip = 4)

cat(sprintf("\n[clinical] patients=%d, samples=%d\n", nrow(clin_pt), nrow(clin_sp)))

# 合并 sample 与 patient 信息
clin_all <- merge(clin_sp, clin_pt, by = "PATIENT_ID", all.x = TRUE)

surv_dt <- merge(score_dt, clin_all, by = "SAMPLE_ID")
cat(sprintf("[survival merge] %d samples have CUS+clinical\n", nrow(surv_dt)))

# OS event: parse "0:LIVING" / "1:DECEASED"
surv_dt[, os_event := as.integer(grepl("^1:", OS_STATUS))]
surv_dt[, os_months := as.numeric(OS_MONTHS)]
surv_dt[, age_dx := as.numeric(AGE_AT_DIAGNOSIS)]
surv_dt[, is_relapse := IS_RELAPSE]

# 过滤: OS_MONTHS 有效 + 非 relapse 样本（首诊样本预后才有意义）
surv_dt[, eln := factor(ELN2017,
                        levels = c("Favorable","Intermediate","Adverse","Unknown"))]
# 多个样本/患者: 取每患者首个 untreated/diagnostic sample
surv_dt <- surv_dt[!is.na(os_months) & os_months > 0]
cat(sprintf("[valid] %d samples with OS data\n", nrow(surv_dt)))
cat("\n[ELN distribution]\n"); print(table(surv_dt$eln, useNA = "ifany"))
cat("\n[stage distribution]\n"); print(table(surv_dt$DISEASE_STAGE_AT_SPECIMEN_COLLECTION, useNA = "ifany"))

# 取每位 patient 第一个 'Initial Diagnosis' specimen
surv_first <- surv_dt[DISEASE_STAGE_AT_SPECIMEN_COLLECTION %in% c("Initial Diagnosis", "Newly Diagnosed AML")]
if (nrow(surv_first) < 20) {
  # 退而求其次：用全部
  surv_first <- surv_dt
  cat("[note] using all samples (Initial Diagnosis filter yielded too few)\n")
}
setorder(surv_first, PATIENT_ID, -AGE_AT_DIAGNOSIS)
surv_first <- surv_first[!duplicated(PATIENT_ID)]
cat(sprintf("\n[final cohort] %d patients (one sample each)\n", nrow(surv_first)))

# ====================================================
# 4) 单变量 + 多变量 Cox
# ====================================================
cat("\n=== Cox: CUS-score alone ===\n")
cx_cus <- coxph(Surv(os_months, os_event) ~ cus_score, data = surv_first)
print(summary(cx_cus))

cat("\n=== Cox: ELN alone ===\n")
cx_eln <- coxph(Surv(os_months, os_event) ~ eln, data = surv_first[!is.na(eln)])
print(summary(cx_eln))

cat("\n=== Cox: Age alone ===\n")
cx_age <- coxph(Surv(os_months, os_event) ~ age_dx, data = surv_first[!is.na(age_dx)])
print(summary(cx_age))

cat("\n=== Cox: Multivariate (CUS + ELN + Age) ===\n")
cx_multi <- coxph(Surv(os_months, os_event) ~ cus_score + eln + age_dx,
                   data = surv_first[!is.na(eln) & !is.na(age_dx)])
print(summary(cx_multi))

cat("\n=== C-index comparison ===\n")
ci <- c(
  CUS_alone = summary(cx_cus)$concordance["C"],
  ELN_alone = summary(cx_eln)$concordance["C"],
  Age_alone = summary(cx_age)$concordance["C"],
  Multivariate = summary(cx_multi)$concordance["C"]
)
print(round(ci, 3))

# ====================================================
# 5) KM (CUS median split)
# ====================================================
median_cus <- median(surv_first$cus_score)
surv_first[, cus_group := factor(ifelse(cus_score >= median_cus, "High CUS", "Low CUS"),
                                   levels = c("Low CUS", "High CUS"))]
km <- survfit(Surv(os_months, os_event) ~ cus_group, data = surv_first)
print(km)
lr <- survdiff(Surv(os_months, os_event) ~ cus_group, data = surv_first)
lr_p <- 1 - pchisq(lr$chisq, df = 1)
cat(sprintf("\n[KM median split] log-rank chi2=%.3f p=%.4g\n", lr$chisq, lr_p))

# ====================================================
# 6) 输出 + 主图
# ====================================================
fwrite(surv_first, file.path(DIR, "beataml_survival_table.csv"))

# KM plot
km_df <- data.table(time = km$time, surv = km$surv,
                     lower = km$lower, upper = km$upper,
                     strata = rep(names(km$strata), km$strata))
km_df[, strata_clean := sub("^cus_group=", "", strata)]
p_km <- ggplot(km_df, aes(time, surv, color = strata_clean, fill = strata_clean)) +
  geom_step(linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  scale_color_manual(values = c("Low CUS" = "#4F86F7", "High CUS" = "#D7263D")) +
  scale_fill_manual(values = c("Low CUS" = "#4F86F7", "High CUS" = "#D7263D")) +
  guides(fill = "none") +
  labs(title = "BeatAML: OS by Naldini-derived CUS score (median split)",
       subtitle = sprintf("log-rank p = %.3g  (n=%d patients)", lr_p, nrow(surv_first)),
       x = "OS months", y = "Overall survival probability", color = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(FIG, "beataml_km_os.pdf"), p_km, width = 7, height = 5)
ggsave(file.path(FIG, "beataml_km_os.png"), p_km, width = 7, height = 5, dpi = 150)

# Tertile split (alternative)
tert <- quantile(surv_first$cus_score, c(1/3, 2/3))
surv_first[, cus_tertile := factor(
  ifelse(cus_score <= tert[1], "Low",
         ifelse(cus_score < tert[2], "Mid", "High")),
  levels = c("Low", "Mid", "High"))]
km_t <- survfit(Surv(os_months, os_event) ~ cus_tertile, data = surv_first)
lr_t <- survdiff(Surv(os_months, os_event) ~ cus_tertile, data = surv_first)
lr_t_p <- 1 - pchisq(lr_t$chisq, df = 2)
cat(sprintf("\n[KM tertile split] log-rank p=%.4g\n", lr_t_p))

# Forest plot
cf <- summary(cx_multi)$coefficients
cm <- summary(cx_multi)$conf.int
forest_dt <- data.table(variable = rownames(cf),
                         HR = cm[, "exp(coef)"],
                         lower = cm[, "lower .95"],
                         upper = cm[, "upper .95"],
                         pvalue = cf[, "Pr(>|z|)"])
fwrite(forest_dt, file.path(DIR, "beataml_cox_forest.csv"))

p_forest <- ggplot(forest_dt, aes(HR, reorder(variable, -HR))) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2, orientation = "y") +
  geom_point(size = 3, color = "#D7263D") +
  geom_text(aes(label = sprintf("HR=%.2f (%.2f-%.2f), p=%.3g", HR, lower, upper, pvalue)),
            hjust = -0.1, size = 3, nudge_x = 0.05) +
  scale_x_log10() +
  labs(title = "BeatAML Multivariate Cox: CUS + ELN + Age",
       x = "Hazard Ratio (log)", y = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(FIG, "beataml_cox_forest.pdf"), p_forest, width = 9, height = 5)
ggsave(file.path(FIG, "beataml_cox_forest.png"), p_forest, width = 9, height = 5, dpi = 150)

saveRDS(list(surv = surv_first, cox_cus = cx_cus, cox_eln = cx_eln,
              cox_multi = cx_multi, km_median = km, km_tertile = km_t,
              c_index = ci),
         file.path(DIR, "beataml_results.rds"))
cat("\n[done]\n")
