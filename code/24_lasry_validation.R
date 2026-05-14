#!/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla
# ============================================================
# 24_lasry_validation.R — Phase 3 / E6 Step 2
# Lasry 外部验证 + iScore head-to-head
#
# 3 个核心问题:
#   Q1 (External B1): 在 Lasry adult/pediatric AML 上用 Naldini D0 signature
#       直接分 malig vs normal. 期待 AUC > 0.85 (Naldini 内部 0.967, 允许下降 10pp)
#   Q2 (Transfer by age): 成人 AML vs 儿童 AML 的 CUS 表现差异
#   Q3 (iScore head-to-head): 对成人 AML 患者级, CUS-based cell proportion 与
#       iScore (occupancy_score) 在 inflammation_group 预测上的 AUC 对比
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(Matrix)
  library(xgboost); library(pROC); library(ggplot2); library(patchwork)
})
.libPaths("/home/shpc_100809/miniconda3/envs/R43/lib/R/library")
set.seed(20260513)

DIR <- "/home/shpc_100809/paper/imeta/result/lasry"
FIG <- file.path(DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CUS_L <- readRDS(file.path(DIR, "cus_matrix.rds"))
META_L <- readRDS(file.path(DIR, "cus_meta.rds"))
setDT(META_L)
stopifnot(identical(colnames(CUS_L), META_L$full_cell))
cat(sprintf("[in] Lasry CUS %d x %d\n", nrow(CUS_L), ncol(CUS_L)))
cat("\n[cells per group]\n")
print(META_L[, .N, by=.(ap_aml_age, malignant)])

# Naldini CUS + meta
CUS_N <- readRDS("/home/shpc_100809/paper/imeta/result/naldini/cus_matrix.rds")
META_N <- readRDS("/home/shpc_100809/paper/imeta/result/naldini/cus_meta.rds")
setDT(META_N)

# CUS break id 应一致（都是 breaks1..3356）
common_breaks <- intersect(rownames(CUS_N), rownames(CUS_L))
cat(sprintf("\n[shared breaks]: %d\n", length(common_breaks)))
CUS_N_c <- CUS_N[common_breaks, ]
CUS_L_c <- CUS_L[common_breaks, ]

# ================================================================
# Q1: 用 Naldini 训好的分类器直接预测 Lasry malig vs normal
# ================================================================
# 训练集: Naldini 诊断期 malig+normal cells
naldini_dx <- META_N[Patient_Sample == "Diagnosis"]
X_train <- CUS_N_c[, naldini_dx$full_cell]
y_train <- as.integer(naldini_dx$Malignant == "Malignant")
cat(sprintf("\n[Naldini train] %d cells (%d malig / %d normal)\n",
            length(y_train), sum(y_train == 1), sum(y_train == 0)))

# diff + top-300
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
dd <- diff_t(X_train, y_train)[order(padj, -abs(cohens_d))]
feat300 <- dd[1:300, feat]

bst <- xgb.train(
  params = list(objective = "binary:logistic", eval_metric = "auc",
                max_depth = 6, eta = 0.1, nthread = 8,
                subsample = 0.8, colsample_bytree = 0.8),
  data = xgb.DMatrix(t(X_train[feat300, ]), label = y_train),
  nrounds = 200, verbose = 0
)
cat("[train] Naldini model done\n")

# Lasry 测试：只看 AML (不含 Control)
test_meta <- META_L[ap_aml_age %in% c("adult_AML", "pediatric_AML") &
                     malignant %in% c("malignant", "microenvironment")]
X_test <- CUS_L_c[, test_meta$full_cell]
y_test <- as.integer(test_meta$malignant == "malignant")
cat(sprintf("\n[Lasry test AML] %d cells (%d malig / %d micro-env)\n",
            length(y_test), sum(y_test == 1), sum(y_test == 0)))

preds <- predict(bst, xgb.DMatrix(t(X_test[feat300, ])))
r <- pROC::roc(y_test, preds, quiet=TRUE, direction="<")
cat(sprintf("\n>>> Q1 External AUC (Naldini→Lasry all AML): %.4f\n", as.numeric(pROC::auc(r))))

# Q2: 成人 vs 儿童分开
for (ag in c("adult_AML", "pediatric_AML")) {
  ix <- which(test_meta$ap_aml_age == ag)
  if (length(ix) < 10 || length(unique(y_test[ix])) < 2) next
  r_ag <- pROC::roc(y_test[ix], preds[ix], quiet=TRUE, direction="<")
  pc <- as.integer(preds[ix] >= 0.5)
  tp <- sum(pc == 1 & y_test[ix] == 1); fp <- sum(pc == 1 & y_test[ix] == 0)
  tn <- sum(pc == 0 & y_test[ix] == 0); fn <- sum(pc == 0 & y_test[ix] == 1)
  cat(sprintf("  [%s] n=%d AUC=%.4f Sens=%.3f Spec=%.3f Acc=%.3f\n",
              ag, length(ix), as.numeric(pROC::auc(r_ag)),
              tp/(tp+fn), tn/(tn+fp), (tp+tn)/length(ix)))
}

# 保存 Q1 预测
test_meta[, pred_malig_prob := preds]
fwrite(test_meta[, .(full_cell, ap_aml_age, malignant, samples, pred_malig_prob,
                      occupancy_score, inflammation_group)],
       file.path(DIR, "external_preds.csv"))

# ================================================================
# Q3: iScore head-to-head (成人 AML 患者级)
# ================================================================
# Lasry 原文 iScore = inflammation_group 的驱动变量; occupancy_score 每细胞都有
# 患者级: mean CUS malig prob vs mean occupancy_score
# 做 inflammation_group (high vs low) 二分预测
adult <- META_L[ap_aml_age == "adult_AML" & malignant == "malignant"]
cat(sprintf("\n[adult AML] %d cells / %d patients\n",
            nrow(adult), uniqueN(adult$samples)))
adult[, pred_malig := preds[match(adult$full_cell, test_meta$full_cell)]]
adult_pt <- adult[, .(mean_cus_score = mean(pred_malig, na.rm = TRUE),
                       mean_iscore = mean(occupancy_score, na.rm = TRUE),
                       inflammation_group = inflammation_group[1],
                       n_cells = .N), by = samples]
cat("\n[adult patient-level]\n")
print(adult_pt)

if (uniqueN(adult_pt$inflammation_group) >= 2) {
  y_infl <- as.integer(adult_pt$inflammation_group == "Inflammation_high")
  r_cus <- pROC::roc(y_infl, adult_pt$mean_cus_score, quiet=TRUE)
  r_is  <- pROC::roc(y_infl, adult_pt$mean_iscore, quiet=TRUE)
  cat(sprintf("\n[Adult inflammation prediction patient-level]\n"))
  cat(sprintf("  CUS-based patient mean score: AUC = %.3f (n=%d)\n",
              as.numeric(pROC::auc(r_cus)), nrow(adult_pt)))
  cat(sprintf("  Lasry iScore (occupancy):     AUC = %.3f\n",
              as.numeric(pROC::auc(r_is))))

  # DeLong 比较
  dlg <- pROC::roc.test(r_cus, r_is, method = "delong")
  cat(sprintf("  DeLong p = %.4g\n", dlg$p.value))
}
fwrite(adult_pt, file.path(DIR, "adult_iscore_head_to_head.csv"))

# ================================================================
# 可视化
# ================================================================
p1 <- ggplot(test_meta, aes(pred_malig_prob, fill = malignant)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ap_aml_age, nrow = 1) +
  scale_fill_manual(values = c(malignant = "#D7263D", microenvironment = "#4F86F7")) +
  labs(title = "External validation: Naldini→Lasry CUS classifier",
       x = "Predicted malignant probability", y = "Density", fill = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(FIG, "external_density.pdf"), p1, width = 9, height = 4.5)
ggsave(file.path(FIG, "external_density.png"), p1, width = 9, height = 4.5, dpi = 150)

# 2) ROC 分 adult/pediatric
rocs <- list()
for (ag in c("adult_AML", "pediatric_AML")) {
  ix <- which(test_meta$ap_aml_age == ag)
  if (length(ix) < 10) next
  ro <- pROC::roc(y_test[ix], preds[ix], quiet=TRUE, direction="<")
  rocs[[ag]] <- data.table(fpr = 1 - ro$specificities, tpr = ro$sensitivities,
                            group = sprintf("%s (AUC=%.3f)", ag, as.numeric(pROC::auc(ro))))
}
rocs_dt <- rbindlist(rocs)
p2 <- ggplot(rocs_dt, aes(fpr, tpr, color = group)) +
  geom_line(linewidth = 1) +
  geom_abline(linetype = 2, color = "grey60") +
  labs(title = "External ROC (Naldini→Lasry)",
       x = "FPR", y = "TPR", color = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = c(0.6, 0.2))
ggsave(file.path(FIG, "external_roc.pdf"), p2, width = 6.5, height = 5)
ggsave(file.path(FIG, "external_roc.png"), p2, width = 6.5, height = 5, dpi = 150)

saveRDS(list(bst = bst, feat300 = feat300,
              test_meta = test_meta, adult_pt = adult_pt),
        file.path(DIR, "lasry_validation_results.rds"))
cat("\n[done]\n")
