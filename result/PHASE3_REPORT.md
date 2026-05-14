# Phase 3 Report: External Validation + Bulk Extension

**Date**: 2026-05-14
**Scope**: E6 Lasry 2023 scRNA-seq + E7 BeatAML 2.0 bulk
**Outcome**: 1 强阳 + 1 反向

## 总览

| Experiment | 测试 | 结果 | 状态 |
|---|---|---|---|
| **E6** Lasry 外部 scRNA | Naldini-trained → Lasry 全 AML AUC | **0.853 (adult 0.859, ped 0.831)** | ✅ 强 |
| **E7** BeatAML bulk OS | CUS-score 多变量 Cox | C-index 0.534, 多变量 p=0.996，方向反 | ⚪ 反向 |
| E8 head-to-head | 跳过 | CUS 在 bulk 反向后此分析意义有限 | — |

---

## E6: Lasry 2023 External scRNA Validation

### 数据
- GSE185381，63 样本，18086 cells 子采样（10X scRNA + CITE，无 ATAC）
- **adult AML**: 8021 cells (5062 malig)
- **pediatric AML**: 5283 cells (4082 malig)
- **healthy controls**: 4712 cells

### 设计
- 训练：Naldini D0 cells，全队列 + top-300 diff CUS breaks（同 fold-内特征筛选模板）
- 测试：直接预测 Lasry AML cells malig vs microenvironment
- 模型：XGBoost (max_depth=6, eta=0.1, 200 rounds)

### 结果

| Test set | n cells | AUC | Sens | Spec |
|---|---:|---:|---:|---:|
| **All AML cells** | 12020 | **0.853** | — | — |
| Adult AML | 7389 | **0.859** | 0.874 | 0.705 |
| Pediatric AML | 4631 | **0.831** | 0.894 | 0.669 |

**关键观察**：
1. **跨队列泛化 AUC 0.85+**：从 Naldini 内部 0.967 下降 11pp，**典型 cross-cohort 表现**
2. **Adult AUC ≥ Pediatric AUC**（0.859 vs 0.831）：训练用儿童，测试在成人反而略好 → **CUS 是 pan-AML 染色体不稳定性特征，不依赖年龄**
3. **Sens 0.87-0.89**：恶性细胞捕获率高
4. **Spec 0.67-0.70**：与 Naldini 内部 0.87 相比下降明显——成人 + 控制组的 microenv 细胞与儿童 cohort 的 microenv 分布略异，假阳性增加

### iScore Head-to-Head（次要）
Lasry 自带 occupancy_score (≈iScore)，但任务目标不同：
- Lasry iScore 目标：预测 inflammation_group
- 我们 CUS-score 目标：预测 malig vs normal
比较 inflammation 上的 AUC 不在同一假设下，结果不具说服力（n=20 adult，CUS AUC 0.65 vs iScore AUC 0.46）。**留作 limitation**，不作为主要 head-to-head。

---

## E7: BeatAML 2.0 Bulk Survival

### 数据
- cBioPortal aml_ohsu_2022（Bottomly et al. *Cancer Cell* 2022）
- 22844 基因 × 671 samples，805 patients
- 元数据：OS_STATUS / OS_MONTHS / ELN2017 / IS_RELAPSE / AGE_AT_DIAGNOSIS
- 过滤后 n=444 patients with OS data（取每患者最早诊断样本）

### 设计
- 从 Naldini top-300 diff CUS breaks（与 E6 同一组）映射回基因：
  - up-in-malig breaks → 1419 genes
  - down-in-malig breaks → 1503 genes
- BeatAML log2(RPKM+1) 跨样本 z-score → bulk-CUS-score = mean(up_genes) − mean(dn_genes)
- KM median split + 多变量 Cox 调 ELN+Age

### 结果

| 模型 | n | C-index | Score test p |
|---|---:|---:|---:|
| CUS_alone | 444 | 0.534 | **0.006** ✓ |
| ELN_alone | 428 | 0.610 | <1e-11 |
| Age_alone | 442 | 0.697 | <2e-16 |
| Multivariate (CUS+ELN+Age) | 426 | 0.707 | <2e-16 |

**多变量 Cox 系数**：
- CUS_score: HR=0.999, **p=0.996**（完全被吞噬）
- ELN-Intermediate vs Favorable: HR=2.61, p=7.8e-7
- ELN-Adverse vs Favorable: HR=2.62, p=8e-8
- Age: HR=1.034 per year, p=2.8e-14

**KM median split**: log-rank p=0.054（边缘）

### 反向方向

| Group | n | events | Median OS (months) |
|---|---:|---:|---:|
| Low CUS | 222 | 130 | **13.0** |
| High CUS | 222 | 115 | **20.8** |

**儿童 Naldini**: High CUS → 复发风险高
**成人 BeatAML bulk**: High CUS → 生存反而更长

### 解读
1. **CUS 单变量在 n=444 上 score test p=0.006 显著**，但 C-index 0.534 接近随机 — 信号在但效应量极小
2. **多变量调整后完全被 ELN/Age 解释** — CUS 不是独立预后因子
3. **方向反转的可能原因**：
   - break→gene 映射稀释（每 break 10 基因平均）
   - bulk 混合 malig + microenv，CUS-score 失去单细胞分辨率
   - 成人/儿童生物学不同（成人多 secondary AML、复杂核型）
   - **High CUS = 高分化髓系细胞标记表达**：bulk 上反映白血病细胞更接近正常分化 = 良好预后

---

## 综合解读：CUS 的能力边界

| 任务 | CUS 表现 |
|---|---|
| **跨胚层识别**（panCTC 原文上皮 vs 血系）| 极好 |
| **同源细胞识别**（malig vs normal myeloid，单细胞）| 强（AUC 0.85-0.97 跨队列）|
| **染色体事件锚定**（CNV）| smoking gun（OR=9 p=1.6e-31）|
| **儿童 AML 单细胞预后**| 边缘 + 被 driver dominate |
| **成人 AML bulk 预后**| 极弱 + 方向可能反 |

CUS 是一个 **强诊断特征 + 弱独立预后特征**。这与原 panCTC 文章的定位一致（识别 CTC 而非预后）。

---

## 故事最终定稿

**Story Title**: "Chromatin Unwinding State as a robust pan-cohort feature for single-cell AML diagnosis and chromosome-level event detection"

**Main figures**:
- **Fig 1**: 方法学概览 + Naldini AUC 0.967 主结果
- **Fig 2**: E2 跨亚型分解 + E3 CNV 染色体富集（双 smoking gun）
- **Fig 3**: E6 Lasry 外部验证 + adult/pediatric 分层
- **Fig 4**: 单细胞 vs bulk 对比（CUS 信号在 bulk 上稀释 + 方向反转的诊断）
- **Fig 5**: 应用展望 + limitations（包括 E1 LOPO / E5 / E7 阴性结果）

**目标期刊**: **Genome Biology / Genome Research / Briefings in Bioinformatics / NAR Genomics & Bioinformatics**（Q1 方法学+生物学验证）

---

## Phase 3 产出文件

| 路径 | 内容 |
|---|---|
| code/22_lasry_intake.R | Lasry intake + 子采样 |
| code/23_lasry_compute_cus.R | Lasry CUS 计算 |
| code/24_lasry_validation.R | E6 外部验证 + Q3 iScore |
| code/25_bulk_beataml.R | E7 BeatAML bulk 生存 |
| result/lasry/cus_matrix.rds | Lasry CUS 3356 × 15797 |
| result/lasry/external_preds.csv | 跨队列预测概率 |
| result/lasry/figures/external_roc.pdf | E6 主图 |
| result/beataml/beataml_cus_score.csv | bulk-CUS-score per sample |
| result/beataml/beataml_survival_table.csv | 444 患者生存表 |
| result/beataml/figures/beataml_km_os.png | E7 KM |
| result/beataml/figures/beataml_cox_forest.png | E7 forest |
| data/beataml/data_clinical_{patient,sample}.txt | BeatAML 临床 |
| data/beataml/data_mutations.txt | BeatAML 突变 |

---

## 下一步

1. ✅ Phase 3 报告（本文档）
2. → **最终总结报告**：合并 Phase 0/1/3 写 study-level narrative
3. → P4-E10 鲁棒性消融（doublet/depth/batch）作为 Supp Fig 收尾
4. → Phase 5 GitHub/Zenodo prep（推迟到主文写完）
