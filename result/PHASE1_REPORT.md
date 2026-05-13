# Phase 1 Report: Naldini Internal Reinforcement

**Date**: 2026-05-13
**Scope**: 四个加固实验（E1-E4），全部在已有 Naldini CUS 矩阵 + 元数据上做，不引入新队列
**Outcome**: 两强两弱

## 总览

| Experiment | 期待效果 | 实际结果 | 状态 |
|---|---|---|---|
| **E1** LOPO D0 relapse signature | 验证原 B2 p=0.011 | **LOPO AUC 0.685, p=0.272** | ❌ 负面（原有信息泄露）|
| **E2** 驱动突变分层 B1 | AUC>0.85 across subgroups | **RUNX 0.98, KMT2A 0.96, CBFB 0.98, FLT 0.91, Other 0.89** | ✅ 强 |
| **E3** Known_CNVs 正交 + chr 富集 | OR>2, p<0.01 smoking gun | **monosomy7 OR=9.0 p=1.6e-31, CBL_del OR=3.1 p=1.1e-5** | ✅ 强 |
| **E4** Remission drift 重采样 | Relapsed vs Censored 差异 | **89% Remission malig 来自 1 患者** | ⚪ 无法评估 |

---

## E1：LOPO D0 Relapse Signature — 负面

**原始声明**（`16_naldini_analysis.R`）：Wilcoxon p=0.011, 4 Censored 聚最低分位

**严格 LOPO 结果**（`17_lopo_relapse.R`）：

| K | AUC | Wilcoxon p |
|---|---:|---:|
| 10 | 0.489 | 0.974 |
| 30 | 0.565 | 0.718 |
| 100 | 0.652 | 0.372 |
| **300** | **0.685** | **0.272** |

**诊断**：原 p=0.011 是信息泄露——特征用全部细胞选，再做患者检验。严格 LOPO 下：
- 3/4 Censored (PAULDS/PAULSL/PAUURD) 仍在最低分位
- **但第 4 位 Censored (PAUWUZ) 分数排 第 20**，破坏了原观察

**结论**：**B2 D0 relapse signature 不泛化**，降级为 hypothesis-generating。作为 limitation 写。

---

## E2：驱动突变亚组分解 — 强阳性

按 `Subgroup` 字段分 5 组做组内 patient-level CV（18_subgroup_b1.R）：

| Subgroup | n_pt | n_cells | AUC | Spec |
|---|---:|---:|---:|---:|
| **RUNX** (RUNX1-RUNX1T1) | 5 | 1557 | **0.980** | 0.900 |
| **KMT2A** (多型) | 11 | 3263 | **0.960** | 0.884 |
| **CBFB** (CBFB-MYH11) | 4 | 1320 | **0.978** | 0.858 |
| FLT (FLT3-ITD/NUP98) | 4 | 1178 | 0.913 | 0.761 |
| Other (罕见) | 3 | 991 | 0.886 | 0.734 |

**关键观察**：
- 3 大常见 AML 融合基因亚型 AUC **全部 ≥ 0.96**
- CUS 信号不依赖单一亚型
- RUNX (chr19p13.3 PRTN3/ELANE/AZU1 颗粒蛋白) Spec 最高 0.90，与 §5' 生物学发现一致
- 即使最弱的 Other (n=3 患者，各驱动突变不同) 仍 AUC 0.89

**解读**：**CUS 是跨亚型稳健的诊断期识别特征**，不是某一亚型的技术 artifact。

---

## E3：Known_CNVs 正交验证 — 强阳性（smoking gun）

Naldini 自带的 `Known_CNVs` 字段（6 类：None/monosomy7/trisomy8/trisomy21/CBL_del/Unknown）是**独立于 malignant 标签**的分子金标准。用它验证 CUS breaks 是否真捕捉到染色体事件（19_cnv_orthogonal.R）：

### 分类性能（CNV-positive vs Normal-None, patient-CV）

| CNV | AUC |
|---|---:|
| CBL_del (chr11q23) | **0.727** |
| trisomy21 | 0.640 |
| trisomy8 | 0.629 |
| monosomy7 | 0.627 |

### 染色体富集（top-100 diff breaks 在目标染色体的 hypergeometric test）

| CNV | target | observed | expected | OR | p |
|---|---|---:|---:|---:|---:|
| **monosomy7** | chr7 | 42 | 4.7 | **8.98** | **1.6e-31** |
| **CBL_del** | chr11 | 18 | 5.8 | **3.11** | **1.1e-5** |
| trisomy21 | chr21 | 0 | 1.3 | 0 | 1.0 |
| trisomy8 | chr8 | 3 | 3.9 | 0.76 | 0.76 |

**两个强 smoking gun**：
- **monosomy7**：top CUS breaks 在 chr7 富集 9 倍（p=1.6e-31）—— CUS 直接抓到染色体缺失带来的区域性基因活性下降
- **CBL_del**：chr11 富集 3.1 倍（p=1.1e-5）—— 11q23 CBL 缺失区域

**trisomy8/21 未富集的解释**：
- trisomy21: chr21 本身只有 44 个 breaks（全基因组 3356），样本少 + 基因稀 → 能检测上限低
- trisomy8: 可能因为 chr8 长度 + 增益（+1 拷贝）对转录活性 pattern 的影响不如缺失明显

**结论**：**CUS 是生物学真实的染色质活性代理，不是技术 artifact**。这回应了审稿人第三把刀。可作为 Figure 1 的"smoking gun"。

---

## E4：Drift 重采样 — 数据内生不足

重做 Naldini 子采样（14b/15b），Remission 期 malignant 全保留（178 → 1287 cells）。

**结果**：
- 有效患者（D0 malig ≥30）：26 位
- **Remission 期 malig ≥3 的患者：只有 1 位（PAWHFW, n=1149）**
- **Censored 患者 Remission malig ≥3 的：0 位**

**原因**：Censored 的临床定义就是"Remission 期无可检测残留"。儿童 AML 完全缓解患者的 scRNA-seq 中 Remission malig 细胞本来就极稀有（全队列 Censored 组 0 个，Relapsed 组分散在 20+ 患者各几个）。

**结论**：**drift 假说在儿童 AML 队列上无法用 scRNA 检验**。要评估需要：
- 成人 AML 混合队列（复发率更高，Remission 期残留更易捕获）
- 或配对 flow-MRD + scRNA（富集 MRD 细胞再测）

**单例观察**（PAWHFW, Relapsed）：
- Remission drift = 67.2 (n=1149)
- Relapse drift = 56.1 (n=240)
- Remission > Relapse → 此例不支持"复发克隆保留 D0 pattern" 假说

n=1 无法下结论。**drift 分析从主图移除，进 limitation**。

---

## Phase 1 结论与 story 调整

### 成立的主线
1. **B1 + E2**：CUS 在诊断期 AML 单细胞识别上 **跨亚型稳健 AUC ≥0.88**
2. **E3**：CUS 直接捕捉染色体事件（monosomy7 / CBL_del chromosome enrichment p<1e-5）—— 生物学真实

### 不成立的声明
- **E1 (LOPO)**：D0 CUS 不能泛化预测复发
- **E4 (drift)**：儿童 AML 数据不足以检验 drift 假说

### Story pivot
原设想：方法学（B1） + 预后（B2 / D0 signature） + drift 动力学 + 外部验证

调整后：**方法学（B1, E2）+ 生物学真实（E3）+ 外部泛化（E6 Lasry/E7 BeatAML）+ 临床增量（E5 Cox + E8 head-to-head）**

预后部分（E5）已跑（见 `20_survival.R`）：CUS 单变量 C-index=0.602, 多变量调整 driver 后 p=0.80。**CUS 在儿童 AML 的预后信号被 driver mutation 完全解释**。进一步支持 story pivot 到"诊断识别 + 染色体事件锚定"为主。

### 期刊重新定位
- 原冲 Nat Commun/Blood 要求"预后强联"：**难**
- 现实定位：**Genome Biology / Genome Research / Nucleic Acids Research / Briefings in Bioinformatics** — 方法学 + 生物学验证 + 外部泛化，Q1/2 区可期
- 若 Phase 3 E6 Lasry 成人队列验证 CUS 在无 driver 已知的环境下有增量价值 → 仍可上冲 Blood / Leukemia

---

## Phase 1 产出文件

| 路径 | 内容 |
|---|---|
| code/17_lopo_relapse.R | E1 LOPO |
| code/18_subgroup_b1.R | E2 亚组分解 |
| code/19_cnv_orthogonal.R | E3 CNV 正交 + 染色体富集 |
| code/14b_naldini_prepare_drift.R | E4 重采样准备 |
| code/15b_naldini_compute_cus_drift.R | E4 drift CUS |
| code/21_drift_naldini_full.R | E4 drift 分析 |
| code/20_survival.R | Phase 2 E5 生存分析（已跑）|
| result/naldini/lopo_auc_by_K.csv | LOPO 汇总 |
| result/naldini/subgroup_b1_summary.csv | 亚组 AUC |
| result/naldini/cnv_orthogonal_cv.csv | CNV 分类 |
| result/naldini/cnv_chrom_enrichment.csv | 染色体富集 p 值 |
| result/naldini_drift/drift_full.csv | drift 结果 |
| result/naldini/survival_table.csv | E5 生存表 |
| result/naldini/cox_multivariate_forest.csv | Cox forest |
| result/naldini/figures/ | 所有主图 PNG |

---

## Phase 3 准备状态

- **GSE185381 (Lasry) 已下载 + 解压** 9.0 GB, 252 metadata/matrix files
- **Lasry metadata 超预期**：含 `occupancy_score` (每细胞 iScore) + `ap_aml_age` (adult/pediatric 分层) + `malignant` + `CNV_pos`
- E6 iScore head-to-head 可直接做，无需重算 iScore

下一步：Phase 3 E6 Lasry intake + CUS + iScore head-to-head
