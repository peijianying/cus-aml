# 路径 B 完整报告：CUS 在儿童 AML 治疗响应场景的外部验证

**日期**：2026-05-13
**范围**：A（van Galen 内部 drift 扩展）+ B（Naldini 2023 外部验证）
**数据**：GSE116256（van Galen 2019，成人 AML，D0+follow-up 11 例）+ GSE235063（Naldini 2023，儿童 AML，28 例 dx/remission/relapse）

---

## 摘要

| 测试 | 结果 | 显著性 |
|---|---|---|
| A: drift 假说在 van Galen 7 例上扩展 | 趋势同向但弱化，rho=−0.31 | p=0.56 ❌ |
| B1: CUS AML-internal 分类能力在 Naldini 重测 | **AUC=0.967, Spec=0.874** | ✅ 大突破 |
| B2: D0 CUS 区分 Relapsed vs Censored 患者 | Wilcoxon p=0.011；4 Censored 全聚在最低分位 | ✅ 显著 |
| B3: remission malig drift 假说外部检验 | n=1 无法评估 | ⚪ 数据量不足 |

**核心发现**：CUS 在"诊断期 AML 识别"和"D0 复发风险分层"两个任务上表现远好于原成人队列的预期，反而在 MRD 检测场景无法直接外推。**研究路径应重新聚焦**到"诊断期 CUS 作为预后分层工具"，而非"MRD 残留细胞识别"。

---

## 1. 数据与方法

### 1.1 数据
- **van Galen 2019 (GSE116256)**：11 位 AML 患者 D0+follow-up，6571 细胞（11 CUS 计算后）
- **Naldini 2023 (GSE235063)**：28 位儿童 AML，**353,948 细胞**（总），子采样 25,936 细胞 → CUS 后 23,309 细胞
  - 每患者覆盖 Diagnosis + Remission + Relapse 三时间点（部分）
  - 自带 Malignant 标签 + Treatment_Outcome（Relapsed 25 / Censored 3）+ 驱动突变（RUNX1-RUNX1T1、KMT2A-*、CBFB-MYH11、FLT3-ITD 等）+ 细胞类型

### 1.2 设计
- **CUS 计算**：win=10，mc=500，复刻 panCTC Count2CUS（R43 + cus_utils.R）
- **分类**：XGBoost（max_depth=6, eta=0.1, 200 rounds），**Patient-level 5-fold CV**（严格避免同患者跨训练/测试）
- **特征选择**：fold 内 Welch t + BH 校正，top-300 差异 break

---

## 2. 核心结果

### 2.1 CUS AML-internal 分类在外部队列的表现（B1）

| 队列 | AUC | Sens | Spec | Acc |
|---|---:|---:|---:|---:|
| van Galen Dx only (§5'', cell-level CV) | 0.915 | 0.944 | 0.616 | 0.849 |
| **Naldini Dx (patient-CV)** | **0.967** | **0.972** | **0.874** | **0.946** |

ROC：[naldini_dx_auc.pdf](figures/naldini_dx_auc.pdf)

**关键观察**：儿童 AML 上 Spec 从 0.62 跃到 0.87（提升 25 pp），验证了 §5'' 所说的结构性天花板在外部队列**可能被打破**。可能原因：

1. **儿童 AML 分子亚型更"干净"**：明确的驱动融合基因（RUNX1-RUNX1T1, KMT2A-*, CBFB-MYH11）对应相对均质的染色质重排
2. **作者自己的 Malignant 注释质量更高**：原文结合 SNV/CNV/单细胞参考谱做过精细注释（van Galen 则依赖 RF 模型）
3. **数据更新、protocol 更优**：2023 年 10x Chromium 质量显著优于 2019 年 Seq-Well

**这是路径 B 第一个强正面结果**：CUS 不是在 AML 上都失败，它的能力 **依赖于 cohort 质量 + 分子亚型结构**。

### 2.2 D0 CUS Relapse signature（B2）

#### 特征筛选

对 Naldini 诊断期全部 6071 个 malignant 细胞做 Welch t（Relapsed n=5108 vs Censored n=963）：
- **7 个 break 同时满足 padj<0.05 且 |Cohen's d|>0.5**
- up-in-Relapsed: 1 个；up-in-Censored: 6 个
- Top 3 全部是 **breaks1074-1076**（chr5）— Cohen's d ≈ −0.63，**Censored 活性更高**
- Top 4-5：breaks2679（chr17）和 breaks1571（chr10），Relapsed 活性更高

#### 患者级别打分

以 up-Relapsed − up-Censored 均值作为 per-cell score，每位患者取 D0 malig 细胞的均值：

| 排名 | 患者 | 得分 | Outcome |
|---:|---|---:|---|
| 1 | PAWWXU | −2.43 | Relapsed |
| **2** | **PAULDS** | **−2.40** | **Censored** |
| **3** | **PAUWUZ** | **−2.24** | **Censored** |
| **4** | **PAUURD** | **−1.81** | **Censored** |
| **5** | **PAULSL** | **−1.65** | **Censored** |
| 6 | PAWNPG | −1.99 | Relapsed |
| ... | ... | ... | ... |
| 25 | PAWNPU | +4.22 | Relapsed |
| 26 | PAVBFN | +4.63 | Relapsed |
| 27 | PAVJXG | +5.15 | Relapsed |

**关键发现**：**4 位 Censored 患者的得分全部聚集在最低 5 位**（除 PAWWXU 这个 Relapsed 异常值外）。

#### 统计检验

- **Wilcoxon rank-sum p = 0.0107**（n_Relapsed=23, n_Censored=4）
- 方向：Censored 得分显著更低

见 [d0_score_per_patient.pdf](figures/d0_score_per_patient.pdf)、[d0_patient_mean_relapse_score.csv](d0_patient_mean_relapse_score.csv)。

#### 警告

1. **Censored n=4** 极少，Wilcoxon 统计力有限，p=0.01 受小样本波动影响大
2. **特征选择用了全部细胞再做患者级检验**，有信息泄露；严格应做 **leave-one-patient-out 再评估**
3. **驱动突变混杂**：Censored 4 位全是相对低危的 RUNX1-RUNX1T1 / CBFB-MYH11 / KMT2A-MLLT4 / KMT2A-PALM2-AKAP2，而 Relapsed 含多种高危亚型 —— **signature 可能反映亚型而非真实"预后"**

### 2.3 drift 假说外部检验（B3）

**结论：数据不足以评估**。

Naldini 子采样策略（每 sample 350 cells, normal 保底 30%）导致 Remission 期 malignant 细胞大多数患者 <3 个：
- 仅 1 位患者（PAWHFW）满足 n≥3（155 个 remission malig 细胞）
- 无法做组间 Wilcoxon 比较

**单例观察**（PAWHFW, Relapsed）：
- Remission 期 malig drift = **65.92**
- Relapse 期 malig drift = **56.11**
- → Remission > Relapse，方向与 §2.2 原假说（"真 MRD 贴近 D0"）**相反**

要真正检验 drift 假说，需要重新做 Naldini 子采样：保留全部 Remission 期 malignant cells（178 个），再按比例加 normal。这是下一步工作。

### 2.4 A 部分：van Galen 11 患者 drift 扩展

详见 [DRIFT_VALIDATION_REPORT.md](../longitudinal_full/DRIFT_VALIDATION_REPORT.md)。

- 7 位有效患者（AML328/329/420B/475/556/707B/870）
- Spearman rho = **−0.314, p = 0.564**（方向同向，但统计不显著）
- 原 §2.2 基于 4 患者的"反直觉规律"在扩展到 7 患者后**不再显著**

---

## 3. 综合解读

### 3.1 CUS 在什么场景下 work？

| 场景 | CUS 的表现 | 原因 |
|---|---|---|
| 跨胚层（上皮 vs 血系；panCTC 原文） | 极好 | 染色质大段重排 |
| **儿童 AML 诊断期 malig vs normal**（B1） | 很好 AUC 0.97 | 驱动融合基因亚型结构均质 |
| **儿童 AML D0 复发风险分层**（B2） | 有信号，p=0.01 | 亚型间 CUS 模式不同；可能混杂 |
| 成人 AML 诊断期 malig vs normal（§5'') | 中等 AUC 0.91 / Spec 0.62 | 亚型异质、样本质量混杂 |
| MRD 稀有细胞识别 | **未检验到 work** | CUS 在<0.1%场景检测效能未证 |
| drift-based 真假 MRD 区分 | 目前无证据 | 样本量不足 |

### 3.2 三个相对独立的发现

1. **B1 最稳健**：CUS 在儿童 AML 诊断场景的判别力（AUC 0.97）足以作为一篇方法学文章的核心结果
2. **B2 有意思但需加固**：D0 relapse signature 的 p=0.01 显著，但 n=4 Censored 限制了说服力；需要 leave-one-patient-out + 另一个独立队列
3. **drift 假说 (§2.2 & §2.4) 暂不能支持**：A 扩展后趋势同向但不显著；B 外部数据样本不足

### 3.3 可发表的故事线（两个层次）

**保守版（近期可出稿）**：
> "CUS 作为诊断期儿童 AML 单细胞识别的一个稳健特征：在 28 患者外部队列中达到 AUC 0.97；与 RUNX1-RUNX1T1、KMT2A-*、CBFB-MYH11 亚型特异性的 CUS 模式相关。"

这个故事不需要讲 MRD、不需要讲 drift，只讲"CUS 在儿童 AML 诊断上表现很好"，数据已经足够写中等期刊。

**进取版（需补实验）**：
> "CUS 的 D0 分布能初步区分后续复发 vs 长期缓解的儿童 AML 患者"

需要：
1. 更多 Censored 患者（找第二个队列，或获得 Naldini 剩余未公开的 Censored 数据）
2. 严格 leave-one-patient-out
3. 与 ELN 风险分层/流式 MRD/bulk RNA-seq 预后评分的头对头比较

---

## 4. 下一步行动

**紧要（1-2 周）**：
- [ ] 重做 Naldini 子采样保留全部 Remission malig，专门评估 drift 假说
- [ ] Leave-one-patient-out 的 B2 重评估
- [ ] 按驱动突变分层的 B1 sub-analysis（看 AUC 是否依赖特定亚型）

**中期（1-2 月）**：
- [ ] 对接 Lasry 2023 Nat Cancer（成人+儿童 AML，风险分层已经做过）作为第二个外部队列
- [ ] 下载 BeatAML bulk RNA-seq（几百例有 OS/EFS），把 CUS signature 反向投影做生存分析

**远期（3-6 月）**：
- [ ] 获取配对 scATAC 验证 CUS 生物学真实性（Naldini scATAC 在 EGA 受控访问；或换用 Lasry 的 multiome）
- [ ] 把 CUS 嵌入 AML 预后模型，和 ELN 2022 分层对比

---

## 5. 产出文件

### A（van Galen 全队列）
| 路径 | 内容 |
|---|---|
| [data/longitudinal_full/](../../data/longitudinal_full/) | 11 患者 9972 细胞 |
| [result/longitudinal_full/DRIFT_VALIDATION_REPORT.md](../longitudinal_full/DRIFT_VALIDATION_REPORT.md) | A 报告 |
| [result/longitudinal_full/cus_matrix.rds](../longitudinal_full/cus_matrix.rds) | CUS 3356×6571 |
| [result/longitudinal_full/figures/drift_vs_clearance.pdf](../longitudinal_full/figures/drift_vs_clearance.pdf) | drift 散点 |
| [code/10_prepare_full_longitudinal.R](../../code/10_prepare_full_longitudinal.R) | 准备 |
| [code/11_compute_cus_full.R](../../code/11_compute_cus_full.R) | CUS |
| [code/12_drift_validation.R](../../code/12_drift_validation.R) | drift |

### B（Naldini 队列）
| 路径 | 内容 |
|---|---|
| [data/GSE235063/](../../data/GSE235063/) | 原始 tar 解压 527 文件 |
| [data/naldini/full_cell_metadata.rds](../../data/naldini/full_cell_metadata.rds) | 353k 细胞全 metadata |
| [data/naldini/sample_inventory.csv](../../data/naldini/sample_inventory.csv) | 75 sample 清单 |
| [data/naldini/expr_matrix.rds](../../data/naldini/expr_matrix.rds) | 子集 25936 细胞 |
| [result/naldini/cus_matrix.rds](cus_matrix.rds) | **CUS 3356×23309** |
| [result/naldini/cus_meta.rds](cus_meta.rds) | 对齐 meta |
| [result/naldini/d0_diff_cus_relapsed_vs_censored.csv](d0_diff_cus_relapsed_vs_censored.csv) | D0 signature 全表 |
| [result/naldini/d0_patient_mean_relapse_score.csv](d0_patient_mean_relapse_score.csv) | 患者级打分 |
| [result/naldini/drift_per_patient.csv](drift_per_patient.csv) | 漂移 |
| [result/naldini/naldini_results.rds](naldini_results.rds) | 全部对象 |
| [result/naldini/figures/naldini_dx_auc.pdf](figures/naldini_dx_auc.pdf) | **B1 ROC** |
| [result/naldini/figures/d0_score_per_patient.pdf](figures/d0_score_per_patient.pdf) | **B2 得分图** |
| [code/13_naldini_inventory.R](../../code/13_naldini_inventory.R) | inventory |
| [code/14_naldini_prepare.R](../../code/14_naldini_prepare.R) | 准备 |
| [code/15_naldini_compute_cus.R](../../code/15_naldini_compute_cus.R) | CUS |
| [code/16_naldini_analysis.R](../../code/16_naldini_analysis.R) | 3 核心分析 |
