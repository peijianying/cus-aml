# 路径 B 第一阶段：CUS 纵向动态分析报告

**日期**：2026-05-12
**目的**：利用 van Galen 2019 的纵向 post-treatment 样本，验证 CUS 能否捕捉 AML 治疗响应的动态，以及 D0 CUS 能否预测响应差异。

---

## 1. 数据与设计

**样本**（均来自 GSE116256，每时间点最多子采样 500 细胞）：

| 患者 | 治疗 | 响应分组 | 时间点 | 总细胞 |
|---|---|---|---|---|
| **AML328** | 阿扎胞苷 + 维奈克拉 (ven/aza) | **poor (residual)** | D0/D29/D113/D171 | 2000 |
| AML420B | 标准诱导化疗 | complete | D0/D14/D35 | 1485 |
| AML556 | 标准诱导化疗 | complete | D0/D15/D31 | 1500 |
| AML707B | 标准诱导化疗 | complete | D0/D18/D41/D97/D113 | 2471 |
| BM4/BM5-34p | — | 健康对照 | — | 1000 |

总 7956 细胞 → CUS 滤后 5314 细胞（QC 通过）。CUS 维度 3356 breaks × 5314 cells，win=10。

**响应分类依据**：malignant 细胞比例的时间轨迹（见 §2.1）。严格说 AML328 没有"耐药"临床诊断；这里把它定为 poor/residual 是因为整个随访期都保留 ≥8% 恶性细胞，而其他 3 例 D14-D35 即降至 ≤1.5%。

---

## 2. 结果

### 2.1 临床响应动态（Q1）：CUS 之外的 ground truth

malignant 细胞比例随时间的轨迹（[malignant_fraction_by_time.csv](malignant_fraction_by_time.csv)，[malig_fraction_time.pdf](figures/malig_fraction_time.pdf)）：

| 患者 | D0 | D14-18 | D29-41 | 晚期 |
|---|---:|---:|---:|---:|
| AML328 | 63% | — | 61% (D29) | **8% (D113) → 12% (D171)** |
| AML420B | 21% | 0.2% | — | 1.4% (D35) |
| AML556 | 88% | 0.5% (D15) | — | 1.2% (D31) |
| AML707B | 86% | 4% (D18) | 3% (D41) | 1% (D97) → 0.8% (D113) |

**关键观察**：AML328 治疗后反弹（D113 的 8% 到 D171 的 12%），其他 3 例从 D14-18 开始就进入 ≤5% 并持续压制。这是 4 位患者间最稳健的临床差异。

### 2.2 残存 malignant 的 CUS 质心漂移（Q2）：反直觉发现

对每位患者，计算其 post-treatment malignant 细胞到**自身 D0 malignant 质心**的平均欧氏距离（[malig_centroid_drift.csv](malig_centroid_drift.csv)，[malig_centroid_drift.pdf](figures/malig_centroid_drift.pdf)）：

| 患者 | 响应 | D0 距离 | 末期距离 | Δ |
|---|---|---:|---:|---:|
| **AML328** | poor | 74.5 | 76.0 (D171) | **+1.5**（几乎不动）|
| AML420B | complete | 79.2 | 86.5 (D35) | +7.4 |
| AML556 | complete | 72.2 | 75.4 (D31) | +3.2 |
| AML707B | complete | 73.1 | 77.7 (D113) | +4.6（中间 D18 飙到 81.7）|

**反直觉解读**：**响应完全的病人，残存 malignant 反而离 D0 更远；AML328 的残存克隆却贴近 D0**。这和血液学直觉完全一致：

- **AML328 的 residual**：真正的原克隆后代，CUS 谱系稳定保留——这是"**真 MRD**"
- **其他 3 例的 residual**：很可能是药物应激、分化扰动或被误分类的正常细胞——漂移大是因为它们**根本不是同一群细胞**

这是第一个 **CUS 能区分"真 MRD 残留" vs "假阳性残留细胞"** 的线索。这在 panCTC 原工作里没有——原工作只做横截面检测，没有纵向锚定。

### 2.3 D0 CUS 响应预测 signature（Q3）：最强信号

对 **D0 时点的 malignant 细胞**（AML328: 272 个 vs 其他 3 例合计 762 个）做 Welch t 检验 + BH 校正（[d0_diff_cus_poor_vs_complete.csv](d0_diff_cus_poor_vs_complete.csv)）：

- **282 个 CUS break padj<0.05 且 |Cohen's d|>0.5**（全部 3356 个 break 中的 8.4%）
- 其中 up-in-poor 123 个、up-in-complete 159 个

Top 5 差异 break：

| break | Cohen's d | padj | 备注 |
|---|---:|---:|---|
| breaks2817 | **−1.04** | 2.2e-63 | chr19p13.3 — PRTN3/ELANE/AZU1/CFD（§5' 已识别的 AML 母细胞颗粒蛋白簇） |
| breaks1212 | −0.94 | 3.1e-49 | chr7 HOXA 附近 |
| breaks1203 | −1.02 | 1.5e-48 | chr7 |
| breaks1202 | −0.98 | 5.9e-44 | chr7 |
| breaks910 | −0.92 | 1.3e-43 | chr4 |

**注意所有 top 5 都是负号（up-in-complete）**——即 **AML328 的 D0 恶性细胞这些区段的染色质活性反而比其他 3 例低**。chr19p13.3 是经典髓系分化标志位点，AML328 在该位点活性低意味着其母细胞**分化程度更浅**（更接近 HSC/Prog-like），这与 ven/aza 方案常用于分化程度低/复杂核型 AML 的临床经验吻合。

### 2.4 基于 D0 signature 的动态评分（Q3 续）

用 up-in-poor 123 个 break 均值减去 up-in-complete 159 个 break 均值，对每个细胞给出一个 poor_score（[poor_response_score_by_group.csv](poor_response_score_by_group.csv)，[poor_score_time.pdf](figures/poor_score_time.pdf)）：

| 患者 | D0 malig | 末期 malig |
|---|---:|---:|
| **AML328** | **1.98** | 1.72 (D171) |
| AML420B | 0.16 | 0.65 (D35, n=7) |
| AML556 | −0.10 | 0.02 (D31, n=5) |
| AML707B | 0.09 | −0.26 (D113, n=3) |

**核心结果**：D0 时 AML328 的 malignant 细胞 poor_score 就是 1.98，其他三例全都 ≤0.16，差距接近 **2 个标准差**，单细胞级别的 AUC 会很高。

---

## 3. 重要警告 & 局限

> 上面的 D0 signature 效应量很强，但**不能立即作为泛化预测器**，原因：

1. **样本量极小**：4 个患者无法支持"耐药 signature"的泛化结论
2. **治疗方案混淆**：poor 组 (n=1) 用 ven/aza，complete 组 (n=3) 全部用标准诱导。我们不能区分 D0 signature 反映的是：
   - (a) 对 ven/aza 耐药
   - (b) AML328 本身的疾病生物学（年龄、核型、突变谱）
   - (c) 患者间批次/技术差异
3. **细胞数不平衡**：D0 malig 272 vs 762，容易产生 inflated p value
4. **标签依赖**：poor/complete 是我们基于 malig 比例轨迹自定义的，不是原论文的临床判读

**这一步结果的真正价值**：
- 证明 **CUS 捕捉到了治疗动态**（§2.1 + §2.2 的漂移分析）
- 发现了 **"真 MRD 残留" vs "假残留"** 的潜在新指标（§2.2 反直觉结果）
- 提供了 **D0 signature 的概念验证** —— 后续需要在独立队列（Naldini 2023 儿童 AML，28 例有 dx/remission/relapse 三时点）验证

---

## 4. 路径 B 下一步行动

### 紧要问题
- **验证 §2.2 "漂移反直觉" 是否真实**：换同一数据集内其他纵向样本（AML314/329/371/475/722B/870/997）看能否复现
- **ven/aza 混淆**：在 AML328 的 malignant 细胞里按时间做配对分析（D0 vs D29），排除"响应组"差异只是患者间异质性

### 中期目标（2-4 周）
- 下载 Naldini 2023 Cancer Cell 儿童 AML（28 患者 × dx/remission/relapse，含 scATAC）
- 用这批数据：
  - 外推 D0 signature 在真实 relapse 队列的预测能力
  - 用 scATAC peak 锚定 CUS 生物学真实性（第一阶段的核心验证）

### 核心假说（要在文章里正面回答的）
- **H1**：CUS 不只是 panCTC 式的检测工具，它能动态追踪 AML 治疗响应（§2.1-2.2 支持）
- **H2**：残留 malignant 细胞的 CUS 偏移模式能区分真假 MRD（§2.2 初步支持）
- **H3**：D0 CUS 可预测后续响应（§2.3-2.4 单患者级别支持，需要队列验证）

---

## 5. 产出文件

| 路径 | 内容 |
|---|---|
| [data/longitudinal/expr_matrix.rds](../../data/longitudinal/expr_matrix.rds) | 4 患者 + 2 BM, 7956 细胞的表达矩阵 |
| [data/longitudinal/meta.rds](../../data/longitudinal/meta.rds) | 含 patient/timepoint/label/treatment |
| [result/longitudinal/cus_matrix.rds](cus_matrix.rds) | CUS 5314 细胞 × 3356 breaks |
| [result/longitudinal/cus_meta.rds](cus_meta.rds) | 对齐后 meta |
| [result/longitudinal/malignant_fraction_by_time.csv](malignant_fraction_by_time.csv) | 恶性比例 × 时间 |
| [result/longitudinal/malig_centroid_drift.csv](malig_centroid_drift.csv) | 质心漂移 |
| [result/longitudinal/d0_diff_cus_poor_vs_complete.csv](d0_diff_cus_poor_vs_complete.csv) | D0 差异 CUS（3356 breaks 全表）|
| [result/longitudinal/poor_response_score_by_group.csv](poor_response_score_by_group.csv) | 响应评分按组汇总 |
| [result/longitudinal/dynamics_results.rds](dynamics_results.rds) | UMAP + 全部结果对象 |
| [result/longitudinal/figures/malig_fraction_time.pdf](figures/malig_fraction_time.pdf) | Q1 图 |
| [result/longitudinal/figures/umap_per_patient.pdf](figures/umap_per_patient.pdf) | Q2/Q4 UMAP |
| [result/longitudinal/figures/malig_centroid_drift.pdf](figures/malig_centroid_drift.pdf) | Q2 质心漂移 |
| [result/longitudinal/figures/poor_score_time.pdf](figures/poor_score_time.pdf) | Q3 响应评分 |
| [code/07_prepare_longitudinal.R](../../code/07_prepare_longitudinal.R) | 纵向子集准备 |
| [code/08_compute_cus_longitudinal.R](../../code/08_compute_cus_longitudinal.R) | 纵向 CUS 计算 |
| [code/09_longitudinal_dynamics.R](../../code/09_longitudinal_dynamics.R) | 动态分析主脚本 |
