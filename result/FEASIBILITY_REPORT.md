# CUS 应用于 AML（血液肿瘤）可行性预实验报告

**日期**：2026-05-12
**目的**：评估 panCTC 的 CUS（chromatin unwinding state）特征在 AML（急性髓系白血病）单细胞 RNA-seq 数据上是否具备区分恶性母细胞与正常造血/免疫细胞的能力，为后续 MRD（微小残留病变）检测方向定调。

---

## 1. 数据与方法

**数据集**：[GSE116256](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116256)（van Galen et al., *Cell*, 2019）
- 3 个 D0 诊断期 AML 患者样本：AML556-D0、AML707B-D0、AML921A-D0
- 2 个健康骨髓对照：BM4、BM5-34p
- 平台：Seq-Well，提供作者整理好的 cell 级注释（`malignant`/`normal` 标签 + 细分细胞类型）

**预处理流程**：
- 子采样：每个分组 × label 类按比例下采到约 2000 细胞（防御 CUS-MCMC 步骤过慢）
- 经过 panCTC 的标准过滤（每细胞 ≥200 基因；每染色体 ≥5 基因），最终保留 **1506 cells × 3356 CUS breaks**

**CUS 算法**：忠实复刻 [panCTC](https://github.com/SiatBioInf/panCTC) 的 `Count2CUS.R`：
1. 表达矩阵按基因绝对位置排序
2. Freeman–Tukey 变换 + 去中心化
3. DLM(order=1) 沿染色体平滑
4. 滑窗 10 基因 + Poisson-Gamma 后验 MCMC（mc=500 次抽样）+ 单侧 t 检验
5. 输出每细胞 3356 个 −log10(p) 值（"染色质解旋"分数）

`copykat::annotateGenes.hg20` 替换为基于 panCTC 自带 `AllGeneSet.rda`（33575 基因 + 染色体坐标）的本地映射函数。

**评估方法**：
- UMAP（uwot, cosine, n_neighbors=30, min_dist=0.3）：CUS vs 表达（top 2000 HVG）的分布对比
- 5 折 CV + XGBoost（max_depth=6, eta=0.1, 200 rounds）：CUS vs 表达 对 malignant/normal 的二分类
- **两类任务**：
  - Task A：所有细胞（含健康 BM 正常对照）—— 经典 panCTC 场景
  - Task B：**仅 AML 患者内部**（malignant vs AML 体内同源正常免疫/造血细胞）—— 真正的 MRD 同源识别难度

---

## 2. 核心结果

### 2.1 分类性能（5-fold CV）

| 任务 | 特征 | AUC | Sens | Spec | Acc |
|---|---|---:|---:|---:|---:|
| 所有细胞（n=1506） | CUS | 0.960 | 0.882 | 0.909 | 0.898 |
| 所有细胞 | 原始表达 (HVG) | **0.982** | 0.937 | 0.929 | 0.932 |
| **AML 内同源**（n=909） | CUS | 0.907 | 0.954 | 0.605 | 0.853 |
| **AML 内同源** | 原始表达 (HVG) | **0.946** | 0.963 | 0.734 | 0.897 |

ROC 曲线见 [roc_compare.pdf](figures/roc_compare.pdf)，UMAP 见 [umap_cus_vs_expr.pdf](figures/umap_cus_vs_expr.pdf)。

### 2.2 关键观察

1. **CUS 在 AML 上是有判别力的**：所有细胞场景 AUC=0.960，AML 内同源场景 AUC=0.907——都远超随机（0.5）。
2. **CUS 在 AML 上输给原始表达**：表达 HVG 在两个任务上 AUC 都比 CUS 高 2–4 个百分点。这与 panCTC 原文的"CUS 优于表达"结论**完全相反**。
3. **同源识别明显更难**：从 Task A 到 Task B，CUS 的特异性从 0.909 跌到 **0.605**，说明 AML 母细胞与同体内正常髓系前体细胞的 CUS 谱有相当程度的混淆。

---

## 3. 解读：为什么 CUS 优势在血液肿瘤被削弱

panCTC 原场景的 CUS 优势建立在两个前提上：
- **跨平台跨批次稳定**：CUS 通过染色体滑窗 + MCMC 检验天然抑制单基因技术噪声
- **目标细胞与背景细胞跨胚层**：上皮源 CTC vs 血系 PBMC，染色体活性谱差异非常显著

而在 AML 场景：
- **目标与背景同胚层**：AML 母细胞与正常 HSPC/GMP 都是髓系，染色质开放区域高度重叠
- **CUS 把高分辨率信号"打包"成 3356 个段**：相当于一种平滑/降维，但当差异本身就稀疏且基因特异（如融合基因 RUNX1::RUNX1T1、CEBPA 调控区）时，这种打包反而稀释了关键信号
- **表达 HVG 的 2000 维包含了髓系特异性 marker**（如 MPO、CD33、IL3RA、HOXA9、MEIS1 等），对 AML 鉴别的信号更直接

这与我们之前对 **同源细胞** 的判断完全吻合——panCTC 思路的"跨胚层"优势在血液肿瘤上发挥不出来。

---

## 4. 对 MRD 场景的推论

MRD 比 Task B 更难：
- Task B 已经是 AML D0 高肿瘤负荷（malignant ≈ 71%），尚有 39.5% 假阳性率（特异性 0.605）
- MRD 场景肿瘤比例 <0.1%，按当前 CUS 特异性，假阳性率会淹没真阳性

**结论：直接套用 panCTC 思路到 AML MRD 不可行**。要走通，至少需要其中之一：

1. **CUS 的同源细化**：用恶性 vs 正常 HSPC 的差异 CUS 段做特征选择（panCTC 用的是 immune vs cancer 通用集），可能能把 Task B 的特异性提上去
2. **CUS + 表达 / CUS + CNV 多视图融合**：CUS 抑制噪声，表达 HVG 提供髓系特异性
3. **改换目标**：把"识别 AML 母细胞"换成"识别 *AML 母细胞中具有特定分化阻滞特征* 的子群体"——这种亚群分类对 CUS 的连续性建模更友好

---

## 5. Go/No-Go 建议

| 路径 | 推荐度 | 理由 |
|---|---|---|
| **直接复用 panCTC pretrained model 检测 AML** | ❌ 不推荐 | 训练集没有血液肿瘤，模型 1 的免疫 vs 癌通用特征对 AML 失效 |
| **用 CUS 作为单一特征训练 AML MRD 模型** | ⚠️ 不推荐 | 同源识别特异性不足，MRD 假阳性会爆炸 |
| **CUS + 表达/CNV 多视图融合 + AML 专用 CUS 特征筛选** | ✅ 值得做 | 保留 CUS 的"染色质代理"概念优势，同时补齐特异性 |
| **换方向：用 CUS 做 AML 亚型分层 / 治疗响应预测** | ✅ 值得做 | 这类任务不需要绝对二分类，CUS 的连续性建模可发挥优势 |

**下一步建议**：
- 如果想继续做检测方向：在 AML 内部做 differential CUS 分析，找出真正区分 malignant 与 normal myeloid 的 break 段，重新训练专用分类器
- 如果想做分型：直接用现有 CUS 矩阵跑 AML 内部聚类，看能否复现 van Galen 报告的 HSC-like / Prog-like / GMP-like / Mono-like 等亚型，并对比表达聚类的稳定性

---

## 5'. 追加实验：AML 专用差异 CUS 特征选择

> 针对第 4 节"路径 3"的可行性验证：用 AML 内部差异 CUS 段重训专用分类器，能否把 Spec 拉起来？

### 5'.1 设计

- 范围：仅 AML 患者样本内 909 个细胞（malignant=646, normal=263），即原 Task B
- 差异分析：Welch t 检验 + Benjamini-Hochberg 校正 + Cohen's d 效应量
- 5 折 CV 内部做特征选择（避免泄露），按 `padj` 升序 + `|d|` 降序排序，取 top-K
- 三组对照：全部 3356 breaks / top-K 差异 breaks（K=100/300/600）/ 随机 300 breaks
- 模型同前：XGBoost (max_depth=6, eta=0.1, 200 rounds)

### 5'.2 结果

| 特征集 | 数量 | AUC | Sens | Spec | Acc |
|---|---:|---:|---:|---:|---:|
| 全部 CUS | 3356 | 0.915 | 0.944 | 0.616 | 0.849 |
| Top 100 diff | 100 | 0.878 | 0.923 | 0.620 | 0.835 |
| **Top 300 diff** | **300** | **0.908** | **0.933** | **0.643** | **0.849** |
| Top 600 diff | 600 | 0.905 | 0.930 | 0.639 | 0.846 |
| Random 300 | 300 | 0.851 | 0.921 | 0.525 | 0.806 |

ROC 见 [roc_diffcus_aml_only.pdf](figures/roc_diffcus_aml_only.pdf)，火山图见 [volcano_diff_cus.pdf](figures/volcano_diff_cus.pdf)。

差异 CUS 段在染色体上的分布（`padj<0.01 & |d|>0.5`，共 165 个）：见 [chrom_distribution_sig_breaks.pdf](figures/chrom_distribution_sig_breaks.pdf)，主要富集在 chr19p、chr4q、chr2p、chr11q。

### 5'.3 关键观察

1. **差异筛选的"净增益"很小**：Top 300 vs 全 CUS，Spec 仅 +2.7pp（0.616 → 0.643），AUC 几乎持平。
2. **但差异特征不是噪声**：Top 300 显著优于 Random 300（AUC 0.908 vs 0.851，Spec 0.643 vs 0.525）—— 证明差异 break 确实捕捉到了真信号，瓶颈不在特征筛选环节。
3. **生物学合理性强**：Top differential breaks 命中已知 AML 相关基因座：
   - **chr19p13.3** (breaks2817/2818，最强差异，malignant 上调)：含 **PRTN3, ELANE, AZU1, CFD** —— 全是中性粒/原始粒细胞颗粒蛋白，AML 母细胞典型髓系分化标志
   - **chr4q31** (breaks839/840/836，malignant 下调)：含 **FBXW7, EDNRA, ARHGAP10** —— FBXW7 是 AML 已知肿瘤抑制基因，下调与白血病转化一致
   - **chr18q21** (breaks2797，malignant 下调)：含 **MALT1, ALPK2**
   - **chr2p16** (breaks376，malignant 下调)：含 **ASB3, GPR75-ASB3**
   - 详细列表见 [top30_diff_breaks_annotated.csv](top30_diff_breaks_annotated.csv)

### 5'.4 结论：瓶颈不在特征，在 CUS 表征本身

- CUS 的 10-基因滑窗 + MCMC 段检验在跨胚层场景（panCTC 原文）能稀释噪声、放大信号，但在 AML 同源场景，**关键差异基因（如 PRTN3、FBXW7）正是被 10 个邻居基因"稀释"的对象** —— 因为同窗口里大多数基因在两组中表达模式相似。
- 即使精确选出生物学正确的差异段，模型也只能把 Spec 从 0.616 提到 0.643，离 MRD 场景所需的 >0.99 仍差 35 个百分点以上。
- **推论：CUS 单一特征路线对 AML MRD 不可行**。要走通 CUS 路线，必须改特征定义：
  - 缩窗（从 10 基因 → 3-5 基因）：可能放大单基因效应，但失去原文的去噪优势，需要重新评估
  - 自适应窗（按基因密度/已知调控元件聚类）：技术上复杂
  - 或回到第 4 节的"路径 3 多视图融合"或"路径 4 亚型分层"

---

## 5''. 追加实验：CUS 滑窗大小扫描（win=3/5/10）

> 针对第 5'.4 节假设"瓶颈在 10-基因滑窗"做直接验证：缩窗能否放出 PRTN3、FBXW7 等关键基因的单基因信号，并把分类性能拉起来？

### 5''.1 设计

- 同一个 1506 细胞子集（来自 02 输出 `expr_matched.rds`，已过滤后的细胞）
- 复用 02 的 `Count2CUS_local`，重新跑 **win=3** 和 **win=5**（win=10 直接复用）
- 输出 CUS 维度：win=3 → **11190 breaks**；win=5 → **6714 breaks**；win=10 → 3356 breaks
- 两层评估：
  1. **分类性能**：5 折 CV w/ XGBoost，"all" vs "top300 diff"（同 5'.1 流程）
  2. **关键基因信号强度**：把 10 个经典 AML 相关基因（PRTN3、ELANE、AZU1、CFD、FBXW7、EDNRA、MPO、CD33、HOXA9、MEIS1）映射到其所在 break，看 Cohen's d 在 win=3/5/10 间的变化

### 5''.2 结果：分类性能（Task B AML-only）

| win | 特征数 | 设置 | AUC | Sens | **Spec** | Acc |
|---:|---:|---|---:|---:|---:|---:|
| 3 | 11190 | all | 0.915 | 0.957 | 0.605 | 0.855 |
| 3 | 300 | top300 diff | 0.914 | 0.947 | **0.658** | 0.864 |
| 5 | 6714 | all | 0.914 | 0.958 | 0.631 | 0.864 |
| 5 | 300 | top300 diff | 0.888 | 0.929 | 0.639 | 0.845 |
| 10 | 3356 | all | 0.915 | 0.944 | 0.616 | 0.849 |
| 10 | 300 | top300 diff | 0.904 | 0.933 | 0.620 | 0.843 |

见 [winsize_sweep_perf.pdf](figures/winsize_sweep_perf.pdf)。**缩窗的分类性能净增益微弱**——AUC 在 0.888–0.915 之间漂动，Spec 最高也只到 0.658（win=3 top300 比 win=10 top300 高 3.9pp）。

### 5''.3 结果：关键基因信号强度（Cohen's d）

完整表见 [key_genes_diff_by_winsize.csv](key_genes_diff_by_winsize.csv)。

| Probe gene | win=10 d | win=5 d | win=3 d | 解读 |
|---|---:|---:|---:|---|
| PRTN3 / ELANE / AZU1 | +0.94 | +0.89 | **+1.08** | chr19p13.3 颗粒蛋白簇，本来就强，缩窗再放大 |
| CFD | +0.89 | +0.85 | **+1.03** | 同一染色体段 |
| HOXA9 | +0.26 | +0.27 | **+0.43** | **被稀释信号被救出**：padj 从 3e-4 → 1e-7 |
| FBXW7 | **−0.81** | −0.84 | −0.69 | 反例：win=10 反而最强（邻居为非编码 RNA，"陪跑"为正） |
| EDNRA | **−0.65** | −0.59 | −0.40 | 同 FBXW7，缩窗反而削弱 |
| MEIS1 | −0.07 | −0.01 | +0.18 | 弱信号，缩窗也救不出来 |
| MPO / CD33 | ≈0 | ≈0 | ≈0 | **CUS 完全看不见**：差异在表达调控层，染色质活性无变化 |

见 [key_genes_winsize.pdf](figures/key_genes_winsize.pdf)。

### 5''.4 关键观察

1. **缩窗的"救信号"效果是真实的，但局限于特定基因**：HOXA9 被显著救出（d 65% 放大），PRTN3 类强信号被进一步放大；但 FBXW7、EDNRA 反而减弱。
2. **关键 AML marker 在 CUS 上根本不存在**：MPO、CD33、MEIS1 在任何 win 下 Cohen's d 都 <0.2 —— 这些基因在 AML 母细胞 vs 正常 myeloid 上的差异主要发生在 *表达水平* 而非 *染色质活性*（如转录因子精细调控、剪接、稳定性），CUS 的"局部窗口活性总和"度量从根本上抓不到。
3. **分类性能与单基因信号脱钩**：缩窗后 HOXA9 等若干基因信号变强，但分类器 AUC/Spec 几乎不变。说明 XGBoost 在 win=10 下已经从 3356 个粗 break 里"凑出"了大致等价的判别力，缩窗增加的细分辨率换来的是更多噪声维度。

### 5''.5 结论：CUS 度量本身的天花板

**CUS 框架对 AML 同源识别有一个结构性天花板：AUC ≈ 0.91，Spec ≈ 0.65**。这一上限既不靠特征筛选（§5'）也不靠缩窗（§5''）能突破，因为：

- CUS 衡量的是 **染色质活性区域的局部浓度**（−log10(p) of MCMC posterior），适合鉴别"整体染色质状态显著重排"的细胞类型（如上皮 vs 血系、增殖 vs 静息）
- 但 AML 母细胞与正常 myeloid 的差异主要是 **关键单基因的精细表达调控**（MPO、CD33、MEIS1 这类），不伴随大段染色质打开/关闭
- 哪怕滑窗缩到 3 基因，CUS 仍是"窗口内 3 个基因的 Freeman-Tukey 变换后均值与 baseline 的差异"，对 MPO、CD33 这种孤立信号几乎无能为力

**最终建议**：要在 AML 上使用 CUS 概念，必须**改造特征定义**——把"染色质活性区域浓度"换成"染色质活性 + 关键基因表达"的混合度量，或彻底转向第 4 节的"亚型分层"等不需要绝对二分类的场景。

---

## 5'''. 追加实验：CUS + 表达 HVG 多视图融合

> 检验 §5''.5 提出的"混合度量"假说：把 CUS 的"染色质活性"与 HVG 的"单基因表达"拼起来，能否突破各自天花板？

### 5'''.1 设计

- 同 Task B（AML 内 909 细胞，malig=646 / norm=263）
- 5 折 CV，**特征选择全部在 fold 内做**（避免泄露）
- 4 路对比：
  1. **CUS-only**：CUS top 300 差异 break
  2. **HVG-only**：表达 log-norm 后按差异 t 检验取 top 300 基因（即"HVG 但用判别力排序"）
  3. **Early fusion**：CUS 300 + HVG 300 拼成 600 维一起喂 XGBoost
  4. **Late fusion**：两个独立 XGBoost，预测概率取平均
- 显著性：以 HVG-only 为基线，对每个融合做 McNemar 检验

### 5'''.2 结果：性能对比

| 模型 | AUC | Sens | **Spec** | Acc |
|---|---:|---:|---:|---:|
| CUS only (300) | 0.899 | 0.930 | 0.631 | 0.844 |
| **HVG only (300)** | **0.954** | **0.963** | **0.741** | **0.899** |
| Early fusion (600) | 0.944 | 0.947 | 0.738 | 0.887 |
| Late fusion (avg) | 0.944 | 0.961 | 0.711 | 0.889 |

McNemar 检验：
- Early vs HVG-only：p = 0.118（无显著差异）
- Late vs HVG-only：p = 0.253（无显著差异）

见 [roc_fusion.pdf](figures/roc_fusion.pdf)、[fusion_bar.pdf](figures/fusion_bar.pdf)。

### 5'''.3 关键观察

**融合不仅没突破 HVG 天花板，反而略差**——AUC 0.944 vs 0.954（−1pp），Spec 几乎持平或略低。这是个比预想更硬的结果。

**特征重要性透露原因**（见 [fusion_imp_source.pdf](figures/fusion_imp_source.pdf)）：
- 早融合 600 维里，HVG 贡献 **67% 总 Gain**，CUS 仅 33%
- Top 30 特征里 21 个是 HVG，只有 9 个 CUS
- Top 1：`HVG_CFD`（单基因 Gain=1.01，独占鳌头）—— CFD 在 CUS 火山图里也是最强差异之一，但表达层信号更直接、更纯净

**这意味着 CUS 提供的信号几乎完全被 HVG 覆盖**。CUS 排第一的 `breaks2817` 含 PRTN3/ELANE/AZU1/CFD，而 HVG 直接拿到了 `HVG_CFD`、`HVG_ELANE`，后者分辨率更高、噪声更小。

### 5'''.4 误判分析：天花板的真实位置

按细胞类型看假阳性率（[fusion_fpr_celltype.pdf](figures/fusion_fpr_celltype.pdf)，[fusion_fp_by_celltype.csv](fusion_fp_by_celltype.csv)）：

| celltype | n | HVG FPR | Early FPR | Late FPR |
|---|---:|---:|---:|---:|
| Plasma | 58 | 0.017 | 0.034 | 0.052 |
| B | 37 | 0.216 | 0.351 | 0.378 |
| NK | 22 | 0.227 | 0.227 | 0.227 |
| HSC | 22 | 0.409 | 0.273 | 0.500 |
| Prog | 11 | 0.455 | 0.364 | 0.364 |
| GMP | 10 | 0.500 | 0.500 | 0.600 |
| **Mono** | **11** | **1.000** | **1.000** | **0.909** |
| **cDC** | **7** | **1.000** | **0.857** | **1.000** |
| **ProMono** | **4** | **1.000** | **1.000** | **1.000** |

假阳性几乎全部集中在 **成熟髓系细胞（Mono / ProMono / cDC）和早期髓系祖细胞（HSC / Prog / GMP）**。这些细胞和 AML 母细胞共享几乎全部分化谱系标志（MPO、CD33、ELANE、CFD…），HVG 也分不开它们。

**这是问题的本质**：AML 母细胞被 van Galen 标注为 "GMP-like / Mono-like / Prog-like" 等"-like"分型，恰恰是因为它们 **就是看起来像** 正常对应细胞类型，只在分化阻滞 + 少量驱动突变上不同。任何依赖转录组（无论 CUS 还是 HVG）的方法在这些类别上都会撞墙——因为正常 GMP 和 GMP-like AML 母细胞在转录层面就是相似的。

### 5'''.5 结论：CUS 的"信息独立性"假说不成立

> **核心发现：在 AML 同源识别任务中，CUS 提供的信号是 HVG 信号的子集，没有互补性。**

具体表现：
1. CUS-only 性能（AUC 0.90）严格 < HVG-only（AUC 0.95）
2. 融合后 AUC 不升反降，且与 HVG-only 在统计上无显著差异
3. XGBoost 自己用 67% 的"信任度"投给了 HVG 特征
4. 假阳性集中在转录层面就难以区分的成熟/未成熟髓系正常细胞——这部分错误 *任何转录组特征都改不了*

**对 panCTC → 血液肿瘤迁移路线的最终结论**：

| 路线 | 状态 |
|---|---|
| 直接复用 panCTC pretrained model | ❌ |
| 单 CUS 重训 AML 分类器 | ❌（§5）|
| AML 专用差异 CUS 特征筛选 | ❌（§5'）|
| CUS 缩窗（3/5 基因） | ❌（§5''）|
| CUS + HVG 多视图融合 | ❌（§5'''，本节）|

**所有"在转录组层面拯救 CUS"的路径都已被走完且证伪**。要继续这个方向，必须引入 *转录组之外* 的信息：
- **CNV** 单细胞推断（如 inferCNV / copyKAT）：白血病通常 CNV 较少，但 t(8;21)、inv(16)、复杂核型 AML 可见
- **突变检测**：如 GoT-seq、scTAM-seq 等单细胞突变分型（FLT3-ITD、NPM1c、IDH1/2、DNMT3A）
- **分化轨迹偏离度**：用正常造血参考做"分化偏移"打分，AML 母细胞系统性偏离正常分化轨迹

或者——如第 4 节"路径 4"建议——彻底换赛道到 AML 亚型分层 / 治疗响应预测，那是 CUS 这种连续度量更适合的任务。

---

## 6. 产出文件

| 路径 | 内容 |
|---|---|
| [data/subset/expr_matrix.rds](data/subset/expr_matrix.rds) | 5 样本合并 count 矩阵（27899 基因 × 3917 细胞） |
| [data/subset/meta.rds](data/subset/meta.rds) | 细胞元信息 |
| [result/cus_matrix.rds](result/cus_matrix.rds) | CUS 矩阵 win=10（3356 × 1506） |
| [result/cus_matrix_win5.rds](result/cus_matrix_win5.rds) | CUS 矩阵 win=5（6714 × 1506） |
| [result/cus_matrix_win3.rds](result/cus_matrix_win3.rds) | CUS 矩阵 win=3（11190 × 1506） |
| [result/cv_summary.csv](result/cv_summary.csv) | Task A/B 5 折 CV 汇总 |
| [result/cv_results.rds](result/cv_results.rds) | 每折预测概率 |
| [result/diff_cus_aml.csv](result/diff_cus_aml.csv) | AML 内部全 CUS 差异分析（3356 breaks） |
| [result/top30_diff_breaks_annotated.csv](result/top30_diff_breaks_annotated.csv) | Top 30 差异 break 染色体坐标+基因 |
| [result/cv_diffcus_summary.csv](result/cv_diffcus_summary.csv) | 差异 CUS 特征选择 CV |
| [result/cv_diffcus_results.rds](result/cv_diffcus_results.rds) | 差异 CUS 实验每折预测 |
| [result/cv_winsize_summary.csv](result/cv_winsize_summary.csv) | win=3/5/10 CV 汇总 |
| [result/key_genes_diff_by_winsize.csv](result/key_genes_diff_by_winsize.csv) | 关键基因在不同 win 下差异强度 |
| [result/fusion_summary.csv](result/fusion_summary.csv) | **多视图融合 CV 汇总** |
| [result/fusion_results.rds](result/fusion_results.rds) | **融合实验每折 4 模型预测** |
| [result/fusion_feature_importance.csv](result/fusion_feature_importance.csv) | **融合 XGBoost 特征重要性（CUS vs HVG 来源）** |
| [result/fusion_fp_by_celltype.csv](result/fusion_fp_by_celltype.csv) | **按细胞类型的假阳性分布** |
| [result/figures/umap_cus_vs_expr.pdf](result/figures/umap_cus_vs_expr.pdf) | UMAP 对比图 |
| [result/figures/roc_compare.pdf](result/figures/roc_compare.pdf) | ROC 曲线 (Task A/B) |
| [result/figures/volcano_diff_cus.pdf](result/figures/volcano_diff_cus.pdf) | 差异 CUS 火山图 |
| [result/figures/chrom_distribution_sig_breaks.pdf](result/figures/chrom_distribution_sig_breaks.pdf) | 显著差异 break 染色体分布 |
| [result/figures/roc_diffcus_aml_only.pdf](result/figures/roc_diffcus_aml_only.pdf) | 5 种特征策略 ROC |
| [result/figures/winsize_sweep_perf.pdf](result/figures/winsize_sweep_perf.pdf) | win=3/5/10 性能扫描 |
| [result/figures/key_genes_winsize.pdf](result/figures/key_genes_winsize.pdf) | 关键基因 Cohen's d vs win |
| [result/figures/roc_fusion.pdf](result/figures/roc_fusion.pdf) | **4 模型 ROC** |
| [result/figures/fusion_bar.pdf](result/figures/fusion_bar.pdf) | **4 模型 4 指标条形图** |
| [result/figures/fusion_imp_source.pdf](result/figures/fusion_imp_source.pdf) | **早融合特征重要性按来源** |
| [result/figures/fusion_fpr_celltype.pdf](result/figures/fusion_fpr_celltype.pdf) | **按细胞类型的假阳性率** |
| [code/01_prepare_subset.R](code/01_prepare_subset.R) | 子集准备 |
| [code/02_compute_cus.R](code/02_compute_cus.R) | CUS 计算（复刻 panCTC Count2CUS） |
| [code/03_eval_separability.R](code/03_eval_separability.R) | UMAP + Task A/B 分类评估 |
| [code/04_diff_cus_and_classifier.R](code/04_diff_cus_and_classifier.R) | 差异 CUS 分析 + 专用分类器 |
| [code/cus_utils.R](code/cus_utils.R) | CUS 计算工具函数 |
| [code/05_cus_winsize_sweep.R](code/05_cus_winsize_sweep.R) | win=3/5/10 滑窗扫描 |
| [code/06_multiview_fusion.R](code/06_multiview_fusion.R) | **CUS + HVG 多视图融合** |
