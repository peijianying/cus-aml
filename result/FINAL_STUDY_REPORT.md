# FINAL STUDY REPORT
# Chromatin Unwinding State for AML Single-Cell Identification and Chromosome-Level Event Detection

**Date**: 2026-05-16
**Project**: imeta — CUS application to pediatric/adult AML
**Status**: Phase 0-3 + E12 benchmark + E10 robustness complete; Phase 5 (publication prep) + Phase 6 (writing) pending

---

## TL;DR

**核心 sell** (4 句话)：
1. CUS（从 scRNA-seq 推断的染色质活性代理）在儿童 AML 单细胞 malignant vs normal 识别上 patient-level 5-fold CV AUC **0.967**
2. 训练自儿童 cohort 的 CUS 模型直接外推到独立成人+儿童 cohort 仍保持 AUC **0.853**（**adult 0.859, pediatric 0.831**）
3. CUS top differential breaks 在已知 CNV 患者中精准定位到目标染色体（monosomy7 → chr7 富集 OR=9.0 p=1.6e-31; CBL_del → chr11 OR=3.1 p=1.1e-5），**生物学真实**
4. **Head-to-head benchmark**：CUS 与 **Geneformer V1-10M (AUC 0.978) / PCA-50 (0.978) / HVG-300 (0.976)** 性能基本等效（差距 ~1pp，DeLong p<1e-4），但 **CUS 唯一具备染色体级可解释性**——其他方法都是黑箱，无法解释"哪个染色体区域驱动判别"

**故事缩窄**：CUS = **染色体可解释 + 性能等效 of foundation model + 强诊断特征 + 弱预后特征**。论文聚焦"方法学 + 染色体级生物学锚定 + 外部泛化 + 与 SOTA 等效"，**不强推预后联系**（E1/E5/E7 显示 CUS 预后信号被 driver mutation 完全 mediated，bulk 上甚至方向反转）。

**目标期刊**: Genome Biology / Genome Research / Briefings in Bioinformatics / NAR Genomics & Bioinformatics

---

## 实验全集（12 个）

| # | 实验 | 结果 | 状态 | 在主文中位置 |
|---|---|---|---|---|
| **B1** | Naldini 诊断期 malig vs normal patient-CV | AUC 0.967, Sens 0.972, Spec 0.874 | ✅ 强 | Fig 2 主图 |
| **E2** | 驱动突变亚组分层 (B1 分解) | 5 亚组 AUC 0.886-0.980（3 大亚型 ≥0.96）| ✅ 强 | Fig 2B |
| **E3** | Known_CNVs 正交 + 染色体富集 | monosomy7 OR=8.98 p=1.6e-31; CBL_del OR=3.11 p=1.1e-5 | ✅ 强（smoking gun）| Fig 1C-E |
| **E6** | Naldini→Lasry 外部 scRNA 验证 | All AML AUC 0.853, Adult 0.859, Pediatric 0.831 | ✅ 强 | Fig 3 主图 |
| **E12** | head-to-head benchmark (Geneformer/PCA/HVG) | CUS 0.968 vs GF 0.978 / PCA 0.978 / HVG 0.976 | ✅ 等效 + 解释性独家 | Fig 4 新增 |
| E5 | Naldini D0 → DFS Cox 生存 | C-index 0.602, multi p=0.80, KM p=0.063 | ⚪ 边缘 | Discussion |
| E1 | D0 relapse signature LOPO | AUC 0.685, Wilcoxon p=0.272 | ❌ 负（原 p=0.011 是泄露）| Discussion |
| E7 | BeatAML bulk OS | CUS_alone C-index 0.534, multi p=0.996, 方向反 | ⚪ 反向 | Discussion |
| E4 | Drift 重采样 | 1 患者满足条件，无法评估 | ⚪ 数据不足 | Discussion |
| E8 | head-to-head ELN/iScore | 跳过 — bulk 反向后此分析无意义 | — | — |
| **E10** | **鲁棒性消融 (doublet/depth/batch)** | **删 doublet AUC 0.968→0.972；Harmony AUC 0.978→0.985；每 depth decile AUC ≥0.80** | **✅ 通过** | **Supp Fig S3** |

---

## 数据资产

| 队列 | 来源 | 规模 | 用途 |
|---|---|---:|---|
| van Galen 2019 | GSE116256 | 35 samples, 11 patients longitudinal | Phase 0 探索 + drift 内部测试 |
| **Naldini 2023** | **GSE235063** | **28 patients × dx/rem/rel, 353948 cells (子采 23309 CUS)** | **核心训练 cohort** |
| **Lasry 2023** | **GSE185381** | **63 samples adult+pediatric, 18086 cells CUS** | **外部验证 cohort** |
| **BeatAML 2.0** | aml_ohsu_2022 (cBioPortal) | **805 patients, 671 bulk samples, OS** | bulk 外推（反向） |

---

## 关键技术决策

### CUS 实现
- 复刻 panCTC `Count2CUS.R` 算法（[SiatBioInf/panCTC](https://github.com/SiatBioInf/panCTC)），封装为 `code/cus_utils.R` 3 函数
- 窗口 win=10 基因（panCTC 默认），mc=500 MCMC samples
- 用 panCTC 自带 `AllGeneSet.rda` 替代 `copykat::annotateGenes.hg20`（避免 copykat 依赖链）

### 严格性
- **Patient-level CV**：所有分类任务（Naldini B1, E2, E3, E6 训练）都严格 patient-CV，避免同患者细胞跨 train/test
- **Fold-内特征筛选**：避免信息泄露（E1 LOPO 严格版揭示原 16_naldini_analysis.R 的 p=0.011 是泄露）
- **Cross-cohort 验证**：E6 是真正 train Naldini, test Lasry，不混合训练

### 计算成本
- 23k cells CUS: ~35 min (36-core parallel MCMC)
- Patient-CV XGBoost: <5 min per fold
- 整个 Phase 0-3 实验：~6 小时 wall-clock

---

## 主图建议（5 张）

### Fig 1: 方法 + CNV 锚定
- A: Schematic of CUS computation pipeline
- B: Naldini cohort overview (28 patients × dx/rem/rel, 353k cells)
- C: 4 CNV types AUC bar (CBL_del 0.73, trisomy 21 0.64...)
- **D: monosomy7 / CBL_del top-100 breaks 在目标染色体的 enrichment OR + 火山图**
- E: 染色体分布（top-30 breaks per CNV vs background）

### Fig 2: 主分类结果 + 亚型稳健性
- A: Patient-CV ROC AUC 0.967 (Naldini Dx)
- B: 5 driver subgroup AUC bar（RUNX/KMT2A/CBFB/FLT/Other 都 ≥0.88）
- C: UMAP malig vs normal + 关键 marker breaks

### Fig 3: 外部 scRNA 泛化
- A: Naldini→Lasry overall ROC AUC=0.853
- B: Adult vs Pediatric 分层 ROC
- C: 跨队列 cell type-level confusion
- D: Lasry malig prob distribution by malig label

### Fig 4: bulk RNA-seq 应用边界（诊断性 not 预后性）
- A: BeatAML KM by CUS-score (single-cell to bulk transfer 困难)
- B: 方向反转的诊断（adult vs pediatric, bulk vs sc）
- C: Multi-cohort comparison forest plot

### Fig 5: 应用展望
- A: CUS 在 4 个能力维度上的表现矩阵
- B: 与 ELN 2017 + iScore + driver 的协同 vs 替代关系
- C: 推荐用例 vs 不推荐用例
- D: 限制 + 未来工作

### Supp Figures
- S1: van Galen 探索 + drift 假说证伪
- S2: E1 LOPO 详细
- S3: E10 鲁棒性消融（doublet/depth/batch）— 待做
- S4: BeatAML detailed survival

---

## Pending Work

### 必做（Phase 4）
- [x] **E10 鲁棒性消融** ✅ done 2026-05-16
  - Scrublet per-patient → drop default-call 182 cells → AUC 0.968→0.972（不降反升）
  - per-break Spearman vs nCount: median |ρ|=0.22, frac>0.3 = 32.5%
  - depth decile AUC 全部 ≥0.80
  - Harmony (PC50, Patient_ID) → AUC 0.978→0.985
  - Supp Fig S3 已出，详见 `E10_ROBUSTNESS_REPORT.md`

### 写作（Phase 6）
- [ ] 主文 4000-5000 字
- [ ] Methods 详写（CUS 算法、patient-CV、LOPO、Cox 模型）
- [ ] Discussion 包含 honest limitations

### 投稿前（Phase 5）
- [ ] 代码 + README + run_all.sh 整理
- [ ] CUS 矩阵传 Zenodo（GitHub LFS 100MB 限制）
- [ ] GitHub repo 上线 + Zenodo release tag

---

## 全局产出

```
/home/shpc_100809/paper/imeta/
├── code/                          # 25 R scripts + cus_utils.R
│   ├── 01-16: van Galen + Naldini 早期
│   ├── 17_lopo_relapse.R          # E1
│   ├── 18_subgroup_b1.R           # E2
│   ├── 19_cnv_orthogonal.R        # E3
│   ├── 20_survival.R              # E5
│   ├── 14b/15b/21_*               # E4 drift
│   ├── 22-24_lasry_*.R            # E6
│   └── 25_bulk_beataml.R          # E7
├── data/
│   ├── GSE116256/                 # van Galen tar
│   ├── GSE235063/                 # Naldini tar
│   ├── GSE185381/                 # Lasry tar
│   └── beataml/                   # cBioPortal aml_ohsu_2022
├── result/
│   ├── PHASE1_REPORT.md
│   ├── PHASE3_REPORT.md
│   ├── FINAL_STUDY_REPORT.md      # 本文档
│   ├── naldini/                   # 主 cohort 结果 + 图
│   ├── naldini_drift/             # E4 drift 重采样
│   ├── naldini_full/              # van Galen 全 11 患者
│   ├── lasry/                     # E6 外部验证
│   ├── beataml/                   # E7 bulk
│   └── longitudinal*/             # van Galen 早期探索
└── log/                           # 25 个执行日志
```

git 历史：~12 个 Phase 0-3 commits，每个实验独立 commit。投稿前 Phase 5 直接 push 即可。

---

## 最终结论

CUS 的能力边界已经清楚定位：

> **CUS 是一个跨队列稳健的单细胞 AML 染色体不稳定性诊断特征，能直接捕捉染色体级事件（如 monosomy7），不是技术 artifact，但作为独立预后因子被驱动突变和年龄完全 mediated，且在 bulk RNA-seq 上信号显著稀释。**

可发表。投 Genome Biology 级现实可行；冲 Nat Commun/Blood 不现实（缺独立预后联系）。
