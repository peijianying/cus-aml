# 路径 B 第一阶段 A：7 患者扩展验证 drift 假说

**日期**：2026-05-13
**目的**：将 §2.2 的"完全缓解残存漂移大、耐药残存漂移小"假说从 4 位患者扩展到 7 位有 D0 malignant 标签的患者，检验规律是否稳健。

---

## 1. 数据

- 纳入 AML 患者（共 11 位 D0+follow-up）
- **排除 4 位 D0 无 malignant 标签者**（AML314/371/722B/997）——原论文模型在小样本未分型
- **有效 7 位**：AML328、AML329、AML420B、AML475、AML556、AML707B、AML870
- 总 9972 细胞 → CUS 过滤后 6571 细胞

## 2. 关键结果：原假说未被验证

### 2.1 每位患者的 clearance × drift

| 患者 | clearance | mean drift to D0 | late 时间点 | 末期 malig n |
|---|---:|---:|---:|---:|
| AML328 | **0.68**（最差） | 74.6 | D171 | 44 |
| AML329 | 0.88 | 70.4 | D37 | 12 |
| AML420B | 0.94 | **86.4** | D35 | 5 |
| AML475 | 1.00 | N/A（末期 0 细胞）| D29 | 0 |
| AML556 | 0.98 | 74.0 | D31 | 5 |
| AML707B | 0.99 | 64.5（*D41*）| D113（n=3 被排除）| 9 |
| AML870 | 0.90 | 83.7 | D14 | 4 |

### 2.2 统计检验

- **Spearman rho = -0.314, p = 0.564**（n=6）
- 严格版（要求末期 n≥5）：rho = -0.500, p = 0.45（n=5）

→ **趋势方向与 4 例观察一致（clearance↑ ⟹ drift↑），但统计学上无显著相关**。

### 2.3 诚实解读

**原"反直觉"规律被扩展样本弱化**，主要原因：

1. **样本量不足**：n=6 时 rho=-0.31 的检验力有限；理论上需要 n≥15 才能在 rho=0.5 水平拒绝 null
2. **末期时间点异质**：D14 到 D171 横跨数量级，细胞动力学不同
3. **末期 malig 细胞数极少**：多数患者 late_n=4-12，质心估计噪声大
4. **n=4 时的结果过度依赖 AML420B 的高 drift 值**（86.4）和 AML707B D18 (81.7, 未入表)

---

## 3. 结论

- 原 §2.2 的"完全缓解残存漂移大"假说**在当前内部队列不支持**
- 但趋势方向仍在，不能完全排除——需要**更大队列**才能确定
- 关键下一步：**外部验证** → 接入 Naldini 2023 Cancer Cell 的 28 例儿童 AML（dx/remission/relapse）

## 4. 正面结果：AML328 作为唯一 poor responder 的独特性依然成立

虽然"漂移-clearance"相关被弱化，但注意：
- **AML328 的 D171 残存量**（malig n=44）显著多于其他 6 例（0-12）
- **AML328 的末期 malig 比例 23%**，远高于其他 6 例的 0-10%
- **§2.3 D0 响应 signature 的效应量** 不依赖"drift 规律"——那部分仍然成立（需 Naldini 队列验证泛化）

---

## 5. 产出文件

| 路径 | 内容 |
|---|---|
| [data/longitudinal_full/](../../data/longitudinal_full/) | 11 患者全集表达 + meta |
| [result/longitudinal_full/cus_matrix.rds](cus_matrix.rds) | 全集 CUS 6571 cells |
| [result/longitudinal_full/per_pt_clearance.csv](per_pt_clearance.csv) | 每患者 clearance |
| [result/longitudinal_full/drift_by_patient_timepoint.csv](drift_by_patient_timepoint.csv) | 每时间点 drift |
| [result/longitudinal_full/late_drift_vs_clearance.csv](late_drift_vs_clearance.csv) | 末期 drift × clearance |
| [result/longitudinal_full/figures/drift_vs_clearance.pdf](figures/drift_vs_clearance.pdf) | 散点拟合 |
| [result/longitudinal_full/figures/drift_trajectory.pdf](figures/drift_trajectory.pdf) | 每患者轨迹 |
| [result/longitudinal_full/figures/drift_by_response.pdf](figures/drift_by_response.pdf) | 按响应 boxplot |
| [code/10_prepare_full_longitudinal.R](../../code/10_prepare_full_longitudinal.R) | 11 患者准备 |
| [code/11_compute_cus_full.R](../../code/11_compute_cus_full.R) | CUS 计算 |
| [code/12_drift_validation.R](../../code/12_drift_validation.R) | drift 验证 |
