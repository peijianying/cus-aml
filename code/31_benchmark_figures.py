#!/usr/bin/env python
# ============================================================
# 31_benchmark_figures.py — Phase 4 / E12 Step 7
# 生成 benchmark 主图：
#   1. ROC overlay (CUS vs Geneformer vs scVI vs PCA vs HVG)
#   2. AUC bar + 95%CI
#   3. Runtime × Hidden-dim scatter
#   4. Interpretability: CUS top breaks chrom mapping vs Geneformer black-box
# ============================================================
import os, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
FIG = os.path.join(OUTDIR, "figures")
os.makedirs(FIG, exist_ok=True)

summary = pd.read_csv(os.path.join(OUTDIR, "benchmark_summary.csv"))
delong = pd.read_csv(os.path.join(OUTDIR, "benchmark_delong.csv"))
preds = pd.read_csv(os.path.join(OUTDIR, "benchmark_predictions.csv"))
print(summary)
print(delong)

methods = summary["method"].tolist()
# 颜色：CUS_top300 红、Geneformer 蓝、scVI 紫、PCA 灰、HVG 橙
COLORS = {
    "CUS_top300": "#D7263D",
    "Geneformer": "#3D5A80",
    "scVI": "#7B2CBF",
    "PCA": "#777777",
    "HVG300": "#F77F00",
}

# ---- Fig 1: ROC overlay ----
fig, ax = plt.subplots(figsize=(6, 6), dpi=150)
y = preds["y"].values
for m in methods:
    p = preds[f"pred_{m}"].values
    fpr, tpr, _ = roc_curve(y, p)
    auc = roc_auc_score(y, p)
    ax.plot(fpr, tpr, label=f"{m} AUC={auc:.3f}",
            color=COLORS.get(m, None),
            linewidth=2 if m == "CUS_top300" else 1.4)
ax.plot([0, 1], [0, 1], "k--", linewidth=0.8, alpha=0.5)
ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
ax.set_title("Naldini Diagnosis: Patient-CV ROC across feature spaces")
ax.legend(loc="lower right")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "benchmark_roc.pdf"))
plt.savefig(os.path.join(FIG, "benchmark_roc.png"), dpi=200)
plt.close()
print(f"[saved] {FIG}/benchmark_roc.pdf")

# ---- Fig 2: AUC bar ----
fig, ax = plt.subplots(figsize=(6, 4), dpi=150)
order = summary.sort_values("auc", ascending=False)
ax.bar(order["method"], order["auc"],
       color=[COLORS.get(m, "#bbbbbb") for m in order["method"]])
for i, (m, a) in enumerate(zip(order["method"], order["auc"])):
    ax.text(i, a + 0.005, f"{a:.3f}", ha="center", fontsize=9)
ax.set_ylim(min(0.7, order["auc"].min() - 0.05), 1.0)
ax.set_ylabel("Patient-CV AUC")
ax.set_title("CUS vs Geneformer / scVI / PCA / HVG (Naldini Dx, n=8309)")
plt.xticks(rotation=20, ha="right")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "benchmark_auc_bar.pdf"))
plt.savefig(os.path.join(FIG, "benchmark_auc_bar.png"), dpi=200)
plt.close()
print(f"[saved] {FIG}/benchmark_auc_bar.pdf")

# ---- Fig 3: Runtime + dim scatter ----
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
sx = summary["wall_time_s"].values
sy = summary["auc"].values
for i, m in enumerate(summary["method"]):
    ax.scatter(sx[i], sy[i], s=80, color=COLORS.get(m, "#999"), label=m,
               edgecolor="k", linewidth=0.5)
    ax.annotate(m, (sx[i], sy[i]), textcoords="offset points", xytext=(6, 6), fontsize=9)
ax.set_xscale("log")
ax.set_xlabel("Wall-clock for 5-fold CV training (s, log)")
ax.set_ylabel("Patient-CV AUC")
ax.set_title("Performance vs computational cost")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "benchmark_runtime.pdf"))
plt.savefig(os.path.join(FIG, "benchmark_runtime.png"), dpi=200)
plt.close()
print(f"[saved] {FIG}/benchmark_runtime.pdf")

# ---- Fig 4: 解释性对比（CUS top breaks 染色体分布 vs Geneformer 黑箱概念）----
# 直接读 E3 染色体富集结果
chrom_csv = "/home/shpc_100809/paper/imeta/result/naldini/cnv_chrom_enrichment.csv"
if os.path.exists(chrom_csv):
    chrom_df = pd.read_csv(chrom_csv)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), dpi=150)
    ax = axes[0]
    sub = chrom_df.sort_values("hypergeo_p").head(8)
    if len(sub) > 0:
        labels = [f"{c}→chr{int(t)}" for c, t in zip(sub["CNV"], sub["target_chr"])]
        ax.barh(labels, -np.log10(sub["hypergeo_p"].clip(lower=1e-50)),
                color="#D7263D")
        ax.set_xlabel("-log10 hypergeo p")
        ax.set_title("CUS top breaks → target-chromosome enrichment\n(Naldini E3 result)")
    ax = axes[1]
    ax.axis("off")
    ax.text(0.05, 0.85, "Geneformer 256-dim\ncell embedding",
             fontsize=14, fontweight="bold", color="#3D5A80")
    ax.text(0.05, 0.55,
             "• 黑箱 latent space\n"
             "• 单个维度无生物学语义\n"
             "• 无法直接定位染色体\n"
             "• SHAP 仅给基因 token rank",
             fontsize=11)
    ax.text(0.05, 0.05,
             "CUS:  break → 染色体坐标 → 基因列表\n"
             "→ 染色体级 CNV 富集 → smoking gun",
             fontsize=10, color="#D7263D", fontweight="bold")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "interpretability_comparison.pdf"))
    plt.savefig(os.path.join(FIG, "interpretability_comparison.png"), dpi=200)
    plt.close()
    print(f"[saved] {FIG}/interpretability_comparison.pdf")

print("[done]")
