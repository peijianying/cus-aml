#!/usr/bin/env python
# 40_infercnv_figures.py — inferCNV head-to-head 出图
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score

OUT = "/home/shpc_100809/paper/imeta/result/naldini/infercnv"
FIG = os.path.join(OUT, "figures")
os.makedirs(FIG, exist_ok=True)

summary = pd.read_csv(os.path.join(OUT, "head_to_head_summary.csv"))
print(summary)

# Panel A: per-patient AUC bar (CUS vs inferCNV chr-signed vs |chr|)
fig, ax = plt.subplots(figsize=(8, 4.5), dpi=150)
n = len(summary); x = np.arange(n); w = 0.27
ax.bar(x - w, summary["auc_CUS_top300"], w, color="#D7263D", label="CUS top-300")
ax.bar(x, summary["auc_inferCNV_chr_signed"], w, color="#3D5A80",
       label="inferCNV target-chr (signed)")
ax.bar(x + w, summary["auc_inferCNV_chr_abs"], w, color="#7B9CC2",
       label="inferCNV target-chr |signal|")
labels = [f"{r['patient']}\n{r['cnv']}\n{r['target_chr']}"
          for _, r in summary.iterrows()]
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=9)
ax.set_ylim(0.4, 1.05)
ax.axhline(0.5, color="k", linestyle=":", linewidth=0.6, alpha=0.5)
ax.set_ylabel("Per-patient malig vs normal AUC")
ax.set_title("CUS vs inferCNV head-to-head (5 CNV-bearing patients)")
ax.legend(loc="lower right", fontsize=8)
for i, r in summary.iterrows():
    ax.text(i - w, r["auc_CUS_top300"] + 0.01, f"{r['auc_CUS_top300']:.2f}",
            ha="center", fontsize=7)
    ax.text(i, r["auc_inferCNV_chr_signed"] + 0.01,
            f"{r['auc_inferCNV_chr_signed']:.2f}", ha="center", fontsize=7)
    ax.text(i + w, r["auc_inferCNV_chr_abs"] + 0.01,
            f"{r['auc_inferCNV_chr_abs']:.2f}", ha="center", fontsize=7)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "auc_bar_per_patient.pdf"))
plt.savefig(os.path.join(FIG, "auc_bar_per_patient.png"), dpi=200)
plt.close()
print(f"  saved auc_bar_per_patient.pdf")

# Panel B: scatter CUS pred vs inferCNV chr-signal, per patient (5 subplots)
fig, axes = plt.subplots(1, 5, figsize=(20, 4.5), dpi=150)
for ax, (_, r) in zip(axes, summary.iterrows()):
    cell = pd.read_csv(os.path.join(OUT,
                       f"per_cell_{r['patient']}_{r['cnv']}.csv"))
    chrom_col = [c for c in cell.columns if c.startswith("infer_chr_")
                 and c.endswith("_abs")][0]
    is_mal = cell["Malignant"] == "Malignant"
    ax.scatter(cell.loc[~is_mal, "cus_pred"], cell.loc[~is_mal, chrom_col],
               s=10, alpha=0.6, color="#3D5A80", label="Normal")
    ax.scatter(cell.loc[is_mal, "cus_pred"], cell.loc[is_mal, chrom_col],
               s=10, alpha=0.6, color="#D7263D", label="Malignant")
    ax.set_xlabel("CUS top-300 pred")
    ax.set_ylabel(f"inferCNV {r['target_chr']} |signal|")
    ax.set_title(f"{r['patient']} ({r['cnv']})\nρ={r['spearman_CUS_vs_inferCNV_chr']:.2f}")
    ax.legend(loc="upper left", fontsize=7)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "scatter_per_patient.pdf"))
plt.savefig(os.path.join(FIG, "scatter_per_patient.png"), dpi=200)
plt.close()
print(f"  saved scatter_per_patient.pdf")

# Panel C: summary table aggregated (mean ± sd by CNV type)
agg = summary.groupby("cnv")[["auc_CUS_top300","auc_inferCNV_chr_signed",
                                "auc_inferCNV_chr_abs","auc_inferCNV_global"]].agg(["mean","std"])
agg.to_csv(os.path.join(OUT, "by_cnv_summary.csv"))
print(agg)
print(f"\n[done] {FIG}/")
