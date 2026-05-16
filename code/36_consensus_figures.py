#!/usr/bin/env python
# 36_consensus_figures.py — visualize consensus breaks
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

CONS = "/home/shpc_100809/paper/imeta/result/naldini/consensus"
FIG = os.path.join(CONS, "figures")
os.makedirs(FIG, exist_ok=True)

cons5 = pd.read_csv(os.path.join(CONS, "consensus_5of5.csv"), index_col=0)
mat = pd.read_csv(os.path.join(CONS, "fold_break_matrix.csv"), index_col=0)
chr_enrich = pd.read_csv(os.path.join(CONS, "consensus_chrom_enrichment.csv"))
overlap = pd.read_csv(os.path.join(CONS, "overlap_with_E3_CNV.csv"))

# Panel A: fold-frequency histogram
fig, ax = plt.subplots(figsize=(5, 4), dpi=150)
fc = mat["n_folds"].value_counts().sort_index()
ax.bar(fc.index.astype(str), fc.values, color="#3D5A80")
for x, v in zip(fc.index, fc.values):
    ax.text(str(x), v + 3, str(v), ha="center", fontsize=10)
ax.set_xlabel("# folds break appears in top-300")
ax.set_ylabel("# breaks")
ax.set_title(f"A. Cross-fold consensus (union={len(mat)})")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelA_fold_consensus.pdf"))
plt.savefig(os.path.join(FIG, "panelA_fold_consensus.png"), dpi=200)
plt.close()

# Panel B: chromosome distribution of consensus(5/5) vs background
fig, ax = plt.subplots(figsize=(9, 4.5), dpi=150)
chrs = list(range(1, 23)) + [23]
labels = [str(c) if c < 23 else "X" for c in chrs]
bg = chr_enrich.set_index("chromosome").reindex(chrs)
x = np.arange(len(chrs)); w = 0.4
# background pct
bg_pct = bg["k_expected"] / bg["k_expected"].sum() * 100
cons_pct = bg["k_observed"] / bg["k_observed"].sum() * 100
ax.bar(x - w/2, bg_pct, w, color="#bbbbbb", label="background (3356 breaks)")
ax.bar(x + w/2, cons_pct, w, color="#D7263D", label="consensus 5/5 (272)")
# annotate p<0.05
for i, c in enumerate(chrs):
    p = chr_enrich[chr_enrich["chromosome"] == c]["hypergeo_p"].values
    if len(p) and p[0] < 0.05:
        ax.text(i, max(bg_pct.iloc[i], cons_pct.iloc[i]) + 0.3,
                "*", ha="center", fontsize=14, color="#D7263D", fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_xlabel("Chromosome"); ax.set_ylabel("% of breaks")
ax.set_title("B. Chromosome distribution: consensus vs background\n(*: hypergeo p<0.05)")
ax.legend(loc="upper right")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelB_chrom_dist.pdf"))
plt.savefig(os.path.join(FIG, "panelB_chrom_dist.png"), dpi=200)
plt.close()

# Panel C: overlap with E3 CNV top-30
fig, ax = plt.subplots(figsize=(6, 4), dpi=150)
overlap_sorted = overlap.sort_values("overlap_pct", ascending=True)
bars = ax.barh(overlap_sorted["CNV"], overlap_sorted["overlap_pct"], color="#3D5A80")
for b, v, n in zip(bars, overlap_sorted["overlap_pct"], overlap_sorted["n_overlap"]):
    ax.text(v + 1, b.get_y() + b.get_height()/2,
            f"{int(n)}/30 ({v:.0f}%)", va="center", fontsize=10)
ax.set_xlim(0, 80)
ax.set_xlabel("% of E3 CNV top-30 in consensus 5/5")
ax.set_title("C. Consensus(5/5) ∩ E3 CNV top-30 breaks")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelC_E3_overlap.pdf"))
plt.savefig(os.path.join(FIG, "panelC_E3_overlap.png"), dpi=200)
plt.close()

# Combined Fig
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), dpi=150,
                         gridspec_kw={"width_ratios":[0.9, 2.0, 1.1]})
# A
ax = axes[0]
ax.bar(fc.index.astype(str), fc.values, color="#3D5A80")
for xv, v in zip(fc.index, fc.values):
    ax.text(str(xv), v + 3, str(v), ha="center", fontsize=9)
ax.set_xlabel("# folds in top-300"); ax.set_ylabel("# breaks")
ax.set_title("A. Fold consensus")

# B
ax = axes[1]
ax.bar(x - w/2, bg_pct, w, color="#bbbbbb", label="background")
ax.bar(x + w/2, cons_pct, w, color="#D7263D", label="consensus 5/5")
for i, c in enumerate(chrs):
    p = chr_enrich[chr_enrich["chromosome"] == c]["hypergeo_p"].values
    if len(p) and p[0] < 0.05:
        ax.text(i, max(bg_pct.iloc[i], cons_pct.iloc[i]) + 0.3,
                "*", ha="center", fontsize=12, color="#D7263D", fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
ax.set_xlabel("Chromosome"); ax.set_ylabel("% of breaks")
ax.set_title("B. Chromosome distribution (* p<0.05)")
ax.legend(loc="upper right", fontsize=8)

# C
ax = axes[2]
bars = ax.barh(overlap_sorted["CNV"], overlap_sorted["overlap_pct"], color="#3D5A80")
for b, v, n in zip(bars, overlap_sorted["overlap_pct"], overlap_sorted["n_overlap"]):
    ax.text(v + 1, b.get_y() + b.get_height()/2,
            f"{int(n)}/30", va="center", fontsize=9)
ax.set_xlim(0, 80)
ax.set_xlabel("% E3 top-30 ∈ consensus")
ax.set_title("C. Overlap with E3 CNV")

plt.suptitle("Consensus breaks across 5-fold patient-CV (n=272 in 5/5)",
             fontsize=12, y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "consensus_summary.pdf"))
plt.savefig(os.path.join(FIG, "consensus_summary.png"), dpi=200)
plt.close()
print(f"[done] {FIG}/")
