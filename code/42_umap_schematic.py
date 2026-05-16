#!/usr/bin/env python
# 42_umap_schematic.py — Fig 1A 算法 schematic + Fig 2C UMAP
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

OUT = "/home/shpc_100809/paper/imeta/result/figures_main"
os.makedirs(OUT, exist_ok=True)

# ============================================================
# Fig 1A: CUS algorithm schematic
# ============================================================
fig, ax = plt.subplots(figsize=(11, 4.5), dpi=150)
ax.axis("off"); ax.set_xlim(0, 11); ax.set_ylim(0, 5)

def box(x, y, w, h, txt, color="#3D5A80", alpha=0.8, fs=10):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.1",
                        facecolor=color, alpha=alpha, edgecolor="black",
                        linewidth=0.6)
    ax.add_patch(p)
    ax.text(x + w/2, y + h/2, txt, ha="center", va="center",
            fontsize=fs, color="white" if alpha>0.5 else "black",
            fontweight="bold")

def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="->", color="#444", lw=1.4))

# Step boxes
box(0.2, 3.0, 1.6, 1.2, "scRNA-seq\n23k genes\n× 8309 cells", "#777777", 0.9, 9)
box(2.2, 3.0, 1.6, 1.2, "Sort by\ngenome\nposition", "#3D5A80", 0.9, 9)
box(4.2, 3.0, 1.6, 1.2, "Sliding window\nwin=10 genes\n→ 3356 windows", "#3D5A80", 0.9, 9)
box(6.2, 3.0, 1.6, 1.2, "MCMC Poisson-\nGamma per cell\n(panCTC)", "#3D5A80", 0.9, 9)
box(8.2, 3.0, 2.6, 1.2, "CUS matrix\n3356 breaks ×\n8309 cells", "#D7263D", 0.95, 9)
arrow(1.8, 3.6, 2.2, 3.6); arrow(3.8, 3.6, 4.2, 3.6); arrow(5.8, 3.6, 6.2, 3.6); arrow(7.8, 3.6, 8.2, 3.6)

# Bottom: applications row
ax.text(0.2, 1.8, "Each CUS break can be mapped to a chromosome region:", fontsize=10)
box(0.2, 0.4, 2.2, 1.0, "Patient-CV\nXGBoost\nAUC 0.97", "#3D5A80", 0.85, 9)
box(2.7, 0.4, 2.2, 1.0, "CNV anchoring\nmonosomy7→chr7\n(OR=9, p<1e-31)", "#D7263D", 0.85, 9)
box(5.2, 0.4, 2.2, 1.0, "Cross-cohort\nNaldini→Lasry\nAUC 0.85", "#3D5A80", 0.85, 9)
box(7.7, 0.4, 3.1, 1.0, "Bulk RNA-seq transfer\nBeatAML chr7 sig:\nHR=0.56 p=3e-5", "#D7263D", 0.85, 9)

ax.set_title("CUS pipeline overview: from scRNA-seq to chromosome-anchored\n"
              "diagnostic and prognostic signatures", fontsize=11, y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Fig1A_schematic.pdf"))
plt.savefig(os.path.join(OUT, "Fig1A_schematic.png"), dpi=200)
plt.close()
print("[saved] Fig1A_schematic.pdf")

# ============================================================
# Fig 2C: UMAP of Naldini Dx malig vs normal + cell types
# ============================================================
print("[fig2c] computing UMAP from PCA-50…")
PCA = np.load("/home/shpc_100809/paper/imeta/result/naldini/benchmark/pca_emb.npy")
cells = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/pca_emb_cells.csv")["full_cell"].tolist()
meta  = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/naldini_dx_meta.csv")
preds = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/benchmark_predictions.csv")
preds = preds.set_index("full_cell")
meta = meta.set_index("full_cell").loc[cells].reset_index()
meta["cus_pred"] = preds.reindex(cells)["pred_CUS_top300"].values

# UMAP via scanpy
import anndata as ad
adata = ad.AnnData(X=np.zeros((len(cells), 1)), obs=meta.set_index("full_cell"))
adata.obsm["X_pca"] = PCA
sc.pp.neighbors(adata, use_rep="X_pca", n_neighbors=15, random_state=42)
sc.tl.umap(adata, random_state=42)
print("  UMAP done")

# 4-panel UMAP figure: malig vs normal | cell type | CUS pred | Patient_ID
fig, axes = plt.subplots(2, 2, figsize=(11, 10), dpi=150)
U = adata.obsm["X_umap"]

# (a) Malignant
ax = axes[0,0]
mal = (meta["Malignant"]=="Malignant").values
ax.scatter(U[~mal,0], U[~mal,1], s=3, alpha=0.6, color="#3D5A80", label="Normal")
ax.scatter(U[mal,0], U[mal,1], s=3, alpha=0.6, color="#D7263D", label="Malignant")
ax.set_title("Malignant vs Normal label"); ax.legend(loc="upper right", fontsize=9)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")

# (b) Cell type (top 10)
ax = axes[0,1]
ct_counts = meta["Classified_Celltype"].value_counts()
top_ct = ct_counts.head(10).index.tolist()
cmap = plt.cm.tab10
for i, ct in enumerate(top_ct):
    m = meta["Classified_Celltype"].values == ct
    ax.scatter(U[m,0], U[m,1], s=3, alpha=0.6, color=cmap(i), label=f"{ct} ({m.sum()})")
ax.set_title("Cell type"); ax.legend(loc="best", fontsize=6, markerscale=2)
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")

# (c) CUS pred prob
ax = axes[1,0]
sc_obj = ax.scatter(U[:,0], U[:,1], s=3, alpha=0.7,
                     c=meta["cus_pred"], cmap="RdBu_r", vmin=0, vmax=1)
ax.set_title("CUS top-300 patient-CV prediction")
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
plt.colorbar(sc_obj, ax=ax, label="P(malignant)")

# (d) Patient ID
ax = axes[1,1]
pids = meta["Patient_ID"].astype(str).values
uniq = sorted(np.unique(pids))
cmap = plt.cm.tab20b
for i, pid in enumerate(uniq):
    m = pids == pid
    ax.scatter(U[m,0], U[m,1], s=2.5, alpha=0.6, color=cmap(i % 20))
ax.set_title(f"Patient ID (n={len(uniq)})")
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")

plt.suptitle("Fig 2C: UMAP of Naldini Diagnosis cohort (n=8309)", fontsize=13, y=1.00)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Fig2C_umap.pdf"))
plt.savefig(os.path.join(OUT, "Fig2C_umap.png"), dpi=200)
plt.close()
print("[saved] Fig2C_umap.pdf")

# Save UMAP coords for downstream use
np.save(os.path.join(OUT, "naldini_dx_umap.npy"), U)
pd.DataFrame({"full_cell": cells, "UMAP1": U[:,0], "UMAP2": U[:,1]}).to_csv(
    os.path.join(OUT, "naldini_dx_umap.csv"), index=False)
print(f"\n[done] {OUT}/")
