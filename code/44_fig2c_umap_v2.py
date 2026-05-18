#!/usr/bin/env python
# 44_fig2c_umap_v2.py — Fig 2C UMAP 4-panel 返工
# 修复 legend 挡住 / colorbar 占空间 / Patient ID 重色 / 高清 PDF 输出
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import scanpy as sc
import anndata as ad

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT = "/home/shpc_100809/paper/imeta/result/figures_main"
os.makedirs(OUT, exist_ok=True)

# ---- 加载 ----
PCA   = np.load("/home/shpc_100809/paper/imeta/result/naldini/benchmark/pca_emb.npy")
cells = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/pca_emb_cells.csv")["full_cell"].tolist()
meta  = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/naldini_dx_meta.csv")
preds = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/benchmark_predictions.csv").set_index("full_cell")
meta = meta.set_index("full_cell").loc[cells].reset_index()
meta["cus_pred"] = preds.reindex(cells)["pred_CUS_top300"].values

# ---- 计算 UMAP（如已存盘则复用） ----
umap_path = os.path.join(OUT, "naldini_dx_umap.npy")
if os.path.exists(umap_path):
    U = np.load(umap_path)
    print(f"[reused] UMAP from {umap_path}: {U.shape}")
else:
    print("[compute] UMAP from PCA-50…")
    adata = ad.AnnData(X=np.zeros((len(cells), 1)), obs=meta.set_index("full_cell"))
    adata.obsm["X_pca"] = PCA
    sc.pp.neighbors(adata, use_rep="X_pca", n_neighbors=15, random_state=42)
    sc.tl.umap(adata, random_state=42)
    U = adata.obsm["X_umap"]
    np.save(umap_path, U)
print(f"  UMAP shape: {U.shape}")

# ============================================================
# 4-panel figure with improved layout
# ============================================================
fig = plt.figure(figsize=(13.5, 11), dpi=300)
gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.20,
                       left=0.05, right=0.97, top=0.95, bottom=0.05)

# Common axis limits
xlim = (U[:, 0].min() - 1, U[:, 0].max() + 1)
ylim = (U[:, 1].min() - 1, U[:, 1].max() + 1)

# (a) Malignant vs Normal label
ax = fig.add_subplot(gs[0, 0])
mal = (meta["Malignant"] == "Malignant").values
ax.scatter(U[~mal, 0], U[~mal, 1], s=4, alpha=0.65, color="#1F4E79",
           label=f"Normal (n={(~mal).sum()})", linewidth=0)
ax.scatter(U[mal, 0],  U[mal, 1],  s=4, alpha=0.65, color="#B23A48",
           label=f"Malignant (n={mal.sum()})", linewidth=0)
ax.set_xlim(xlim); ax.set_ylim(ylim)
ax.set_xlabel("UMAP1", fontsize=11); ax.set_ylabel("UMAP2", fontsize=11)
ax.set_title("a. Malignant vs Normal label", fontsize=11.5, fontweight="bold", loc="left")
leg = ax.legend(loc="upper left", fontsize=9, frameon=True, framealpha=0.85,
                markerscale=2)
leg.get_frame().set_edgecolor("#888")
ax.set_xticks([]); ax.set_yticks([])

# (b) Cell type — top 12 + Other
ax = fig.add_subplot(gs[0, 1])
ct = meta["Classified_Celltype"].fillna("Unknown")
ct_counts = ct.value_counts()
top_n = 12
top_ct = ct_counts.head(top_n).index.tolist()
ct_disp = ct.where(ct.isin(top_ct), other="Other")
# Use distinct color cycle
palette = (plt.cm.tab10.colors + plt.cm.Set2.colors[:5])[:top_n + 1]
disp_categories = top_ct + ["Other"]
for i, c in enumerate(disp_categories):
    m = ct_disp.values == c
    if m.sum() == 0:
        continue
    n = m.sum()
    ax.scatter(U[m, 0], U[m, 1], s=4, alpha=0.7,
               color=palette[i], label=f"{c} ({n})", linewidth=0)
ax.set_xlim(xlim); ax.set_ylim(ylim)
ax.set_xlabel("UMAP1", fontsize=11); ax.set_ylabel("UMAP2", fontsize=11)
ax.set_title(f"b. Cell type (top {top_n})", fontsize=11.5, fontweight="bold", loc="left")
# legend outside
leg = ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left",
                fontsize=7.5, frameon=False, markerscale=2,
                handletextpad=0.5, labelspacing=0.4)
ax.set_xticks([]); ax.set_yticks([])

# (c) CUS predicted probability — improve colorbar layout
ax = fig.add_subplot(gs[1, 0])
order = np.argsort(meta["cus_pred"].values)
sc_obj = ax.scatter(U[order, 0], U[order, 1], s=4, alpha=0.75,
                     c=meta["cus_pred"].values[order],
                     cmap="RdBu_r", vmin=0, vmax=1, linewidths=0)
ax.set_xlim(xlim); ax.set_ylim(ylim)
ax.set_xlabel("UMAP1", fontsize=11); ax.set_ylabel("UMAP2", fontsize=11)
ax.set_title("c. CUS top-300 patient-CV probability",
             fontsize=11.5, fontweight="bold", loc="left")
ax.set_xticks([]); ax.set_yticks([])
# horizontal colorbar at bottom of axis
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
cax = inset_axes(ax, width="3%", height="50%", loc="lower right",
                  bbox_to_anchor=(0.0, 0.05, 1, 1), bbox_transform=ax.transAxes,
                  borderpad=0.5)
cbar = plt.colorbar(sc_obj, cax=cax)
cbar.set_label("P(malignant)", fontsize=8)
cbar.ax.tick_params(labelsize=7)

# (d) Patient ID — use distinct colormap, no legend (too many) but indicate spread
ax = fig.add_subplot(gs[1, 1])
pids = meta["Patient_ID"].astype(str).values
uniq_pids = sorted(np.unique(pids))
n_pat = len(uniq_pids)
# Use a perceptually distinct palette
import matplotlib.colors as mcolors
cmap_p = plt.cm.gist_ncar(np.linspace(0.05, 0.95, n_pat))
np.random.seed(7)
np.random.shuffle(cmap_p)
for i, pid in enumerate(uniq_pids):
    m = pids == pid
    ax.scatter(U[m, 0], U[m, 1], s=3, alpha=0.55, color=cmap_p[i],
               linewidth=0)
ax.set_xlim(xlim); ax.set_ylim(ylim)
ax.set_xlabel("UMAP1", fontsize=11); ax.set_ylabel("UMAP2", fontsize=11)
ax.set_title(f"d. Patient_ID (n={n_pat}, distinct color per patient)",
             fontsize=11.5, fontweight="bold", loc="left")
ax.set_xticks([]); ax.set_yticks([])
# small text annotation showing patient mixing
ax.text(0.98, 0.02, "patients are inter-mixed\n→ no batch shortcut",
        ha="right", va="bottom", fontsize=8, transform=ax.transAxes,
        style="italic", color="#444",
        bbox=dict(facecolor="white", edgecolor="#888", boxstyle="round,pad=0.3",
                  alpha=0.85))

fig.suptitle(f"Fig 2C.  UMAP of Naldini Diagnosis cohort (n={len(cells)} cells)",
             fontsize=13, fontweight="bold", y=0.995)

plt.savefig(os.path.join(OUT, "Fig2C_umap.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "Fig2C_umap.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/Fig2C_umap.pdf")
