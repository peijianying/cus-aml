#!/usr/bin/env python
# ============================================================
# 29b_pca_hvg_only.py — Phase 4 / E12 替代 29
# 跳过 scVI（CPU 不可行），只保留 PCA + HVG-300
# ============================================================
import os, time
import numpy as np
import pandas as pd
import scanpy as sc

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
H5AD = os.path.join(OUTDIR, "naldini_dx.h5ad")

print("[load] adata")
adata = sc.read_h5ad(H5AD)
adata.layers["counts"] = adata.X.copy()
cell_index = adata.obs_names.tolist()
pd.DataFrame({"full_cell": cell_index}).to_csv(
    os.path.join(OUTDIR, "pca_emb_cells.csv"), index=False)

# PCA
print("[PCA] HVG-2000 + log1p + PCA-50")
t0 = time.time()
ad_pca = adata.copy()
sc.pp.normalize_total(ad_pca, target_sum=1e4)
sc.pp.log1p(ad_pca)
sc.pp.highly_variable_genes(ad_pca, n_top_genes=2000, flavor="seurat")
ad_pca = ad_pca[:, ad_pca.var.highly_variable].copy()
sc.pp.scale(ad_pca, max_value=10)
sc.tl.pca(ad_pca, n_comps=50, random_state=42)
np.save(os.path.join(OUTDIR, "pca_emb.npy"), ad_pca.obsm["X_pca"])
print(f"  PCA emb {ad_pca.obsm['X_pca'].shape}, {time.time()-t0:.1f}s")

# HVG-300 lognorm raw
print("[HVG] HVG-300 log1p raw expression (matches CUS top-300 in feature count)")
t0 = time.time()
ad_hvg = adata.copy()
sc.pp.normalize_total(ad_hvg, target_sum=1e4)
sc.pp.log1p(ad_hvg)
sc.pp.highly_variable_genes(ad_hvg, n_top_genes=300, flavor="seurat")
ad_hvg = ad_hvg[:, ad_hvg.var.highly_variable].copy()
X = ad_hvg.X
if hasattr(X, "toarray"):
    X = X.toarray()
np.save(os.path.join(OUTDIR, "hvg300_emb.npy"), X)
print(f"  HVG-300 emb {X.shape}, {time.time()-t0:.1f}s")

print("[done]")
