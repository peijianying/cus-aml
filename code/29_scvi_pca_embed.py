#!/usr/bin/env python
# ============================================================
# 29_scvi_pca_embed.py — Phase 4 / E12 Step 4-5
# scVI VAE embedding + PCA baseline on Naldini Dx 8309 cells
# ============================================================
import os, sys, time
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
H5AD = os.path.join(OUTDIR, "naldini_dx.h5ad")

print("[load] adata")
adata = sc.read_h5ad(H5AD)
print(f"  {adata.shape}")
adata.layers["counts"] = adata.X.copy()

# ====== Step 1: PCA baseline ======
print("\n[PCA] HVG-2000 + log1p + PCA")
t0 = time.time()
ad_pca = adata.copy()
sc.pp.normalize_total(ad_pca, target_sum=1e4)
sc.pp.log1p(ad_pca)
sc.pp.highly_variable_genes(ad_pca, n_top_genes=2000, flavor="seurat")
ad_pca = ad_pca[:, ad_pca.var.highly_variable].copy()
sc.pp.scale(ad_pca, max_value=10)
sc.tl.pca(ad_pca, n_comps=50, random_state=42)
pca_emb = ad_pca.obsm["X_pca"]
np.save(os.path.join(OUTDIR, "pca_emb.npy"), pca_emb)
pd.DataFrame({"full_cell": adata.obs_names}).to_csv(
    os.path.join(OUTDIR, "pca_emb_cells.csv"), index=False)
print(f"  PCA emb {pca_emb.shape}, {time.time()-t0:.1f}s")

# ====== Step 2: scVI ======
print("\n[scVI] HVG-2000 + train VAE")
t0 = time.time()
import torch
torch.set_num_threads(36)
import scvi
ad_scvi = adata.copy()
sc.pp.highly_variable_genes(ad_scvi, n_top_genes=2000, flavor="seurat_v3", layer="counts", batch_key=None)
ad_scvi = ad_scvi[:, ad_scvi.var.highly_variable].copy()

scvi.model.SCVI.setup_anndata(ad_scvi, layer="counts", batch_key="Patient_ID")
m = scvi.model.SCVI(ad_scvi, n_latent=30, n_layers=2, n_hidden=128, dropout_rate=0.1)
m.train(max_epochs=30, train_size=0.9, batch_size=1024, plan_kwargs={"lr": 1e-3},
        accelerator="cpu", check_val_every_n_epoch=5, early_stopping=True,
        early_stopping_patience=5,
        datasplitter_kwargs={"num_workers": 8})
scvi_emb = m.get_latent_representation()
np.save(os.path.join(OUTDIR, "scvi_emb.npy"), scvi_emb)
print(f"  scVI emb {scvi_emb.shape}, {time.time()-t0:.1f}s")

# ====== Step 3: HVG counts log-norm （作为 raw HVG baseline）======
print("\n[HVG] HVG-300 log1p (raw expression baseline, ~CUS top-300 等量)")
t0 = time.time()
ad_hvg = adata.copy()
sc.pp.normalize_total(ad_hvg, target_sum=1e4)
sc.pp.log1p(ad_hvg)
sc.pp.highly_variable_genes(ad_hvg, n_top_genes=300, flavor="seurat")
ad_hvg = ad_hvg[:, ad_hvg.var.highly_variable].copy()
hvg300 = ad_hvg.X
if hasattr(hvg300, "toarray"):
    hvg300 = hvg300.toarray()
np.save(os.path.join(OUTDIR, "hvg300_emb.npy"), hvg300)
print(f"  HVG-300 emb {hvg300.shape}, {time.time()-t0:.1f}s")

print("\n[done]")
