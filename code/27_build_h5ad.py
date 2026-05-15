#!/usr/bin/env python
# ============================================================
# 27_build_h5ad.py — Phase 4 / E12 Step 2
# mtx + meta → AnnData h5ad
# 同时构建 Ensembl ID 列（Geneformer 需要 Ensembl）
# ============================================================
import os, sys, time, pickle
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io as sio
import anndata as ad

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
GFDIR = "/home/shpc_100809/paper/imeta/data/geneformer"

t0 = time.time()
print("[load] mtx + tsv + meta")
counts = sio.mmread(os.path.join(OUTDIR, "naldini_dx_counts.mtx")).tocsr()
genes = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_genes.tsv"), sep="\t", header=None)[0].tolist()
cells = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_cells.tsv"), sep="\t", header=None)[0].tolist()
meta = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_meta.csv"))
meta.set_index("full_cell", inplace=True)
meta = meta.loc[cells]

print(f"  counts: {counts.shape} genes={len(genes)} cells={len(cells)}")

# AnnData = cells x genes (transpose mtx)
X = counts.T.tocsr()
adata = ad.AnnData(X=X, obs=meta.copy(), var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
adata.obs["full_cell"] = adata.obs.index.astype(str)
print(f"  adata: {adata.shape}")

# Ensembl 映射：用 Geneformer 自带 dict
print("[map] gene symbols -> Ensembl IDs")
with open(os.path.join(GFDIR, "geneformer/gene_dictionaries_30m/gene_name_id_dict_gc30M.pkl"), "rb") as f:
    name2id = pickle.load(f)

ensembl_ids = [name2id.get(g, None) for g in adata.var_names]
n_mapped = sum(x is not None for x in ensembl_ids)
print(f"  symbol->Ensembl: {n_mapped} / {adata.n_vars} ({100*n_mapped/adata.n_vars:.1f}%)")

adata.var["ensembl_id"] = ensembl_ids
adata.var["gene_symbol"] = adata.var_names

# Geneformer tokenizer 期望: var.index 是 Ensembl ID, 缺失的应保留但会被 tokenizer 跳过
# 为兼容 Geneformer tokenizer 习惯，再保存一份 Ensembl-indexed 版本
adata.write_h5ad(os.path.join(OUTDIR, "naldini_dx.h5ad"))
print(f"[saved] naldini_dx.h5ad ({(time.time()-t0):.1f}s)")

# Geneformer 专用：var.index = ensembl_id（去掉无映射）
adata_gf = adata[:, [x is not None for x in ensembl_ids]].copy()
adata_gf.var["ensembl_id"] = [x for x in ensembl_ids if x is not None]
adata_gf.var.index = adata_gf.var["ensembl_id"]
# Geneformer 还需要 obs.n_counts 列
adata_gf.obs["n_counts"] = np.asarray(adata_gf.X.sum(axis=1)).flatten()
adata_gf.write_h5ad(os.path.join(OUTDIR, "naldini_dx_gf.h5ad"))
print(f"[saved] naldini_dx_gf.h5ad with {adata_gf.n_vars} mappable genes")
