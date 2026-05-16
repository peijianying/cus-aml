#!/usr/bin/env python
# ============================================================
# 37_infercnv_benchmark.py
# Head-to-head: CUS vs inferCNVpy on Naldini Dx CNV-bearing patients
#
# Targets:
#   monosomy7 patients: PAUWUZ (n=337), PAVBCV (n=329) → expect chr7 loss
#   CBL_del patients:   PAUXCD (n=337), PAVGJG (n=346), PAWMKP (n=295) → expect chr11 partial loss
#
# Reference:
#   ALL Diagnosis "Normal"-labeled cells (n=2238) pooled across patients
#
# For each target patient:
#   1. infercnvpy.tl.infercnv(adata, reference_key="Malignant", reference_cat="Normal", ...)
#   2. Extract per-cell chrom-X CNV score (sum of |CNV| over chr X bins)
#   3. Compare to CUS top-300 prediction probability for malig vs normal
#   4. Report: per-cell Spearman ρ between CNV score and CUS pred
#              chr-target enrichment (does inferCNV chr7 distinguish malig vs normal?)
# ============================================================
import os, sys, time, json, traceback
import numpy as np
import pandas as pd
import scanpy as sc
import infercnvpy as cnv
import pyreadr
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/infercnv"
os.makedirs(OUTDIR, exist_ok=True)
BENCH  = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"

print("="*60); print(f"start {time.ctime()}"); print("="*60, flush=True)

# ---- Load adata
print("[load] adata + pos + cus_meta", flush=True)
adata = sc.read_h5ad(os.path.join(BENCH, "naldini_dx.h5ad"))
print(f"  adata {adata.shape}", flush=True)

# Gene positions
genes = pd.read_csv(os.path.join(BENCH, "genes_position.csv"))
genes = genes.drop_duplicates("gene_name").set_index("gene_name")
common = adata.var_names.intersection(genes.index)
adata = adata[:, common].copy()
adata.var["chromosome"] = genes.loc[adata.var_names, "chromosome"].values
adata.var["start"] = genes.loc[adata.var_names, "start"].values.astype(int)
adata.var["end"]   = genes.loc[adata.var_names, "end"].values.astype(int)
print(f"  after gene-position filter: {adata.shape}", flush=True)

# Add Known_CNVs from cus_meta (h5ad doesn't have it)
m = pyreadr.read_r("/home/shpc_100809/paper/imeta/result/naldini/cus_meta.rds")
m = list(m.values())[0]
m = m[m["Patient_Sample"]=="Diagnosis"][["full_cell","Known_CNVs"]]
known = m.set_index("full_cell")["Known_CNVs"].to_dict()
adata.obs["Known_CNVs"] = adata.obs["full_cell"].map(known).fillna("None")

# ---- Targets
targets = [
    {"patient": "PAUWUZ", "cnv": "monosomy7", "target_chr": "chr7"},
    {"patient": "PAVBCV", "cnv": "monosomy7", "target_chr": "chr7"},
    {"patient": "PAUXCD", "cnv": "CBL_del",   "target_chr": "chr11"},
    {"patient": "PAVGJG", "cnv": "CBL_del",   "target_chr": "chr11"},
    {"patient": "PAWMKP", "cnv": "CBL_del",   "target_chr": "chr11"},
]

# Reference: all Normal cells pooled across patients
ref_mask = adata.obs["Malignant"].astype(str) == "Normal"
print(f"\n[ref] all Normal cells pooled: {ref_mask.sum()}", flush=True)

# ---- Load CUS predictions (E12 patient-CV, has both malig + normal scores)
preds = pd.read_csv(os.path.join(BENCH, "benchmark_predictions.csv"))
preds = preds.set_index("full_cell")
adata.obs["cus_pred"] = preds.reindex(adata.obs["full_cell"].values)["pred_CUS_top300"].values

# ---- Run inferCNV per target patient (target + all normal as reference)
results_rows = []
auc_rows = []

for t in targets:
    pid = t["patient"]; chrt = t["target_chr"]; cnvname = t["cnv"]
    print(f"\n[{pid}] CNV={cnvname} target={chrt}", flush=True)
    target_mask = adata.obs["Patient_ID"].astype(str) == pid
    n_target = int(target_mask.sum())
    n_malig  = int((target_mask & (adata.obs["Malignant"]=="Malignant")).sum())
    n_norm_t = int((target_mask & (adata.obs["Malignant"]=="Normal")).sum())
    print(f"  target n={n_target}, malig={n_malig}, normal={n_norm_t}", flush=True)

    # 数据子集: 全部 normal pooled + this patient cells
    keep_mask = ref_mask | target_mask
    ad_sub = adata[keep_mask].copy()
    # 标 reference
    ad_sub.obs["cnv_ref"] = np.where(
        ad_sub.obs["Patient_ID"].astype(str)==pid, "target", "ref")
    print(f"  ad_sub: {ad_sub.shape}, ref={ (ad_sub.obs['cnv_ref']=='ref').sum() }, "
          f"target={ (ad_sub.obs['cnv_ref']=='target').sum() }", flush=True)

    # log-norm 必须先做（infercnvpy 默认期望 log-norm 表达）
    ad_sub.layers["counts"] = ad_sub.X.copy()
    sc.pp.normalize_total(ad_sub, target_sum=1e4)
    sc.pp.log1p(ad_sub)

    # infercnv
    t0 = time.time()
    try:
        cnv.tl.infercnv(
            ad_sub,
            reference_key="cnv_ref",
            reference_cat=["ref"],
            window_size=250,    # 250 genes per window (默认)
            n_jobs=20,
            inplace=True,
        )
    except Exception as e:
        print(f"  ERR: {e}", flush=True)
        traceback.print_exc()
        continue
    print(f"  inferCNV done in {time.time()-t0:.1f}s", flush=True)

    # X_cnv 是 (cells x bins) sparse
    Xcnv = ad_sub.obsm["X_cnv"]
    if hasattr(Xcnv, "toarray"):
        Xcnv = np.asarray(Xcnv.todense()) if hasattr(Xcnv, "todense") else Xcnv.toarray()
    chr_map = ad_sub.uns["cnv"]["chr_pos"]  # dict: chr -> start_bin_idx
    print(f"  X_cnv {Xcnv.shape}, chr_map keys: {list(chr_map.keys())[:10]}…", flush=True)

    # 为每条染色体计算 mean CNV signal per cell
    chrs_sorted = sorted(chr_map.keys(), key=lambda x: chr_map[x])
    bins_per_chr = {}
    for i, c in enumerate(chrs_sorted):
        s = chr_map[c]
        e = chr_map[chrs_sorted[i+1]] if i+1 < len(chrs_sorted) else Xcnv.shape[1]
        bins_per_chr[c] = (s, e)

    target_idx = np.where(ad_sub.obs["cnv_ref"]=="target")[0]
    target_cells = ad_sub.obs["full_cell"].values[target_idx]
    target_malig = (ad_sub.obs["Malignant"].values[target_idx] == "Malignant").astype(int)
    cus_pred_t = ad_sub.obs["cus_pred"].values[target_idx]

    # target chrom CNV score（带方向：mean）和 magnitude（mean |·|）
    s, e = bins_per_chr[chrt]
    cnv_target = Xcnv[target_idx, s:e].mean(axis=1)
    cnv_target_abs = np.abs(Xcnv[target_idx, s:e]).mean(axis=1)
    # whole-genome CNV burden as control
    cnv_global = np.abs(Xcnv[target_idx]).mean(axis=1)

    # 计 score（手算 mean(|X_cnv|) 替代 cnv_score，避免依赖 leiden 聚类）
    cnv_sc_all = np.abs(Xcnv).mean(axis=1)
    cnv_sc = cnv_sc_all[target_idx]

    # ==== Metrics ====
    # 1. inferCNV target-chr signal: Malig vs Normal AUC
    if target_malig.sum()>=3 and (1-target_malig).sum()>=3:
        auc_chr_signed = roc_auc_score(target_malig, -cnv_target)  # loss = more negative for malig
        auc_chr_abs    = roc_auc_score(target_malig, cnv_target_abs)
        auc_global     = roc_auc_score(target_malig, cnv_global)
        auc_score      = roc_auc_score(target_malig, cnv_sc)
        # 2. CUS Malig vs Normal AUC on this patient (E12 OOF preds)
        auc_cus = roc_auc_score(target_malig, cus_pred_t)
    else:
        auc_chr_signed = auc_chr_abs = auc_global = auc_score = auc_cus = np.nan
    # 3. Spearman: CUS pred vs inferCNV target chrom abs signal
    rho, p = spearmanr(cus_pred_t, cnv_target_abs)

    print(f"  AUC (chr-signed loss-direction): {auc_chr_signed:.3f}", flush=True)
    print(f"  AUC (chr |signal|):              {auc_chr_abs:.3f}", flush=True)
    print(f"  AUC (whole-genome |signal|):     {auc_global:.3f}", flush=True)
    print(f"  AUC (cnv_score built-in):        {auc_score:.3f}", flush=True)
    print(f"  AUC (CUS top-300 OOF):           {auc_cus:.3f}", flush=True)
    print(f"  Spearman(CUS, infer chr |sig|):  ρ={rho:.3f} (p={p:.2e})", flush=True)

    auc_rows.append(dict(
        patient=pid, cnv=cnvname, target_chr=chrt,
        n_cells=n_target, n_malig=n_malig, n_normal=n_norm_t,
        auc_inferCNV_chr_signed=auc_chr_signed,
        auc_inferCNV_chr_abs=auc_chr_abs,
        auc_inferCNV_global=auc_global,
        auc_inferCNV_score=auc_score,
        auc_CUS_top300=auc_cus,
        spearman_CUS_vs_inferCNV_chr=rho,
        spearman_p=p,
    ))

    # 保存 per-cell scores 这个 patient
    df_cell = pd.DataFrame({
        "full_cell": target_cells,
        "Malignant": ad_sub.obs["Malignant"].values[target_idx],
        "cus_pred": cus_pred_t,
        f"infer_chr_{chrt}_mean": cnv_target,
        f"infer_chr_{chrt}_abs":  cnv_target_abs,
        "infer_global_abs": cnv_global,
        "cnv_score": cnv_sc,
    })
    df_cell.to_csv(os.path.join(OUTDIR, f"per_cell_{pid}_{cnvname}.csv"), index=False)

# ---- Save summary
df_auc = pd.DataFrame(auc_rows)
df_auc.to_csv(os.path.join(OUTDIR, "head_to_head_summary.csv"), index=False)
print("\n=== SUMMARY ==="); print(df_auc.to_string(index=False), flush=True)

# Means across patients
print("\n=== Mean across 5 patients ===")
for col in ["auc_CUS_top300","auc_inferCNV_chr_signed","auc_inferCNV_chr_abs",
            "auc_inferCNV_global","auc_inferCNV_score","spearman_CUS_vs_inferCNV_chr"]:
    print(f"  {col}: mean={df_auc[col].mean():.3f}, sd={df_auc[col].std():.3f}", flush=True)

print(f"\n[done] {time.ctime()} -> {OUTDIR}/", flush=True)
