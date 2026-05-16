#!/usr/bin/env python
# ============================================================
# 32_robustness_ablation.py — Phase 4 / E10 Robustness Ablation
# Three orthogonal challenges to CUS top-300 patient-CV finding:
#   A. Doublet contamination (Scrublet per-patient → drop high-score cells → rerun)
#   B. Sequencing depth confound (Spearman ρ between nCount_RNA and CUS predictions
#      + per-break ρ distribution; depth-decile AUC)
#   C. Batch effect (Harmony on PCA-50 with Patient_ID as batch → rerun)
# All AUC use same patient-level GroupKFold(n_splits=5) seed/order as E12.
# ============================================================
import os, time, json
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr
import xgboost as xgb

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
ROBDIR = "/home/shpc_100809/paper/imeta/result/naldini/robustness"
os.makedirs(ROBDIR, exist_ok=True)

XGB_KW = dict(max_depth=6, eta=0.1, subsample=0.8, colsample_bytree=0.8,
              objective="binary:logistic", eval_metric="auc", verbosity=0,
              nthread=20, tree_method="hist")
N_ROUNDS = 200


def cv_cus_top300(X_cus, y, groups, folds, seed_msg=""):
    """Replicate E12 CUS top-300 fold-internal Welch t selection + XGBoost."""
    preds = np.zeros(len(y))
    for fold_idx, (tr, te) in enumerate(folds):
        Xtr, Xte = X_cus[tr], X_cus[te]
        ytr, yte = y[tr], y[te]
        idx_pos = ytr == 1; idx_neg = ytr == 0
        m1 = Xtr[idx_pos].mean(0); m0 = Xtr[idx_neg].mean(0)
        v1 = Xtr[idx_pos].var(0) + 1e-12; v0 = Xtr[idx_neg].var(0) + 1e-12
        n1 = idx_pos.sum(); n0 = idx_neg.sum()
        t = (m1 - m0) / np.sqrt(v1/n1 + v0/n0)
        top = np.argsort(-np.abs(t))[:300]
        Xtr = Xtr[:, top]; Xte = Xte[:, top]
        dtr = xgb.DMatrix(Xtr, label=ytr); dte = xgb.DMatrix(Xte)
        bst = xgb.train(XGB_KW, dtr, num_boost_round=N_ROUNDS)
        preds[te] = bst.predict(dte)
    auc = roc_auc_score(y, preds)
    print(f"  [CUS top-300{seed_msg}] AUC = {auc:.4f}")
    return preds, auc


def cv_dense(X, y, groups, folds, label):
    """Run patient-CV XGBoost on a dense embedding (no fold-internal feature select)."""
    preds = np.zeros(len(y))
    for fold_idx, (tr, te) in enumerate(folds):
        dtr = xgb.DMatrix(X[tr], label=y[tr]); dte = xgb.DMatrix(X[te])
        bst = xgb.train(XGB_KW, dtr, num_boost_round=N_ROUNDS)
        preds[te] = bst.predict(dte)
    auc = roc_auc_score(y, preds)
    print(f"  [{label}] AUC = {auc:.4f}")
    return preds, auc


# ===========================================================
# Load data
# ===========================================================
print("[load] adata + CUS")
adata = sc.read_h5ad(os.path.join(OUTDIR, "naldini_dx.h5ad"))
cus = np.load(os.path.join(OUTDIR, "cus_dx_for_python.npy"))  # cells x breaks
cus_cells = pd.read_csv(os.path.join(OUTDIR, "cus_dx_cells.csv"))["full_cell"].tolist()
meta = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_meta.csv"))
meta = meta.set_index("full_cell").loc[cus_cells].reset_index()
y = (meta["Malignant"] == "Malignant").astype(int).values
groups = meta["Patient_ID"].values
ncount = meta["nCount_RNA"].values.astype(float)
print(f"  cells={len(y)}, malig={y.sum()}, patients={meta['Patient_ID'].nunique()}, "
      f"breaks={cus.shape[1]}")

# 让 adata 与 cus 对齐（adata 的 obs 索引就是 full_cell）
adata = adata[cus_cells].copy()
assert list(adata.obs_names) == cus_cells

# 5-fold GroupKFold（与 E12 完全一致）
gkf = GroupKFold(n_splits=5)
folds = list(gkf.split(np.zeros(len(y)), y, groups))
print(f"  5 folds: " + ", ".join(str(len(v)) for _, v in folds))

# ===========================================================
# Baseline: CUS top-300 (replicate E12 0.9676)
# ===========================================================
print("\n[A] baseline CUS top-300 (replicate E12)")
preds_base, auc_base = cv_cus_top300(cus, y, groups, folds, seed_msg=" baseline")

# ===========================================================
# A. Doublet ablation (Scrublet per-patient)
# ===========================================================
print("\n[B] Doublet detection (Scrublet per Patient_ID)")
import scrublet as scr
# raw counts dense matrix (sparse → dense per patient is fine; 8309 cells × 29338 genes)
counts = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
db_score = np.full(len(y), np.nan, dtype=float)
db_call = np.zeros(len(y), dtype=bool)
t0 = time.time()
for pid in meta["Patient_ID"].unique():
    idx = np.where(meta["Patient_ID"].values == pid)[0]
    if len(idx) < 30:
        # scrublet 不稳定，标记为 non-doublet
        db_score[idx] = 0.0
        continue
    sub = counts[idx]
    try:
        s = scr.Scrublet(sub, expected_doublet_rate=0.06, random_state=42)
        ds, dc = s.scrub_doublets(min_counts=2, min_cells=3,
                                  min_gene_variability_pctl=85, n_prin_comps=30,
                                  verbose=False)
        db_score[idx] = ds
        if dc is not None:
            db_call[idx] = dc.astype(bool)
    except Exception as e:
        print(f"   [{pid}] scrublet failed: {e}, mark all 0")
        db_score[idx] = 0.0
print(f"  scrublet done in {time.time()-t0:.1f}s, "
      f"called doublets: {db_call.sum()} ({100*db_call.mean():.2f}%)")

# 输出 doublet 分数
pd.DataFrame({
    "full_cell": cus_cells, "Patient_ID": groups, "y": y,
    "doublet_score": db_score, "doublet_call": db_call.astype(int)
}).to_csv(os.path.join(ROBDIR, "scrublet_scores.csv"), index=False)

# 用 0.20 阈值（更严格）和默认 call 都做一次
keep_default = ~db_call
keep_strict = db_score < 0.20
print(f"  after default-call filter: {keep_default.sum()} cells")
print(f"  after 0.20 threshold:     {keep_strict.sum()} cells")

# rerun CUS-top300
res_doublet = []
for label, keep in [("default_call", keep_default), ("score_lt_0.20", keep_strict)]:
    n_drop = (~keep).sum()
    if n_drop == 0:
        # no cells dropped, baseline AUC
        res_doublet.append(dict(filter=label, n_drop=0, auc=auc_base, dauc=0.0))
        print(f"   {label}: no cells dropped → AUC {auc_base:.4f}")
        continue
    # 重新做 patient-CV (在保留的 cells 上)
    folds_kept = list(GroupKFold(n_splits=5).split(
        np.zeros(keep.sum()), y[keep], groups[keep]))
    _, auc_k = cv_cus_top300(cus[keep], y[keep], groups[keep], folds_kept,
                             seed_msg=f" {label}")
    res_doublet.append(dict(filter=label, n_drop=int(n_drop),
                            auc=float(auc_k), dauc=float(auc_k - auc_base)))
df_db = pd.DataFrame(res_doublet)
df_db.to_csv(os.path.join(ROBDIR, "doublet_ablation.csv"), index=False)
print(df_db.to_string(index=False))

# ===========================================================
# B. Depth correlation
# ===========================================================
print("\n[C] Depth correlation analysis")
# C.1 baseline CUS prediction vs nCount
rho_pred, p_pred = spearmanr(ncount, preds_base)
print(f"  Spearman(nCount, CUS_pred) = {rho_pred:.4f}, p = {p_pred:.3g}")

# C.2 per-break Spearman with nCount (genome-wide depth confound check)
print("  per-break Spearman with nCount (this may take 1-2 min)…")
t0 = time.time()
n_breaks = cus.shape[1]
# vectorize Spearman: rank both axes then Pearson
from scipy.stats import rankdata
rk_nc = rankdata(ncount)
# rank each break (column-wise on transposed matrix)
rk_brk = np.apply_along_axis(rankdata, 0, cus)
# Pearson between rk_nc and each break rank
rk_nc_c = rk_nc - rk_nc.mean()
rk_brk_c = rk_brk - rk_brk.mean(axis=0, keepdims=True)
num = (rk_brk_c * rk_nc_c[:, None]).sum(axis=0)
den = np.sqrt((rk_brk_c**2).sum(axis=0) * (rk_nc_c**2).sum())
rho_brk = num / den
print(f"  per-break ρ done in {time.time()-t0:.1f}s")
print(f"    median |ρ| = {np.median(np.abs(rho_brk)):.4f}")
print(f"    fraction |ρ|>0.3 = {(np.abs(rho_brk)>0.3).mean():.4f}")
print(f"    fraction |ρ|>0.5 = {(np.abs(rho_brk)>0.5).mean():.4f}")

# C.3 depth-decile AUC stability
print("  AUC per nCount decile:")
deciles = pd.qcut(ncount, q=10, labels=False, duplicates="drop")
dec_rows = []
for d in sorted(np.unique(deciles)):
    idx = deciles == d
    if y[idx].sum() < 5 or (1-y[idx]).sum() < 5:
        a = np.nan
    else:
        a = roc_auc_score(y[idx], preds_base[idx])
    dec_rows.append(dict(decile=int(d), n=int(idx.sum()),
                         malig=int(y[idx].sum()),
                         norm=int((1-y[idx]).sum()),
                         nCount_med=float(np.median(ncount[idx])),
                         auc=float(a) if not np.isnan(a) else None))
    print(f"    D{d}: n={idx.sum():4d}, malig={int(y[idx].sum()):3d}, "
          f"normal={int((1-y[idx]).sum()):3d}, AUC={a if not np.isnan(a) else 'NA'}")
df_dec = pd.DataFrame(dec_rows)
df_dec.to_csv(os.path.join(ROBDIR, "depth_decile_auc.csv"), index=False)

# 保存 per-break ρ
pd.DataFrame({"break_idx": np.arange(n_breaks), "rho": rho_brk}).to_csv(
    os.path.join(ROBDIR, "depth_per_break_spearman.csv"), index=False)

# 保存 summary
depth_summary = dict(
    rho_pred_vs_nCount=float(rho_pred),
    p_pred_vs_nCount=float(p_pred),
    median_abs_rho_per_break=float(np.median(np.abs(rho_brk))),
    frac_abs_rho_gt_0p3=float((np.abs(rho_brk)>0.3).mean()),
    frac_abs_rho_gt_0p5=float((np.abs(rho_brk)>0.5).mean()),
    decile_aucs=[float(r["auc"]) if r["auc"] is not None else None for r in dec_rows]
)
with open(os.path.join(ROBDIR, "depth_summary.json"), "w") as f:
    json.dump(depth_summary, f, indent=2)
print(f"  → {ROBDIR}/depth_summary.json")

# ===========================================================
# C. Batch correction (Harmony on PCA-50 — same embedding as E12 PCA)
# ===========================================================
print("\n[D] Harmony batch correction on PCA-50")
import harmonypy as hm

pca = np.load(os.path.join(OUTDIR, "pca_emb.npy"))
pca_cells = pd.read_csv(os.path.join(OUTDIR, "pca_emb_cells.csv"))["full_cell"].tolist()
pca = pd.DataFrame(pca, index=pca_cells).loc[cus_cells].values
print(f"  PCA: {pca.shape}")

# AUC pre-Harmony (与 E12 PCA 0.9782 应一致)
print("  pre-Harmony PCA…")
preds_pca, auc_pca = cv_dense(pca, y, groups, folds, "PCA-50 pre")

# Harmony
print("  running Harmony (Patient_ID as batch)…")
t0 = time.time()
meta_hm = pd.DataFrame({"Patient_ID": groups})
ho = hm.run_harmony(pca, meta_hm, vars_use=["Patient_ID"], max_iter_harmony=20,
                    nclust=50, theta=2)
pca_hm = np.asarray(ho.Z_corr)
if pca_hm.shape[0] != len(y):
    pca_hm = pca_hm.T
assert pca_hm.shape[0] == len(y), f"shape mismatch {pca_hm.shape}"
print(f"  Harmony done in {time.time()-t0:.1f}s, shape {pca_hm.shape}")

print("  post-Harmony PCA…")
preds_pcahm, auc_pcahm = cv_dense(pca_hm, y, groups, folds, "PCA-50 post-Harmony")

batch_rows = [
    dict(stage="pre_Harmony",  feature="PCA50", auc=float(auc_pca)),
    dict(stage="post_Harmony", feature="PCA50", auc=float(auc_pcahm),
         dauc=float(auc_pcahm - auc_pca)),
]
df_b = pd.DataFrame(batch_rows)
df_b.to_csv(os.path.join(ROBDIR, "harmony_batch.csv"), index=False)
print(df_b.to_string(index=False))

# 保存 harmony 后嵌入
np.save(os.path.join(ROBDIR, "pca_harmony_emb.npy"), pca_hm)


# ===========================================================
# Final summary
# ===========================================================
print("\n" + "="*60)
print("E10 Robustness Ablation Summary")
print("="*60)
final = {
    "baseline_CUS_top300_AUC": float(auc_base),
    "doublet_ablation": res_doublet,
    "depth": depth_summary,
    "batch": batch_rows,
}
with open(os.path.join(ROBDIR, "robustness_summary.json"), "w") as f:
    json.dump(final, f, indent=2)
print(json.dumps(final, indent=2))
print(f"\n[done] saved to {ROBDIR}/")
