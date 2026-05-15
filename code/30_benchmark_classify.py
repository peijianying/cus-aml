#!/usr/bin/env python
# ============================================================
# 30_benchmark_classify.py — Phase 4 / E12 Step 6
# Patient-level 5-fold CV XGBoost on 4 cell embeddings:
#   CUS top-300 (R-side via fold-internal diff selection — replicated here)
#   Geneformer V1-10M (zero-shot, 256-dim)
#   scVI (HVG-2000 → 30-dim VAE)
#   PCA (HVG-2000 → 50 PCs)
#   HVG-300 log-norm raw expression
# Compare AUC + DeLong
# ============================================================
import os, sys, time, pickle
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold, GroupKFold
from sklearn.metrics import roc_auc_score, roc_curve
import xgboost as xgb

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"

# ---------- DeLong test ----------
def compute_midrank(x):
    J = np.argsort(x)
    Z = x[J]
    N = len(x)
    T = np.zeros(N, dtype=float)
    i = 0
    while i < N:
        j = i
        while j < N and Z[j] == Z[i]:
            j += 1
        T[i:j] = 0.5*(i + j - 1) + 1
        i = j
    T2 = np.empty(N, dtype=float)
    T2[J] = T
    return T2

def fast_delong(predictions_sorted_transposed, label_1_count):
    m = label_1_count
    n = predictions_sorted_transposed.shape[1] - m
    positive_examples = predictions_sorted_transposed[:, :m]
    negative_examples = predictions_sorted_transposed[:, m:]
    k = predictions_sorted_transposed.shape[0]
    tx = np.empty([k, m]); ty = np.empty([k, n]); tz = np.empty([k, m + n])
    for r in range(k):
        tx[r, :] = compute_midrank(positive_examples[r, :])
        ty[r, :] = compute_midrank(negative_examples[r, :])
        tz[r, :] = compute_midrank(predictions_sorted_transposed[r, :])
    aucs = tz[:, :m].sum(axis=1) / m / n - float(m + 1.0) / 2.0 / n
    v01 = (tz[:, :m] - tx[:, :]) / n
    v10 = 1.0 - (tz[:, m:] - ty[:, :]) / m
    sx = np.cov(v01); sy = np.cov(v10)
    if sx.ndim == 0: sx = sx.reshape(1,1)
    if sy.ndim == 0: sy = sy.reshape(1,1)
    delongcov = sx / m + sy / n
    return aucs, delongcov

def delong_test(y_true, p1, p2):
    order = np.argsort(-y_true)
    label_1_count = int(np.sum(y_true == 1))
    preds = np.vstack([p1, p2])[:, order]
    aucs, cov = fast_delong(preds, label_1_count)
    L = np.array([[1, -1]])
    z = (aucs[0] - aucs[1]) / np.sqrt(L @ cov @ L.T)[0, 0]
    from scipy.stats import norm
    p = 2 * (1 - norm.cdf(abs(z)))
    return float(aucs[0]), float(aucs[1]), float(z), float(p)


# ---------- Load meta ----------
meta = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_meta.csv"))
meta["y"] = (meta["Malignant"] == "Malignant").astype(int)
print(f"[meta] {len(meta)} cells, malig={meta['y'].sum()}, patients={meta['Patient_ID'].nunique()}")

# ---------- CUS top-300 (R-side data) ----------
import subprocess, json
# 直接从 R 端读已保存的 cus_matrix.rds 是麻烦事；改：用 R 算一遍并存 csv
cus_csv = os.path.join(OUTDIR, "cus_dx_for_python.npy")
cus_breaks_csv = os.path.join(OUTDIR, "cus_dx_breaks.csv")
cus_cells_csv = os.path.join(OUTDIR, "cus_dx_cells.csv")
if not os.path.exists(cus_csv):
    print("[CUS] exporting CUS matrix via R subprocess...")
    rscript = """
suppressPackageStartupMessages({library(data.table); library(reticulate)})
.libPaths('/home/shpc_100809/miniconda3/envs/R43/lib/R/library')
CUS <- readRDS('/home/shpc_100809/paper/imeta/result/naldini/cus_matrix.rds')
meta <- readRDS('/home/shpc_100809/paper/imeta/result/naldini/cus_meta.rds')
dx_cells <- meta[meta$Patient_Sample == 'Diagnosis', 'full_cell']
CUSdx <- CUS[, dx_cells]
saveRDS(CUSdx, '/home/shpc_100809/paper/imeta/result/naldini/benchmark/cus_dx.rds')
fwrite(data.table(break_id = rownames(CUSdx)),
       '/home/shpc_100809/paper/imeta/result/naldini/benchmark/cus_dx_breaks.csv')
fwrite(data.table(full_cell = colnames(CUSdx)),
       '/home/shpc_100809/paper/imeta/result/naldini/benchmark/cus_dx_cells.csv')
"""
    subprocess.run(["/home/shpc_100809/miniconda3/envs/R43/bin/Rscript", "--vanilla", "-e", rscript], check=True)
    # 然后再用 R 转 npy（写一个简单转换）— 也可以这里用 rpy2 / 直接 RDS 在 Python 读
    rscript2 = """
suppressPackageStartupMessages({library(data.table)})
.libPaths('/home/shpc_100809/miniconda3/envs/R43/lib/R/library')
CUSdx <- readRDS('/home/shpc_100809/paper/imeta/result/naldini/benchmark/cus_dx.rds')
M <- as.matrix(CUSdx)
# transpose to cells x breaks
M <- t(M)
fwrite(as.data.table(M), '/home/shpc_100809/paper/imeta/result/naldini/benchmark/cus_dx_matrix.csv')
"""
    subprocess.run(["/home/shpc_100809/miniconda3/envs/R43/bin/Rscript", "--vanilla", "-e", rscript2], check=True)
    # 读回 numpy
    df = pd.read_csv(os.path.join(OUTDIR, "cus_dx_matrix.csv"))
    cus = df.values.astype(np.float32)
    np.save(cus_csv, cus)
    print(f"  CUS dx matrix saved: {cus.shape}")

cus = np.load(cus_csv)
cus_cells = pd.read_csv(cus_cells_csv)["full_cell"].tolist()
cus_breaks = pd.read_csv(cus_breaks_csv)["break_id"].tolist()
print(f"[CUS] {cus.shape} (cells x breaks)")
assert cus.shape[0] == len(cus_cells)

# 对齐 meta 顺序
meta_cus = meta.set_index("full_cell").loc[cus_cells].reset_index()
y_cus = meta_cus["y"].values
groups_cus = meta_cus["Patient_ID"].values

# ---------- Load other embeddings (align to meta) ----------
gf = np.load(os.path.join(OUTDIR, "geneformer_emb.npy"))
gf_cells = pd.read_csv(os.path.join(OUTDIR, "geneformer_emb_cells.csv"))["full_cell"].tolist()
gf_df = pd.DataFrame(gf, index=gf_cells)
gf_aligned = gf_df.loc[cus_cells].values
print(f"[GF] {gf_aligned.shape}")

pca = np.load(os.path.join(OUTDIR, "pca_emb.npy"))
pca_cells = pd.read_csv(os.path.join(OUTDIR, "pca_emb_cells.csv"))["full_cell"].tolist()
pca_df = pd.DataFrame(pca, index=pca_cells)
pca_aligned = pca_df.loc[cus_cells].values
print(f"[PCA] {pca_aligned.shape}")

hvg_path = os.path.join(OUTDIR, "hvg300_emb.npy")
if os.path.exists(hvg_path):
    hvg = np.load(hvg_path)
    hvg_aligned = pd.DataFrame(hvg, index=pca_cells).loc[cus_cells].values
    print(f"[HVG-300] {hvg_aligned.shape}")
else:
    hvg_aligned = None

scvi_path = os.path.join(OUTDIR, "scvi_emb.npy")
if os.path.exists(scvi_path):
    scvi_ = np.load(scvi_path)
    scvi_aligned = pd.DataFrame(scvi_, index=pca_cells).loc[cus_cells].values
    print(f"[scVI] {scvi_aligned.shape}")
else:
    scvi_aligned = None
    print("[scVI] not yet available, will skip")


# ---------- Patient-level 5-fold CV ----------
np.random.seed(42)
gkf = GroupKFold(n_splits=5)
folds = list(gkf.split(np.zeros(len(y_cus)), y_cus, groups_cus))
print(f"\n[CV] 5-fold patient-level. Sizes: " +
      ", ".join(str(len(v)) for _, v in folds))

XGB_KW = dict(max_depth=6, eta=0.1, subsample=0.8, colsample_bytree=0.8,
               objective="binary:logistic", eval_metric="auc", verbosity=0,
               nthread=20, tree_method="hist")
N_ROUNDS = 200

def cv_with_features(X, y, groups, name, fold_iter, feature_select=None):
    """If feature_select='cus_diff_top300': do fold-internal top-300 diff t-test selection."""
    preds = np.zeros(len(y))
    t0 = time.time()
    for fold_idx, (tr, te) in enumerate(fold_iter):
        Xtr, Xte = X[tr], X[te]
        ytr, yte = y[tr], y[te]
        if feature_select == "cus_diff_top300":
            # Welch t-test in train only
            idx_pos = ytr == 1; idx_neg = ytr == 0
            m1 = Xtr[idx_pos].mean(0); m0 = Xtr[idx_neg].mean(0)
            v1 = Xtr[idx_pos].var(0) + 1e-12; v0 = Xtr[idx_neg].var(0) + 1e-12
            n1 = idx_pos.sum(); n0 = idx_neg.sum()
            t = (m1 - m0) / np.sqrt(v1/n1 + v0/n0)
            top = np.argsort(-np.abs(t))[:300]
            Xtr = Xtr[:, top]; Xte = Xte[:, top]
        dtr = xgb.DMatrix(Xtr, label=ytr)
        dte = xgb.DMatrix(Xte)
        bst = xgb.train(XGB_KW, dtr, num_boost_round=N_ROUNDS)
        preds[te] = bst.predict(dte)
    auc = roc_auc_score(y, preds)
    elapsed = time.time() - t0
    print(f"  [{name}] AUC = {auc:.4f}  ({elapsed:.1f}s)")
    return preds, auc, elapsed

print("\n[run] Patient-CV XGBoost on each feature set")
results = {}

p, auc, t = cv_with_features(cus, y_cus, groups_cus, "CUS top-300 (fold-internal)", folds,
                              feature_select="cus_diff_top300")
results["CUS_top300"] = {"pred": p, "auc": auc, "time": t, "ndim": 300}

p, auc, t = cv_with_features(gf_aligned, y_cus, groups_cus, "Geneformer V1-10M (256d)", folds)
results["Geneformer"] = {"pred": p, "auc": auc, "time": t, "ndim": gf_aligned.shape[1]}

p, auc, t = cv_with_features(pca_aligned, y_cus, groups_cus, "PCA (HVG2000->50PC)", folds)
results["PCA"] = {"pred": p, "auc": auc, "time": t, "ndim": pca_aligned.shape[1]}

if hvg_aligned is not None:
    p, auc, t = cv_with_features(hvg_aligned, y_cus, groups_cus, "HVG-300 lognorm", folds)
    results["HVG300"] = {"pred": p, "auc": auc, "time": t, "ndim": 300}

if scvi_aligned is not None:
    p, auc, t = cv_with_features(scvi_aligned, y_cus, groups_cus, "scVI (HVG2000->30 VAE)", folds)
    results["scVI"] = {"pred": p, "auc": auc, "time": t, "ndim": scvi_aligned.shape[1]}

# ---------- DeLong vs CUS ----------
print("\n[DeLong] vs CUS top-300:")
delong_rows = []
p_cus = results["CUS_top300"]["pred"]
auc_cus = results["CUS_top300"]["auc"]
for name in ["Geneformer", "PCA", "HVG300", "scVI"]:
    if name not in results: continue
    p_other = results[name]["pred"]
    auc1, auc2, z, p_val = delong_test(y_cus.astype(int), p_cus, p_other)
    print(f"  CUS vs {name}: AUC {auc1:.4f} vs {auc2:.4f}, z={z:.3f}, p={p_val:.4g}")
    delong_rows.append({"method": name, "auc_cus": auc1, "auc_other": auc2,
                         "z": z, "p_value": p_val})

# ---------- Save ----------
summary = pd.DataFrame([
    {"method": k, "auc": v["auc"], "n_features_used": v["ndim"], "wall_time_s": v["time"]}
    for k, v in results.items()
])
print("\n[summary]")
print(summary)
summary.to_csv(os.path.join(OUTDIR, "benchmark_summary.csv"), index=False)
pd.DataFrame(delong_rows).to_csv(os.path.join(OUTDIR, "benchmark_delong.csv"), index=False)

# 保存 per-cell predictions
pred_df = pd.DataFrame({"full_cell": cus_cells, "y": y_cus, "Patient_ID": groups_cus})
for k, v in results.items():
    pred_df[f"pred_{k}"] = v["pred"]
pred_df.to_csv(os.path.join(OUTDIR, "benchmark_predictions.csv"), index=False)
print("[done]")
