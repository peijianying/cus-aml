#!/usr/bin/env python
# 32b: 仅补完 Harmony batch 部分 + 合并 final JSON（已存的 scrublet/depth 不重跑）
import os, time, json
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
import xgboost as xgb
import harmonypy as hm

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
ROBDIR = "/home/shpc_100809/paper/imeta/result/naldini/robustness"

XGB_KW = dict(max_depth=6, eta=0.1, subsample=0.8, colsample_bytree=0.8,
              objective="binary:logistic", eval_metric="auc", verbosity=0,
              nthread=20, tree_method="hist")
N_ROUNDS = 200

def cv_dense(X, y, folds, label):
    preds = np.zeros(len(y))
    for tr, te in folds:
        dtr = xgb.DMatrix(X[tr], label=y[tr]); dte = xgb.DMatrix(X[te])
        preds[te] = xgb.train(XGB_KW, dtr, num_boost_round=N_ROUNDS).predict(dte)
    auc = roc_auc_score(y, preds)
    print(f"  [{label}] AUC = {auc:.4f}")
    return preds, auc

cus_cells = pd.read_csv(os.path.join(OUTDIR, "cus_dx_cells.csv"))["full_cell"].tolist()
meta = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_meta.csv"))
meta = meta.set_index("full_cell").loc[cus_cells].reset_index()
y = (meta["Malignant"] == "Malignant").astype(int).values
groups = meta["Patient_ID"].values
folds = list(GroupKFold(n_splits=5).split(np.zeros(len(y)), y, groups))

pca = np.load(os.path.join(OUTDIR, "pca_emb.npy"))
pca_cells = pd.read_csv(os.path.join(OUTDIR, "pca_emb_cells.csv"))["full_cell"].tolist()
pca = pd.DataFrame(pca, index=pca_cells).loc[cus_cells].values
print(f"PCA shape {pca.shape}")

print("[pre]")
preds_pca, auc_pca = cv_dense(pca, y, folds, "PCA-50 pre")

print("[harmony]")
t0 = time.time()
ho = hm.run_harmony(pca, pd.DataFrame({"Patient_ID": groups}),
                    vars_use=["Patient_ID"], max_iter_harmony=20, nclust=50, theta=2)
pca_hm = np.asarray(ho.Z_corr)
if pca_hm.shape[0] != len(y):
    pca_hm = pca_hm.T
assert pca_hm.shape[0] == len(y), pca_hm.shape
print(f"Harmony shape {pca_hm.shape}  ({time.time()-t0:.1f}s)")

preds_hm, auc_hm = cv_dense(pca_hm, y, folds, "PCA-50 post-Harmony")

batch_rows = [
    dict(stage="pre_Harmony",  feature="PCA50", auc=float(auc_pca), dauc=0.0),
    dict(stage="post_Harmony", feature="PCA50", auc=float(auc_hm),
         dauc=float(auc_hm - auc_pca)),
]
df_b = pd.DataFrame(batch_rows)
df_b.to_csv(os.path.join(ROBDIR, "harmony_batch.csv"), index=False)
print(df_b.to_string(index=False))
np.save(os.path.join(ROBDIR, "pca_harmony_emb.npy"), pca_hm)

# 合并 final summary
res_doublet = pd.read_csv(os.path.join(ROBDIR, "doublet_ablation.csv")).to_dict("records")
with open(os.path.join(ROBDIR, "depth_summary.json")) as f:
    depth_summary = json.load(f)

final = {
    "baseline_CUS_top300_AUC": 0.9676,
    "doublet_ablation": res_doublet,
    "depth": depth_summary,
    "batch": batch_rows,
}
with open(os.path.join(ROBDIR, "robustness_summary.json"), "w") as f:
    json.dump(final, f, indent=2)
print("\n=== robustness_summary.json ===")
print(json.dumps(final, indent=2))
print("[done]")
