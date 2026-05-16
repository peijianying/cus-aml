#!/usr/bin/env python
# ============================================================
# 38_celltype_calibration.py
# Two reviewer-blockers, fast on existing E12 predictions:
#   A. Per-cell-type AUC + confusion (does CUS work in all cell types?)
#   B. Calibration curve + Brier score
#   C. Decision Curve Analysis (DCA, net benefit at clinical thresholds)
# ============================================================
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import (roc_auc_score, brier_score_loss,
                              confusion_matrix)
from sklearn.calibration import calibration_curve
from scipy.stats import spearmanr

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/celltype_calib"
os.makedirs(OUTDIR, exist_ok=True)
FIG = os.path.join(OUTDIR, "figures")
os.makedirs(FIG, exist_ok=True)

# ---- Load
preds = pd.read_csv(
    "/home/shpc_100809/paper/imeta/result/naldini/benchmark/benchmark_predictions.csv")
meta  = pd.read_csv(
    "/home/shpc_100809/paper/imeta/result/naldini/benchmark/naldini_dx_meta.csv")
meta = meta.set_index("full_cell")
preds = preds.set_index("full_cell")
df = preds.join(meta[["Classified_Celltype","nCount_RNA"]], how="left")
df["y"] = df["y"].astype(int)
print(f"[in] {len(df)} cells, celltypes={df['Classified_Celltype'].nunique()}")

# ===========================================================
# A. Per-cell-type performance
# ===========================================================
print("\n=== A. Per-cell-type CUS top-300 performance ===")
ct_rows = []
for ct in sorted(df["Classified_Celltype"].dropna().unique()):
    sub = df[df["Classified_Celltype"] == ct]
    n = len(sub); npos = int(sub["y"].sum()); nneg = n - npos
    if min(npos, nneg) < 5:
        ct_rows.append(dict(celltype=ct, n=n, n_malig=npos, n_normal=nneg,
                            cus_auc=np.nan, cus_pred_mean_malig=np.nan,
                            cus_pred_mean_normal=np.nan,
                            note="insufficient class balance"))
        continue
    auc = roc_auc_score(sub["y"], sub["pred_CUS_top300"])
    auc_gf = roc_auc_score(sub["y"], sub["pred_Geneformer"])
    auc_pca = roc_auc_score(sub["y"], sub["pred_PCA"])
    p_mal = sub.loc[sub["y"]==1, "pred_CUS_top300"].mean()
    p_norm = sub.loc[sub["y"]==0, "pred_CUS_top300"].mean()
    ct_rows.append(dict(
        celltype=ct, n=n, n_malig=npos, n_normal=nneg,
        cus_auc=auc, geneformer_auc=auc_gf, pca_auc=auc_pca,
        cus_pred_mean_malig=p_mal, cus_pred_mean_normal=p_norm,
        note="ok"))
ct_df = pd.DataFrame(ct_rows).sort_values("cus_auc", ascending=False)
ct_df.to_csv(os.path.join(OUTDIR, "celltype_auc.csv"), index=False)
print(ct_df.to_string(index=False))

# ===========================================================
# B. Calibration + Brier
# ===========================================================
print("\n=== B. Calibration + Brier ===")
y = df["y"].values
calib_rows = []
for col in ["pred_CUS_top300", "pred_Geneformer", "pred_PCA", "pred_HVG300"]:
    p = df[col].values
    brier = brier_score_loss(y, p)
    # 10-bin calibration
    frac_pos, mean_pred = calibration_curve(y, p, n_bins=10, strategy="quantile")
    calib_rows.append(dict(method=col.replace("pred_",""),
                           brier=float(brier),
                           mean_pred=mean_pred.tolist(),
                           frac_pos=frac_pos.tolist()))
    print(f"  {col}: Brier={brier:.4f}")

# Save calibration
import json
with open(os.path.join(OUTDIR, "calibration.json"), "w") as f:
    json.dump(calib_rows, f, indent=2)

# ===========================================================
# C. Decision Curve Analysis
# Net benefit = (TP/N) - (FP/N) * pt/(1-pt)
# pt: threshold probability of malignancy
# ===========================================================
print("\n=== C. Decision Curve Analysis ===")
def net_benefit(y, p, pt):
    pred = p >= pt
    tp = int(((pred==1) & (y==1)).sum())
    fp = int(((pred==1) & (y==0)).sum())
    n = len(y)
    if n == 0: return np.nan
    if pt >= 1: return 0.0
    return tp/n - fp/n * pt/(1-pt)

pts = np.arange(0.01, 0.99, 0.02)
dca_rows = []
for col in ["pred_CUS_top300", "pred_Geneformer", "pred_PCA", "pred_HVG300"]:
    p = df[col].values
    nbs = [net_benefit(y, p, pt) for pt in pts]
    dca_rows.append({"method": col.replace("pred_",""), "pt": pts.tolist(),
                     "nb": nbs})
# 边界曲线: treat-all + treat-none
prev = float(y.mean())
nb_all = [prev - (1-prev)*pt/(1-pt) if pt<1 else 0 for pt in pts]
nb_none = [0]*len(pts)
dca_rows.append({"method":"treat_all","pt":pts.tolist(),"nb":nb_all})
dca_rows.append({"method":"treat_none","pt":pts.tolist(),"nb":nb_none})
with open(os.path.join(OUTDIR, "dca.json"), "w") as f:
    json.dump(dca_rows, f, indent=2)

# ===========================================================
# Figures
# ===========================================================
COLORS = {"CUS_top300":"#D7263D","Geneformer":"#3D5A80",
          "PCA":"#777777","HVG300":"#F77F00",
          "treat_all":"#888888","treat_none":"#cccccc"}

# Panel A: per-cell-type AUC bar
fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
plot_df = ct_df[ct_df["note"]=="ok"].copy().sort_values("cus_auc")
y_pos = np.arange(len(plot_df))
ax.barh(y_pos, plot_df["cus_auc"], color="#D7263D", alpha=0.85, label="CUS")
ax.barh(y_pos+0.25, plot_df["geneformer_auc"], height=0.25, color="#3D5A80",
        alpha=0.85, label="Geneformer")
ax.set_yticks(y_pos)
ax.set_yticklabels([f"{ct} (n={n})" for ct, n in zip(plot_df["celltype"], plot_df["n"])],
                   fontsize=8)
for i, (auc, n_m, n_n) in enumerate(zip(plot_df["cus_auc"], plot_df["n_malig"], plot_df["n_normal"])):
    ax.text(auc+0.005, i, f"{auc:.3f} ({n_m}M/{n_n}N)", va="center", fontsize=7)
ax.axvline(0.5, color="k", linestyle="--", linewidth=0.5, alpha=0.5)
ax.set_xlim(0.4, 1.05)
ax.set_xlabel("AUC")
ax.set_title("Per-cell-type CUS performance (Naldini Dx)")
ax.legend(loc="lower right", fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "celltype_auc.pdf"))
plt.savefig(os.path.join(FIG, "celltype_auc.png"), dpi=200)
plt.close()
print(f"  saved celltype_auc.pdf")

# Panel B: calibration
fig, ax = plt.subplots(figsize=(5, 5), dpi=150)
for r in calib_rows:
    ax.plot(r["mean_pred"], r["frac_pos"], "o-",
            color=COLORS[r["method"]],
            label=f"{r['method']} (Brier={r['brier']:.3f})", linewidth=1.6)
ax.plot([0,1],[0,1], "k--", linewidth=0.8, alpha=0.5, label="perfectly calibrated")
ax.set_xlabel("mean predicted probability")
ax.set_ylabel("fraction positive")
ax.set_title("Calibration curve (10-bin quantile)")
ax.legend(loc="lower right", fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "calibration.pdf"))
plt.savefig(os.path.join(FIG, "calibration.png"), dpi=200)
plt.close()
print(f"  saved calibration.pdf")

# Panel C: DCA
fig, ax = plt.subplots(figsize=(7, 5), dpi=150)
for r in dca_rows:
    ax.plot(r["pt"], r["nb"], color=COLORS.get(r["method"],"#aaa"),
            label=r["method"],
            linewidth=2 if r["method"]=="CUS_top300" else 1.2,
            linestyle="--" if r["method"] in ("treat_all","treat_none") else "-")
ax.set_xlabel("Threshold probability $p_t$")
ax.set_ylabel("Net benefit")
ax.set_title("Decision curve analysis (Naldini Dx)")
ax.set_ylim(-0.05, prev+0.05)
ax.legend(loc="upper right", fontsize=8)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "dca.pdf"))
plt.savefig(os.path.join(FIG, "dca.png"), dpi=200)
plt.close()
print(f"  saved dca.pdf")

# ---- Brier summary
print("\n=== Brier scores ===")
print(pd.DataFrame([{"method":r["method"],"brier":r["brier"]} for r in calib_rows]).to_string(index=False))
print(f"\n[done] {OUTDIR}/")
