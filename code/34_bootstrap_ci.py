#!/usr/bin/env python
# ============================================================
# 34_bootstrap_ci.py — 1000-bootstrap 95% CI for all key AUCs
# Patient-level cluster bootstrap to reflect the true unit of replication
# ============================================================
import os, json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
ROBDIR = "/home/shpc_100809/paper/imeta/result/naldini/robustness"
LASRY  = "/home/shpc_100809/paper/imeta/result/lasry"
CIDIR  = "/home/shpc_100809/paper/imeta/result/ci"
os.makedirs(CIDIR, exist_ok=True)

N_BOOT = 1000
RNG = np.random.default_rng(42)

def cluster_bootstrap_auc(y, p, groups, n_boot=N_BOOT, rng=RNG):
    """Resample groups (patients) with replacement; collect AUCs."""
    groups = np.asarray(groups); y = np.asarray(y); p = np.asarray(p)
    uniq = np.unique(groups)
    aucs = []
    for _ in range(n_boot):
        sel = rng.choice(uniq, size=len(uniq), replace=True)
        # gather indices of all cells whose patient is in `sel` (with multiplicity)
        idx_lists = []
        for g in sel:
            idx_lists.append(np.where(groups == g)[0])
        idx = np.concatenate(idx_lists)
        ys, ps = y[idx], p[idx]
        if len(np.unique(ys)) < 2:
            continue
        aucs.append(roc_auc_score(ys, ps))
    a = np.array(aucs)
    return float(np.mean(a)), float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5)), len(a)


# ===========================================================
# 1. Naldini benchmark (CUS / Geneformer / PCA / HVG) — patient-CV preds
# ===========================================================
print("=== Naldini benchmark 4 methods ===")
preds = pd.read_csv(os.path.join(OUTDIR, "benchmark_predictions.csv"))
y = preds["y"].values; groups = preds["Patient_ID"].values
rows = []
for col in ["pred_CUS_top300", "pred_Geneformer", "pred_PCA", "pred_HVG300"]:
    p = preds[col].values
    pt_auc = roc_auc_score(y, p)
    mean, lo, hi, n = cluster_bootstrap_auc(y, p, groups)
    rows.append(dict(cohort="Naldini_Dx", method=col.replace("pred_",""),
                     auc=pt_auc, boot_mean=mean, ci_lo=lo, ci_hi=hi, n_boot=n))
    print(f"  {col}: AUC={pt_auc:.4f}  95%CI=[{lo:.4f}, {hi:.4f}] (mean {mean:.4f})")

# ===========================================================
# 2. Lasry external validation (Naldini->Lasry zero-shot)
# ===========================================================
print("\n=== Lasry external validation ===")
las = pd.read_csv(os.path.join(LASRY, "external_preds.csv"))
las["y"] = (las["malignant"] == "malignant").astype(int)
groups_l = las["samples"].values
y_l = las["y"].values
p_l = las["pred_malig_prob"].values

# All
auc = roc_auc_score(y_l, p_l)
mean, lo, hi, n = cluster_bootstrap_auc(y_l, p_l, groups_l)
rows.append(dict(cohort="Lasry_all", method="CUS_Naldini->Lasry",
                 auc=auc, boot_mean=mean, ci_lo=lo, ci_hi=hi, n_boot=n))
print(f"  All AML: AUC={auc:.4f}  95%CI=[{lo:.4f}, {hi:.4f}]")

# Adult
m_ad = las["ap_aml_age"] == "adult_AML"
auc = roc_auc_score(y_l[m_ad], p_l[m_ad])
mean, lo, hi, n = cluster_bootstrap_auc(y_l[m_ad], p_l[m_ad], groups_l[m_ad])
rows.append(dict(cohort="Lasry_adult", method="CUS_Naldini->Lasry",
                 auc=auc, boot_mean=mean, ci_lo=lo, ci_hi=hi, n_boot=n))
print(f"  Adult:   AUC={auc:.4f}  95%CI=[{lo:.4f}, {hi:.4f}]")

# Pediatric
m_pd = las["ap_aml_age"] == "pediatric_AML"
auc = roc_auc_score(y_l[m_pd], p_l[m_pd])
mean, lo, hi, n = cluster_bootstrap_auc(y_l[m_pd], p_l[m_pd], groups_l[m_pd])
rows.append(dict(cohort="Lasry_pediatric", method="CUS_Naldini->Lasry",
                 auc=auc, boot_mean=mean, ci_lo=lo, ci_hi=hi, n_boot=n))
print(f"  Pediatric: AUC={auc:.4f}  95%CI=[{lo:.4f}, {hi:.4f}]")

# ===========================================================
# 3. Robustness ablations: CUS top-300 doublet-filtered + Harmony PCA
#    (重新做 patient-CV 太重；这里直接 bootstrap 用现有 preds)
# 实际上 doublet_ablation.csv 仅记 AUC，未存 preds → 跳过单独 CI；
# Harmony post 也未存 preds。这里只做 baseline 对比即可。
# ===========================================================

# ===========================================================
# Save
# ===========================================================
df = pd.DataFrame(rows)
df.to_csv(os.path.join(CIDIR, "auc_bootstrap_ci.csv"), index=False)
print("\n=== Summary ===")
print(df.to_string(index=False))
print(f"\nsaved -> {CIDIR}/auc_bootstrap_ci.csv")
