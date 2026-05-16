#!/usr/bin/env python
# ============================================================
# 33_robustness_figures.py — Supp Fig S3 (E10 robustness)
# Panels:
#   A. Doublet ablation: AUC bar (baseline / default-call / 0.20-thresh)
#   B. Per-break depth Spearman ρ histogram
#   C. AUC by nCount decile
#   D. Harmony pre/post AUC + delta
# ============================================================
import os, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROBDIR = "/home/shpc_100809/paper/imeta/result/naldini/robustness"
FIG = os.path.join(ROBDIR, "figures")
os.makedirs(FIG, exist_ok=True)

with open(os.path.join(ROBDIR, "robustness_summary.json")) as f:
    summ = json.load(f)
auc_base = summ["baseline_CUS_top300_AUC"]
db = summ["doublet_ablation"]
depth = summ["depth"]
batch = summ["batch"]

# --- Panel A: doublet ---
fig, ax = plt.subplots(figsize=(5, 4), dpi=150)
labels = ["baseline\n(8309 cells)"] + [
    f"{d['filter']}\n(drop {d['n_drop']})" for d in db]
aucs = [auc_base] + [d["auc"] for d in db]
colors = ["#D7263D", "#3D5A80", "#3D5A80"]
bars = ax.bar(labels, aucs, color=colors)
for b, a in zip(bars, aucs):
    ax.text(b.get_x() + b.get_width()/2, a + 0.001, f"{a:.4f}",
            ha="center", fontsize=9)
ax.set_ylim(0.94, 0.99)
ax.set_ylabel("Patient-CV AUC")
ax.set_title("A. Doublet ablation (Scrublet per Patient_ID)")
plt.xticks(rotation=15, ha="right", fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelA_doublet.pdf"))
plt.savefig(os.path.join(FIG, "panelA_doublet.png"), dpi=200)
plt.close()
print("[A] saved")

# --- Panel B: per-break ρ histogram ---
df_rho = pd.read_csv(os.path.join(ROBDIR, "depth_per_break_spearman.csv"))
fig, ax = plt.subplots(figsize=(5, 4), dpi=150)
ax.hist(df_rho["rho"], bins=60, color="#777777", edgecolor="white", alpha=0.85)
ax.axvline(0, color="k", linewidth=0.6, alpha=0.5)
ax.axvline(0.3, color="#D7263D", linestyle="--", linewidth=0.8)
ax.axvline(-0.3, color="#D7263D", linestyle="--", linewidth=0.8)
med_abs = depth["median_abs_rho_per_break"]
frac3 = depth["frac_abs_rho_gt_0p3"]
ax.text(0.02, 0.96,
        f"median |ρ| = {med_abs:.3f}\nfrac |ρ|>0.3 = {frac3:.2%}\n"
        f"pred-vs-nCount ρ = {depth['rho_pred_vs_nCount']:.3f}",
        transform=ax.transAxes, va="top", fontsize=9,
        bbox=dict(facecolor="white", edgecolor="gray", boxstyle="round,pad=0.4"))
ax.set_xlabel("Spearman ρ (CUS break vs nCount_RNA)")
ax.set_ylabel("# breaks")
ax.set_title("B. Per-break depth correlation")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelB_depth_rho.pdf"))
plt.savefig(os.path.join(FIG, "panelB_depth_rho.png"), dpi=200)
plt.close()
print("[B] saved")

# --- Panel C: AUC by decile ---
df_dec = pd.read_csv(os.path.join(ROBDIR, "depth_decile_auc.csv"))
fig, ax = plt.subplots(figsize=(6, 4), dpi=150)
ax.plot(df_dec["decile"], df_dec["auc"], "o-",
        color="#D7263D", linewidth=2, markersize=6)
for _, r in df_dec.iterrows():
    ax.text(r["decile"], r["auc"] + 0.005,
            f"n={int(r['n'])}\nM={int(r['malig'])}/N={int(r['norm'])}",
            ha="center", va="bottom", fontsize=7, color="#444")
ax.axhline(auc_base, color="k", linestyle="--", linewidth=0.6, alpha=0.5,
           label=f"overall AUC={auc_base:.3f}")
ax.set_ylim(0.7, 1.02)
ax.set_xlabel("nCount_RNA decile (0=lowest depth)")
ax.set_ylabel("Patient-CV AUC")
ax.set_title("C. AUC stability across depth deciles")
ax.legend(loc="lower right", fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelC_decile_auc.pdf"))
plt.savefig(os.path.join(FIG, "panelC_decile_auc.png"), dpi=200)
plt.close()
print("[C] saved")

# --- Panel D: Harmony pre/post ---
fig, ax = plt.subplots(figsize=(5, 4), dpi=150)
labels = [b["stage"].replace("_", "\n") for b in batch]
aucs = [b["auc"] for b in batch]
bars = ax.bar(labels, aucs, color=["#777777", "#3D5A80"])
for b, a in zip(bars, aucs):
    ax.text(b.get_x() + b.get_width()/2, a + 0.001, f"{a:.4f}",
            ha="center", fontsize=10)
delta = batch[1]["dauc"]
ax.set_ylim(0.95, 1.0)
ax.set_ylabel("Patient-CV AUC")
ax.set_title(f"D. Harmony batch correction (PCA-50)\nΔAUC = {delta:+.4f}")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "panelD_harmony.pdf"))
plt.savefig(os.path.join(FIG, "panelD_harmony.png"), dpi=200)
plt.close()
print("[D] saved")

# --- Combined Supp Fig S3 ---
fig, axes = plt.subplots(2, 2, figsize=(11, 8), dpi=150)

# A
ax = axes[0, 0]
labels_a = ["baseline"] + [d["filter"] for d in db]
aucs_a = [auc_base] + [d["auc"] for d in db]
bars = ax.bar(labels_a, aucs_a, color=["#D7263D", "#3D5A80", "#3D5A80"])
for b, a in zip(bars, aucs_a):
    ax.text(b.get_x()+b.get_width()/2, a+0.001, f"{a:.3f}", ha="center", fontsize=9)
ax.set_ylim(0.94, 0.99)
ax.set_ylabel("Patient-CV AUC")
ax.set_title("A. Doublet ablation")
ax.tick_params(axis="x", rotation=15, labelsize=8)

# B
ax = axes[0, 1]
ax.hist(df_rho["rho"], bins=60, color="#777", edgecolor="white", alpha=0.85)
ax.axvline(0.3, color="#D7263D", linestyle="--", linewidth=0.8)
ax.axvline(-0.3, color="#D7263D", linestyle="--", linewidth=0.8)
ax.text(0.02, 0.96,
        f"median |ρ|={med_abs:.3f}\nfrac>|0.3|={frac3:.1%}",
        transform=ax.transAxes, va="top", fontsize=9,
        bbox=dict(facecolor="white", edgecolor="gray", boxstyle="round,pad=0.3"))
ax.set_xlabel("Spearman ρ (break vs nCount)")
ax.set_ylabel("# breaks")
ax.set_title("B. Depth correlation per break")

# C
ax = axes[1, 0]
ax.plot(df_dec["decile"], df_dec["auc"], "o-", color="#D7263D",
        linewidth=2, markersize=6)
ax.axhline(auc_base, color="k", linestyle="--", linewidth=0.6, alpha=0.5)
ax.set_ylim(0.75, 1.02)
ax.set_xlabel("nCount_RNA decile")
ax.set_ylabel("Patient-CV AUC")
ax.set_title("C. AUC by depth decile")

# D
ax = axes[1, 1]
labels_d = ["pre-Harmony", "post-Harmony"]
aucs_d = [b["auc"] for b in batch]
bars = ax.bar(labels_d, aucs_d, color=["#777777", "#3D5A80"])
for b, a in zip(bars, aucs_d):
    ax.text(b.get_x()+b.get_width()/2, a+0.001, f"{a:.4f}",
            ha="center", fontsize=10)
ax.set_ylim(0.95, 1.0)
ax.set_ylabel("Patient-CV AUC (PCA-50)")
ax.set_title(f"D. Harmony batch (Patient_ID); ΔAUC={delta:+.4f}")

plt.suptitle("Supp Fig S3: CUS robustness ablation (Naldini Dx, n=8309)",
             fontsize=12, y=1.00)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "SuppFig_S3_robustness.pdf"))
plt.savefig(os.path.join(FIG, "SuppFig_S3_robustness.png"), dpi=200)
plt.close()
print(f"[combined] {FIG}/SuppFig_S3_robustness.pdf")
print("[done]")
