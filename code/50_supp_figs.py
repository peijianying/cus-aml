#!/usr/bin/env python
# 50_supp_figs.py — Supp Figures S1/S2/S3
#   S1 robustness  (4-panel) — doublet / depth-decile / per-break depth ρ / Harmony
#   S2 winsize ablation       — AUC vs win∈{5,10,20,50} + n_breaks twin axis
#   S3 benchmark vs SOTA      — CUS vs Geneformer/PCA/HVG: AUC bar + runtime + DeLong
import os, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT  = "/home/shpc_100809/paper/imeta/result/figures_main"
NALD = "/home/shpc_100809/paper/imeta/result/naldini"
RB   = f"{NALD}/robustness"
WS   = f"{NALD}/winsize"
BCH  = f"{NALD}/benchmark"
os.makedirs(OUT, exist_ok=True)

C_RED   = "#D7263D"
C_BLUE  = "#3D5A80"
C_BLUEL = "#6CA0DC"
C_REDL  = "#F4A6B0"
C_GREEN = "#5FA974"
C_TEAL  = "#7FCDCD"
C_YEL   = "#E89B3A"
INK     = "#2B2B2B"

# ============================================================
# Supp S1 — robustness 4-panel
# ============================================================
fig = plt.figure(figsize=(13.5, 10), dpi=300)
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.30,
                       left=0.07, right=0.97, top=0.92, bottom=0.07)

# ---- (a) Doublet ablation ----
ax = fig.add_subplot(gs[0, 0])
db = pd.read_csv(f"{RB}/doublet_ablation.csv")
with open(f"{RB}/robustness_summary.json") as f:
    summ = json.load(f)
baseline = summ["baseline_CUS_top300_AUC"]

cats = ["baseline", "default scDbl", "score<0.20"]
aucs = [baseline] + db["auc"].tolist()
n_drop = [0] + db["n_drop"].tolist()
colors = [C_BLUE] + [C_RED, C_GREEN]

bars = ax.bar(cats, aucs, color=colors, edgecolor=INK, linewidth=0.9, width=0.6)
ax.set_ylim(0.94, 0.99)
ax.set_ylabel("Patient-CV AUC", fontsize=11)
ax.set_title("a. Doublet ablation",
             fontsize=11.5, fontweight="bold", loc="left")
for i, (a, n) in enumerate(zip(aucs, n_drop)):
    ax.text(i, a + 0.001, f"{a:.4f}\n(drop n={n})",
            ha="center", va="bottom", fontsize=8.5, color=INK)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.text(0.02, 0.98, "AUC stable to ±0.005", transform=ax.transAxes,
        ha="left", va="top", fontsize=9, color="#444", style="italic",
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.85))

# ---- (b) Depth decile AUC ----
ax = fig.add_subplot(gs[0, 1])
dp = pd.read_csv(f"{RB}/depth_decile_auc.csv")
ax.plot(dp["decile"], dp["auc"], "-o", color=C_RED, linewidth=2.0,
        markersize=8, markerfacecolor="white", markeredgewidth=1.6)
ax.fill_between(dp["decile"], dp["auc"], 0.5, alpha=0.10, color=C_RED)
ax.axhline(0.5, linestyle=":", color="#888", linewidth=0.7)
ax.set_xticks(range(10))
ax.set_xticklabels([f"D{i+1}\n({int(r['nCount_med'])})"
                    for i, (_, r) in enumerate(dp.iterrows())], fontsize=8)
ax.set_xlabel("nCount_RNA decile  (median value below)", fontsize=10)
ax.set_ylabel("Patient-CV AUC", fontsize=11)
ax.set_ylim(0.7, 1.02)
ax.set_title("b. AUC stratified by sequencing depth decile",
             fontsize=11.5, fontweight="bold", loc="left")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.text(0.02, 0.98, f"min decile AUC = {dp['auc'].min():.3f}\n"
        f"max decile AUC = {dp['auc'].max():.3f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=9, color="#444",
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))

# ---- (c) Per-break depth Spearman ρ histogram ----
ax = fig.add_subplot(gs[1, 0])
sp = pd.read_csv(f"{RB}/depth_per_break_spearman.csv")
abs_rho = sp.iloc[:, -1].abs() if "rho" in sp.columns[-1] else sp["abs_rho"]
# Find the column robustly
rho_col = [c for c in sp.columns if "rho" in c.lower()][0]
abs_rho = sp[rho_col].abs()

ax.hist(abs_rho, bins=50, color=C_BLUEL, edgecolor=INK, linewidth=0.4)
ax.axvline(0.3, linestyle="--", color=C_RED, linewidth=1.2)
ax.axvline(0.5, linestyle="--", color="#7A1F2C", linewidth=1.2)
ax.axvline(abs_rho.median(), linestyle="-", color=C_GREEN, linewidth=1.4,
           label=f"median = {abs_rho.median():.3f}")
ax.set_xlabel("|Spearman ρ|  (per-break vs nCount_RNA)", fontsize=10)
ax.set_ylabel("# breaks", fontsize=11)
ax.set_xlim(0, 1)
ax.set_title("c. Per-break correlation with sequencing depth",
             fontsize=11.5, fontweight="bold", loc="left")
ax.legend(loc="upper right", fontsize=9, frameon=False)
frac_03 = summ["depth"]["frac_abs_rho_gt_0p3"]
frac_05 = summ["depth"]["frac_abs_rho_gt_0p5"]
ax.text(0.40, 0.85,
        f"|ρ| > 0.3  → {frac_03*100:.1f}%\n|ρ| > 0.5  → {frac_05*100:.1f}%",
        transform=ax.transAxes, ha="left", va="top", fontsize=9, color="#444",
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ---- (d) Harmony batch correction ----
ax = fig.add_subplot(gs[1, 1])
hb = pd.read_csv(f"{RB}/harmony_batch.csv")
xs = np.arange(len(hb))
bars = ax.bar(xs, hb["auc"], color=[C_BLUE, C_RED],
              edgecolor=INK, linewidth=0.9, width=0.55)
for i, (_, r) in enumerate(hb.iterrows()):
    ax.text(i, r["auc"] + 0.001, f"{r['auc']:.4f}",
            ha="center", va="bottom", fontsize=10, color=INK,
            fontweight="bold")
ax.set_xticks(xs)
ax.set_xticklabels([s.replace("_", " ") for s in hb["stage"]], fontsize=10)
ax.set_ylim(0.95, 0.995)
ax.set_ylabel("Patient-CV AUC", fontsize=11)
ax.set_title("d. Harmony batch correction (PCA50 features)",
             fontsize=11.5, fontweight="bold", loc="left")
delta = hb["auc"].iloc[1] - hb["auc"].iloc[0]
ax.text(0.5, 0.95, f"Δ AUC = +{delta:.4f}\n→ no batch shortcut",
        transform=ax.transAxes, ha="center", va="bottom", fontsize=9,
        color="#444", style="italic",
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

fig.suptitle("Supp Fig S1.  Technical robustness of CUS classification",
             fontsize=13, fontweight="bold", y=0.985)
fig.text(0.5, 0.945,
         "doublet / sequencing depth / batch — Naldini Dx, n=8309 cells, 27 patients",
         ha="center", va="top", fontsize=9.5, style="italic", color="#555")

plt.savefig(os.path.join(OUT, "SuppS1_robustness.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "SuppS1_robustness.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/SuppS1_robustness.pdf")

# ============================================================
# Supp S2 — winsize ablation
# ============================================================
fig, ax1 = plt.subplots(figsize=(8.5, 5.5), dpi=300)
fig.subplots_adjust(left=0.10, right=0.88, top=0.86, bottom=0.13)

ws_dt = pd.read_csv(f"{WS}/winsize_ablation_summary.csv")
ws_dt = ws_dt.sort_values("win").reset_index(drop=True)

xs = np.arange(len(ws_dt))
# AUC line (red)
ax1.plot(xs, ws_dt["auc"], "-o", color=C_RED, linewidth=2.4, markersize=10,
         markerfacecolor="white", markeredgewidth=2.0, zorder=5,
         label="Patient-CV AUC")
ax1.set_ylim(0.945, 0.985)
ax1.set_ylabel("Patient-CV AUC", color=C_RED, fontsize=11)
ax1.tick_params(axis="y", labelcolor=C_RED)
ax1.set_xticks(xs)
ax1.set_xticklabels([f"win={w}" for w in ws_dt["win"]], fontsize=11)
for i, (_, r) in enumerate(ws_dt.iterrows()):
    ax1.text(i, r["auc"] + 0.001, f"{r['auc']:.4f}",
             ha="center", va="bottom", fontsize=9.5, color=C_RED,
             fontweight="bold")

# n_breaks bar (blue, secondary axis)
ax2 = ax1.twinx()
ax2.bar(xs, ws_dt["n_breaks"], color=C_BLUEL, alpha=0.45,
        edgecolor=C_BLUE, linewidth=0.8, width=0.55, zorder=1)
ax2.set_ylabel("# breaks (chromosome resolution)", color=C_BLUE, fontsize=11)
ax2.tick_params(axis="y", labelcolor=C_BLUE)
ax2.set_ylim(0, ws_dt["n_breaks"].max() * 1.15)
for i, (_, r) in enumerate(ws_dt.iterrows()):
    ax2.text(i, r["n_breaks"] + 100, f"{int(r['n_breaks'])} breaks",
             ha="center", va="bottom", fontsize=8.5, color=C_BLUE)

# Highlight default
ax1.axvline(1, linestyle=":", color="#888", linewidth=0.8, zorder=0)
ax1.text(1, 0.946, "default\n(panCTC)", ha="center", va="bottom",
         fontsize=9, color="#444", style="italic")

ax1.set_xlabel("Sliding window size  (genes per window)", fontsize=11)
ax1.set_title("Supp Fig S2.  CUS window-size ablation  (Naldini Dx)",
              fontsize=12, fontweight="bold", loc="left")
ax1.spines["top"].set_visible(False); ax2.spines["top"].set_visible(False)

# caveat banner
fig.text(0.5, 0.02,
         "non-monotonic: coarser windows yield marginally higher AUC at the cost of "
         "chromosome resolution; win=10 retained for focal CNV detection (CBL_del 11q23, ~1Mb)",
         ha="center", va="bottom", fontsize=9, style="italic", color="#555")

plt.savefig(os.path.join(OUT, "SuppS2_winsize.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "SuppS2_winsize.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/SuppS2_winsize.pdf")

# ============================================================
# Supp S3 — benchmark vs Geneformer/PCA/HVG
# ============================================================
bm = pd.read_csv(f"{BCH}/benchmark_summary.csv")
dl = pd.read_csv(f"{BCH}/benchmark_delong.csv")
# Order: CUS, HVG300, Geneformer, PCA  (semantic: ours, simple baseline, foundation, low-dim)
bm["method"] = bm["method"].astype(str)
order = ["CUS_top300", "HVG300", "Geneformer", "PCA"]
bm = bm.set_index("method").loc[order].reset_index()

fig = plt.figure(figsize=(13.5, 5.5), dpi=300)
gs = fig.add_gridspec(1, 2, wspace=0.30,
                       left=0.07, right=0.97, top=0.86, bottom=0.13)

# ---- (a) AUC bar with DeLong test brackets ----
ax = fig.add_subplot(gs[0, 0])
xs = np.arange(len(bm))
colors_b = {C_RED: True, "#bbb": False}
col_list = [C_RED if m == "CUS_top300" else C_BLUEL for m in bm["method"]]
ax.bar(xs, bm["auc"], color=col_list, edgecolor=INK, linewidth=0.9, width=0.55)
ax.set_ylim(0.94, 0.995)
ax.set_xticks(xs)
ax.set_xticklabels([m.replace("_", "\n") for m in bm["method"]], fontsize=10)
ax.set_ylabel("Patient-CV AUC", fontsize=11)
ax.set_title("a. CUS vs benchmark methods  (Naldini Dx, 5-fold patient CV)",
             fontsize=11.5, fontweight="bold", loc="left")
for i, (_, r) in enumerate(bm.iterrows()):
    ax.text(i, r["auc"] + 0.0008,
            f"{r['auc']:.4f}\n({int(r['n_features_used'])} feat)",
            ha="center", va="bottom", fontsize=9, color=INK)

# DeLong p-values: CUS vs each other
dl = dl.set_index("method")
def stars(p):
    if p < 1e-6:  return "***"
    if p < 1e-3:  return "**"
    if p < 0.05:  return "*"
    return "n.s."
top = bm["auc"].max() + 0.005
y = top
gap = 0.0035
for j, oth in enumerate(["HVG300", "Geneformer", "PCA"]):
    p = dl.loc[oth, "p_value"]; d = dl.loc[oth, "auc_other"] - dl.loc[oth, "auc_cus"]
    yy = y + gap*j
    # bracket between CUS_top300 (idx 0) and oth (idx in bm)
    j_idx = bm.index[bm["method"] == oth][0]
    ax.plot([0, 0, j_idx, j_idx], [yy-gap*0.4, yy, yy, yy-gap*0.4],
            color="#444", linewidth=0.8)
    ax.text((0 + j_idx)/2, yy + 0.0003,
            f"DeLong p={p:.1e}  Δ={d:+.3f}  {stars(p)}",
            ha="center", va="bottom", fontsize=8, color="#333")

ax.set_ylim(0.94, top + gap*4)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ---- (b) Runtime bar ----
ax = fig.add_subplot(gs[0, 1])
bm_sorted = bm.sort_values("wall_time_s")
col_list2 = [C_RED if m == "CUS_top300" else C_BLUEL for m in bm_sorted["method"]]
ax.barh(np.arange(len(bm_sorted))[::-1], bm_sorted["wall_time_s"],
        color=col_list2, edgecolor=INK, linewidth=0.9, height=0.55)
ax.set_yticks(np.arange(len(bm_sorted))[::-1])
ax.set_yticklabels(bm_sorted["method"].str.replace("_", " "), fontsize=10)
ax.set_xlabel("Wall-clock (seconds, single CV fold)", fontsize=11)
ax.set_title("b. Runtime  (CPU-only, no GPU)",
             fontsize=11.5, fontweight="bold", loc="left")
for i, (_, r) in enumerate(bm_sorted.iterrows()):
    y = (len(bm_sorted) - 1 - i)
    ax.text(r["wall_time_s"] + 2, y, f"{r['wall_time_s']:.1f}s",
            ha="left", va="center", fontsize=9.5, color=INK,
            fontweight="bold")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.text(0.97, 0.05,
        "Geneformer: pretrained foundation\n(zero-shot embedding,\nrequires ~1 GB model)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
        color="#444", style="italic",
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))

fig.suptitle("Supp Fig S3.  CUS vs PCA / HVG / Geneformer head-to-head",
             fontsize=13, fontweight="bold", y=0.985)
fig.text(0.5, 0.02,
         "AUC equivalent across methods (Δ ≤ 0.011); CUS uniquely provides chromosome-anchored interpretability "
         "(Fig 2B, Fig 5B-D)",
         ha="center", va="bottom", fontsize=9, style="italic", color="#555")

plt.savefig(os.path.join(OUT, "SuppS3_benchmark.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "SuppS3_benchmark.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/SuppS3_benchmark.pdf")
print("[done]")
