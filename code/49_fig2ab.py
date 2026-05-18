#!/usr/bin/env python
# 49_fig2ab.py — Fig 2A/B
#   (a) Subgroup patient-CV AUC bar       — RUNX/CBFB/KMT2A/FLT/Other
#   (b) CNV chromosome enrichment forest  — k_obs/k_exp + OR + hypergeo p
#                                            spotlight monosomy7→chr7 OR=8.98 p=1.6e-31
# 风格与 Fig 1A v3 / Fig 2C v2 / Fig 3 / 4 / 5 一致
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT  = "/home/shpc_100809/paper/imeta/result/figures_main"
NALD = "/home/shpc_100809/paper/imeta/result/naldini"
os.makedirs(OUT, exist_ok=True)

C_RED   = "#B23A48"
C_BLUE  = "#1F4E79"
C_GREEN = "#5F8A6E"
C_BLUEL = "#7FA0C5"
C_REDL  = "#D89BA3"
C_TEAL  = "#2C7873"
INK     = "#1A202C"

# ---- load ----
sub = pd.read_csv(f"{NALD}/subgroup_b1_summary.csv")
enr = pd.read_csv(f"{NALD}/cnv_chrom_enrichment.csv")
cv  = pd.read_csv(f"{NALD}/cnv_orthogonal_cv.csv")

# Order subgroups by AUC descending
sub = sub.sort_values("AUC", ascending=False).reset_index(drop=True)

# Order CNVs: monosomy7 first (headline), then CBL_del, then nulls
cnv_order = ["monosomy7", "CBL_del", "trisomy8", "trisomy21"]
enr = enr.set_index("CNV").loc[cnv_order].reset_index()
cv  = cv.set_index("CNV").loc[cnv_order].reset_index()

# ============================================================
fig = plt.figure(figsize=(13.5, 5.6), dpi=300)
gs = fig.add_gridspec(1, 2, wspace=0.34,
                       left=0.07, right=0.97, top=0.86, bottom=0.13,
                       width_ratios=[0.95, 1.05])

# ============================================================
# (a) Subgroup AUC bar
# ============================================================
ax = fig.add_subplot(gs[0, 0])
n = len(sub)
ys = np.arange(n)[::-1]

# color by AUC: high (>0.95) red, mid (0.9-0.95) coral, low (<0.9) blue
def auc_color(a):
    if a >= 0.95: return C_RED
    if a >= 0.90: return "#D89BA3"
    return C_BLUEL

for i, (_, r) in enumerate(sub.iterrows()):
    y = ys[i]
    col = auc_color(r["AUC"])
    ax.barh(y, r["AUC"], color=col, edgecolor=INK, linewidth=0.9, height=0.62)
    # contrast-aware label color: dark bg -> white, light bg -> ink
    txt_col = "white" if col == C_RED else INK
    ax.text(r["AUC"] - 0.01, y, f"{r['AUC']:.3f}",
            ha="right", va="center", fontsize=10, color=txt_col,
            fontweight="bold")
    ax.text(1.02, y,
            f"n={r['n_cells']} cells  ({r['n_patients']} pt, {int(r['nfold'])}-fold)",
            ha="left", va="center", fontsize=9,
            transform=ax.get_yaxis_transform(), color="#333")

ax.set_yticks(ys)
ax.set_yticklabels(sub["Subgroup"], fontsize=11, fontweight="bold")
ax.set_xlim(0.5, 1.0)
ax.axvline(0.5, linestyle=":", color="#aaa", linewidth=0.7)
ax.axvline(0.9, linestyle="--", color="#888", linewidth=0.7)
ax.set_xlabel("Patient-level CV AUC", fontsize=11)
ax.set_title("a. Within-subgroup CUS classification  (Naldini Dx malig vs normal)",
             fontsize=11.5, fontweight="bold", loc="left")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
# small chance/0.9 reference labels
ax.text(0.5, -0.04, "chance", ha="center", va="top", fontsize=8,
        color="#888", style="italic", transform=ax.get_xaxis_transform())
ax.text(0.9, -0.04, "0.9", ha="center", va="top", fontsize=8,
        color="#888", style="italic", transform=ax.get_xaxis_transform())

# ============================================================
# (b) CNV chromosome enrichment — bar of k_obs vs k_expected + OR/p annotation
# ============================================================
ax = fig.add_subplot(gs[0, 1])
n_cnv = len(enr)
y_pos = np.arange(n_cnv)[::-1]
bar_h = 0.32

for i, (_, r) in enumerate(enr.iterrows()):
    y = y_pos[i]
    sig = r["hypergeo_p"] < 0.05
    obs_col = C_RED if sig else "#bbb"
    exp_col = "#9aa3ad"
    # observed (top sub-bar)
    ax.barh(y + bar_h/2, r["k_observed"], height=bar_h, color=obs_col,
            edgecolor=INK, linewidth=0.7, label="observed" if i == 0 else None)
    # expected (bottom sub-bar)
    ax.barh(y - bar_h/2, r["k_expected"], height=bar_h, color=exp_col,
            edgecolor=INK, linewidth=0.7, label="expected (random)" if i == 0 else None)
    # values inline
    ax.text(r["k_observed"] + 0.4, y + bar_h/2, f"{int(r['k_observed'])}",
            ha="left", va="center", fontsize=8.5, color=INK,
            fontweight="bold" if sig else "normal")
    ax.text(r["k_expected"] + 0.4, y - bar_h/2, f"{r['k_expected']:.1f}",
            ha="left", va="center", fontsize=8.5, color="#555")

# y-tick labels: CNV → chrN
ytick_lbls = []
for _, r in enr.iterrows():
    auc_v = cv[cv["CNV"] == r["CNV"]].iloc[0]["AUC"]
    ytick_lbls.append(f"{r['CNV']}\n→ chr{r['target_chr']}  (CV AUC={auc_v:.2f})")
ax.set_yticks(y_pos)
ax.set_yticklabels(ytick_lbls, fontsize=9.5)
ax.set_xlim(0, max(enr["k_observed"].max(), enr["k_expected"].max()) * 1.40)
ax.set_xlabel("# top-diff breaks on target chromosome", fontsize=11)
ax.set_title("b. CNV orthogonal validation  (chromosome enrichment of top-diff breaks)",
             fontsize=11.5, fontweight="bold", loc="left")

# annotate OR + p on the right of each pair
xmax = ax.get_xlim()[1]
for i, (_, r) in enumerate(enr.iterrows()):
    y = y_pos[i]
    if r["hypergeo_p"] < 1e-10:
        ptxt = f"OR={r['OR']:.1f}\np={r['hypergeo_p']:.1e}"
        col = C_RED
    elif r["hypergeo_p"] < 0.05:
        ptxt = f"OR={r['OR']:.1f}\np={r['hypergeo_p']:.1e}"
        col = C_RED
    elif r["k_observed"] == 0:
        ptxt = "n.s.  (k_obs=0)"
        col = "#888"
    else:
        ptxt = f"OR={r['OR']:.1f}\np={r['hypergeo_p']:.2f}  (n.s.)"
        col = "#888"
    ax.text(xmax * 0.96, y, ptxt, ha="right", va="center", fontsize=9,
            color=col,
            fontweight="bold" if r["hypergeo_p"] < 0.05 else "normal",
            bbox=dict(facecolor="white", edgecolor=col,
                      boxstyle="round,pad=0.3", alpha=0.85, linewidth=0.7))

# headline annotation for monosomy7 row — placed below to avoid title clip
spot_y = y_pos[0]
ax.annotate("smoking gun", xy=(enr.iloc[0]["k_observed"], spot_y + bar_h/2),
            xytext=(enr.iloc[0]["k_observed"] + 8, spot_y - 0.05),
            fontsize=9, fontweight="bold", color=C_RED, style="italic",
            arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0))

leg = ax.legend(loc="lower right", fontsize=9, frameon=True, framealpha=0.9)
leg.get_frame().set_edgecolor("#888")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# Super-title
# ============================================================
fig.suptitle("Fig 2A,B.  Subgroup robustness and CNV orthogonal validation",
             fontsize=13, fontweight="bold", y=0.97)

plt.savefig(os.path.join(OUT, "Fig2AB.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "Fig2AB.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/Fig2AB.pdf")
