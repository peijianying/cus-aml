#!/usr/bin/env python
# 46_fig3_lopo.py — Fig 3  LOPO D0 Relapse signature  (4-panel)
#   (a) AUC by top-K bar      — honest report, peak K=300 AUC=0.685
#   (b) ROC at best K (=300)  — patient-level out-of-fold
#   (c) per-patient OOF score boxplot (best K)  + jitter w/ patient IDs
#   (d) volcano of D0 diff-CUS (Relapsed vs Censored, full-cohort reference)
# 风格：与 Fig 1A v3 / Fig 2C v2 一致（DejaVu Sans, pdf.fonttype=42, 柔和配色）
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import FancyBboxPatch

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT  = "/home/shpc_100809/paper/imeta/result/figures_main"
NALD = "/home/shpc_100809/paper/imeta/result/naldini"
os.makedirs(OUT, exist_ok=True)

# Palette (与之前两图保持一致)
C_BLUE   = "#1F4E79"
C_RED    = "#B23A48"
C_GREY   = "#888888"
C_BLUEL  = "#7FA0C5"
C_REDL   = "#D89BA3"
INK      = "#1A202C"

# ---- load ----
auc_by_K = pd.read_csv(f"{NALD}/lopo_auc_by_K.csv")
pt_lvl   = pd.read_csv(f"{NALD}/lopo_patient_scores.csv")
cell_dt  = pd.read_csv(f"{NALD}/lopo_cell_scores.csv")
diff_dt  = pd.read_csv(f"{NALD}/d0_diff_cus_relapsed_vs_censored.csv")

best_K = int(auc_by_K.loc[auc_by_K["AUC"].idxmax(), "K"])
best_row = auc_by_K[auc_by_K["K"] == best_K].iloc[0]
best_auc = best_row["AUC"]
best_p   = best_row["wilcox_p"]

# ============================================================
# Figure
# ============================================================
fig = plt.figure(figsize=(13.5, 10), dpi=300)
gs = fig.add_gridspec(2, 2, hspace=0.30, wspace=0.25,
                       left=0.07, right=0.97, top=0.93, bottom=0.07)

# ============================================================
# (a) AUC × K bar
# ============================================================
ax = fig.add_subplot(gs[0, 0])
ks = auc_by_K["K"].astype(int).tolist()
aucs = auc_by_K["AUC"].values
pvals = auc_by_K["wilcox_p"].values
bar_colors = [C_BLUEL if k != best_K else C_RED for k in ks]
bars = ax.bar(range(len(ks)), aucs, color=bar_colors, edgecolor=INK,
              linewidth=1.0, width=0.62)
ax.set_xticks(range(len(ks)))
ax.set_xticklabels([f"K={k}" for k in ks], fontsize=10)
ax.axhline(0.5, linestyle="--", color=C_GREY, linewidth=0.8, zorder=0)
ax.text(len(ks)-0.5, 0.51, "chance", ha="right", va="bottom",
        fontsize=8, color=C_GREY, style="italic")
ax.set_ylim(0, 1.0)
ax.set_ylabel("Patient-level AUC", fontsize=11)
ax.set_title("a. LOPO AUC across top-K choices",
             fontsize=11.5, fontweight="bold", loc="left")
for i, (auc, p, k) in enumerate(zip(aucs, pvals, ks)):
    ax.text(i, auc + 0.025, f"AUC={auc:.3f}\np={p:.2f}",
            ha="center", va="bottom", fontsize=8.5,
            color=INK if k != best_K else C_RED,
            fontweight="bold" if k == best_K else "normal")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# (b) ROC at best K  (patient-level)
# ============================================================
ax = fig.add_subplot(gs[0, 1])
best_pt = pt_lvl[pt_lvl["K"] == best_K].copy()
y_true = (best_pt["outcome"].values == "Relapsed").astype(int)
score = best_pt["mean_score"].values

# manual ROC (sklearn 可能没装；用 numpy 直接计算)
order = np.argsort(-score)
y_sorted = y_true[order]
P = y_true.sum(); N = len(y_true) - P
tpr = np.concatenate([[0], np.cumsum(y_sorted) / max(P, 1)])
fpr = np.concatenate([[0], np.cumsum(1 - y_sorted) / max(N, 1)])
auc_check = np.trapz(tpr, fpr)

ax.plot(fpr, tpr, color=C_RED, linewidth=2.2, solid_capstyle="round",
        label=f"K={best_K}  AUC={best_auc:.3f}")
ax.plot([0, 1], [0, 1], linestyle="--", color=C_GREY, linewidth=0.9)
ax.fill_between(fpr, 0, tpr, color=C_RED, alpha=0.10)
ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
ax.set_xlabel("False Positive Rate", fontsize=11)
ax.set_ylabel("True Positive Rate", fontsize=11)
ax.set_title(f"b. Patient-level ROC at best K={best_K}",
             fontsize=11.5, fontweight="bold", loc="left")
leg = ax.legend(loc="lower right", fontsize=10, frameon=True, framealpha=0.85)
leg.get_frame().set_edgecolor("#888")
# annotation: n_rel/n_cens
ax.text(0.02, 0.97,
        f"n_relapsed={int(best_row['n_relapsed'])}, "
        f"n_censored={int(best_row['n_censored'])}\n"
        f"Wilcoxon p={best_p:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=9,
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# (c) per-patient OOF score boxplot (best K)
# ============================================================
ax = fig.add_subplot(gs[1, 0])
groups = ["Censored", "Relapsed"]
data = [best_pt[best_pt["outcome"] == g]["mean_score"].values for g in groups]
positions = [0, 1]
colors_box = [C_BLUEL, C_REDL]
edge = [C_BLUE, C_RED]

bp = ax.boxplot(data, positions=positions, widths=0.45, patch_artist=True,
                showfliers=False)
for patch, c, e in zip(bp["boxes"], colors_box, edge):
    patch.set_facecolor(c); patch.set_edgecolor(e); patch.set_linewidth(1.2)
for med in bp["medians"]:
    med.set_color(INK); med.set_linewidth(1.6)
for whis in bp["whiskers"]:
    whis.set_color("#666"); whis.set_linewidth(1.0)
for cap in bp["caps"]:
    cap.set_color("#666"); cap.set_linewidth(1.0)

rng = np.random.default_rng(7)
for i, (g, c, dat) in enumerate(zip(groups, edge, data)):
    pids = best_pt[best_pt["outcome"] == g]["Patient_ID"].values
    ncells = best_pt[best_pt["outcome"] == g]["n_cells"].values
    xs = positions[i] + rng.uniform(-0.18, 0.18, size=len(dat))
    sizes = 20 + (ncells / ncells.max()) * 80 if len(ncells) > 0 else 30
    ax.scatter(xs, dat, s=sizes, color=c, alpha=0.75, edgecolor="white",
               linewidth=0.6, zorder=3)
    for x, y, pid in zip(xs, dat, pids):
        ax.text(x + 0.04, y, pid, fontsize=6.5, color="#444", va="center")

ax.set_xticks(positions)
ax.set_xticklabels([f"{g}\n(n={len(d)})" for g, d in zip(groups, data)],
                   fontsize=10)
ax.set_ylabel(f"LOPO out-of-fold CUS score (K={best_K})", fontsize=11)
ax.set_title(f"c. Per-patient OOF score by outcome  (Wilcoxon p={best_p:.2f})",
             fontsize=11.5, fontweight="bold", loc="left")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.axhline(0, color="#bbb", linewidth=0.6, linestyle=":", zorder=0)

# ============================================================
# (d) Volcano of D0 diff-CUS  (full-cohort reference; NOT cross-validated)
# ============================================================
ax = fig.add_subplot(gs[1, 1])
d = diff_dt.copy()
d["nlog10_padj"] = -np.log10(d["padj"].clip(lower=1e-300))
d["sig"] = "ns"
d.loc[(d["padj"] < 0.05) & (d["cohens_d"] >  0.2), "sig"] = "up_in_Relapsed"
d.loc[(d["padj"] < 0.05) & (d["cohens_d"] < -0.2), "sig"] = "up_in_Censored"

color_map = {"ns": "#cfcfcf", "up_in_Relapsed": C_RED, "up_in_Censored": C_BLUE}
for lab, col in color_map.items():
    sub = d[d["sig"] == lab]
    ax.scatter(sub["cohens_d"], sub["nlog10_padj"], s=8, alpha=0.65,
               color=col, linewidth=0,
               label=f"{lab}  (n={len(sub)})")

# annotate top 3 up and top 3 down by padj — stagger y to avoid overlap
top_up = d[d["sig"] == "up_in_Relapsed"].nsmallest(3, "padj").reset_index(drop=True)
top_dn = d[d["sig"] == "up_in_Censored"].nsmallest(3, "padj").reset_index(drop=True)
y_max = d["nlog10_padj"].max()
y_off_step = y_max * 0.06
for i, r in top_up.iterrows():
    yy = r["nlog10_padj"] + y_off_step * (i + 1.2)
    ax.annotate(r["feat"], xy=(r["cohens_d"], r["nlog10_padj"]),
                xytext=(r["cohens_d"] + 0.18, yy),
                fontsize=8, ha="left", va="center", color=C_RED,
                fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=C_RED,
                                lw=0.5, alpha=0.6))
for i, r in top_dn.iterrows():
    yy = r["nlog10_padj"] + y_off_step * (i + 1.2)
    ax.annotate(r["feat"], xy=(r["cohens_d"], r["nlog10_padj"]),
                xytext=(r["cohens_d"] - 0.18, yy),
                fontsize=8, ha="right", va="center", color=C_BLUE,
                fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=C_BLUE,
                                lw=0.5, alpha=0.6))

ax.axhline(-np.log10(0.05), linestyle="--", color="#aaa", linewidth=0.7)
ax.axvline(0.2, linestyle=":", color="#aaa", linewidth=0.6)
ax.axvline(-0.2, linestyle=":", color="#aaa", linewidth=0.6)
ax.set_xlabel("Cohen's d  (Relapsed − Censored)", fontsize=11)
ax.set_ylabel("−log10 (BH-adjusted p)", fontsize=11)
ax.set_title("d. D0 differential CUS (full-cohort reference)",
             fontsize=11.5, fontweight="bold", loc="left")
leg = ax.legend(loc="upper left", fontsize=8.5, frameon=True, framealpha=0.85,
                markerscale=1.4)
leg.get_frame().set_edgecolor("#888")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# Super-title + caveat banner
# ============================================================
fig.suptitle("Fig 3.  Leave-one-patient-out (LOPO) re-evaluation of the D0 Relapse signature",
             fontsize=13, fontweight="bold", y=0.985)
# small caveat banner under title
fig.text(0.5, 0.948,
         "honest reporting — LOPO patient-level signal is weak (best AUC 0.685, p=0.27); "
         "diff-CUS catalog (panel d) is hypothesis-generating",
         ha="center", va="top", fontsize=9.5, style="italic", color="#555")

plt.savefig(os.path.join(OUT, "Fig3_LOPO.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "Fig3_LOPO.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/Fig3_LOPO.pdf  best_K={best_K}  AUC={best_auc:.3f}  p={best_p:.3f}")
