#!/usr/bin/env python
# 48_fig5_external.py — Fig 5  External validation + bulk transfer  (4-panel)
#   (a) Lasry external ROC                       — Naldini→Lasry n=12020, AUC 0.853
#   (b) Lasry CUS vs iScore scatter (sample-lvl) — head-to-head with adult iScore
#   (c) BeatAML chr-anchored Cox forest          — chr7_z HR=0.56 p=3.4e-5
#   (d) BeatAML KM by chr7_z median split        — log-rank p=0.007
# 风格：与 Fig 1A v3 / Fig 2C v2 / Fig 3 / Fig 4 一致
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT  = "/home/shpc_100809/paper/imeta/result/figures_main"
LSY  = "/home/shpc_100809/paper/imeta/result/lasry"
BAM  = "/home/shpc_100809/paper/imeta/result/beataml_chranchored"
os.makedirs(OUT, exist_ok=True)

C_RED   = "#B23A48"
C_BLUE  = "#1F4E79"
C_GREEN = "#5F8A6E"
C_BLUEL = "#7FA0C5"
C_REDL  = "#D89BA3"
INK     = "#1A202C"

# ---- load ----
roc_dt    = pd.read_csv(f"{LSY}/external_roc_curve.csv")
roc_meta  = pd.read_csv(f"{LSY}/external_roc_meta.csv").iloc[0]
iscore_dt = pd.read_csv(f"{LSY}/adult_iscore_head_to_head.csv")
cox_v2    = pd.read_csv(f"{BAM}/cox_v2.csv")
km        = pd.read_csv(f"{BAM}/km_chr7_curve.csv")
risk      = pd.read_csv(f"{BAM}/km_chr7_at_risk.csv")

# ============================================================
fig = plt.figure(figsize=(13.5, 10.5), dpi=300)
gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.27,
                       left=0.07, right=0.97, top=0.92, bottom=0.07)

# ============================================================
# (a) Lasry external ROC
# ============================================================
ax = fig.add_subplot(gs[0, 0])
ax.plot(roc_dt["fpr"], roc_dt["tpr"], color=C_RED, linewidth=2.2,
        solid_capstyle="round")
ax.fill_between(roc_dt["fpr"], 0, roc_dt["tpr"], color=C_RED, alpha=0.10)
ax.plot([0, 1], [0, 1], linestyle="--", color="#888", linewidth=0.9)
ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
ax.set_xlabel("False Positive Rate", fontsize=11)
ax.set_ylabel("True Positive Rate", fontsize=11)
ax.set_title("a. Naldini → Lasry external validation",
             fontsize=11.5, fontweight="bold", loc="left")
ax.text(0.97, 0.05,
        f"AUC = {roc_meta['AUC']:.3f}\n"
        f"95% CI [{roc_meta['lo']:.3f}, {roc_meta['hi']:.3f}]\n"
        f"n = {int(roc_meta['n_cells'])} cells\n"
        f"(42 adult + pediatric AML samples)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=10,
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.35", alpha=0.9))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# (b) CUS vs iScore  (Lasry adult, sample-level)
# ============================================================
ax = fig.add_subplot(gs[0, 1])
df = iscore_dt.copy()
group_color = {"Inflammation_low": C_BLUE, "Inflammation_high": C_RED}
for g, col in group_color.items():
    sub = df[df["inflammation_group"] == g]
    sizes = 40 + 4.0 * np.sqrt(sub["n_cells"].clip(lower=1))
    ax.scatter(sub["mean_iscore"], sub["mean_cus_score"],
               s=sizes, color=col, alpha=0.75,
               edgecolor="white", linewidth=0.7,
               label=f"{g.replace('_',' ')} (n={len(sub)})")

# pearson + spearman
from numpy import corrcoef
r = corrcoef(df["mean_iscore"], df["mean_cus_score"])[0, 1]
ax.set_xlabel("Lasry iScore (sample-level)", fontsize=11)
ax.set_ylabel("CUS pred. P(malignant)  (sample-level mean)", fontsize=11)
ax.set_title("b. CUS score vs Lasry iScore  (head-to-head)",
             fontsize=11.5, fontweight="bold", loc="left")
xmin, xmax = df["mean_iscore"].min()*0.98, 1.005
ymin, ymax = df["mean_cus_score"].min()*0.95, 1.005
ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax)
ax.text(0.04, 0.96, f"Pearson r = {r:.2f}\nn = {len(df)} samples",
        transform=ax.transAxes, ha="left", va="top", fontsize=10,
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))
leg = ax.legend(loc="lower right", fontsize=9, frameon=True, framealpha=0.9,
                markerscale=0.7)
leg.get_frame().set_edgecolor("#888")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# (c) BeatAML chr-anchored Cox forest
# ============================================================
ax = fig.add_subplot(gs[1, 0])
forest_df = cox_v2.rename(columns={
    "exp(coef)": "HR", "exp(coef) lower 95%": "lower",
    "exp(coef) upper 95%": "upper", "p": "pvalue", "covariate": "variable"
})[["variable", "HR", "lower", "upper", "pvalue"]].copy()

vlabels = {
    "chr7_z":  "chr7_z (per SD)",
    "chr8_z":  "chr8_z (per SD)",
    "chr11_z": "chr11_z (per SD)",
    "chr17_z": "chr17_z (per SD)",
    "age":     "Age (per year)",
    "eln_adv": "ELN: Adverse",
    "eln_int": "ELN: Intermediate",
}

forest_df["log_HR"] = np.log(forest_df["HR"])
forest_df["log_lo"] = np.log(forest_df["lower"])
forest_df["log_hi"] = np.log(forest_df["upper"])
n = len(forest_df)
ys = np.arange(n)[::-1]

for i, (_, r) in enumerate(forest_df.iterrows()):
    y = ys[i]
    sig = r["pvalue"] < 0.05
    col = C_RED if sig else C_BLUE
    ax.plot([r["log_lo"], r["log_hi"]], [y, y], color=col, linewidth=2.0,
            solid_capstyle="round", zorder=2)
    ax.scatter([r["log_HR"]], [y], s=70 + (-np.log10(max(r["pvalue"], 1e-30)))*5,
               color=col, edgecolor="white", linewidth=1.0, zorder=3)
    ax.text(-0.02, y, vlabels.get(r["variable"], r["variable"]),
            fontsize=10, ha="right", va="center",
            transform=ax.get_yaxis_transform(), color=INK)
    ptxt = (f"p={r['pvalue']:.1e}" if r["pvalue"] < 0.001
            else f"p={r['pvalue']:.3f}")
    ax.text(1.02, y,
            f"HR={r['HR']:.2f}  [{r['lower']:.2f}, {r['upper']:.2f}]  {ptxt}",
            fontsize=9, ha="left", va="center",
            transform=ax.get_yaxis_transform(),
            color=col if sig else "#444",
            fontweight="bold" if sig else "normal")
ax.axvline(0, linestyle="--", color="#888", linewidth=0.8)
hr_ticks = [0.25, 0.5, 0.75, 1, 1.5, 2, 3]
ax.set_xticks([np.log(t) for t in hr_ticks])
ax.set_xticklabels([str(t) for t in hr_ticks], fontsize=9)
ax.set_xlabel("Hazard ratio (log scale)", fontsize=10)
ax.set_yticks([])
ax.set_ylim(-0.5, n - 0.5)
ax.set_xlim(np.log(0.20), np.log(3.5))
ax.set_title("c. BeatAML 2.0 chr-anchored Cox  (n=593, OS)",
             fontsize=11.5, fontweight="bold", loc="left")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# (d) BeatAML KM by chr7_z
# ============================================================
ax = fig.add_subplot(gs[1, 1])
xmax = 84  # months  ~7 years

for g, color in [("chr7_z high", C_BLUE), ("chr7_z low", C_RED)]:
    sub = km[km["group"] == g].sort_values("time")
    n0 = int(risk[risk["group"] == g].iloc[0]["n_at_risk"])
    ax.step(sub["time"], sub["surv"], where="post", color=color, linewidth=2.0,
            label=f"{g}  (n={n0})")
    ax.fill_between(sub["time"], sub["lower"], sub["upper"], color=color,
                    alpha=0.10, step="post", linewidth=0)
    cens = sub[sub["n.censor"] > 0]
    ax.scatter(cens["time"], cens["surv"], marker="|", color=color, s=20,
               linewidth=0.8, alpha=0.6, zorder=4)

ax.set_xlim(0, xmax); ax.set_ylim(0, 1.02)
ax.set_xlabel("Months from diagnosis", fontsize=11)
ax.set_ylabel("Overall survival probability", fontsize=11)
ax.set_title("d. BeatAML chr7_z median split  (lower chr7_z → worse OS)",
             fontsize=11.5, fontweight="bold", loc="left")
leg = ax.legend(loc="upper right", fontsize=10, frameon=True, framealpha=0.9)
leg.get_frame().set_edgecolor("#888")
ax.text(0.03, 0.05,
        "log-rank p = 0.007\n"
        "median OS:  high 17.1 mo  vs  low 13.8 mo\n"
        "Cox multiv. (adj. age, ELN):\n"
        "  HR per SD = 0.56  [0.43, 0.74]  p = 3.4×10⁻⁵",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=9,
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.35", alpha=0.9))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# at-risk table beneath KM
ax_risk = ax.inset_axes([0, -0.25, 1, 0.16], transform=ax.transAxes)
ax_risk.axis("off")
risk_times = sorted(risk["time"].unique())
risk_x_norm = [t / xmax for t in risk_times]
ax_risk.text(-0.03, 0.85, "At risk", fontsize=8.5, fontweight="bold",
             ha="right", transform=ax_risk.transAxes, color=INK)
for i, g, color in [(0, "chr7_z high", C_BLUE), (1, "chr7_z low", C_RED)]:
    yy = 0.55 - i*0.30
    ax_risk.text(-0.03, yy, g, fontsize=8.5, ha="right",
                 transform=ax_risk.transAxes, color=color, fontweight="bold")
    sub = risk[risk["group"] == g].set_index("time")
    for t, x in zip(risk_times, risk_x_norm):
        if t in sub.index and pd.notna(sub.loc[t, "n_at_risk"]):
            ax_risk.text(x, yy, str(int(sub.loc[t, "n_at_risk"])),
                         fontsize=8, ha="center", va="center",
                         transform=ax_risk.transAxes, color="#333")
for t, x in zip(risk_times, risk_x_norm):
    ax_risk.text(x, 0.85, f"{t//12}y" if t > 0 else "0",
                 fontsize=7.5, ha="center",
                 transform=ax_risk.transAxes, color="#666")

# ============================================================
# Super-title + caveat banner
# ============================================================
fig.suptitle("Fig 5.  External cohort validation and chr-anchored bulk RNA-seq transfer",
             fontsize=13, fontweight="bold", y=0.985)
fig.text(0.5, 0.948,
         "Naldini single-cell signature transfers to (i) adult Lasry scRNA cohort and "
         "(ii) BeatAML 2.0 bulk RPKM via chromosome-anchored z-score signatures",
         ha="center", va="top", fontsize=9.5, style="italic", color="#555")

plt.savefig(os.path.join(OUT, "Fig5_external.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "Fig5_external.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/Fig5_external.pdf  Lasry AUC={roc_meta['AUC']:.3f}  "
      f"BeatAML chr7_z HR=0.56")
