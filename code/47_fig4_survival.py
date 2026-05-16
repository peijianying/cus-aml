#!/usr/bin/env python
# 47_fig4_survival.py — Fig 4  Naldini Disease-Free Survival  (4-panel)
#   (a) KM curves: High vs Low CUS, with at-risk table
#   (b) Forest: Cox univariate (per-SD CUS score)
#   (c) Forest: Cox multivariate (per-SD CUS + subgroup + age)
#   (d) Swimmer plot: per-patient DFS with event marker, colored by CUS group
# 风格：与 Fig 1A v3 / Fig 2C v2 / Fig 3 一致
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

C_HIGH = "#D7263D"   # red — High CUS
C_LOW  = "#3D5A80"   # blue — Low CUS
C_GREY = "#888888"
INK    = "#2B2B2B"

# ---- load ----
km     = pd.read_csv(f"{NALD}/km_curve_points.csv")
risk   = pd.read_csv(f"{NALD}/km_at_risk_table.csv")
uni    = pd.read_csv(f"{NALD}/cox_univariate_z.csv")
multi  = pd.read_csv(f"{NALD}/cox_multivariate_z.csv")
ptbl   = pd.read_csv(f"{NALD}/survival_table.csv")

# log-rank values from prior R run
lr_chisq = 3.4517; lr_p = 0.0632

# ============================================================
# Figure layout: 2x2 with KM panel slightly taller (room for at-risk)
# ============================================================
fig = plt.figure(figsize=(13.5, 10), dpi=300)
gs = fig.add_gridspec(2, 2, hspace=0.34, wspace=0.28,
                       left=0.07, right=0.97, top=0.92, bottom=0.07,
                       height_ratios=[1.0, 1.0])

# ============================================================
# (a) KM curves with at-risk table
# ============================================================
ax = fig.add_subplot(gs[0, 0])
xmax = 2700  # ~7.4 years

for g, color in [("High CUS", C_HIGH), ("Low CUS", C_LOW)]:
    sub = km[km["group"] == g].sort_values("time")
    # step plot
    ax.step(sub["time"], sub["surv"], where="post", color=color, linewidth=2.0,
            label=f"{g}  (n={int(risk[risk['group']==g].iloc[0]['n_at_risk'])})")
    ax.fill_between(sub["time"], sub["lower"], sub["upper"], color=color,
                    alpha=0.10, step="post", linewidth=0)
    # censor ticks
    cens = sub[sub["n.censor"] > 0]
    ax.scatter(cens["time"], cens["surv"], marker="|", color=color, s=70,
               linewidth=1.5, zorder=4)

ax.set_xlim(0, xmax); ax.set_ylim(0, 1.02)
ax.set_xlabel("Days since diagnosis", fontsize=11)
ax.set_ylabel("Disease-free survival probability", fontsize=11)
ax.set_title("a. KM by CUS group (median split)",
             fontsize=11.5, fontweight="bold", loc="left")
leg = ax.legend(loc="upper right", fontsize=10, frameon=True, framealpha=0.9)
leg.get_frame().set_edgecolor("#888")
ax.text(0.02, 0.05, f"log-rank χ² = {lr_chisq:.2f}\np = {lr_p:.3f}",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=10,
        bbox=dict(facecolor="white", edgecolor="#aaa",
                  boxstyle="round,pad=0.3", alpha=0.9))
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# at-risk table beneath KM
ax_risk = ax.inset_axes([0, -0.32, 1, 0.20], transform=ax.transAxes)
ax_risk.axis("off")
risk_times = sorted(risk["time"].unique())
risk_x_norm = [t / xmax for t in risk_times]
ax_risk.text(-0.05, 0.85, "At risk", fontsize=8.5, fontweight="bold",
             ha="right", transform=ax_risk.transAxes, color=INK)
for i, g, color in [(0, "High CUS", C_HIGH), (1, "Low CUS", C_LOW)]:
    yy = 0.55 - i*0.30
    ax_risk.text(-0.05, yy, g, fontsize=8.5, ha="right",
                 transform=ax_risk.transAxes, color=color, fontweight="bold")
    sub = risk[risk["group"] == g].set_index("time")
    for t, x in zip(risk_times, risk_x_norm):
        if t in sub.index:
            ax_risk.text(x, yy, str(int(sub.loc[t, "n_at_risk"])),
                         fontsize=8, ha="center", va="center",
                         transform=ax_risk.transAxes, color="#333")
# Year tick labels
for t, x in zip(risk_times, risk_x_norm):
    yr = t // 365
    ax_risk.text(x, 0.85, f"{yr}y", fontsize=7.5, ha="center",
                 transform=ax_risk.transAxes, color="#666")

# ============================================================
# Helper: forest panel
# ============================================================
def forest(ax, df, var_labels=None, title=None):
    df = df.copy()
    df["log_HR"] = np.log(df["HR"])
    df["log_lo"] = np.log(df["lower"])
    df["log_hi"] = np.log(df["upper"])
    n = len(df)
    ys = np.arange(n)[::-1]  # top = first row

    for i, (_, r) in enumerate(df.iterrows()):
        y = ys[i]
        sig = r["pvalue"] < 0.05
        col = C_HIGH if sig else C_LOW
        # CI line
        ax.plot([r["log_lo"], r["log_hi"]], [y, y], color=col, linewidth=2.0,
                solid_capstyle="round", zorder=2)
        # point estimate
        ax.scatter([r["log_HR"]], [y], s=70 + (-np.log10(max(r["pvalue"], 1e-10)))*5,
                   color=col, edgecolor="white", linewidth=1.0, zorder=3)
        # text annotations on the right
        lab = (var_labels.get(r["variable"], r["variable"])
               if var_labels else r["variable"])
        ax.text(-0.02, y, lab, fontsize=10, ha="right", va="center",
                transform=ax.get_yaxis_transform(), color=INK)
        ax.text(1.02, y,
                f"HR={r['HR']:.2f}  [{r['lower']:.2f}, {r['upper']:.2f}]  "
                f"p={r['pvalue']:.3f}",
                fontsize=9, ha="left", va="center",
                transform=ax.get_yaxis_transform(),
                color=col if sig else "#444",
                fontweight="bold" if sig else "normal")
    ax.axvline(0, linestyle="--", color="#888", linewidth=0.8)
    # x ticks in HR scale
    hr_ticks = [0.1, 0.25, 0.5, 1, 2, 4, 10, 25]
    log_ticks = [np.log(t) for t in hr_ticks]
    ax.set_xticks(log_ticks)
    ax.set_xticklabels([str(t) for t in hr_ticks], fontsize=9)
    ax.set_xlabel("Hazard ratio (log scale)", fontsize=10)
    ax.set_yticks([])
    ax.set_ylim(-0.5, n - 0.5)
    # set a reasonable x limit
    pad = 0.5
    ax.set_xlim(min(df["log_lo"].min() - pad, np.log(0.1)),
                max(df["log_hi"].max() + pad, np.log(25)))
    if title:
        ax.set_title(title, fontsize=11.5, fontweight="bold", loc="left")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# ============================================================
# (b) Univariate Cox forest
# ============================================================
ax = fig.add_subplot(gs[0, 1])
forest(ax, uni,
       var_labels={"score_z (per SD)": "CUS score (per SD)"},
       title="b. Cox univariate")
# Annotation: small caveat
ax.text(0.5, -0.18, "(disease-free survival, n=27, 23 events)",
        ha="center", va="top", transform=ax.transAxes,
        fontsize=9, style="italic", color="#555")

# ============================================================
# (c) Multivariate Cox forest
# ============================================================
ax = fig.add_subplot(gs[1, 0])
mlabels = {
    "score_z": "CUS score (per SD)",
    "subgroupFLT": "Subgroup: FLT (vs CBFB)",
    "subgroupKMT2A": "Subgroup: KMT2A (vs CBFB)",
    "subgroupOther": "Subgroup: Other (vs CBFB)",
    "subgroupRUNX": "Subgroup: RUNX (vs CBFB)",
    "age_year": "Age (per year)",
}
forest(ax, multi, var_labels=mlabels,
       title="c. Cox multivariate (CUS + subgroup + age)")
ax.text(0.5, -0.13,
        "(reference subgroup: CBFB; HR scale capped to keep CIs visible)",
        ha="center", va="top", transform=ax.transAxes,
        fontsize=9, style="italic", color="#555")

# ============================================================
# (d) Swimmer plot
# ============================================================
ax = fig.add_subplot(gs[1, 1])
sw = ptbl.sort_values("dfs_days").reset_index(drop=True)
sw["color"] = np.where(sw["cus_group"] == "High CUS", C_HIGH, C_LOW)
ys = np.arange(len(sw))

for i, r in sw.iterrows():
    ax.plot([0, r["dfs_days"]], [i, i], color=r["color"], linewidth=2.4,
            solid_capstyle="round", alpha=0.85)
    if r["event"] == 1:
        ax.scatter([r["dfs_days"]], [i], marker="X", s=70, color=r["color"],
                   edgecolor="white", linewidth=0.8, zorder=4)
    else:
        ax.scatter([r["dfs_days"]], [i], marker=">", s=60, color=r["color"],
                   edgecolor="white", linewidth=0.6, zorder=4)
    # patient ID + subgroup
    ax.text(-30, i, f"{r['Patient_ID']} · {r['subgroup']}",
            fontsize=6.5, ha="right", va="center", color="#333")

ax.set_xlim(-700, 2700)
ax.set_xticks([0, 365, 730, 1095, 1460, 1825, 2190, 2555])
ax.set_xticklabels(["0", "1y", "2y", "3y", "4y", "5y", "6y", "7y"], fontsize=9)
ax.set_yticks([])
ax.set_xlabel("Days since diagnosis", fontsize=11)
ax.set_title("d. Swimmer plot  (X = relapse event; ▶ = censored)",
             fontsize=11.5, fontweight="bold", loc="left")
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(sw) - 0.4)
# small in-plot legend
ax.scatter([], [], marker="o", color=C_HIGH, s=60, label="High CUS")
ax.scatter([], [], marker="o", color=C_LOW,  s=60, label="Low CUS")
leg = ax.legend(loc="lower right", fontsize=9, frameon=True, framealpha=0.9)
leg.get_frame().set_edgecolor("#888")

# ============================================================
# Super-title + caveat banner
# ============================================================
fig.suptitle("Fig 4.  Naldini disease-free survival vs LOPO patient-level CUS score",
             fontsize=13, fontweight="bold", y=0.985)
fig.text(0.5, 0.948,
         "honest reporting — KM borderline (log-rank p=0.063); Cox HR direction "
         "consistent (>1) but not significant on n=27/23-events cohort",
         ha="center", va="top", fontsize=9.5, style="italic", color="#555")

plt.savefig(os.path.join(OUT, "Fig4_survival.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "Fig4_survival.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/Fig4_survival.pdf  log-rank p={lr_p}")
