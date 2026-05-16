#!/usr/bin/env python
# 41c: 出图 + 加 chr8 / chr17 KM + multi-cox forest plot
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

OUT = "/home/shpc_100809/paper/imeta/result/beataml_chranchored"
FIG = os.path.join(OUT, "figures")
df = pd.read_csv(os.path.join(OUT, "patient_os.csv"))

# ---- KM panels for chr7, chr8, chr17 ----
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), dpi=150)
for ax, sig in zip(axes, ["chr7_z","chr8_z","chr17_z"]):
    sub = df.dropna(subset=[sig,"OS_months","event"])
    med = sub[sig].median()
    sub = sub.copy()
    sub["g"] = np.where(sub[sig]>=med, "high","low")
    g_lo = sub[sub["g"]=="low"]; g_hi = sub[sub["g"]=="high"]
    lr = logrank_test(g_lo["OS_months"], g_hi["OS_months"],
                      g_lo["event"], g_hi["event"])
    kmf = KaplanMeierFitter()
    for grp, color in [("low","#D7263D"),("high","#3D5A80")]:
        s = sub[sub["g"]==grp]
        kmf.fit(s["OS_months"], s["event"], label=f"{grp} (n={len(s)})")
        kmf.plot_survival_function(ax=ax, color=color)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Months")
    ax.set_ylabel("OS")
    ax.set_title(f"{sig.replace('_z','')} signature\nlog-rank p={lr.p_value:.4f}")
plt.suptitle("BeatAML chr-anchored z-score (median split, patient-level)",
             fontsize=12, y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "km_3sig.pdf"))
plt.savefig(os.path.join(FIG, "km_3sig.png"), dpi=200)
plt.close()
print("[saved] km_3sig.pdf")

# ---- Forest plot of Cox ----
cox_df = pd.read_csv(os.path.join(OUT,"cox_v2.csv"), index_col=0)
print(cox_df)
plot_rows = ["chr7_z","chr8_z","chr11_z","chr17_z","age","eln_adv","eln_int"]
labels = ["chr7 z-score","chr8 z-score","chr11 z-score","chr17 z-score",
          "Age (per year)","ELN Adverse","ELN Intermediate"]
hr = cox_df.loc[plot_rows, "exp(coef)"]
lo = cox_df.loc[plot_rows, "exp(coef) lower 95%"]
hi = cox_df.loc[plot_rows, "exp(coef) upper 95%"]
p  = cox_df.loc[plot_rows, "p"]

fig, ax = plt.subplots(figsize=(7, 5), dpi=150)
y_pos = np.arange(len(plot_rows))
colors = ["#D7263D" if x in ("chr7_z","chr17_z") else "#3D5A80" for x in plot_rows]
for i, (h, l, u, c) in enumerate(zip(hr, lo, hi, colors)):
    ax.plot([l, u], [i, i], color=c, linewidth=2)
    ax.plot(h, i, "o", color=c, markersize=8)
ax.axvline(1, color="k", linestyle="--", linewidth=0.6)
ax.set_yticks(y_pos)
ax.set_yticklabels([f"{lab}  HR={h:.2f}\n[{l:.2f},{u:.2f}] p={pp:.1e}"
                     for lab,h,l,u,pp in zip(labels, hr, lo, hi, p)],
                    fontsize=8)
ax.set_xlabel("Hazard ratio (multivariate Cox, n=593)")
ax.set_xlim(0.2, 3)
ax.set_xscale("log")
ax.set_title("BeatAML OS — chr-anchored signatures + ELN + age")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "cox_forest.pdf"))
plt.savefig(os.path.join(FIG, "cox_forest.png"), dpi=200)
plt.close()
print("[saved] cox_forest.pdf")

# ---- Boxplot: chr signature by karyotype ----
df2 = pd.read_csv(os.path.join(OUT, "beataml_chranchored_scores_v2.csv"))
fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), dpi=150)
# chr7 z by minus7
ax = axes[0]
sub = df2[df2["chr7_z"].notna() & df2["minus7"].notna()]
data = [sub.loc[sub["minus7"]==False, "chr7_z"], sub.loc[sub["minus7"]==True, "chr7_z"]]
parts = ax.violinplot(data, positions=[0,1], widths=0.7, showmedians=True)
for pc, c in zip(parts["bodies"], ["#3D5A80","#D7263D"]):
    pc.set_facecolor(c); pc.set_alpha(0.6)
ax.set_xticks([0,1]); ax.set_xticklabels([f"non-7q (n={len(data[0])})",
                                            f"monosomy 7 (n={len(data[1])})"])
ax.set_ylabel("chr7 z-score signature")
ax.set_title("BeatAML chr7 sig vs karyotype  p=1.4e-10")
ax.axhline(0, color="k", linewidth=0.5, alpha=0.5)

# chr8 z by plus8
ax = axes[1]
sub = df2[df2["chr8_z"].notna() & df2["plus8"].notna()]
data = [sub.loc[sub["plus8"]==False, "chr8_z"], sub.loc[sub["plus8"]==True, "chr8_z"]]
parts = ax.violinplot(data, positions=[0,1], widths=0.7, showmedians=True)
for pc, c in zip(parts["bodies"], ["#3D5A80","#D7263D"]):
    pc.set_facecolor(c); pc.set_alpha(0.6)
ax.set_xticks([0,1]); ax.set_xticklabels([f"non-+8 (n={len(data[0])})",
                                            f"trisomy 8 (n={len(data[1])})"])
ax.set_ylabel("chr8 z-score signature")
ax.set_title("BeatAML chr8 sig vs karyotype  p=1.9e-18")
ax.axhline(0, color="k", linewidth=0.5, alpha=0.5)

plt.tight_layout()
plt.savefig(os.path.join(FIG, "violin_karyotype.pdf"))
plt.savefig(os.path.join(FIG, "violin_karyotype.png"), dpi=200)
plt.close()
print("[saved] violin_karyotype.pdf")
