#!/usr/bin/env python
# 43_fig1a_schematic_v2.py — Fig 1A schematic 返工版
# 加 mini-illustrations: chromosome ribbon / sliding windows /
# MCMC distribution / mini heatmap
# 输出: 高清 PDF (vector) + PNG 300dpi

import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
from matplotlib.collections import LineCollection
import matplotlib as mpl

mpl.rcParams["pdf.fonttype"] = 42      # editable text in PDF
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT = "/home/shpc_100809/paper/imeta/result/figures_main"
os.makedirs(OUT, exist_ok=True)

fig = plt.figure(figsize=(13, 6.0), dpi=300)
gs = fig.add_gridspec(2, 5, height_ratios=[1.5, 1.0],
                       hspace=0.45, wspace=0.35,
                       left=0.04, right=0.98, top=0.92, bottom=0.06)

# ============================================================
# Top row: 5 algorithm steps with mini-illustrations
# ============================================================

# Color palette
PRIMARY = "#3D5A80"   # blue
ACCENT  = "#D7263D"   # red
NEUTRAL = "#777777"   # grey
BG_BLUE = "#E0E6F0"
BG_GREY = "#EAEAEA"
BG_RED  = "#F8DADF"

def step_box(ax, title, subtitle, color=PRIMARY, bg=BG_BLUE):
    """Draw a step header box at top of subplot axis."""
    ax.text(0.5, 0.92, title, ha="center", va="top",
            transform=ax.transAxes, fontsize=10.5, fontweight="bold",
            color=color)
    ax.text(0.5, 0.79, subtitle, ha="center", va="top",
            transform=ax.transAxes, fontsize=8, color="#444")

# ---- Step 1: scRNA-seq input ----
ax = fig.add_subplot(gs[0, 0])
ax.axis("off")
step_box(ax, "1. scRNA-seq input", "23k genes × 8309 cells", NEUTRAL)
# mini cell scatter
np.random.seed(7)
cx = np.random.uniform(0.1, 0.9, 35); cy = np.random.uniform(0.05, 0.55, 35)
ax.scatter(cx, cy, s=22, c=NEUTRAL, alpha=0.7, transform=ax.transAxes,
           edgecolors="white", linewidths=0.4)
# annotation
ax.text(0.5, 0.66, "cells", ha="center", fontsize=7,
        transform=ax.transAxes, color="#666", style="italic")

# ---- Step 2: Sort by genome position ----
ax = fig.add_subplot(gs[0, 1])
ax.axis("off")
step_box(ax, "2. Sort by genome position", "chromosomes 1 → X", PRIMARY)
# 23 chromosome ribbon
chr_widths = np.array([320,246,167,131,159,164,157,132,128,122,194,175,
                        56,134,113,153,199,63,213,89,44,84,114])  # consensus break counts
chr_widths = chr_widths / chr_widths.sum()
cmap_chr = plt.cm.tab20b
left = 0.05
ribbon_y = 0.30; ribbon_h = 0.16
for i, w in enumerate(chr_widths):
    rect = Rectangle((left, ribbon_y), w*0.9, ribbon_h,
                     facecolor=cmap_chr(i / 23), edgecolor="white",
                     linewidth=0.3, transform=ax.transAxes)
    ax.add_patch(rect)
    if i % 4 == 0:
        chr_lbl = str(i+1) if i < 22 else "X"
        ax.text(left + w*0.45, ribbon_y - 0.08, chr_lbl,
                ha="center", fontsize=6.5, transform=ax.transAxes,
                color="#666")
    left += w*0.9

# ---- Step 3: Sliding windows ----
ax = fig.add_subplot(gs[0, 2])
ax.axis("off")
step_box(ax, "3. Sliding windows", "win = 10 genes → 3356 breaks", PRIMARY)
# 4-5 overlapping windows示意
y0 = 0.32
# gene track
ax.add_patch(Rectangle((0.05, y0+0.10), 0.90, 0.04, facecolor="#bbb",
                       edgecolor="none", transform=ax.transAxes))
# tick marks for genes
for x in np.linspace(0.07, 0.93, 18):
    ax.plot([x, x], [y0+0.10, y0+0.14], color="#666", linewidth=0.5,
            transform=ax.transAxes)
# 4 sliding windows
win_colors = ["#3D5A80", "#5B779F", "#3D5A80", "#5B779F"]
for i, (xs, c) in enumerate(zip([0.07, 0.20, 0.34, 0.48], win_colors)):
    ax.add_patch(Rectangle((xs, y0-0.02), 0.18, 0.18,
                            facecolor=c, alpha=0.30, edgecolor=c,
                            linewidth=1.0, transform=ax.transAxes))
ax.text(0.16, y0-0.10, "win 1", fontsize=6.5, ha="center",
        transform=ax.transAxes, color=PRIMARY)
ax.text(0.57, y0-0.10, "...", fontsize=10, ha="center",
        transform=ax.transAxes, color="#444", fontweight="bold")
# arrow showing sliding
ax.annotate("", xy=(0.92, y0+0.07), xytext=(0.04, y0+0.07),
            xycoords="axes fraction",
            arrowprops=dict(arrowstyle="->", color="#666", lw=0.8))
ax.text(0.5, y0+0.20, "slide along chromosomes", fontsize=6.5, ha="center",
        transform=ax.transAxes, color="#444", style="italic")

# ---- Step 4: MCMC test ----
ax = fig.add_subplot(gs[0, 3])
ax.axis("off")
step_box(ax, "4. MCMC Poisson-Γ", "per cell × per window", PRIMARY)
# 两个 distribution curves (posterior vs reference)
xx = np.linspace(0, 1, 200)
ref = np.exp(-((xx-0.30)**2) / 0.012)
post = np.exp(-((xx-0.55)**2) / 0.008) * 1.15
# scaled into axes coords
def overlay(xs, ys, axes, x0, y0, w, h, color, label=None, lw=1.5):
    xa = x0 + xs * w
    ya = y0 + ys/ys.max() * h
    axes.plot(xa, ya, color=color, linewidth=lw,
              transform=axes.transAxes)
    if label:
        axes.fill_between(xa, y0, ya, color=color, alpha=0.20,
                          transform=axes.transAxes)
overlay(xx, ref, ax, 0.10, 0.13, 0.80, 0.40, "#666", "ref Q1", 1.2)
overlay(xx, post, ax, 0.10, 0.13, 0.80, 0.40, ACCENT, "window", 1.6)
ax.text(0.32, 0.58, "ref", fontsize=7, color="#666",
        transform=ax.transAxes)
ax.text(0.65, 0.58, "window", fontsize=7, color=ACCENT,
        transform=ax.transAxes, fontweight="bold")
# t-test arrow
ax.annotate("", xy=(0.55, 0.40), xytext=(0.32, 0.40),
            xycoords="axes fraction",
            arrowprops=dict(arrowstyle="<->", color="#444", lw=0.7))
ax.text(0.45, 0.45, "t-test", ha="center", fontsize=6,
        transform=ax.transAxes, color="#444", style="italic")
ax.text(0.5, 0.05, "−log10 p → break-state", ha="center", fontsize=7,
        transform=ax.transAxes, color="#444", style="italic")

# ---- Step 5: CUS matrix output ----
ax = fig.add_subplot(gs[0, 4])
ax.axis("off")
step_box(ax, "5. CUS matrix", "3356 breaks × 8309 cells", ACCENT)
# mini heatmap
np.random.seed(11)
hm = np.random.gamma(0.6, 0.5, (15, 24))
hm[3:7, 6:13] += 1.4   # focal "CNV-like" hot region
hm[10:13, 17:22] += 0.9
ax.imshow(hm, aspect="auto", cmap="RdBu_r", vmin=0, vmax=2.5,
          extent=[0.10, 0.90, 0.10, 0.55], transform=ax.transAxes)
# axis labels
ax.text(0.50, 0.06, "cells →", ha="center", fontsize=7,
        transform=ax.transAxes, color="#444", style="italic")
ax.text(0.04, 0.32, "breaks", ha="center", fontsize=7,
        rotation=90, transform=ax.transAxes, color="#444", style="italic")

# ---- Top row arrows between steps ----
for i in range(4):
    fig.add_artist(FancyArrowPatch(
        (0.04 + 0.193 + 0.193*i, 0.78),
        (0.04 + 0.193*(i+1) + 0.005, 0.78),
        transform=fig.transFigure,
        arrowstyle="->", color="#333", linewidth=1.6,
        mutation_scale=18))

# ============================================================
# Bottom row: 4 application boxes (with thumbnail icon)
# ============================================================
fig.text(0.04, 0.42, "Each break maps to a chromosome region — enabling:",
         fontsize=10, color="#222", fontweight="bold")

# Helper to draw application card
def app_card(ax_idx_left, ax_idx_right, title, val, sub, color, icon_func):
    ax = fig.add_subplot(gs[1, ax_idx_left:ax_idx_right])
    ax.axis("off")
    # background card
    ax.add_patch(FancyBboxPatch(
        (0.02, 0.02), 0.96, 0.85, boxstyle="round,pad=0.03",
        facecolor=color, alpha=0.18, edgecolor=color, linewidth=1.4,
        transform=ax.transAxes))
    # icon top-left
    icon_func(ax, color)
    # title + main
    ax.text(0.50, 0.72, title, ha="center", fontsize=10,
            transform=ax.transAxes, color="#222", fontweight="bold")
    ax.text(0.50, 0.45, val, ha="center", fontsize=14,
            transform=ax.transAxes, color=color, fontweight="bold")
    ax.text(0.50, 0.20, sub, ha="center", fontsize=7.5,
            transform=ax.transAxes, color="#333")

def icon_roc(ax, c):
    xx = np.linspace(0, 1, 50)
    yy = 1 - (1-xx)**4
    ax.plot(0.08 + xx*0.18, 0.80 + yy*0.12, color=c, linewidth=1.3,
            transform=ax.transAxes)
def icon_chr(ax, c):
    ax.add_patch(Rectangle((0.08, 0.86), 0.18, 0.05, facecolor=c, alpha=0.6,
                            transform=ax.transAxes, edgecolor="none"))
    ax.add_patch(Rectangle((0.16, 0.84), 0.03, 0.09, facecolor="white",
                            transform=ax.transAxes, edgecolor=c, linewidth=0.5))
def icon_arrow(ax, c):
    ax.annotate("", xy=(0.26, 0.88), xytext=(0.08, 0.88),
                xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->", color=c, lw=1.6))
def icon_km(ax, c):
    xx = np.linspace(0, 1, 30)
    y1 = np.exp(-xx*1.4); y2 = np.exp(-xx*2.4)
    ax.plot(0.08+xx*0.18, 0.84+y1*0.10, color="#3D5A80", linewidth=1.0,
            transform=ax.transAxes)
    ax.plot(0.08+xx*0.18, 0.84+y2*0.10, color=c, linewidth=1.0,
            transform=ax.transAxes)

app_card(0, 1, "Patient-level CV", "AUC 0.97",
         "5-fold CV   95%CI [0.96, 0.98]", PRIMARY, icon_roc)
app_card(1, 2, "CNV anchoring", "OR = 9.0",
         "monosomy7 → chr7   p=1.6×10⁻³¹", ACCENT, icon_chr)
app_card(2, 3, "Cross-cohort", "AUC 0.85",
         "Naldini → Lasry n=18086", PRIMARY, icon_arrow)
app_card(3, 5, "Bulk RNA-seq transfer", "HR = 0.56",
         "BeatAML chr7 sig (n=593)   p=3.4×10⁻⁵", ACCENT, icon_km)

# Title
fig.suptitle("Fig 1A.  CUS pipeline: from scRNA-seq to chromosome-anchored "
             "diagnostic and prognostic signatures",
             fontsize=12, fontweight="bold", y=0.98)

plt.savefig(os.path.join(OUT, "Fig1A_schematic.pdf"),
            bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "Fig1A_schematic.png"),
            bbox_inches="tight", dpi=300)
plt.close()
print(f"[saved] {OUT}/Fig1A_schematic.pdf")
