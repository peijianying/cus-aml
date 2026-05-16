#!/usr/bin/env python
# 45_fig1a_biorender.py — Fig 1A BioRender 风格
# 柔和粉彩 / 圆角 / 卡通生物图标 / drop shadow
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.patches as mpatches
from matplotlib.patches import (FancyBboxPatch, Rectangle, Circle, Ellipse,
                                 FancyArrowPatch, Wedge, PathPatch)
from matplotlib.path import Path
from matplotlib.patheffects import withSimplePatchShadow, withStroke

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"]  = 42
mpl.rcParams["font.family"]  = "DejaVu Sans"

OUT = "/home/shpc_100809/paper/imeta/result/figures_main"
os.makedirs(OUT, exist_ok=True)

# ============================================================
# BioRender-like soft palette
# ============================================================
C_BLUE   = "#6CA0DC"   # sky blue
C_PINK   = "#F4A6B0"   # soft pink
C_GREEN  = "#B5D99C"   # sage
C_YELLOW = "#FFD580"   # soft yellow
C_PURPLE = "#C8B6E2"   # lavender
C_CORAL  = "#FF8C7A"   # coral
C_TEAL   = "#7FCDCD"   # teal
C_NAVY   = "#3D5A80"   # accent navy
C_RED    = "#D7263D"   # accent red
INK      = "#2B2B2B"   # text
SOFT_BG  = "#FAFAFC"   # page bg

# Light tints (for card backgrounds)
def tint(c, frac=0.30):
    """Lighten color toward white."""
    import matplotlib.colors as mc
    rgb = np.array(mc.to_rgb(c))
    return tuple(rgb + (1 - rgb) * (1 - frac))

shadow = withSimplePatchShadow(offset=(1.5, -1.5), shadow_rgbFace="#888",
                                alpha=0.25, rho=0.6)

# ============================================================
# Figure
# ============================================================
fig = plt.figure(figsize=(14, 7.5), dpi=300, facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 14); ax.set_ylim(0, 7.5)
ax.axis("off")

# ============================================================
# Header
# ============================================================
ax.text(7.0, 7.15,
        "CUS pipeline:  from scRNA-seq to chromosome-anchored signatures",
        ha="center", va="center", fontsize=14, fontweight="bold",
        color=INK)

# ============================================================
# Top row: 5 algorithm steps  (y ~ 4.2 — 6.6)
# ============================================================

STEP_Y = 5.30          # icon center y
STEP_W = 2.40
STEP_H = 2.20
STEP_BG_Y = 4.10
step_centers_x = [1.55, 4.05, 6.55, 9.05, 11.55]
step_colors    = [C_BLUE, C_GREEN, C_YELLOW, C_PURPLE, C_PINK]
step_titles    = ["scRNA-seq input", "Sort by genome", "Sliding windows",
                  "MCMC Poisson-Γ", "CUS matrix"]
step_subs      = ["23k genes\n8309 cells",
                  "chr1 → chrX",
                  "win = 10 genes\n→ 3356 windows",
                  "per cell × window",
                  "3356 breaks ×\n8309 cells"]

# ---- backdrops (rounded soft card) ----
for cx, col in zip(step_centers_x, step_colors):
    bg = FancyBboxPatch(
        (cx - STEP_W/2, STEP_BG_Y), STEP_W, STEP_H,
        boxstyle="round,pad=0.04,rounding_size=0.18",
        facecolor=tint(col, 0.78), edgecolor=col,
        linewidth=1.3)
    bg.set_path_effects([shadow])
    ax.add_patch(bg)

# ---- step number badges ----
for i, cx in enumerate(step_centers_x, start=1):
    badge = Circle((cx - STEP_W/2 + 0.25, STEP_BG_Y + STEP_H - 0.25),
                    0.20, facecolor=step_colors[i-1], edgecolor="white",
                    linewidth=1.5, zorder=5)
    badge.set_path_effects([shadow])
    ax.add_patch(badge)
    ax.text(cx - STEP_W/2 + 0.25, STEP_BG_Y + STEP_H - 0.25, str(i),
            ha="center", va="center", fontsize=10, fontweight="bold",
            color="white", zorder=6)

# ---- titles + subtitles ----
for cx, t, s in zip(step_centers_x, step_titles, step_subs):
    ax.text(cx, STEP_BG_Y + STEP_H - 0.28, t, ha="center", va="center",
            fontsize=10.5, fontweight="bold", color=INK)
    ax.text(cx, STEP_BG_Y + 0.32, s, ha="center", va="top",
            fontsize=8.5, color="#444", linespacing=1.35)

# ============================================================
# Step 1: scRNA-seq input → cluster of cells
# ============================================================
cx, cy = step_centers_x[0], STEP_Y
np.random.seed(11)
# 7 cells stylized: outer membrane + nucleus
positions = np.array([
    [-0.5, 0.30], [0.0, 0.45], [0.55, 0.30],
    [-0.30, -0.05], [0.30, -0.05], [-0.55, -0.40], [0.50, -0.40],
])
cell_colors = [C_BLUE, C_TEAL, C_BLUE, C_TEAL, C_BLUE, C_TEAL, C_BLUE]
for (dx, dy), cc in zip(positions, cell_colors):
    # cell membrane
    e = Ellipse((cx + dx, cy + dy), 0.42, 0.32,
                 facecolor=tint(cc, 0.55), edgecolor=cc, linewidth=1.4)
    ax.add_patch(e)
    # nucleus
    n = Ellipse((cx + dx - 0.04, cy + dy + 0.02), 0.18, 0.14,
                 facecolor=cc, edgecolor="white", linewidth=0.8, alpha=0.9)
    ax.add_patch(n)

# ============================================================
# Step 2: Sort by genome → chromosome (with centromere)
# ============================================================
cx, cy = step_centers_x[1], STEP_Y
# two rounded "arms" with centromere gap
arm_w = 0.95; arm_h = 0.30; gap = 0.10
# left arm
ax.add_patch(FancyBboxPatch(
    (cx - arm_w - gap/2, cy - arm_h/2), arm_w, arm_h,
    boxstyle="round,pad=0.0,rounding_size=0.14",
    facecolor=C_GREEN, edgecolor="#5FA974", linewidth=1.3))
# right arm (q arm)
ax.add_patch(FancyBboxPatch(
    (cx + gap/2, cy - arm_h/2), arm_w*1.15, arm_h,
    boxstyle="round,pad=0.0,rounding_size=0.14",
    facecolor=C_GREEN, edgecolor="#5FA974", linewidth=1.3))
# centromere (small notched circle)
ax.add_patch(Circle((cx, cy), 0.10, facecolor="white", edgecolor="#5FA974",
                     linewidth=1.3, zorder=4))

# small banding
for x_off in [-0.85, -0.55, -0.25]:
    ax.add_patch(Rectangle((cx + x_off, cy - 0.10), 0.08, 0.20,
                            facecolor="#7DBE93", edgecolor="none"))
for x_off in [0.30, 0.60, 0.90]:
    ax.add_patch(Rectangle((cx + x_off, cy - 0.10), 0.08, 0.20,
                            facecolor="#7DBE93", edgecolor="none"))

# chrN label below
ax.text(cx, cy - 0.55, "chr 1, 2, 3, …, X", ha="center", fontsize=8,
        color="#3F7C53", style="italic")

# ============================================================
# Step 3: Sliding windows → genes with bracket windows
# ============================================================
cx, cy = step_centers_x[2], STEP_Y
# gene track baseline
ax.plot([cx - 1.05, cx + 1.05], [cy - 0.05, cy - 0.05],
        color="#999", linewidth=1.4, zorder=1)
# gene boxes
n_genes = 14
gx = np.linspace(cx - 0.95, cx + 0.95, n_genes)
gene_cols = [C_YELLOW, "#FFCC66", C_CORAL, C_YELLOW, "#FFCC66"] * 4
for i, x in enumerate(gx):
    ax.add_patch(Rectangle((x - 0.05, cy - 0.13), 0.08, 0.16,
                            facecolor=gene_cols[i % len(gene_cols)],
                            edgecolor="#B88A2A", linewidth=0.6, zorder=2))

# sliding window brackets (3 overlapping, BELOW gene track to avoid title)
window_positions = [-0.95, -0.35, 0.25]
window_colors = ["#E89B3A", "#D7263D", "#7A3E9D"]
for j, (xs, col) in enumerate(zip(window_positions, window_colors)):
    # bracket as rounded rect, placed below baseline
    ax.add_patch(FancyBboxPatch(
        (cx + xs - 0.05, cy - 0.32 - j*0.10), 0.70, 0.07,
        boxstyle="round,pad=0.0,rounding_size=0.04",
        facecolor=col, alpha=0.35, edgecolor=col, linewidth=1.0))
ax.text(cx, cy - 0.62, "windows of 10 genes", ha="center", fontsize=7.5,
        color="#7A5A23", style="italic")

# slide arrow (just above gene track)
ax.annotate("", xy=(cx + 1.0, cy + 0.20), xytext=(cx - 1.0, cy + 0.20),
            arrowprops=dict(arrowstyle="->", color="#B88A2A", lw=1.0,
                            mutation_scale=10))

# ============================================================
# Step 4: MCMC → two posterior distributions + null
# ============================================================
cx, cy = step_centers_x[3], STEP_Y
xx = np.linspace(-1.1, 1.1, 200)

# reference (grey)
ref = np.exp(-((xx + 0.45)**2) / 0.12)
ax.fill_between(cx + xx, cy - 0.55, cy - 0.55 + 0.55 * ref / ref.max(),
                 facecolor="#BBBBBB", alpha=0.55, edgecolor="#888",
                 linewidth=1.2)
# break-positive (purple)
brk = np.exp(-((xx - 0.40)**2) / 0.08) * 1.05
ax.fill_between(cx + xx, cy - 0.55, cy - 0.55 + 0.55 * brk / brk.max(),
                 facecolor=C_PURPLE, alpha=0.75, edgecolor="#7A5BAE",
                 linewidth=1.4)

# dice icon to convey 'MCMC sampling'
dx, dy = cx - 0.85, cy + 0.40
ax.add_patch(FancyBboxPatch((dx - 0.18, dy - 0.18), 0.36, 0.36,
                             boxstyle="round,pad=0.0,rounding_size=0.07",
                             facecolor="white", edgecolor=C_PURPLE,
                             linewidth=1.4))
for px, py in [(-0.07, 0.07), (0.07, -0.07), (0, 0)]:
    ax.add_patch(Circle((dx + px, dy + py), 0.025, facecolor=C_PURPLE,
                         edgecolor="none"))
ax.text(dx + 0.30, dy, "MCMC", fontsize=7.5, va="center",
        color="#5A3E8E", fontweight="bold")

# labels for distributions
ax.text(cx - 0.45, cy + 0.12, "null", fontsize=7, color="#666",
        ha="center", style="italic")
ax.text(cx + 0.40, cy + 0.12, "break", fontsize=7.5, color="#5A3E8E",
        ha="center", fontweight="bold", style="italic")

# ============================================================
# Step 5: CUS matrix → mini heatmap with rounded corners
# ============================================================
cx, cy = step_centers_x[4], STEP_Y
np.random.seed(7)
hm = np.random.gamma(0.6, 0.5, (12, 18))
hm[2:5, 4:9] += 1.4
hm[7:10, 12:16] += 1.0

# mask outside rounded corners using clip path
from matplotlib.patches import FancyBboxPatch as FBB
box_w, box_h = 2.0, 1.15
box_x, box_y = cx - box_w/2, cy - box_h/2
# background card
ax.add_patch(FBB((box_x, box_y), box_w, box_h,
                  boxstyle="round,pad=0.0,rounding_size=0.10",
                  facecolor="white", edgecolor=C_PINK, linewidth=1.4))

# heatmap inside via imshow constrained to box
hm_img = ax.imshow(hm, aspect="auto", cmap="RdBu_r", vmin=0, vmax=2.5,
                    extent=[box_x + 0.06, box_x + box_w - 0.06,
                            box_y + 0.10, box_y + box_h - 0.12],
                    zorder=2)
# axis labels around heatmap
ax.text(cx, box_y - 0.05, "cells →", fontsize=7.5, ha="center",
        color="#444", style="italic")
ax.text(box_x - 0.05, cy, "breaks", fontsize=7.5, ha="center",
        rotation=90, color="#444", style="italic")

# ============================================================
# Arrows between steps  (curved BioRender-style)
# ============================================================
for i in range(4):
    x_start = step_centers_x[i] + STEP_W/2 - 0.04
    x_end   = step_centers_x[i+1] - STEP_W/2 + 0.04
    arrow = FancyArrowPatch(
        (x_start, STEP_BG_Y + STEP_H/2),
        (x_end,   STEP_BG_Y + STEP_H/2),
        arrowstyle="-|>,head_length=8,head_width=6",
        connectionstyle="arc3,rad=0",
        color="#666", linewidth=2.0, mutation_scale=1.0)
    ax.add_patch(arrow)

# ============================================================
# Bottom row: Applications header + 4 cards  (y ~ 0.4 — 3.3)
# ============================================================
ax.text(0.45, 3.50, "Each break maps to a chromosome region — enabling:",
        fontsize=11, fontweight="bold", color=INK)

app_y      = 0.55
app_h      = 2.65
app_w      = 3.10
app_x      = [0.45, 3.80, 7.15, 10.50]
app_colors = [C_BLUE, C_CORAL, C_GREEN, C_PURPLE]
app_titles = ["Patient-level CV",
              "CNV anchoring",
              "Cross-cohort",
              "Bulk RNA-seq transfer"]
app_metric = ["AUC 0.97",
              "OR = 9.0",
              "AUC 0.85",
              "HR = 0.56"]
app_sub    = ["5-fold patient CV\n95% CI [0.96, 0.98]",
              "monosomy 7 → chr 7\np = 1.6 × 10⁻³¹",
              "Naldini → Lasry\nn = 18,086 cells",
              "BeatAML chr7 sig\nn = 593,  p = 3.4 × 10⁻⁵"]

# ---- cards ----
for x, col, t, m, s in zip(app_x, app_colors, app_titles, app_metric, app_sub):
    card = FancyBboxPatch(
        (x, app_y), app_w, app_h,
        boxstyle="round,pad=0.05,rounding_size=0.22",
        facecolor=tint(col, 0.82), edgecolor=col, linewidth=1.6)
    card.set_path_effects([shadow])
    ax.add_patch(card)
    # color band at top
    band = FancyBboxPatch(
        (x, app_y + app_h - 0.45), app_w, 0.45,
        boxstyle="round,pad=0,rounding_size=0.18",
        facecolor=col, edgecolor="none")
    ax.add_patch(band)
    # title on band
    ax.text(x + app_w/2, app_y + app_h - 0.225, t, ha="center", va="center",
            fontsize=11, fontweight="bold", color="white")
    # big metric (use INK for high contrast on light tinted bg)
    ax.text(x + app_w/2, app_y + app_h - 1.10, m, ha="center", va="center",
            fontsize=20, fontweight="bold", color=INK)
    # sub
    ax.text(x + app_w/2, app_y + 0.42, s, ha="center", va="center",
            fontsize=9, color="#333", linespacing=1.45)

# ---- icons inside cards (above subtitle, below metric) ----
def card_center(ix):
    return app_x[ix] + app_w/2, app_y + 0.95

# (a) Patient-CV — ROC curve icon
xc, yc = card_center(0)
xx = np.linspace(0, 0.7, 50)
yy = 1 - (1 - xx/0.7)**4
ax.plot(xc - 0.35 + xx, yc - 0.35 + yy*0.55, color=C_BLUE, linewidth=2.4,
         solid_capstyle="round")
ax.plot([xc - 0.35, xc + 0.35], [yc - 0.35, yc + 0.20],
         color="#999", linewidth=0.8, linestyle="--")
# axes
ax.plot([xc - 0.35, xc + 0.35], [yc - 0.35, yc - 0.35],
         color="#666", linewidth=0.8)
ax.plot([xc - 0.35, xc - 0.35], [yc - 0.35, yc + 0.20],
         color="#666", linewidth=0.8)

# (b) CNV anchoring — chromosome with red highlighted region
xc, yc = card_center(1)
ax.add_patch(FancyBboxPatch((xc - 0.55, yc - 0.10), 0.50, 0.20,
                             boxstyle="round,pad=0,rounding_size=0.09",
                             facecolor="#DDDDDD", edgecolor="#999",
                             linewidth=1.0))
ax.add_patch(Circle((xc - 0.05, yc), 0.08, facecolor="white",
                     edgecolor="#999", linewidth=1.0, zorder=4))
ax.add_patch(FancyBboxPatch((xc + 0.05, yc - 0.10), 0.55, 0.20,
                             boxstyle="round,pad=0,rounding_size=0.09",
                             facecolor=C_RED, edgecolor="#A4192C",
                             linewidth=1.0))
ax.text(xc + 0.32, yc + 0.25, "chr 7", fontsize=8, ha="center",
        color="#A4192C", fontweight="bold")

# (c) Cross-cohort — two cohorts with arrow (no labels — subtitle has them)
xc, yc = card_center(2)
# left cohort (Naldini) — clustered tight
for off in [(-0.55, 0.06), (-0.51, -0.08), (-0.43, 0.08), (-0.39, -0.04), (-0.47, 0.0)]:
    ax.add_patch(Circle((xc + off[0], yc + off[1]), 0.055,
                         facecolor=C_GREEN, edgecolor="#5FA974", linewidth=0.8))
# right cohort (Lasry) — clustered tight
for off in [(0.37, 0.06), (0.41, -0.08), (0.50, 0.04), (0.53, -0.04),
            (0.45, -0.10), (0.55, 0.10)]:
    ax.add_patch(Circle((xc + off[0], yc + off[1]), 0.055,
                         facecolor=C_BLUE, edgecolor="#446F9D", linewidth=0.8))
# arrow shaft (thin line) + manual triangle head
ax.plot([xc - 0.22, xc + 0.20], [yc, yc], color="#666", linewidth=1.6,
        solid_capstyle="round", zorder=3)
from matplotlib.patches import Polygon
head = Polygon([[xc + 0.30, yc],
                [xc + 0.20, yc + 0.06],
                [xc + 0.20, yc - 0.06]],
               closed=True, facecolor="#666", edgecolor="none", zorder=3)
ax.add_patch(head)

# (d) Bulk RNA-seq transfer — KM curves
xc, yc = card_center(3)
xx = np.linspace(0, 1, 50)
y1 = np.exp(-xx * 1.2)
y2 = np.exp(-xx * 2.5)
ax.plot(xc - 0.35 + xx*0.70, yc - 0.30 + y1*0.55,
         color=C_NAVY, linewidth=2.2, solid_capstyle="round")
ax.plot(xc - 0.35 + xx*0.70, yc - 0.30 + y2*0.55,
         color=C_CORAL, linewidth=2.2, solid_capstyle="round")
# axes
ax.plot([xc - 0.35, xc + 0.35], [yc - 0.30, yc - 0.30],
         color="#666", linewidth=0.8)
ax.plot([xc - 0.35, xc - 0.35], [yc - 0.30, yc + 0.30],
         color="#666", linewidth=0.8)
ax.text(xc + 0.40, yc + 0.18, "low", fontsize=6.5, color=C_NAVY,
        fontweight="bold")
ax.text(xc + 0.40, yc - 0.08, "high", fontsize=6.5, color=C_CORAL,
        fontweight="bold")

# ============================================================
# Connecting flow:  CUS matrix (step 5) → horizontal bus → 4 app cards
# ============================================================
cx_step5 = step_centers_x[4]
bus_y = 3.55
BUS_COL = "#9aa3ad"
BUS_LW  = 1.8

# vertical drop from step 5 box bottom to bus
ax.plot([cx_step5, cx_step5], [STEP_BG_Y - 0.05, bus_y],
        color=BUS_COL, linewidth=BUS_LW, solid_capstyle="round", zorder=1)

# horizontal bus across all four card centers (and step5)
card_centers_x = [x + app_w/2 for x in app_x]
bus_left  = min(min(card_centers_x), cx_step5)
bus_right = max(max(card_centers_x), cx_step5)
ax.plot([bus_left, bus_right], [bus_y, bus_y],
        color=BUS_COL, linewidth=BUS_LW, solid_capstyle="round", zorder=1)

# vertical drops to each card top
for cx_app in card_centers_x:
    ax.plot([cx_app, cx_app], [bus_y, app_y + app_h + 0.02],
            color=BUS_COL, linewidth=BUS_LW, solid_capstyle="round", zorder=1)
    # tiny round terminal at card top
    ax.add_patch(Circle((cx_app, app_y + app_h + 0.02), 0.06,
                         facecolor=BUS_COL, edgecolor="none", zorder=2))

# dot at the join point step5 ↓ bus
ax.add_patch(Circle((cx_step5, bus_y), 0.07, facecolor=BUS_COL,
                     edgecolor="none", zorder=4))

# ============================================================
# Save
# ============================================================
plt.savefig(os.path.join(OUT, "Fig1A_schematic.pdf"),
            bbox_inches="tight", dpi=300, facecolor="white")
plt.savefig(os.path.join(OUT, "Fig1A_schematic.png"),
            bbox_inches="tight", dpi=300, facecolor="white")
plt.close()
print(f"[saved] {OUT}/Fig1A_schematic.pdf")
