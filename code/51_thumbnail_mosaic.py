#!/usr/bin/env python
# 51_thumbnail_mosaic.py — assemble all 9 figures into a single preview PDF/PNG
# Reads the existing rendered .png files and lays them out with titles + captions.
import os
from PIL import Image, ImageDraw, ImageFont

OUT  = "/home/shpc_100809/paper/imeta/result/figures_main"

# Ordered list of (filename_stem, label, one-line caption)
FIGS = [
    ("Fig1A_schematic",   "Fig 1A",  "CUS pipeline schematic (BioRender style)"),
    ("Fig2AB",            "Fig 2A,B","Subgroup AUC + CNV chromosome orthogonal forest"),
    ("Fig2C_umap",        "Fig 2C",  "UMAP of Naldini Diagnosis cohort (4-panel)"),
    ("Fig3_LOPO",         "Fig 3",   "LOPO D0 relapse re-evaluation (4-panel, honest report)"),
    ("Fig4_survival",     "Fig 4",   "Naldini DFS: KM + Cox forests + swimmer (4-panel)"),
    ("Fig5_external",     "Fig 5",   "Lasry external + BeatAML chr-anchored bulk (4-panel)"),
    ("SuppS1_robustness", "Supp S1", "Doublet / depth / batch robustness (4-panel)"),
    ("SuppS2_winsize",    "Supp S2", "CUS window-size ablation"),
    ("SuppS3_benchmark",  "Supp S3", "vs Geneformer / PCA / HVG (AUC + runtime)"),
]

CELL_W = 1400          # px per cell (image area, before padding)
PAD    = 30            # padding around each cell
TITLE_H = 56           # space for title bar
CAPTION_H = 48         # space for caption text
COLS = 3               # 3-column mosaic
BG = (250, 250, 252)   # near-white card background
INK = (43, 43, 43)

# Try to load DejaVu Sans Bold (matplotlib default font)
def get_font(size, bold=False):
    paths_b = ["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
               "/home/shpc_100809/miniconda3/envs/scvelo/fonts/DejaVuSans-Bold.ttf"]
    paths_r = ["/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
               "/home/shpc_100809/miniconda3/envs/scvelo/fonts/DejaVuSans.ttf"]
    for p in (paths_b if bold else paths_r):
        if os.path.exists(p):
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()

font_title  = get_font(36, bold=True)
font_caption= get_font(22, bold=False)
font_super  = get_font(56, bold=True)
font_subhead= get_font(28, bold=False)

# Open all PNGs, compute scaled height per cell
imgs = []
for stem, lbl, cap in FIGS:
    p = os.path.join(OUT, f"{stem}.png")
    im = Image.open(p).convert("RGB")
    aspect = im.height / im.width
    scaled_h = int(CELL_W * aspect)
    imgs.append({"img": im, "label": lbl, "caption": cap, "h": scaled_h})

# Compute row heights = max content height per row of 3
n_rows = (len(imgs) + COLS - 1) // COLS
row_heights = []
for r in range(n_rows):
    cells = imgs[r*COLS : (r+1)*COLS]
    row_h = max(c["h"] for c in cells)
    row_heights.append(row_h)

# Page geometry
HEADER_H = 140
FOOTER_H = 60
canvas_w = COLS * (CELL_W + 2*PAD)
cell_total_h = lambda rh: TITLE_H + rh + CAPTION_H + 2*PAD
canvas_h = HEADER_H + sum(cell_total_h(rh) for rh in row_heights) + FOOTER_H

# Render
canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))
draw = ImageDraw.Draw(canvas)

# Header
draw.rectangle([0, 0, canvas_w, HEADER_H], fill=(245, 247, 250))
title_str = "CUS pediatric/adult AML — main + supplementary figures preview"
sub_str = "9 figures · all vector PDF · Type1 fonts · DejaVu Sans · pdf.fonttype=42"
tw = draw.textlength(title_str, font=font_super)
draw.text(((canvas_w - tw)//2, 22), title_str, fill=INK, font=font_super)
sw = draw.textlength(sub_str, font=font_subhead)
draw.text(((canvas_w - sw)//2, 92), sub_str, fill=(85, 85, 85), font=font_subhead)

# Cells
y_cursor = HEADER_H
for r, rh in enumerate(row_heights):
    for c in range(COLS):
        idx = r*COLS + c
        if idx >= len(imgs):
            break
        cell = imgs[idx]
        x = c * (CELL_W + 2*PAD) + PAD
        y = y_cursor + PAD
        # cell card background
        card_h = TITLE_H + rh + CAPTION_H
        draw.rounded_rectangle([x-6, y-6, x+CELL_W+6, y+card_h+6],
                                radius=12, fill=BG, outline=(200, 205, 215),
                                width=2)
        # title bar
        draw.text((x, y+8), cell["label"], fill=(215, 38, 61),
                  font=font_title)
        # image scaled to (CELL_W, h)
        scaled = cell["img"].resize((CELL_W, cell["h"]), Image.LANCZOS)
        # vertical-center within rh
        y_img = y + TITLE_H + (rh - cell["h"]) // 2
        canvas.paste(scaled, (x, y_img))
        # caption
        cap_y = y + TITLE_H + rh + 8
        draw.text((x, cap_y), cell["caption"], fill=(60, 60, 60),
                  font=font_caption)
    y_cursor += cell_total_h(rh)

# Footer
draw.text((PAD, canvas_h - 40),
          "Generated: code/51_thumbnail_mosaic.py  ·  Source PDFs: result/figures_main/",
          fill=(120, 120, 120), font=font_caption)

# Save large preview PNG
out_png = os.path.join(OUT, "Mosaic_preview.png")
canvas.save(out_png, optimize=True)
print(f"[saved] {out_png}  ({canvas_w}x{canvas_h} px,"
      f" {os.path.getsize(out_png)/1024/1024:.1f} MB)")

# Also save a smaller half-resolution PNG for fast preview
small = canvas.resize((canvas_w//2, canvas_h//2), Image.LANCZOS)
out_small = os.path.join(OUT, "Mosaic_preview_small.png")
small.save(out_small, optimize=True)
print(f"[saved] {out_small}  ({canvas_w//2}x{canvas_h//2} px,"
      f" {os.path.getsize(out_small)/1024/1024:.1f} MB)")

# Save as PDF too (single big page)
out_pdf = os.path.join(OUT, "Mosaic_preview.pdf")
canvas.convert("RGB").save(out_pdf, "PDF", resolution=150.0)
print(f"[saved] {out_pdf}  ({os.path.getsize(out_pdf)/1024/1024:.1f} MB)")
