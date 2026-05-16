#!/usr/bin/env python
# ============================================================
# 35_consensus_breaks.py
# 跨 5 fold 重做 CUS top-300 selection 记录每 fold top-300 break id；
# 输出：consensus (5/5)、frequent (≥3/5)、染色体分布、与 E3 CNV breaks 重叠
# ============================================================
import os, json
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
CONSDIR = "/home/shpc_100809/paper/imeta/result/naldini/consensus"
os.makedirs(CONSDIR, exist_ok=True)

# ----- load
cus = np.load(os.path.join(OUTDIR, "cus_dx_for_python.npy"))  # cells x breaks (8309 x 3356)
breaks = pd.read_csv(os.path.join(OUTDIR, "cus_dx_breaks.csv"))["break_id"].tolist()
cells  = pd.read_csv(os.path.join(OUTDIR, "cus_dx_cells.csv"))["full_cell"].tolist()
meta   = pd.read_csv(os.path.join(OUTDIR, "naldini_dx_meta.csv"))
meta   = meta.set_index("full_cell").loc[cells].reset_index()
y      = (meta["Malignant"] == "Malignant").astype(int).values
groups = meta["Patient_ID"].values
chr_map = pd.read_csv(os.path.join(OUTDIR, "breaks_chr_map.csv"))
chr_map = chr_map.set_index("break_id")
print(f"[in] CUS {cus.shape}, breaks {len(breaks)}, cells {len(cells)}, "
      f"patients {meta['Patient_ID'].nunique()}")

# ----- 5-fold patient-CV, replicate E12 ordering
folds = list(GroupKFold(n_splits=5).split(np.zeros(len(y)), y, groups))

K_TOP = 300
fold_tops = []
fold_tscores = []
for fi, (tr, te) in enumerate(folds):
    Xtr = cus[tr]; ytr = y[tr]
    pos = ytr == 1; neg = ytr == 0
    m1 = Xtr[pos].mean(0); m0 = Xtr[neg].mean(0)
    v1 = Xtr[pos].var(0) + 1e-12; v0 = Xtr[neg].var(0) + 1e-12
    n1 = pos.sum(); n0 = neg.sum()
    t = (m1 - m0) / np.sqrt(v1/n1 + v0/n0)
    abs_t = np.abs(t)
    top = np.argsort(-abs_t)[:K_TOP]
    fold_tops.append(set(breaks[i] for i in top))
    fold_tscores.append(pd.DataFrame({
        "break_id": [breaks[i] for i in top],
        "abs_t": abs_t[top], "t": t[top]
    }))
    print(f"  fold {fi}: |t| median over top-300 = {np.median(abs_t[top]):.2f}")

# ----- consensus matrix: break × fold (0/1)
all_top = sorted(set().union(*fold_tops))
print(f"[union] breaks appearing in any fold top-300: {len(all_top)}")
mat = pd.DataFrame(
    {f"fold{i}": [1 if b in fold_tops[i] else 0 for b in all_top]
     for i in range(5)},
    index=all_top
)
mat["n_folds"] = mat.sum(axis=1)
mat["chromosome"] = chr_map.reindex(all_top)["chromosome"].values
mat["start_gene"] = chr_map.reindex(all_top)["start_gene"].values

# 5/5 consensus
cons5 = mat[mat["n_folds"] == 5].copy()
cons5 = cons5.sort_values("chromosome")
cons5.to_csv(os.path.join(CONSDIR, "consensus_5of5.csv"))
print(f"[5/5] {len(cons5)} consensus breaks across all 5 folds")
print(f"  chrom: " + ", ".join(f"{c}:{n}" for c, n in
      cons5["chromosome"].value_counts().sort_index().items()))

# ≥3/5
freq = mat[mat["n_folds"] >= 3].copy()
freq.to_csv(os.path.join(CONSDIR, "frequent_3of5.csv"))
print(f"[≥3/5] {len(freq)} frequent breaks")

# full matrix
mat.to_csv(os.path.join(CONSDIR, "fold_break_matrix.csv"))

# ----- 染色体分布对比（consensus vs background）
bg = chr_map.iloc[:3356]["chromosome"]
bg_counts = bg.value_counts().sort_index()
cons5_counts = cons5["chromosome"].value_counts().sort_index().reindex(
    bg_counts.index, fill_value=0)
chr_table = pd.DataFrame({
    "background_n_breaks": bg_counts,
    "background_pct": bg_counts / bg_counts.sum() * 100,
    "consensus5_n_breaks": cons5_counts,
    "consensus5_pct": cons5_counts / max(cons5_counts.sum(), 1) * 100,
})
chr_table["enrichment_ratio"] = (chr_table["consensus5_pct"] /
                                  chr_table["background_pct"].replace(0, np.nan))

# hypergeometric test per chromosome
from scipy.stats import hypergeom
N_bg = bg_counts.sum()
n_top = cons5_counts.sum()
rows = []
for c, n_t in cons5_counts.items():
    K_bg = int(bg_counts[c])
    # P(X >= n_t)
    if n_top > 0 and n_t > 0:
        p = hypergeom.sf(n_t - 1, N_bg, K_bg, n_top)
    else:
        p = 1.0
    rows.append(dict(chromosome=c, k_observed=int(n_t), k_expected=K_bg * n_top / N_bg,
                     OR=(n_t / n_top) / (K_bg / N_bg) if (n_top>0 and K_bg>0) else np.nan,
                     hypergeo_p=float(p)))
chr_enrich = pd.DataFrame(rows).sort_values("hypergeo_p")
chr_enrich.to_csv(os.path.join(CONSDIR, "consensus_chrom_enrichment.csv"), index=False)
print("\n=== Top 8 chromosomes by enrichment ===")
print(chr_enrich.head(8).to_string(index=False))

# ----- 与 E3 CNV top breaks 重叠
e3 = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/cnv_top_breaks.csv")
overlap_rows = []
for cnv in e3["CNV"].unique():
    e3_set = set(e3[e3["CNV"] == cnv]["feat"])
    n_e3 = len(e3_set)
    inter = e3_set & set(cons5.index)
    overlap_rows.append(dict(
        CNV=cnv,
        n_e3_top=n_e3,
        n_consensus5=len(cons5),
        n_overlap=len(inter),
        overlap_pct=len(inter) / n_e3 * 100 if n_e3 else 0
    ))
df_ov = pd.DataFrame(overlap_rows)
df_ov.to_csv(os.path.join(CONSDIR, "overlap_with_E3_CNV.csv"), index=False)
print("\n=== Overlap consensus(5/5) with E3 CNV top-30 ===")
print(df_ov.to_string(index=False))

print(f"\n[done] -> {CONSDIR}/")
