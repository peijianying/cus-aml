#!/usr/bin/env python
# 41b: 同样 chr-anchored signature, 但用 z-score (per-gene 标化) + GSVA 风格 score
# 也加 trisomy8 / del11q 的 karyotype 解析做 sanity check
import os, re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

OUT = "/home/shpc_100809/paper/imeta/result/beataml_chranchored"
FIG = os.path.join(OUT, "figures")

# Load same data
cons = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/consensus/consensus_5of5.csv", index_col=0)
chr_map = pd.read_csv("/home/shpc_100809/paper/imeta/result/naldini/benchmark/breaks_chr_map.csv").set_index("break_id")
cons["genes_in_window"] = chr_map.loc[cons.index, "genes_in_window"]
def chrom_genes(c):
    sub = cons[cons["chromosome"]==c]
    g = set()
    for gw in sub["genes_in_window"]: g.update(gw.split(","))
    return sorted({x for x in g if not x.startswith(("RP","AC","AP","CTC","CTD","RNA")) and "-" not in x and "." not in x})
sigs = {f"chr{c}": chrom_genes(c) for c in [7,8,11,17]}

rpkm = pd.read_csv("/home/shpc_100809/paper/imeta/data/beataml/data_mrna_seq_rpkm.txt",
                   sep="\t", index_col=0)
if "Entrez_Gene_Id" in rpkm.columns:
    rpkm = rpkm.drop(columns=["Entrez_Gene_Id"])
rpkm = rpkm[~rpkm.index.duplicated(keep="first")].fillna(0)
log_rpkm = np.log2(rpkm + 1)
# z-score per gene
mu = log_rpkm.mean(axis=1)
sd = log_rpkm.std(axis=1).replace(0, 1)
z = log_rpkm.sub(mu, axis=0).div(sd, axis=0)

scores_z = {}
for k, g in sigs.items():
    inter = [x for x in g if x in z.index]
    if len(inter) < 5: continue
    scores_z[k] = z.loc[inter].mean(axis=0)
    print(f"  {k}: {len(inter)} genes, z-score median={scores_z[k].median():.2f}")

# Also: GSVA-style ssGSEA (rank-based) per sample
print("\n[ssGSEA-style] rank-sum per signature")
ranks = log_rpkm.rank(axis=0)  # rank per sample
n_genes = len(log_rpkm)
scores_rank = {}
for k, g in sigs.items():
    inter = [x for x in g if x in ranks.index]
    if len(inter) < 5: continue
    # mean rank — high if signature genes are highly expressed
    scores_rank[k] = ranks.loc[inter].mean(axis=0) / n_genes  # normalize 0-1
    print(f"  {k}: ssGSEA-style score median={scores_rank[k].median():.3f}")

# Load clinical
sam = pd.read_csv("/home/shpc_100809/paper/imeta/data/beataml/data_clinical_sample.txt",
                  sep="\t", comment="#", header=0)
sam.columns = sam.columns.str.strip()
sam = sam.rename(columns={"PATIENT_ID":"patient_id","SAMPLE_ID":"sample_id",
                          "KARYOTYPE":"Karyotype","AGE_AT_DIAGNOSIS":"Age",
                          "OTHER_CYTOGENETICS":"Other_Cyto"})

pat = pd.read_csv("/home/shpc_100809/paper/imeta/data/beataml/data_clinical_patient.txt",
                  sep="\t", comment="#", header=0)
pat.columns = pat.columns.str.strip()
pat = pat.rename(columns={"PATIENT_ID":"patient_id","OS_STATUS":"OS_status",
                          "OS_MONTHS":"OS_months"})
pat["event"] = pat["OS_status"].astype(str).str.contains("DECEASED").astype(int)
pat["OS_months"] = pd.to_numeric(pat["OS_months"], errors="coerce")

# Cytogenetics flags
def flag(k_str, pats):
    if pd.isna(k_str): return None
    s = str(k_str).lower()
    for p in pats:
        if p.lower() in s: return True
    if any(x in s for x in ["46,xx","46,xy"]): return False
    return None

sam["minus7"]   = sam["Karyotype"].apply(lambda k: flag(k, ["-7", "monosomy 7", "-7,"]))
sam["plus8"]    = sam["Karyotype"].apply(lambda k: flag(k, ["+8", "trisomy 8"]))
sam["chr11_anom"] = sam["Karyotype"].apply(lambda k: flag(k, ["11q", "del(11", "-11"]))
sam["complex_karyo"] = sam["Karyotype"].apply(
    lambda k: True if (pd.notna(k) and "complex" in str(k).lower()) else None)

print("\n[karyotype counts]")
for c in ["minus7","plus8","chr11_anom","complex_karyo"]:
    print(f"  {c}: pos={(sam[c]==True).sum()} neg={(sam[c]==False).sum()} na={sam[c].isna().sum()}")

# Merge: scores by sample_id
df = sam.copy()
for k, s in scores_z.items():
    df[f"{k}_z"] = df["sample_id"].map(s)
for k, s in scores_rank.items():
    df[f"{k}_rk"] = df["sample_id"].map(s)
df = df.merge(pat[["patient_id","OS_months","event"]], on="patient_id", how="left")

# === Karyotype sanity ===
print("\n=== Sanity: scores by karyotype ===")
for cnv_col, sig in [("minus7","chr7"),("plus8","chr8"),("chr11_anom","chr11")]:
    for variant in ["_z", "_rk"]:
        col = sig+variant
        if col not in df.columns: continue
        sub = df[df[col].notna() & df[cnv_col].notna()]
        pos = sub.loc[sub[cnv_col]==True, col]
        neg = sub.loc[sub[cnv_col]==False, col]
        if len(pos)<3 or len(neg)<3: continue
        # for monosomy7 / 11q-del expect pos < neg; for trisomy8 expect pos > neg
        alt = "less" if cnv_col in ("minus7","chr11_anom") else "greater"
        u, p = mannwhitneyu(pos, neg, alternative=alt)
        sign = "<" if alt=="less" else ">"
        print(f"  {cnv_col} (n+={len(pos)}, n-={len(neg)}) {col} expect pos {sign} neg, "
              f"medians {pos.median():.3f} vs {neg.median():.3f}, p={p:.3e}")

# Save
df.to_csv(os.path.join(OUT, "beataml_chranchored_scores_v2.csv"), index=False)

# === KM/Cox using z-score ===
print("\n=== KM by chr7_z (median) ===")
df_os = df.dropna(subset=["chr7_z","OS_months","event"]).drop_duplicates("patient_id", keep="first")
print(f"  patient-level n={len(df_os)}")
med = df_os["chr7_z"].median()
df_os["group"] = np.where(df_os["chr7_z"] >= med, "chr7-high","chr7-low")
g_lo = df_os[df_os["group"]=="chr7-low"]
g_hi = df_os[df_os["group"]=="chr7-high"]
lr = logrank_test(g_lo["OS_months"], g_hi["OS_months"], g_lo["event"], g_hi["event"])
print(f"  log-rank p={lr.p_value:.4f}")

fig, ax = plt.subplots(figsize=(5.5,4.5), dpi=150)
kmf = KaplanMeierFitter()
for grp, color in [("chr7-low","#D7263D"),("chr7-high","#3D5A80")]:
    sub = df_os[df_os["group"]==grp]
    kmf.fit(sub["OS_months"], sub["event"], label=f"{grp} n={len(sub)}")
    kmf.plot_survival_function(ax=ax, color=color)
ax.set_title(f"BeatAML chr7-anchored z-score (median split)\nlog-rank p={lr.p_value:.3f}")
ax.set_xlabel("Months"); ax.set_ylabel("OS")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "km_chr7_z.pdf"))
plt.savefig(os.path.join(FIG, "km_chr7_z.png"), dpi=200)
plt.close()

print(f"\n[done] {OUT}/")
