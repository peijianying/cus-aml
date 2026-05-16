#!/usr/bin/env python
# ============================================================
# 41_chr_anchored_signature_beataml.py
# CNV-anchored bulk signature on BeatAML (E15a)
#
# Hypothesis: BeatAML monosomy7 patients should have lower chr7 expression;
# our chr7 consensus breaks gene signature should stratify them.
# Stronger test: in cytogenetically heterogeneous BeatAML, does the chr7
# signature correlate with karyotype-confirmed monosomy7?
# Then test if chr7-low signature predicts worse OS.
# ============================================================
import os, re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

OUT = "/home/shpc_100809/paper/imeta/result/beataml_chranchored"
FIG = os.path.join(OUT, "figures")
os.makedirs(FIG, exist_ok=True)

# ===========================================================
# 1. Load consensus breaks → per-chromosome gene lists
# ===========================================================
cons = pd.read_csv(
    "/home/shpc_100809/paper/imeta/result/naldini/consensus/consensus_5of5.csv",
    index_col=0)
chr_map = pd.read_csv(
    "/home/shpc_100809/paper/imeta/result/naldini/benchmark/breaks_chr_map.csv"
).set_index("break_id")
cons["genes_in_window"] = chr_map.loc[cons.index, "genes_in_window"]

def chrom_genes(chr_id):
    sub = cons[cons["chromosome"] == chr_id]
    g = set()
    for gw in sub["genes_in_window"]:
        g.update(gw.split(","))
    # filter pseudogenes / non-standard symbols
    g = {x for x in g if not x.startswith(("RP","AC","AP","CTC","CTD","RNA"))
         and "-" not in x and "." not in x}
    return sorted(g)

sigs = {f"chr{c}": chrom_genes(c) for c in [7, 11, 8, 17]}
for k, v in sigs.items():
    print(f"  {k}: {len(v)} genes  e.g. {v[:5]}")

# ===========================================================
# 2. Load BeatAML RPKM + clinical
# ===========================================================
print("\n[load] BeatAML RPKM (large file ~22k genes x ~700 samples)")
rpkm = pd.read_csv("/home/shpc_100809/paper/imeta/data/beataml/data_mrna_seq_rpkm.txt",
                   sep="\t", index_col=0)
# col 1 is Hugo_Symbol, col 2 is Entrez_Gene_Id
print(f"  cols: {rpkm.columns[:5].tolist()}, rows={len(rpkm)}")
# 第一列实际是 Hugo Symbol；index 已是它
# 过滤后面的 Entrez_Gene_Id 列
if "Entrez_Gene_Id" in rpkm.columns:
    rpkm = rpkm.drop(columns=["Entrez_Gene_Id"])
sample_cols = [c for c in rpkm.columns if c.startswith("aml_ohsu") or re.match(r".*_\d+$", c)]
if not sample_cols:
    sample_cols = list(rpkm.columns)
rpkm = rpkm[sample_cols]
rpkm = rpkm[~rpkm.index.duplicated(keep="first")]
print(f"  RPKM matrix: {rpkm.shape} (genes x samples)")
print(f"  sample cols head: {sample_cols[:3]}")

# ===========================================================
# 3. Compute chr-anchored signatures (mean log2 RPKM)
# ===========================================================
print("\n[score] mean log2(RPKM+1) per signature per sample")
log_rpkm = np.log2(rpkm.fillna(0) + 1)
scores = {}
for k, gset in sigs.items():
    overlap = [g for g in gset if g in log_rpkm.index]
    if len(overlap) < 5:
        print(f"  {k}: only {len(overlap)} genes in BeatAML, skip")
        continue
    s = log_rpkm.loc[overlap].mean(axis=0)
    scores[k] = s
    print(f"  {k}: {len(overlap)}/{len(gset)} genes mapped, "
          f"score median={s.median():.2f}")

# ===========================================================
# 4. BeatAML clinical / cytogenetics
# ===========================================================
print("\n[load] BeatAML sample clinical")
sam = pd.read_csv("/home/shpc_100809/paper/imeta/data/beataml/data_clinical_sample.txt",
                  sep="\t", comment="#", header=0)
print(f"  cols: {sam.columns[:8].tolist()}")
sam.columns = sam.columns.str.strip()
# 兼容 cBioPortal upper 化的列名
col_map = {
    "PATIENT_ID":"patient_id", "SAMPLE_ID":"sample_id",
    "ELN2017":"ELN2017", "KARYOTYPE":"Karyotype",
    "OTHER_CYTOGENETICS":"Other Cytogenetics",
    "AGE_AT_DIAGNOSIS":"Age at Diagnosis",
    "DIAGNOSIS_MDS_MPN":"Diagnosis MDS, MPN",
    "SPECIMEN_TYPE":"Specimen Type",
}
sam = sam.rename(columns=col_map)
sam_sub = sam[[c for c in col_map.values() if c in sam.columns]].copy()
print(f"  samples: {len(sam_sub)}, kept cols: {list(sam_sub.columns)}")

# Patient-level OS
print("[load] BeatAML patient OS")
pat = pd.read_csv("/home/shpc_100809/paper/imeta/data/beataml/data_clinical_patient.txt",
                  sep="\t", comment="#", header=0)
pat.columns = pat.columns.str.strip()
pat_map = {
    "PATIENT_ID":"patient_id",
    "OS_STATUS":"OS_status",
    "OS_MONTHS":"OS_months",
}
pat = pat.rename(columns=pat_map)
pat["event"] = pat["OS_status"].astype(str).str.contains("DECEASED").astype(int)
pat["OS_months"] = pd.to_numeric(pat["OS_months"], errors="coerce")
print(f"  patients: {len(pat)}, deaths: {pat['event'].sum()}, "
      f"OS NA: {pat['OS_months'].isna().sum()}")

# ===========================================================
# 5. Karyotype parsing — flag monosomy7
# ===========================================================
def is_minus7(k):
    if pd.isna(k): return None
    s = str(k).lower()
    if any(p in s for p in ["-7", "monosomy 7", "monosomy7"]):
        return True
    if any(p in s for p in ["46,xx", "46,xy"]) and "-7" not in s:
        return False
    return None

sam_sub["minus7"] = sam_sub["Karyotype"].apply(is_minus7)
print(f"\n[karyotype] -7 flag: pos={sum(sam_sub['minus7']==True)}, "
      f"neg={sum(sam_sub['minus7']==False)}, na={sam_sub['minus7'].isna().sum()}")

# 整合 score → sample
df = sam_sub.copy()
for k, s in scores.items():
    df[k] = df["sample_id"].map(s)
df = df.merge(pat[["patient_id","OS_months","event"]], on="patient_id", how="left")
print(f"\n[merged] {len(df)} samples; with chr7 score {df['chr7'].notna().sum()}, "
      f"with OS {df['OS_months'].notna().sum()}")

# ===========================================================
# 6. CHECK 1: chr7 signature 在 monosomy7 vs others 上是否更低
# ===========================================================
print("\n=== Check 1: chr7 sig in monosomy7 vs non-monosomy7 ===")
for k in ["chr7","chr11","chr8","chr17"]:
    sub = df[df[k].notna() & df["minus7"].notna()]
    pos = sub.loc[sub["minus7"]==True, k]
    neg = sub.loc[sub["minus7"]==False, k]
    if len(pos)<3 or len(neg)<3:
        print(f"  {k}: too few"); continue
    u, p = mannwhitneyu(pos, neg, alternative="less")  # expect minus7 < others on chr7
    print(f"  {k}: monosomy7 (n={len(pos)}) median {pos.median():.2f} vs "
          f"others (n={len(neg)}) median {neg.median():.2f}  "
          f"Mann-W (less) p={p:.3e}")

# Save table
df.to_csv(os.path.join(OUT, "beataml_chranchored_scores.csv"), index=False)

# ===========================================================
# 7. CHECK 2: KM of chr7 score (low vs high) — 仅成人 AML
# ===========================================================
print("\n=== Check 2: KM by chr7 sig (median split) ===")
df_os = df.dropna(subset=["chr7","OS_months","event"]).copy()
df_os = df_os.drop_duplicates("patient_id", keep="first")  # 每患者一行
print(f"  patient-level n={len(df_os)} for KM")

med = df_os["chr7"].median()
df_os["group"] = np.where(df_os["chr7"] >= med, "chr7-high", "chr7-low")
print(df_os.groupby("group").agg(n=("chr7","size"),
                                  median_OS=("OS_months","median"),
                                  events=("event","sum")))

g_lo = df_os[df_os["group"]=="chr7-low"]
g_hi = df_os[df_os["group"]=="chr7-high"]
lr = logrank_test(g_lo["OS_months"], g_hi["OS_months"],
                  g_lo["event"], g_hi["event"])
print(f"  log-rank p = {lr.p_value:.4f}")

fig, ax = plt.subplots(figsize=(5.5, 4.5), dpi=150)
kmf = KaplanMeierFitter()
for grp, color in [("chr7-low","#D7263D"), ("chr7-high","#3D5A80")]:
    sub = df_os[df_os["group"]==grp]
    kmf.fit(sub["OS_months"], sub["event"], label=f"{grp} (n={len(sub)})")
    kmf.plot_survival_function(ax=ax, color=color, ci_show=True)
ax.set_xlabel("Months from diagnosis")
ax.set_ylabel("Overall survival")
ax.set_title(f"BeatAML chr7-anchored signature (median split)\nlog-rank p={lr.p_value:.3f}")
plt.tight_layout()
plt.savefig(os.path.join(FIG, "km_chr7.pdf"))
plt.savefig(os.path.join(FIG, "km_chr7.png"), dpi=200)
plt.close()
print(f"  saved KM")

# ===========================================================
# 8. CHECK 3: Cox multivariate (调 ELN2017 + Age)
# ===========================================================
print("\n=== Check 3: multivariate Cox ===")
df_cox = df_os[["chr7","ELN2017","Age at Diagnosis","OS_months","event"]].dropna()
df_cox["age"] = pd.to_numeric(df_cox["Age at Diagnosis"], errors="coerce")
df_cox = df_cox.dropna(subset=["age"])
df_cox["eln_high"] = df_cox["ELN2017"].astype(str).str.contains("Adverse|adverse|3").astype(int)
df_cox = df_cox[["chr7","age","eln_high","OS_months","event"]]
print(f"  Cox n={len(df_cox)}")

if len(df_cox) > 50:
    cox = CoxPHFitter()
    cox.fit(df_cox, duration_col="OS_months", event_col="event")
    print(cox.summary)
    cox.summary.to_csv(os.path.join(OUT, "cox_summary.csv"))

print(f"\n[done] {OUT}/")
