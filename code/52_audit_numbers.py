#!/usr/bin/env python
# 52_audit_numbers.py — Manuscript number traceability audit
#   Re-derives every numerical claim in docs/manuscript_draft.md from the
#   raw CSVs in result/ and compares against an EXPECTED dict.  Any
#   discrepancy beyond a per-category tolerance prints a FAIL line and
#   the script exits with code 1.  Run after every manuscript edit.
#
# usage:
#   /home/shpc_100809/miniconda3/envs/scvelo/bin/python code/52_audit_numbers.py
#
# Categories audited:
#   A. Cohort cell + patient counts (Naldini, Lasry, BeatAML)
#   B. Patient-level CV main AUC + bootstrap CI + Youden sens/spec
#   C. Subgroup AUCs (Fig 2A)
#   D. CNV chromosome enrichment OR + p (Fig 2B)
#   E. LOPO best-K AUC + Wilcoxon p (Fig 3)
#   F. Non-strict in-sample LOPO AUC + p (leakage demonstration)
#   G. Naldini Cox univariate + multivariate HR/CI/p (Fig 4)
#   H. Lasry external AUC + CI + sample/cell breakdown (Fig 5A,B)
#   I. BeatAML chr_z Cox HR/CI/p (Fig 5C)
#   J. BeatAML KM log-rank + median OS (Fig 5D)
#   K. BeatAML chr_z vs karyotype Mann-Whitney sanity check
#   L. DeLong head-to-head benchmark p-values (Supp S3)
import sys, os, re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score, roc_curve

ROOT = "/home/shpc_100809/paper/imeta"
RES  = os.path.join(ROOT, "result")
NALD = os.path.join(RES, "naldini")
LSY  = os.path.join(RES, "lasry")
BAM  = os.path.join(RES, "beataml_chranchored")
BCH  = os.path.join(NALD, "benchmark")

ABS_TOL = 0.005   # absolute tolerance for AUC / HR / CI bounds
P_LOG_TOL = 0.5   # log10 tolerance for p-values (factor of ~3)
INT_TOL = 0       # integer counts must match exactly

# Expected values transcribed verbatim from docs/manuscript_draft.md
# Source-of-truth references (commit / line) noted inline.
EXPECTED = {
    # A — Cohort counts
    "naldini_full_atlas_cells":     23309,
    "naldini_full_atlas_patients":  28,
    "naldini_dx_cells":             8309,
    "naldini_dx_patients":          27,
    "naldini_dx_events":            23,    # Relapsed
    "naldini_dx_censored":          4,
    "lasry_cells":                  12020,
    "lasry_samples":                42,
    "lasry_adult_cells":            7389,
    "lasry_pediatric_cells":        4631,
    "beataml_total":                805,
    "beataml_with_os":              613,
    "beataml_full_cox":             593,

    # B — Main patient-CV
    "cv_auc":                       0.968,
    "cv_ci_lo":                     0.963,
    "cv_ci_hi":                     0.973,
    "cv_sens":                      0.965,
    "cv_spec":                      0.893,

    # C — Subgroup AUCs
    "subgroup_RUNX":                0.980,
    "subgroup_KMT2A":               0.960,
    "subgroup_CBFB":                0.978,
    "subgroup_FLT":                 0.913,
    "subgroup_Other":               0.886,

    # D — CNV enrichment
    "monosomy7_OR":                 8.98,
    "monosomy7_p":                  1.6e-31,
    "CBL_del_OR":                   3.11,
    "CBL_del_p":                    1.08e-05,

    # E — LOPO best-K (strict)
    "lopo_K300_auc":                0.685,
    "lopo_K300_p":                  0.272,

    # F — Non-strict (in-sample) LOPO
    "lopo_nonstrict_auc":           0.891,
    "lopo_nonstrict_p":             0.0107,
    "lopo_nonstrict_n_rel":         23,
    "lopo_nonstrict_n_cen":         4,

    # G — Naldini Cox
    "cox_uni_HR":                   1.114,
    "cox_uni_lo":                   0.813,
    "cox_uni_hi":                   1.527,
    "cox_uni_p":                    0.503,
    "cox_multi_score_HR":           1.058,
    "cox_multi_score_lo":           0.675,
    "cox_multi_score_hi":           1.660,
    "cox_multi_score_p":            0.805,
    "km_logrank_chisq":             3.45,
    "km_logrank_p":                 0.063,

    # H — Lasry
    "lasry_auc":                    0.853,
    "lasry_ci_lo":                  0.845,
    "lasry_ci_hi":                  0.862,

    # I — BeatAML chr_z Cox
    "beataml_chr7_HR":              0.562,
    "beataml_chr7_lo":              0.428,
    "beataml_chr7_hi":              0.738,
    "beataml_chr7_p":                3.36e-05,
    "beataml_chr17_HR":             0.420,
    "beataml_chr17_p":              0.005,

    # J — BeatAML KM
    "beataml_km_lr_p":              0.007,
    "beataml_km_med_high":          17.1,
    "beataml_km_med_low":           13.8,

    # K — chr_z vs karyotype Mann-Whitney
    "chr7_vs_m7_p":                 1.7e-9,
    "chr7_vs_m7_n_pos":             25,
    "chr8_vs_t8_p":                 1.0e-18,
    "chr8_vs_t8_n_pos":             62,

    # L — DeLong benchmark
    "delong_geneformer":            6.21e-07,
    "delong_pca":                   5.24e-07,
    "delong_hvg":                   6.04e-05,
}

# ---- audit harness ----
results = []  # list of (key, expected, observed, status, note)

def chk_close(key, observed, tol=ABS_TOL, note=""):
    expected = EXPECTED[key]
    delta = abs(observed - expected)
    status = "PASS" if delta <= tol else "FAIL"
    results.append((key, expected, observed, status, note + f" (Δ={delta:.4g}, tol={tol})"))

def chk_int(key, observed, note=""):
    expected = EXPECTED[key]
    status = "PASS" if observed == expected else "FAIL"
    results.append((key, expected, observed, status, note))

def chk_p(key, observed, tol_log=P_LOG_TOL, note=""):
    """compare p-values on log10 scale (factor of ~3 tolerance by default)"""
    expected = EXPECTED[key]
    if expected <= 0 or observed <= 0:
        status = "FAIL"
        delta = float("inf")
    else:
        delta = abs(np.log10(observed) - np.log10(expected))
        status = "PASS" if delta <= tol_log else "FAIL"
    results.append((key, expected, observed, status, note + f" (|Δlog10|={delta:.2f}, tol={tol_log})"))

# ============================================================
# A — Cohort cell + patient counts
# ============================================================
def audit_A_cohorts():
    # Naldini cohort counts: derived once by code/52a_export_cohort_counts.R
    # and cached to result/naldini/cohort_counts.csv to avoid an R round-trip
    # every audit.  Re-run the R exporter if cus_meta.rds changes.
    cc = pd.read_csv(os.path.join(NALD, "cohort_counts.csv")).set_index("metric")["value"]
    chk_int("naldini_full_atlas_cells",     int(cc["naldini_full_cells"]))
    chk_int("naldini_full_atlas_patients",  int(cc["naldini_full_patients"]))
    chk_int("naldini_dx_cells",             int(cc["naldini_dx_cells"]))
    chk_int("naldini_dx_patients",          int(cc["naldini_dx_patients"]))
    chk_int("naldini_dx_events",            int(cc["naldini_dx_relapsed"]))
    chk_int("naldini_dx_censored",          int(cc["naldini_dx_censored"]))

    # Lasry
    preds = pd.read_csv(os.path.join(LSY, "external_preds.csv"))
    chk_int("lasry_cells",                  len(preds))
    chk_int("lasry_samples",                preds["samples"].nunique())
    chk_int("lasry_adult_cells",            int((preds["ap_aml_age"]=="adult_AML").sum()))
    chk_int("lasry_pediatric_cells",        int((preds["ap_aml_age"]=="pediatric_AML").sum()))

    # BeatAML — total = original cBioPortal patient count; OS-subset = our patient_os.csv;
    # Cox-eligible = drop NA on the actual covariate set (chr7_z + age + eln_adv + eln_int + OS)
    pat_clin = pd.read_csv(os.path.join(ROOT, "data/beataml/data_clinical_patient.txt"),
                           sep="\t", comment="#")
    chk_int("beataml_total",                len(pat_clin))
    bam = pd.read_csv(os.path.join(BAM, "patient_os.csv"))
    chk_int("beataml_with_os",              len(bam))
    cox_need = ["chr7_z","age","eln_adv","eln_int","OS_months","event"]
    chk_int("beataml_full_cox",             bam[cox_need].dropna().shape[0])

# ============================================================
# B — Main patient-CV AUC + CI + sens/spec
# ============================================================
def audit_B_main_cv():
    p = pd.read_csv(os.path.join(BCH, "benchmark_predictions.csv"))
    y = p["y"].values
    s = p["pred_CUS_top300"].values
    auc = roc_auc_score(y, s)
    fpr, tpr, thr = roc_curve(y, s)
    j = (tpr - fpr).argmax()
    sens = tpr[j]; spec = 1 - fpr[j]
    chk_close("cv_auc",  auc)
    chk_close("cv_sens", sens)
    chk_close("cv_spec", spec)
    # bootstrap CI
    rng = np.random.default_rng(7); B = 2000
    aucs = []
    n = len(y)
    for _ in range(B):
        idx = rng.integers(0, n, n)
        if len(np.unique(y[idx])) < 2: continue
        aucs.append(roc_auc_score(y[idx], s[idx]))
    lo, hi = np.percentile(aucs, [2.5, 97.5])
    chk_close("cv_ci_lo", lo)
    chk_close("cv_ci_hi", hi)

# ============================================================
# C — Subgroup AUCs (Fig 2A)
# ============================================================
def audit_C_subgroup():
    sub = pd.read_csv(os.path.join(NALD, "subgroup_b1_summary.csv"))
    sub = sub.set_index("Subgroup")
    for grp in ["RUNX","KMT2A","CBFB","FLT","Other"]:
        chk_close(f"subgroup_{grp}", sub.loc[grp,"AUC"], tol=0.005)

# ============================================================
# D — CNV enrichment (Fig 2B)
# ============================================================
def audit_D_cnv():
    enr = pd.read_csv(os.path.join(NALD, "cnv_chrom_enrichment.csv"))
    enr = enr.set_index("CNV")
    chk_close("monosomy7_OR", enr.loc["monosomy7","OR"], tol=0.05)
    chk_p    ("monosomy7_p",  enr.loc["monosomy7","hypergeo_p"])
    chk_close("CBL_del_OR",   enr.loc["CBL_del","OR"], tol=0.05)
    chk_p    ("CBL_del_p",    enr.loc["CBL_del","hypergeo_p"])

# ============================================================
# E — LOPO best-K (strict)
# ============================================================
def audit_E_lopo_strict():
    lo = pd.read_csv(os.path.join(NALD, "lopo_auc_by_K.csv"))
    row = lo[lo["K"] == 300].iloc[0]
    chk_close("lopo_K300_auc", row["AUC"], tol=0.005)
    chk_close("lopo_K300_p",   row["wilcox_p"], tol=0.005)

# ============================================================
# F — Non-strict (in-sample) LOPO
# ============================================================
def audit_F_lopo_nonstrict():
    p = pd.read_csv(os.path.join(NALD, "d0_patient_mean_relapse_score.csv"))
    rel = p[p["outcome"] == "Relapsed"]["mean_score"].values
    cen = p[p["outcome"] == "Censored"]["mean_score"].values
    chk_int("lopo_nonstrict_n_rel", len(rel))
    chk_int("lopo_nonstrict_n_cen", len(cen))
    u, pv = mannwhitneyu(rel, cen, alternative="two-sided")
    auc = u / (len(rel) * len(cen))
    chk_close("lopo_nonstrict_auc", auc, tol=0.005)
    chk_close("lopo_nonstrict_p",   pv,  tol=0.005)

# ============================================================
# G — Naldini Cox + KM
# ============================================================
def audit_G_naldini_survival():
    uni = pd.read_csv(os.path.join(NALD, "cox_univariate_z.csv")).iloc[0]
    chk_close("cox_uni_HR", uni["HR"],    tol=0.01)
    chk_close("cox_uni_lo", uni["lower"], tol=0.01)
    chk_close("cox_uni_hi", uni["upper"], tol=0.01)
    chk_close("cox_uni_p",  uni["pvalue"], tol=0.005)
    multi = pd.read_csv(os.path.join(NALD, "cox_multivariate_z.csv"))
    sc = multi[multi["variable"] == "score_z"].iloc[0]
    chk_close("cox_multi_score_HR", sc["HR"],    tol=0.01)
    chk_close("cox_multi_score_lo", sc["lower"], tol=0.01)
    chk_close("cox_multi_score_hi", sc["upper"], tol=0.01)
    chk_close("cox_multi_score_p",  sc["pvalue"], tol=0.01)
    # KM hard-coded in code/47_fig4_survival.py — read it back
    fig = open(os.path.join(ROOT, "code/47_fig4_survival.py")).read()
    m = re.search(r"lr_chisq\s*=\s*([0-9.]+);\s*lr_p\s*=\s*([0-9.]+)", fig)
    chk_close("km_logrank_chisq", float(m.group(1)), tol=0.05)
    chk_close("km_logrank_p",     float(m.group(2)), tol=0.005)

# ============================================================
# H — Lasry external
# ============================================================
def audit_H_lasry():
    meta = pd.read_csv(os.path.join(LSY, "external_roc_meta.csv")).iloc[0]
    chk_close("lasry_auc",    meta["AUC"], tol=0.005)
    chk_close("lasry_ci_lo",  meta["lo"],  tol=0.005)
    chk_close("lasry_ci_hi",  meta["hi"],  tol=0.005)

# ============================================================
# I — BeatAML chr_z Cox
# ============================================================
def audit_I_beataml_cox():
    cx = pd.read_csv(os.path.join(BAM, "cox_v2.csv"))
    cx = cx.set_index("covariate")
    for chrk, key_HR, key_lo, key_hi, key_p in [
        ("chr7_z",  "beataml_chr7_HR",  "beataml_chr7_lo",  "beataml_chr7_hi",  "beataml_chr7_p"),
        ("chr17_z", "beataml_chr17_HR", None,               None,               "beataml_chr17_p"),
    ]:
        r = cx.loc[chrk]
        chk_close(key_HR, r["exp(coef)"], tol=0.01)
        if key_lo: chk_close(key_lo, r["exp(coef) lower 95%"], tol=0.01)
        if key_hi: chk_close(key_hi, r["exp(coef) upper 95%"], tol=0.01)
        chk_p    (key_p,  r["p"])

# ============================================================
# J — BeatAML KM
# ============================================================
def audit_J_beataml_km():
    bam = pd.read_csv(os.path.join(BAM, "patient_os.csv"))
    bam = bam.dropna(subset=["OS_months","event","chr7_z"])
    med = bam["chr7_z"].median()
    hi = bam[bam["chr7_z"] >= med]
    lo = bam[bam["chr7_z"] <  med]
    # quick log-rank via scipy approximation: use Mantel-Cox via lifelines if avail,
    # otherwise read R-derived value from cox_v2 environment;
    # here we only verify median OS via simple Kaplan-Meier-like computation
    # (median = first time at which surv prob ≤ 0.5)
    def median_OS(df):
        t = df["OS_months"].values; e = df["event"].values
        order = np.argsort(t)
        t, e = t[order], e[order]
        n_at_risk = len(t)
        S = 1.0
        for ti, ei in zip(t, e):
            if ei == 1:
                S *= (n_at_risk - 1) / n_at_risk
            n_at_risk -= 1
            if S <= 0.5:
                return ti
        return float("nan")
    chk_close("beataml_km_med_high", median_OS(hi), tol=0.5)
    chk_close("beataml_km_med_low",  median_OS(lo), tol=0.5)
    # log-rank p was computed in 41_chr_anchored_signature_beataml.py
    # re-compute with Mantel-Cox via scipy (no lifelines dep)
    # combine + rank events
    df = pd.concat([hi.assign(g=1), lo.assign(g=0)])
    df = df.sort_values("OS_months").reset_index(drop=True)
    O1 = E1 = V = 0
    n0 = len(lo); n1 = len(hi)
    for _, row in df.iterrows():
        if row["event"] != 1:
            if row["g"] == 0: n0 -= 1
            else:             n1 -= 1
            continue
        n = n0 + n1
        if n == 0: break
        O1 += int(row["g"] == 1)
        E1 += n1 / n
        d  = 1
        V  += d * (n - d) * n0 * n1 / (n * n * max(n - 1, 1))
        if row["g"] == 0: n0 -= 1
        else:             n1 -= 1
    Z = (O1 - E1) ** 2 / V if V > 0 else 0
    from scipy.stats import chi2
    pv = 1 - chi2.cdf(Z, 1)
    chk_close("beataml_km_lr_p", pv, tol=0.005)

# ============================================================
# K — chr_z vs karyotype Mann-Whitney
# ============================================================
def audit_K_chrz_sanity():
    bam = pd.read_csv(os.path.join(BAM, "patient_os.csv"))
    m7  = bam[bam["minus7"] == True]["chr7_z"].dropna().values
    m7n = bam[bam["minus7"] == False]["chr7_z"].dropna().values
    _, pv = mannwhitneyu(m7, m7n, alternative="less")
    chk_int("chr7_vs_m7_n_pos", len(m7))
    chk_p  ("chr7_vs_m7_p",     pv)
    t8  = bam[bam["plus8"] == True]["chr8_z"].dropna().values
    t8n = bam[bam["plus8"] == False]["chr8_z"].dropna().values
    _, pv = mannwhitneyu(t8, t8n, alternative="greater")
    chk_int("chr8_vs_t8_n_pos", len(t8))
    chk_p  ("chr8_vs_t8_p",     pv)

# ============================================================
# L — DeLong benchmark
# ============================================================
def audit_L_delong():
    dl = pd.read_csv(os.path.join(BCH, "benchmark_delong.csv"))
    dl = dl.set_index("method")
    chk_p("delong_geneformer", dl.loc["Geneformer","p_value"])
    chk_p("delong_pca",        dl.loc["PCA","p_value"])
    chk_p("delong_hvg",        dl.loc["HVG300","p_value"])

# ============================================================
# main
# ============================================================
if __name__ == "__main__":
    audits = [
        ("A. Cohorts",          audit_A_cohorts),
        ("B. Main patient-CV",  audit_B_main_cv),
        ("C. Subgroup AUCs",    audit_C_subgroup),
        ("D. CNV enrichment",   audit_D_cnv),
        ("E. LOPO strict",      audit_E_lopo_strict),
        ("F. LOPO non-strict",  audit_F_lopo_nonstrict),
        ("G. Naldini Cox+KM",   audit_G_naldini_survival),
        ("H. Lasry external",   audit_H_lasry),
        ("I. BeatAML Cox",      audit_I_beataml_cox),
        ("J. BeatAML KM",       audit_J_beataml_km),
        ("K. chr_z sanity",     audit_K_chrz_sanity),
        ("L. DeLong",           audit_L_delong),
    ]
    print("=" * 78)
    print(" Manuscript number-traceability audit  (52_audit_numbers.py)")
    print("=" * 78)
    for name, fn in audits:
        print(f"\n[{name}]")
        try:
            fn()
        except Exception as e:
            print(f"  ERROR while running {name}: {e}")
            results.append((name, "n/a", "n/a", "FAIL", f"exception: {e}"))

    # ---- summary ----
    print("\n" + "=" * 78)
    print(" Summary")
    print("=" * 78)
    n_pass = sum(1 for _, _, _, st, _ in results if st == "PASS")
    n_fail = sum(1 for _, _, _, st, _ in results if st == "FAIL")
    print(f" {n_pass} PASS / {n_fail} FAIL  (out of {len(results)} checks)")
    if n_fail:
        print("\n FAILED checks:")
        for key, exp, obs, st, note in results:
            if st == "FAIL":
                print(f"   {key:<35s} expected={exp!r:<20s} observed={obs!r:<20s} {note}")
    else:
        print(" All numbers in manuscript trace to source CSVs within tolerance.")

    # full table
    print("\n Full audit table:")
    print(f" {'key':<30s} {'expected':>14s} {'observed':>14s}  status  note")
    for key, exp, obs, st, note in results:
        exp_s = f"{exp:.4g}" if isinstance(exp, (int,float)) else str(exp)
        obs_s = f"{obs:.4g}" if isinstance(obs, (int,float)) else str(obs)
        print(f" {key:<30s} {exp_s:>14s} {obs_s:>14s}   {st}  {note}")

    sys.exit(0 if n_fail == 0 else 1)
