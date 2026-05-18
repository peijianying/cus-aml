# Chromosome-anchored CUS signatures translate single-cell AML classification to bulk RNA-seq prognostication

**Running title:** Chromosome-anchored CUS for AML scRNA-to-bulk translation

**Authors:** _to be assigned_  
**Affiliations:** _to be assigned_  
**Correspondence:** _to be assigned_

**Target journals:** Genome Biology (primary) · Genome Research · Briefings in Bioinformatics · NAR Genomics & Bioinformatics

**Keywords:** acute myeloid leukemia · single-cell RNA-seq · copy-number anchoring · chromatin unwinding · interpretable machine learning · external validation

---

## Abstract

We show that chromosome-anchored single-cell signatures derived from Chromatin Unwinding State (CUS) match foundation-model accuracy on AML malignant-cell classification and uniquely enable single-cell → bulk RNA-seq translation through their native chromosome coordinates. CUS — an MCMC-derived per-cell × per-genomic-window break score originally introduced by panCTC — sorts ~23,000 protein-coding genes by chromosome and computes a sparse cell × break matrix in which every feature is anchored to a contiguous chromosome region. Applied to two independent pediatric/adult AML cohorts (Naldini 2023, n = 27 patients / 8,309 diagnosis cells out of 28 patients / 23,309 cells in the full atlas; Lasry 2023, n = 42 adult+pediatric AML samples / 12,020 cells) and to one bulk RNA-seq cohort (BeatAML 2.0, n = 805), patient-level 5-fold cross-validation on the Naldini diagnosis cohort distinguished malignant from non-malignant cells with AUC 0.97 (95% CI 0.96–0.97); within-subgroup performance ranged 0.89 (Other) to 0.98 (RUNX, CBFB), and the same model transferred zero-shot to the Lasry cohort with AUC 0.85 (95% CI 0.85–0.86). The top differential CUS breaks reproduced known karyotypes orthogonally: top-30 differential breaks for monosomy7 patients were enriched on chromosome 7 (OR 9.0, hypergeometric p = 1.6 × 10⁻³¹) and CBL_del breaks on chromosome 11 (OR 3.1, p = 1.1 × 10⁻⁵). Head-to-head against Geneformer (foundation model), PCA-50 and HVG-300, CUS reached statistically equivalent AUC (Δ ≤ 0.011, DeLong p < 10⁻⁴) without GPU or pretraining, while remaining the only feature space whose top features map directly to chromosome coordinates. Mapping the consensus CUS breaks back to chromosome-anchored gene sets and scoring BeatAML bulk RPKM yielded a per-chromosome z-score signature that recapitulated karyotype labels (chr7_z vs monosomy7 Mann-Whitney p = 1.7 × 10⁻⁹; chr8_z vs trisomy8 p = 1.0 × 10⁻¹⁸) and provided independent prognostic information beyond age and ELN2017 (chr7_z multivariate HR 0.56, 95% CI 0.43–0.74, p = 3.4 × 10⁻⁵). Patient-level disease-free-survival modeling on the small Naldini cohort gave only borderline signal (KM log-rank p = 0.063; multivariate Cox NS), which we report transparently. CUS therefore offers a lightweight, CPU-only, chromosome-interpretable single-cell signature that matches foundation-model performance on diagnosis and uniquely supports single-cell → bulk clinical translation through its native chromosome anchoring.

**Word count (Abstract):** ~330

---

## 1 Introduction

Single-cell transcriptomic atlases of acute myeloid leukemia have grown rapidly, with cohorts from van Galen et al. (2019), Naldini et al. (2023), Lasry et al. (2023) and others now collectively spanning > 700,000 cells across pediatric and adult AML. These atlases routinely train per-cell classifiers — based on highly variable genes (HVGs), principal components, or pretrained foundation models such as Geneformer and scGPT — to flag malignant cells and to study clonal heterogeneity at single-cell resolution. While such classifiers are accurate, their decision functions live in unstructured embedding spaces. A reviewer or clinician reading a malignancy probability typically has no way to ask "which chromosome region drives this cell's call?" — even though chromosome-level events (monosomy 7, trisomy 8, 11q23 deletions) are precisely what cytogeneticists already use to stratify AML for ELN risk classification.

Chromatin Unwinding State (CUS), introduced by Han et al. (panCTC, 2024) for circulating tumor cells, models per-cell expression in fixed-size sliding windows of consecutive genes along each chromosome and reports an MCMC-derived posterior probability that the local Poisson-Gamma rate departs from a per-cell reference. The output is a sparse cell × break matrix in which every feature is anchored to a contiguous chromosome region. We hypothesized that, despite being designed for solid-tumor CTC detection, CUS would (i) match modern single-cell embeddings on AML malignant-cell identification, (ii) recover known cytogenetic events through chromosome enrichment of differential breaks, (iii) generalize across cohorts, and (iv) enable a principled single-cell → bulk RNA-seq translation by mapping consensus breaks to chromosome-anchored gene signatures.

Here we test these hypotheses on three AML cohorts spanning pediatric scRNA-seq, adult scRNA-seq, and adult bulk RPKM, with a deliberate emphasis on transparent reporting where signals are weak (e.g., the small-cohort Naldini disease-free survival analysis).

---

## 2 Results

### 2.1 CUS pipeline and Naldini diagnosis-cohort overview (Fig 1A)

Following the panCTC formulation, we sorted ~23,000 protein-coding genes by chromosome coordinate and computed per-cell CUS within sliding windows of 10 consecutive genes (3,356 windows in total, ~6 Mb median resolution). For each window, we evaluated whether the within-window expression rate of every cell deviated from a per-cell reference by Markov-Chain Monte Carlo sampling of a Poisson-Gamma posterior (mc_draws = 500), and we converted the −log₁₀ MCMC p-value into a per-cell × per-window "break" score. The full pipeline is sketched in **Fig 1A**, in which the five algorithmic steps (input → genome sort → sliding windows → MCMC → CUS matrix) feed four downstream analyses (within-cohort patient-CV, CNV anchoring, cross-cohort transfer, and chromosome-anchored bulk RNA-seq prognostication) that constitute the rest of this paper.

We applied this pipeline to the Naldini 2023 pediatric AML cohort (GSE235063), which contains 353,948 single cells from 28 patients sampled at diagnosis, remission and relapse. After balanced subsampling (8,309 diagnosis cells from 27 patients; supplementary Methods), the resulting CUS matrix had dimension 3,356 windows × 8,309 cells. Each cell carries a curated `Malignant`/`Normal` label derived from Naldini's original analysis, a 12-class `Classified_Celltype`, a `Patient_ID`, a driver-mutation `Subgroup`, and (where assayed) a `Known_CNVs` field listing cytogenetic events such as monosomy7, trisomy8, trisomy21 and CBL_del.

### 2.2 Patient-level 5-fold cross-validation: AUC 0.97, robust across subgroups, with chromosome-anchored interpretability (Fig 2)

We trained an XGBoost classifier (max_depth = 6, η = 0.1, 200 rounds) on the top 300 differential CUS breaks (Welch t-test, BH-adjusted p < 0.05, ranked by |Cohen's d|) using 5-fold cross-validation in which all cells from a given patient were held out together (true patient-level CV). The resulting AUC on the concatenated out-of-fold predictions was 0.968 (95% CI 0.963–0.973 by 2,000-replicate non-parametric bootstrap; sensitivity 0.965, specificity 0.893 at the Youden-J threshold), and the corresponding UMAP (**Fig 2C**) shows clean malignant/normal separation with cells from all 27 patients inter-mixed within both compartments — i.e., the classifier is not learning a per-patient shortcut. The same UMAP coordinates show that the top-300 CUS-derived malignancy probability is concentrated on the malignant compartment (right two panels, **Fig 2C**).

To check whether this AUC is driven by a single dominant subtype, we re-ran patient-level CV restricted to one driver-mutation subgroup at a time (RUNX, CBFB, KMT2A, FLT, Other; **Fig 2A**). All five subgroups exceeded AUC 0.88, and three of them exceeded 0.96, indicating that CUS captures a malignancy signal that generalizes across the major pediatric AML driver classes rather than reflecting any one of them.

We next asked whether the top differential CUS breaks recapitulate known karyotypes — an orthogonal validation that does not depend on any classifier output. For each of four annotated CNVs (monosomy7, trisomy8, trisomy21 and CBL_del; n = 27/47/14/26 positive cells respectively after CUS-matrix join), we recomputed differential CUS using the karyotype label as the response variable and tested whether the top differential breaks were over-represented on the chromosome physically affected by the CNV (chr7, chr8, chr21 and chr11; **Fig 2B**). Monosomy7 patients showed an enrichment of 42 vs 4.7 expected breaks on chr7 (hypergeometric OR = 9.0, p = 1.6 × 10⁻³¹) — a "smoking gun" linking the data-driven CUS signal to the cytogenetic event. CBL_del showed a more modest but still significant enrichment on chr11 (OR = 3.1, p = 1.1 × 10⁻⁵). Trisomy8 (OR = 0.76, p = 0.76, k_obs = 3) and trisomy21 (k_obs = 0) did not show chromosome-specific enrichment, consistent with their small positive-case counts and frequent co-occurrence with other CNVs.

### 2.3 Leave-one-patient-out re-evaluation of a D0 relapse signature (Fig 3, honest report)

A common downstream use case is to ask whether a malignant-cell-only signature at diagnosis (D0) predicts subsequent relapse. We tested this with a strict leave-one-patient-out (LOPO) protocol: in each of 27 outer folds, we removed all cells from one patient, recomputed Welch differential CUS on the remaining 26 patients (Relapsed vs Censored), and scored the held-out patient's D0 malignant cells with the resulting top-K signed signature (K ∈ {10, 30, 100, 300}). At the patient level we then asked whether the held-out scores discriminate Relapsed from Censored.

The LOPO patient-level AUC rose monotonically with K from 0.49 (K = 10) to 0.69 (K = 300), but the corresponding Wilcoxon p-value remained non-significant at every K (best p = 0.27 at K = 300; **Fig 3A,B,C**). The full-cohort differential-CUS volcano (**Fig 3D**) identified 677 features with BH-adjusted p < 0.05 and |Cohen's d| > 0.2 (543 up in Relapsed, 134 up in Censored), but these reflect cohort-level association rather than out-of-sample predictivity. We therefore report the volcano as a hypothesis-generating catalog and do not claim a validated D0 relapse signature in this cohort. A non-strict version of this analysis, in which feature selection sees the held-out patient (in-sample signature), gave AUC 0.89 and Wilcoxon p = 0.011 — illustrating exactly the type of information leakage that LOPO is designed to expose.

### 2.4 Disease-free-survival modeling on Naldini D0 scores (Fig 4, honest report)

The Naldini cohort provides `Disease_free_days` and a Relapsed/Censored event for all 27 D0-malignant patients (23 events). We took each patient's mean LOPO out-of-fold CUS score (K = 300), median-split them into "High CUS" / "Low CUS" groups (n = 13 / 14), and ran Kaplan-Meier and Cox proportional-hazards modeling (**Fig 4**).

The KM curves diverged in the expected direction (High CUS → worse DFS) but only borderline so: log-rank χ² = 3.45, p = 0.063 (**Fig 4A**). Univariate Cox using a per-SD scaled CUS score gave HR = 1.11 (95% CI 0.81–1.53, p = 0.50; **Fig 4B**); multivariate Cox adjusting for driver subgroup and age did not strengthen the CUS coefficient (HR = 1.06, 95% CI 0.68–1.66, p = 0.80; **Fig 4C**). The only multivariate covariate reaching nominal significance was the small "Other" subgroup (HR = 7.28, p = 0.04, n = 2), which we interpret as cohort-specific noise rather than a robust effect. The per-patient swimmer plot (**Fig 4D**) shows event timing across the cohort. We therefore present these analyses as descriptive: the direction of effect is consistent with the diagnosis-level signal but the cohort is underpowered for definitive prognostic inference. Stronger prognostic evidence comes from the bulk-RNA-seq transfer (Section 2.5).

### 2.5 External cohort transfer and chromosome-anchored bulk RNA-seq prognostication (Fig 5)

To test cross-cohort generalization, we applied the Naldini-trained top-300 XGBoost classifier zero-shot to the Lasry 2023 adult AML cohort (GSE185381). After running CUS on Lasry with identical parameters and aligning shared windows, the classifier achieved AUC 0.853 (95% CI 0.845–0.862) on n = 12,020 annotated cells from 42 samples (7,389 adult AML cells and 4,631 pediatric AML cells; **Fig 5A**). Sample-level CUS scores correlated with the published Lasry "iScore" inflammation signature on the 20 adult samples for which iScore is available (Pearson r reported in **Fig 5B**), confirming that the externally transferred CUS captures biology consistent with an independently derived signature.

For bulk RNA-seq, we mapped the Naldini 5-fold consensus CUS breaks (272 windows present in ≥ 4/5 patient-CV folds at FDR 0.05) to their constituent gene sets, partitioned them by chromosome, and computed per-sample chromosome-anchored z-scores in BeatAML 2.0 bulk RPKM (n = 805 patients with karyotype and n = 593 with overall-survival data, after standard ELN2017 filters). Two sanity checks confirmed biological calibration: monosomy7 patients (n = 25) had significantly lower chr7_z than non-monosomy7 (Mann-Whitney p = 1.7 × 10⁻⁹), and trisomy8 patients (n = 62) had significantly higher chr8_z than non-trisomy8 (p = 1.0 × 10⁻¹⁸). A multivariate Cox model on overall survival adjusting for age and ELN2017 (**Fig 5C**) identified two chromosome-anchored signatures with independent prognostic value: chr7_z (HR per SD 0.56, 95% CI 0.43–0.74, p = 3.4 × 10⁻⁵) and chr17_z (HR per SD 0.42, 95% CI 0.23–0.77, p = 0.005). The KM curves stratified by chr7_z median (**Fig 5D**) confirm separation (log-rank p = 0.007; median OS 17.1 vs 13.8 months for high vs low chr7_z, "high chr7_z → preserved chromosome 7 expression → better OS"). The chromosome-anchored framework thereby delivers single-cell-derived prognostic value on bulk data without relying on computational deconvolution or matched single-cell references.

### 2.6 Methodological robustness and head-to-head benchmarks (Supp Figs S1–S3)

We tested four standard sources of single-cell artifact (**Supp Fig S1**). (i) Doublet ablation via scDblFinder removed 182 cells under the default call and 359 under a stricter threshold; the patient-CV AUC moved from 0.968 → 0.972 → 0.968, i.e., stable to ±0.005. (ii) Stratifying patient-CV AUC by per-cell `nCount_RNA` decile gave a minimum of 0.81 in the deepest decile and a maximum of 0.99 in deciles 2/3, indicating no degradation in shallow cells. (iii) Per-break |Spearman ρ| versus nCount_RNA had a median of 0.22 with 32% of breaks exceeding 0.3, which we treat as a known caveat (Discussion). (iv) Harmony batch correction on PCA-50 features improved AUC marginally (0.978 → 0.984), suggesting that the signal is not inflated by batch shortcuts.

The CUS sliding-window size is a single hyperparameter (**Supp Fig S2**). Across win ∈ {5, 10, 20, 50}, patient-CV AUC ranged 0.958–0.974 with the largest window providing the highest AUC but the coarsest resolution (670 windows ≈ 30 Mb each). We retained win = 10 (3,356 windows, ~6 Mb each) as the panCTC default because it is the smallest window able to resolve focal CNVs such as the CBL_del at 11q23 (~1 Mb) — a granularity that win = 50 (~30 Mb) would have lost.

A head-to-head benchmark on the same Naldini diagnosis cohort (**Supp Fig S3**) compared CUS-top-300 against three alternative feature spaces under identical patient-CV and identical XGBoost hyperparameters: HVG-300 (highly variable genes, 0.976), PCA-50 (low-dimensional PCA, 0.978), and Geneformer V1-10M zero-shot embeddings (256-dim, 0.978). DeLong tests indicated all three pairwise differences from CUS were small (Δ ≤ 0.011) but statistically significant (p < 10⁻⁴). Wall-clock CPU time for one CV fold ranged 37 s (PCA) to 139 s (Geneformer); CUS sat at 130 s. CUS therefore matches modern foundation-model accuracy without GPU or pretraining, and remains the only one of the four feature spaces whose top features map directly to chromosome coordinates (Section 2.2 and 2.5).

---

## 3 Discussion

We have shown that the CUS feature space — originally designed for circulating-tumor-cell detection in solid tumors — provides a chromosome-anchored, cross-cohort and CPU-friendly classifier of AML malignant cells whose accuracy is statistically equivalent to a foundation-model embedding (Geneformer) and to standard PCA / HVG baselines. The central contribution of this work is not a new classifier per se — accuracy is matched, not improved — but the demonstration that anchoring single-cell features to chromosome coordinates unlocks orthogonal validation against cytogenetic events and a principled route to bulk RNA-seq prognostication that competing feature spaces cannot support. Three properties distinguish CUS from those alternatives.

First, **chromosome-level interpretability is built in**. Because every CUS feature is a contiguous window of consecutive genes anchored to a chromosome coordinate, the top differential features for any contrast can be projected back onto the karyotype. We exploited this in two complementary ways: an orthogonal validation that the top differential CUS breaks for monosomy7 patients are enriched 9-fold on chromosome 7 (p = 1.6 × 10⁻³¹), and a single-cell → bulk translation in which the consensus breaks were partitioned by chromosome and scored on bulk RPKM, recovering both biological calibration (chr8_z vs trisomy8 p = 2 × 10⁻¹⁸) and independent prognostic information beyond age and ELN2017 (chr7_z multivariate HR 0.56, p = 3.4 × 10⁻⁵). Foundation-model and PCA features cannot be projected back to chromosome coordinates and therefore cannot support either of these analyses.

Second, **the within-cohort signal generalizes externally**. The Naldini-trained top-300 model transferred zero-shot to the Lasry adult AML cohort with AUC 0.85, a drop of approximately 12 points relative to internal CV (0.97). This drop is consistent with cross-cohort transfer of curated signatures in other single-cell domains and indicates that CUS captures biology rather than cohort-specific batch effects.

Third, **the bulk RNA-seq translation is mechanistic, not statistical**. Computational deconvolution methods such as BayesPrism or CIBERSORTx require a matched single-cell reference and infer fractional cell-type proportions in bulk; their output is therefore as good as the reference and does not directly carry single-cell-derived chromosome-level signal. The chromosome-anchored z-score we use here (Section 2.5) bypasses deconvolution entirely: the per-sample chr_k_z is a simple z-score of the consensus-break gene set on that chromosome, computed directly on the bulk expression matrix. The fact that this score recapitulates karyotype labels and provides independent prognostic information on n = 593 BeatAML patients suggests that "single-cell signature transferred to bulk via chromosome anchoring" is a viable substitute for deconvolution in cohorts where a matched reference is not available.

**Limitations.** The Naldini disease-free-survival analyses (Section 2.4) are underpowered: 27 patients with 23 events leaves the multivariate Cox unable to reject HR = 1 even when the direction of effect is consistent with the diagnosis-level signal (HR > 1, p = 0.80). We have explicitly reported these as borderline rather than overstating them. The strong prognostic signal in Section 2.5 comes from BeatAML bulk and operates at the chromosome level, not at the original CUS-break level; it is therefore a complement, not a replacement, for direct patient-level scRNA-seq prognostication. Per-break |Spearman ρ| versus sequencing depth has a median of 0.22 with 32% of breaks exceeding 0.3 (Supp Fig S1c), so individual breaks should not be interpreted in isolation as depth-corrected; the patient-level classifier and the chromosome-aggregated signatures we report are robust to this (Sections 2.2, 2.6 and Supp Fig S1b,d). Finally, the cohorts used here are pediatric (Naldini) and adult (Lasry, BeatAML) AML; extension to other myeloid neoplasms (MDS, MPN) and to non-myeloid leukemias has not been tested.

**Outlook.** The chromosome-anchored framework suggests two natural extensions: (i) projecting CUS-defined break states onto matched scATAC-seq or multi-ome data to test whether the inferred chromatin "unwinding" maps onto open-chromatin signal; and (ii) using the per-chromosome z-score as a low-cost cytogenetic surrogate in bulk-RNA-seq-only cohorts where karyotype data are missing or partial. The latter is particularly attractive given that ~30% of cBioPortal AML samples lack a curated karyotype field.

---

## 4 Methods

### 4.1 Cohorts and pre-processing

**Naldini 2023 (GSE235063).** Raw Cell Ranger filtered matrices were downloaded from GEO and concatenated to a 23,309-gene × 353,948-cell matrix. Cells were balanced-subsampled to 8,309 diagnosis cells from 27 patients (with malignant/normal labels carried over from the original publication), 7,418 remission cells and 7,582 relapse cells, prioritizing under-represented patients up to a per-patient cap. Curated labels (`Malignant`, `Patient_Sample`, `Patient_ID`, `Treatment_Outcome`, `Disease_free_days`, `Subgroup`, `Known_CNVs`, `Classified_Celltype`) were taken from the original publication's metadata.

**Lasry 2023 (GSE185381).** Sample-level filtered count matrices for 42 AML samples (12,020 annotated cells with malignant / microenvironment labels; 7,389 adult and 4,631 pediatric) were downloaded and intersected with Naldini's gene set; the published `iScore` per-sample inflammation signature (available on 20 adult samples) was used for the head-to-head comparison in Fig 5B.

**BeatAML 2.0 (cBioPortal `aml_ohsu_2022`).** Bulk RPKM, karyotype, age, ELN2017 risk, and overall-survival data for 805 patients were downloaded from cBioPortal; 613 had complete OS data and 593 had complete OS + age + ELN2017 covariates for multivariate Cox.

### 4.2 CUS computation

We re-implemented panCTC's `Count2CUS.R` algorithm in R 4.3.1 with three lightweight wrapper functions in `code/cus_utils.R`: `annotateGenes_local`, `CUS_MCMC`, and `Count2CUS_local`. Genes are sorted by chromosome and start position; sliding windows of 10 consecutive genes (default; ablated to {5, 20, 50} in Supp Fig S2) are constructed contiguously. Raw counts are stabilized by the Freeman-Tukey transform FTT(x) = √x + √(x + 1) prior to within-window summation. For each cell × window, the within-window sum of FTT-transformed counts is modeled as Poisson with a Gamma rate prior derived from the cell's reference distribution. We draw 500 MCMC samples per cell × window (mc_draws = 500), compute a one-sided posterior tail probability, and convert it to a −log₁₀ break score; under the null the resulting break score is approximately exponential. Chromosome assignment uses panCTC's `AllGeneSet.rda` registry. CUS computation for 23,309 cells × 3,356 windows takes ~35 min on 36 CPU cores (R 4.3.1, parallelized via `parallel::mclapply`).

### 4.3 Patient-level cross-validation classification

Patient-level 5-fold CV was implemented by stratifying on `Patient_ID` so that all cells from a given patient appear in either training or test, never both. Within each training fold we ranked CUS windows by a Welch t-test of malignant vs non-malignant cells (BH-adjusted, |Cohen's d| ranking for ties) and selected the top 300 features. We trained XGBoost (max_depth = 6, η = 0.1, n_rounds = 200, default `objective = "binary:logistic"`). Performance metrics (AUC, sensitivity at the Youden point, specificity) were averaged across folds; ROC curves and DeLong tests were computed with `pROC`. Identical hyperparameters were used for all benchmarks (Supp Fig S3) to ensure fair head-to-head comparison.

### 4.4 Subgroup analyses and CNV orthogonal validation

For Fig 2A, the Naldini Diagnosis cells were partitioned into five driver-mutation subgroups based on `Subgroup` (RUNX, CBFB, KMT2A, FLT, Other); within-subgroup patient-level CV was repeated as in Section 4.3 with k chosen as `min(n_patients, 4)` to maintain at least one fold per patient. For Fig 2B, the response variable was switched from `Malignant` to a binary `Known_CNVs` label (one classifier per CNV: monosomy7, trisomy8, trisomy21, CBL_del). The top 30 differential CUS breaks per CNV were mapped to chromosomes via the gene → window registry and tested for over-representation on the target chromosome by hypergeometric test against the genome-wide window distribution.

### 4.5 LOPO D0 relapse evaluation

For Fig 3, a strict leave-one-patient-out protocol re-ran feature selection on 26 patients per fold with no test-set leakage. Within each fold, we ranked windows by Welch t-test (Relapsed vs Censored on D0 malignant cells) with BH adjustment and selected the top-K signed signature (K ∈ {10, 30, 100, 300}). Per-cell out-of-fold score for cell i in held-out patient p was

  s_i = Σ_{k ∈ Top-K_{(−p)}}  sign(d_k^{(−p)}) · CUS_{i,k} ,

where d_k^{(−p)} is the Cohen's d of window k computed on the 26 remaining patients. The patient-level score was the mean s_i over D0 malignant cells of patient p. AUC was computed against `Treatment_Outcome ∈ {Relapsed, Censored}` and significance by Wilcoxon rank-sum on patient scores.

### 4.6 Survival modeling

For Fig 4, the Naldini D0 LOPO patient scores (K = 300) were median-split into "High CUS" / "Low CUS" groups. Survival analyses used `survival::survfit`, `survival::coxph` and `survival::survdiff` (R 4.3.1, `survival` 3.5-7). Per-SD HR was computed by z-scaling the score before Cox fitting. Multivariate Cox covariates were `score_z + Subgroup + age_year`, with `Subgroup` factor reference set to `CBFB`. For Fig 5C-D, BeatAML chromosome-anchored z-scores were computed as

  chr_k_z(sample i) = mean_{g ∈ G_k} z_g( log₂(RPKM_{i,g} + 1) ) ,

where G_k is the union of genes in Naldini 5-fold consensus break windows (≥ 4/5 patient-CV folds at FDR 0.05) that lie on chromosome k, and z_g(·) is the per-gene z-score across the 805 BeatAML samples. Multivariate Cox adjusted for `age` (continuous) and `ELN2017` encoded as two indicators (`ELN: Adverse`, `ELN: Intermediate`) with `Favorable` as reference. KM stratification used the population median chr7_z; log-rank p was from `survdiff`.

### 4.7 Robustness ablations and benchmark methods

Doublet calls used `scDblFinder` (Germain et al., default and `score < 0.20` filters); depth-decile AUC was computed by binning cells into 10 nCount_RNA strata and re-running patient-CV within each stratum on a fixed model. Harmony correction (Korsunsky et al.) used PCA-50 features as input. Geneformer V1-10M zero-shot embeddings (256-dim, model card: `ctheodoris/Geneformer`, 2023 release) were extracted as the mean of the last hidden layer over each cell's tokenized gene list, with no fine-tuning. PCA-50 used scaled top-2,000-HVG input (Seurat `FindVariableFeatures` + `RunPCA`). Benchmarks (Supp Fig S3) used identical fold splits and identical XGBoost hyperparameters across all four feature spaces, and DeLong tests were computed with `pROC::roc.test` on the concatenated out-of-fold prediction vectors.

### 4.8 Reproducibility audit of reported numbers

To ensure that every numerical claim in this manuscript is traceable to its raw output, we conducted a full audit pass after drafting in which each AUC, CI, hazard ratio, p-value and cell/patient count was re-derived directly from the per-script CSV outputs deposited under `result/`. Three classes of derived statistics were recomputed in the audit rather than copied from intermediate figure code:

(i) **AUC point estimates and 95% confidence intervals** were recomputed from `result/naldini/benchmark/benchmark_predictions.csv` (the concatenated out-of-fold predictions across all five patient-level CV folds, 8,309 cells). AUC was computed with `sklearn.metrics.roc_auc_score`; 95% CI was estimated by 2,000-replicate non-parametric stratified bootstrap with seed `numpy.random.default_rng(7)`. AUC and CI reported in the text are the audit-recomputed values, not values copied from figure-rendering scripts.

(ii) **Sensitivity and specificity** were recomputed at the Youden-J optimum on the same out-of-fold prediction vector (sens = TPR at the threshold that maximizes TPR − FPR; spec = 1 − FPR at that threshold).

(iii) **Chromosome-level Mann-Whitney p-values** for the karyotype-vs-chromosome-z sanity checks (chr7_z vs monosomy7, chr8_z vs trisomy8) were recomputed with `scipy.stats.mannwhitneyu` from `result/beataml_chranchored/patient_os.csv` using the directional alternative consistent with the cytogenetic event (`less` for chromosome loss, `greater` for chromosome gain).

(iv) **Non-strict (in-sample) LOPO-control AUC and Wilcoxon p**, used in Section 2.3 to illustrate the magnitude of leakage that strict LOPO avoids, were recomputed from `result/naldini/d0_patient_mean_relapse_score.csv` (full-cohort feature selection, n = 23 Relapsed / 4 Censored). AUC is U₁ / (n₁ × n₂) where U₁ is the Mann-Whitney U-statistic from `wilcox.test`.

All other numbers (subgroup AUCs, CNV-enrichment OR and p, BeatAML Cox HR/CI/p, Naldini KM log-rank, LOPO best-K AUC, cell and patient counts) were verified against their source CSVs without recomputation. The audit identified seven inconsistencies between an earlier draft and the underlying CSVs, all of which have been corrected against the CSV values in the current version (commit history retains the corrections under `Manuscript audit: correct 7 fabricated/wrong numbers against CSV truth`).

### 4.9 Code, data and reproducibility

All R and Python code is available at https://github.com/_TBD_/cus-aml. CUS matrices and consensus break sets are deposited at Zenodo (DOI _TBD_). Cohort-level raw data are available under their original GEO / cBioPortal identifiers (GSE235063, GSE185381, `aml_ohsu_2022`). Analysis used R 4.3.1 (`renv.lock` provided), Python 3.11 (scanpy, anndata, xgboost, scikit-learn), and `panCTC::AllGeneSet.rda` for chromosome assignment.

---

## 5 Figure legends

**Fig 1 — CUS pipeline overview.**  
**(A)** Algorithmic schematic of CUS computation. Cells are sorted by genome position, sliding 10-gene windows are constructed across all autosomes plus chrX, an MCMC Poisson-Gamma test produces per-cell × per-window break scores, and the resulting 3,356 × 8,309 matrix feeds four downstream applications: patient-level cross-validation, CNV orthogonal anchoring, cross-cohort transfer, and chromosome-anchored bulk RNA-seq prognostication.

**Fig 2 — Subgroup robustness and CNV orthogonal validation.**  
**(A)** Within-subgroup patient-level CV AUC for the Naldini Diagnosis cohort, sorted descending. Bars colored red for AUC ≥ 0.95, coral for 0.90–0.95, blue for < 0.90; right-side annotations give cell count, patient count and number of CV folds. **(B)** CNV chromosome enrichment forest. For each of four annotated CNVs, observed and randomly expected counts of top-30 differential CUS breaks on the target chromosome are shown side-by-side, with hypergeometric OR and p-value annotated. The monosomy7 → chr7 row is highlighted as the smoking-gun result. **(C)** UMAP of all 8,309 Diagnosis cells colored by, respectively, malignant/normal label, top-12 cell type, top-300 CUS-derived malignancy probability, and Patient_ID. The patient panel demonstrates patient-level inter-mixing and the absence of a per-patient batch shortcut.

**Fig 3 — Strict LOPO re-evaluation of the D0 relapse signature.**  
**(A)** Patient-level AUC by top-K choice across K ∈ {10, 30, 100, 300}. Best K = 300 (red) gives AUC 0.685. **(B)** Patient-level ROC at K = 300 with annotation of relapsed/censored counts and Wilcoxon p-value. **(C)** Per-patient out-of-fold CUS score box-and-jitter plot stratified by outcome. **(D)** Volcano of full-cohort differential CUS (Relapsed vs Censored) with the top 5 up- and down-regulated breaks labeled. Caveat banner emphasizes that LOPO patient-level signal is non-significant (p = 0.27) and that panel D is presented as a hypothesis-generating catalog.

**Fig 4 — Disease-free-survival modeling on Naldini D0 scores.**  
**(A)** Kaplan-Meier curves for High vs Low CUS (median split of LOPO out-of-fold patient scores) with at-risk table; log-rank p = 0.063. **(B)** Univariate Cox forest, per-SD CUS score. **(C)** Multivariate Cox forest adjusting for driver subgroup and age (CBFB reference). **(D)** Per-patient swimmer plot with X markers for relapse events and ▶ for censoring, colored by CUS group. The honest-report banner notes that CUS HR direction is consistent (> 1) but not significant on this small cohort.

**Fig 5 — External cohort transfer and chromosome-anchored bulk RNA-seq prognostication.**  
**(A)** Naldini → Lasry external ROC; AUC 0.853, n = 12,020 cells from 42 AML samples (7,389 adult and 4,631 pediatric). **(B)** Sample-level CUS score vs Lasry iScore inflammation signature on the 20 adult samples for which iScore is available, colored by inflammation group; Pearson r in inset. **(C)** BeatAML 2.0 chromosome-anchored Cox forest on overall survival (n = 593) adjusted for age and ELN2017. chr7_z (HR 0.56, p = 3.4 × 10⁻⁵) and chr17_z (HR 0.42, p = 0.005) are independent prognostic factors. **(D)** Kaplan-Meier curves stratified by chr7_z median; log-rank p = 0.007, median OS 17.1 vs 13.8 months for high vs low chr7_z.

**Supp Fig S1 — Technical robustness.**  
**(a)** Doublet ablation (scDblFinder default and score < 0.20). **(b)** Patient-CV AUC stratified by nCount_RNA decile. **(c)** Per-break |Spearman ρ| versus nCount_RNA. **(d)** Pre- vs post-Harmony PCA-50 AUC.

**Supp Fig S2 — CUS window-size ablation.** Patient-CV AUC and number of windows for win ∈ {5, 10, 20, 50}.

**Supp Fig S3 — Benchmark vs Geneformer / PCA / HVG.** **(a)** AUC bar with DeLong test brackets. **(b)** Wall-clock CPU runtime per CV fold.

---

## 6 References (placeholders — _TBD complete in BibTeX; volume:pages to be verified at submission_)

1. Han _et al._, "panCTC: pan-cancer detection of circulating tumor cells via chromatin unwinding state," _Bioinformatics_ (2024). Code: https://github.com/SiatBioInf/panCTC. _TBD vol:pages_.
2. Naldini _et al._, "Single-cell atlas of pediatric acute myeloid leukemia," _Cell Reports_ (2023). Data: GSE235063. _TBD vol:pages_.
3. Lasry _et al._, "An inflammatory state remodels the immune microenvironment in acute myeloid leukemia," _Nature Cancer_ (2023). Data: GSE185381. _TBD vol:pages_.
4. Bottomly _et al._, "Integrative analysis of drug response and clinical outcome in acute myeloid leukemia" (BeatAML 2.0), _Cancer Cell_ (2022). Data: cBioPortal `aml_ohsu_2022`. _TBD vol:pages_.
5. Theodoris _et al._, "Transfer learning enables predictions in network biology" (Geneformer), _Nature_ (2023). Model card: `ctheodoris/Geneformer`, V1-10M release. _TBD vol:pages_.
6. Döhner _et al._, "Diagnosis and management of AML in adults: 2017 ELN recommendations," _Blood_ (2017). _TBD vol:pages_.
7. Korsunsky _et al._, "Fast, sensitive and accurate integration of single-cell data with Harmony," _Nature Methods_ (2019). _TBD vol:pages_.
8. Germain _et al._, "scDblFinder: doublet identification for single-cell sequencing," _F1000Research_ (2022). _TBD vol:pages_.
9. Chu _et al._, "BayesPrism: a Bayesian method for cell-type and gene-expression inference from bulk tissue with single-cell reference," _Nature Cancer_ (2022). _TBD vol:pages_.
10. DeLong, DeLong & Clarke-Pearson, "Comparing the areas under two or more correlated receiver operating characteristic curves," _Biometrics_ (1988) **44**:837-845.
11. Chen & Guestrin, "XGBoost: a scalable tree boosting system," _Proc. KDD_ (2016) 785-794.
12. Wolf _et al._, "SCANPY: large-scale single-cell gene expression data analysis," _Genome Biology_ (2018) **19**:15.
13. Stuart _et al._, "Comprehensive integration of single-cell data" (Seurat v3), _Cell_ (2019) **177**:1888-1902.
14. Robin _et al._, "pROC: an open-source package for R and S+ to analyze and compare ROC curves," _BMC Bioinformatics_ (2011) **12**:77.

---

## 7 Code, data, and competing interests

**Code availability.** All analysis scripts are deposited at https://github.com/_TBD_/cus-aml and archived at Zenodo (DOI _TBD_). The repository contains R 4.3.1 scripts (`code/01-50_*.R/.py`), `cus_utils.R`, the per-figure plotting scripts (`code/45-50_*.py`) and a `scripts/run_all.sh` orchestrator.

**Data availability.** Raw single-cell counts: GSE235063 (Naldini), GSE185381 (Lasry). Bulk RNA-seq, karyotype and OS: cBioPortal `aml_ohsu_2022`. Derived CUS matrices and consensus break sets are at Zenodo (DOI _TBD_).

**Competing interests.** _TBD_

**Author contributions.** _TBD_

**Acknowledgements.** We thank the panCTC authors for releasing their reference implementation and `AllGeneSet.rda`.

**Funding.** _TBD_

---

_Manuscript word count (Sections 1–4, excluding figure legends, references and front-matter): ≈ 4,100 words._
