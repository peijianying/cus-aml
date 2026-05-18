# cus-aml

**Chromosome-anchored CUS signatures translate single-cell AML classification to bulk RNA-seq prognostication**

Code and analysis pipeline accompanying the manuscript (Pei _et al._, in preparation).

This repository implements the full analysis chain — Chromatin Unwinding State (CUS) computation, patient-level cross-validation, CNV orthogonal validation, leave-one-patient-out re-evaluation, survival modelling, external cohort transfer, and chromosome-anchored bulk RNA-seq prognostication — across three AML cohorts (Naldini 2023, Lasry 2023, BeatAML 2.0).

---

## What's in this repository

```
cus-aml/
├── code/                  # 50+ R / Python analysis scripts (numbered by stage)
│   ├── cus_utils.R        # core CUS algorithm (annotateGenes / CUS_MCMC / Count2CUS)
│   ├── 01–14_*.R          # data ingest + QC + balanced subsampling
│   ├── 15–20_*.R          # patient-CV, subgroup, CNV orthogonal, LOPO, survival
│   ├── 21–25_*.R          # Lasry external + iScore head-to-head
│   ├── 31–37_*.R/.py      # benchmark prep + Geneformer + PCA + HVG
│   ├── 41–43_*.R/.py      # BeatAML chromosome-anchored bulk transfer
│   ├── 45–51_*.py         # publication figures (Fig 1A / 2 / 3 / 4 / 5 + Supp S1–S3)
│   └── 52_audit_numbers.py + 52a_export_cohort_counts.R
│                          # 62-check reproducibility audit harness
├── docs/
│   └── manuscript_draft.md
├── result/
│   └── figures_main/      # final figures (PDF + PNG, 9 panels)
├── scripts/
│   └── run_all.sh         # one-button reproduction from CUS matrices to figures
├── requirements.txt       # Python pins
├── sessionInfo.txt        # R 4.3.1 package pins
└── LICENSE                # MIT
```

---

## Reproduction

### Hardware

- 40 CPU cores, 512 GB RAM (no GPU required)
- Naldini CUS matrix: ~35 min on 36 cores
- Lasry CUS matrix: ~50 min on 36 cores
- All downstream analyses + figures: <1 hour

### Software

| Component | Version |
|---|---|
| OS | Linux (tested on Ubuntu 22.04 / Kernel 5.19) |
| R | 4.3.1 (conda env `R43`) |
| Python | 3.11 |
| Key R packages | xgboost, pROC, data.table, Matrix, survival, ggplot2 |
| Key Python packages | scanpy 1.9, anndata 0.8, scikit-learn 1.2, scipy 1.10, matplotlib 3.6, pandas 1.5 |

Full pinned versions in `sessionInfo.txt` (R) and `requirements.txt` (Python).

### Quick start

```bash
# 1. clone
git clone git@github.com:peijianying/cus-aml.git
cd cus-aml

# 2. set up Python env (one-time)
conda create -n cus-aml python=3.11
conda activate cus-aml
pip install -r requirements.txt

# 3. set up R env (one-time)
conda create -n R43 r-base=4.3.1
# install R packages listed in sessionInfo.txt

# 4. download CUS matrices (Zenodo, see Data section below)
#    place .rds files under result/<cohort>/cus_matrix.rds

# 5. one-button reproduction of figures + tables
bash scripts/run_all.sh

# 6. number-traceability audit (62 checks)
python code/52_audit_numbers.py
```

---

## Data

### Raw single-cell / bulk data (download from public sources)

| Cohort | Accession | Source |
|---|---|---|
| Naldini 2023 (pediatric AML scRNA) | **GSE235063** | NCBI GEO |
| Lasry 2023 (adult+pediatric AML scRNA) | **GSE185381** | NCBI GEO |
| BeatAML 2.0 (adult AML bulk RPKM) | `aml_ohsu_2022` | cBioPortal |

### Derived data (deposited at Zenodo, _DOI to be assigned_)

- `result/naldini/cus_matrix.rds` (3,356 windows × 23,309 cells, ~130 MB)
- `result/lasry/cus_matrix.rds` (~150 MB)
- consensus break list across 5-fold patient-CV
- per-cell out-of-fold prediction vectors

These derived artefacts are too large to track in git. Download from Zenodo and place under `result/<cohort>/`.

---

## Citation

If you use this code, please cite:

```
Pei et al., 2026.
Chromosome-anchored CUS signatures translate single-cell AML classification
to bulk RNA-seq prognostication.  In preparation.
```

The CUS algorithm itself is from:

```
Han et al., 2024.  panCTC: pan-cancer detection of circulating tumor cells
via chromatin unwinding state.  Bioinformatics.
[https://github.com/SiatBioInf/panCTC]
```

---

## License

MIT (see `LICENSE`).

---

## Contact

Issues and pull requests welcome via GitHub. For correspondence about the manuscript: _to be assigned_.
