#!/usr/bin/env bash
# scripts/run_all.sh — one-button reproduction from CUS matrices to figures
#
# Prerequisites:
#   1. CUS matrices downloaded from Zenodo and placed under result/<cohort>/cus_matrix.rds
#      (re-running CUS from raw counts requires data/<cohort>/ — see README)
#   2. conda env `R43` with R 4.3.1 + packages in sessionInfo.txt
#   3. conda env `cus-aml` (or `scvelo`) with Python 3.11 + requirements.txt
#
# Usage:
#   bash scripts/run_all.sh           # run all stages
#   bash scripts/run_all.sh figures   # skip analyses, just re-render figures
#   bash scripts/run_all.sh audit     # run audit only
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")"/.. && pwd)"
cd "$ROOT"

R="/home/shpc_100809/miniconda3/envs/R43/bin/Rscript --vanilla"
PY="/home/shpc_100809/miniconda3/envs/scvelo/bin/python"

stage="${1:-all}"

run_step() {
    local name="$1"; shift
    echo ""
    echo "========================================================================"
    echo "  $name"
    echo "========================================================================"
    "$@"
}

if [[ "$stage" == "all" || "$stage" == "analyses" ]]; then
    run_step "Naldini patient-CV + subgroup + CNV orthogonal" \
        $R code/16_naldini_analysis.R
    run_step "LOPO strict re-evaluation"        $R code/17_lopo_relapse.R
    run_step "Subgroup B1"                      $R code/18_subgroup_b1.R
    run_step "CNV orthogonal validation"        $R code/19_cnv_orthogonal.R
    run_step "Naldini survival modeling"        $R code/20_survival.R
    run_step "Lasry external validation"        $R code/22_lasry_validation.R
    run_step "iScore head-to-head"              $R code/23_iscore_head_to_head.R
    run_step "BeatAML chr-anchored signature"   $PY code/41_chr_anchored_signature_beataml.py
    run_step "BeatAML chr_z + Cox"              $PY code/41b_chr_signature_zscore.py
fi

if [[ "$stage" == "all" || "$stage" == "figures" ]]; then
    run_step "Fig 1A schematic"                 $PY code/45_fig1a_biorender.py
    run_step "Fig 2C UMAP"                      $PY code/44_fig2c_umap_v2.py
    run_step "Fig 2A,B"                         $PY code/49_fig2ab.py
    run_step "Fig 3 LOPO"                       $PY code/46_fig3_lopo.py
    run_step "Fig 4 Survival"                   $PY code/47_fig4_survival.py
    run_step "Fig 5 External"                   $PY code/48_fig5_external.py
    run_step "Supp Fig S1/S2/S3"                $PY code/50_supp_figs.py
    run_step "Mosaic"                           $PY code/51_thumbnail_mosaic.py
fi

if [[ "$stage" == "all" || "$stage" == "audit" ]]; then
    run_step "Cohort counts export (R -> CSV)"  $R code/52a_export_cohort_counts.R
    run_step "Number-traceability audit (62 checks)" $PY code/52_audit_numbers.py
fi

echo ""
echo "========================================================================"
echo "  Done."
echo "  Figures: result/figures_main/"
echo "  Audit:   re-run with 'bash scripts/run_all.sh audit'"
echo "========================================================================"
