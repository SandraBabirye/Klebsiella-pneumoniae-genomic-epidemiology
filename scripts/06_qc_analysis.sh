#!/usr/bin/env bash
# STEP 11 — Final QC analysis: multi-criteria attrition, plots, curated exports
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_QC}"
set -u

mkdir -p "${QC_ANALYSIS_DIR}"

# ── Verify all four inputs exist before running ──────────────────────────────
for F in "${METADATA_FILE}" "${CHECKM_DIR}/quality_report.tsv" \
         "${KLEBORATE_OUTPUT}" "${CLONAL_DIR}/cg_assignments.tsv"; do
    if [[ ! -f "${F}" ]]; then
        echo "[qc_analysis] ERROR: required input missing: ${F}"
        exit 1
    fi
done

python3 "${ROOT}/scripts/qc_analysis_pipeline.py" \
    --metadata "${METADATA_FILE}" \
    --qc_report "${CHECKM_DIR}/quality_report.tsv" \
    --kleborate_output "${KLEBORATE_OUTPUT}" \
    --clonal_groups "${CLONAL_DIR}/cg_assignments.tsv" \
    --outdir "${QC_ANALYSIS_DIR}"

echo "[qc_analysis] Done. Outputs in ${QC_ANALYSIS_DIR}"
