#!/usr/bin/env bash
# STEP 10 — Clonal group (CG) assignment from Kleborate's ST/MLST calls
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_CLONAL}"
set -u

mkdir -p "${CLONAL_DIR}"

if [[ ! -f "${KLEBORATE_OUTPUT}" ]]; then
    echo "[clonal_groups] ERROR: Kleborate output not found: ${KLEBORATE_OUTPUT}"
    echo "[clonal_groups] (run 'kleborate' first)"
    exit 1
fi

# ── Use the PubMLST profiles table if present, else the script's own fallback
PROFILES_FLAG=()
if [[ -n "${CLONAL_PROFILES}" && -f "${CLONAL_PROFILES}" ]]; then
    echo "[clonal_groups] using PubMLST profiles: ${CLONAL_PROFILES}"
    PROFILES_FLAG=(--profiles "${CLONAL_PROFILES}")
else
    echo "[clonal_groups] WARNING: no profiles table (CLONAL_PROFILES); using data-derived fallback"
fi

SLV_FLAG=()
if [[ "${CLONAL_SLV_RESCUE}" == false ]]; then
    echo "[clonal_groups] SLV rescue disabled — singletons kept as their own ST"
    SLV_FLAG=(--no-slv-rescue)
fi

python3 "${ROOT}/scripts/assign_clonal_groups.py" \
    "${KLEBORATE_OUTPUT}" \
    --output "${CLONAL_DIR}/cg_assignments.tsv" \
    --summary "${CLONAL_DIR}/cg_summary.tsv" \
    "${PROFILES_FLAG[@]}" \
    "${SLV_FLAG[@]}"

echo "[clonal_groups] Done. Outputs in ${CLONAL_DIR}"
