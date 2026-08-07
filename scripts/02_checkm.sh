#!/usr/bin/env bash
# STEP 02 — CheckM2 completeness / contamination prediction
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_CHECKM}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_CHECKM}}
mkdir -p "${CHECKM_DIR}"

if [[ $(ls "${ASSEMBLIES_DIR}"/*.fna 2>/dev/null | wc -l) -eq 0 ]]; then
    echo "[checkm] ERROR: no .fna files in ${ASSEMBLIES_DIR}"
    exit 1
fi

echo "[checkm] Running CheckM2 predict (${THREADS} threads)"
checkm2 predict \
    --threads "${THREADS}" \
    --input "${ASSEMBLIES_DIR}" \
    --output-directory "${CHECKM_DIR}" \
    --force

echo "[checkm] Done. Report: ${CHECKM_DIR}/quality_report.tsv"
