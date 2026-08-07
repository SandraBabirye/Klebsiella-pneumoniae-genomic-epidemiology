#!/usr/bin/env bash
# STEP 05 — Kleborate KpSC typing (all genomes in one run)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_KLEBORATE}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_KLEBORATE}}
mkdir -p "${KLEBORATE_DIR}"

FILES=$(find "${ASSEMBLIES_DIR}" -type f \( -name "*.fna" -o -name "*.fna.gz" \))
if [[ -z "${FILES}" ]]; then
    echo "[kleborate] ERROR: no genomes in ${ASSEMBLIES_DIR}"
    exit 1
fi

echo "[kleborate] Typing $(echo "${FILES}" | wc -l) genomes (${THREADS} threads)"
kleborate \
    -a ${FILES} \
    -o "${KLEBORATE_DIR}" \
    -p "${KLEBORATE_PREFIX}" \
    --threads "${THREADS}"

echo "[kleborate] Done. Outputs in ${KLEBORATE_DIR}"
