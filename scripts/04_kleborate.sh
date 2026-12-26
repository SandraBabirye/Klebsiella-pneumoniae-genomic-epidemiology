#!/usr/bin/env bash
# STEP 05 — Kleborate KpSC typing
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD:-}" ]] && module load ${MODULE_LOAD}

unset PYTHONPATH
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_KLEBORATE}"
set -u

THREADS="${SLURM_CPUS_PER_TASK:-${THREADS_KLEBORATE}}"
mkdir -p "${KLEBORATE_DIR}"

GENOME_FILES=()

while read -r FNA; do
    GENOME_FILES+=("${FNA}")
done < <(
    find "${ASSEMBLIES_DIR}" -type f \
        \( -name "*.fna" -o -name "*.fna.gz" \) |
    sort
)

if [[ ${#GENOME_FILES[@]} -eq 0 ]]; then
    echo "[kleborate] ERROR: no genomes in ${ASSEMBLIES_DIR}"
    exit 1
fi

echo "[kleborate] Typing ${#GENOME_FILES[@]} genomes"

kleborate \
    -a "${GENOME_FILES[@]}" \
    -o "${KLEBORATE_DIR}" \
    -p "${KLEBORATE_PREFIX}" \
    --threads "${THREADS}"

echo "[kleborate] Done. Outputs in ${KLEBORATE_DIR}"