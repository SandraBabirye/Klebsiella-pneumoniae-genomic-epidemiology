#!/usr/bin/env bash
# STEP — Panaroo pangenome analysis, using Bakta's .gff3 files as input
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_PANAROO}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_PANAROO}}
mkdir -p "${PANAROO_DIR}"

# ── Collect Bakta's .gff3 outputs ────────────────────────────────────────────
GFF_FILES=()

while read -r GFF; do
    GFF_FILES+=("${GFF}")
done < <(find "${BAKTA_DIR}" -type f -name "*.gff3" | sort)

if [[ ${#GFF_FILES[@]} -eq 0 ]]; then
    echo "[panaroo] ERROR: no GFF3 files found"
    exit 1
fi

panaroo \
    -i "${GFF_FILES[@]}" \
    -o "${PANAROO_DIR}" \
    --clean-mode "${PANAROO_CLEAN_MODE}" \
    --remove-invalid-genes \
    -a core \
    --core_threshold "${PANAROO_CORE_THRESHOLD}" \
    -t "${THREADS}"
echo "[panaroo] Done. Pangenome reference: ${PANAROO_DIR}/pan_genome_reference.fa"
