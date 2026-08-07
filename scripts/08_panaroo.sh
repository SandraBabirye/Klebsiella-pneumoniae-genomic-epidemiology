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
GFFS=$(find "${BAKTA_DIR}" -name "*.gff3")
if [[ -z "${GFFS}" ]]; then
    echo "[panaroo] ERROR: no .gff3 files found in ${BAKTA_DIR} (run 'bakta' first)"
    exit 1
fi
echo "[panaroo] Found $(echo "${GFFS}" | wc -l) annotated genome(s)"

# ── Run Panaroo ───────────────────────────────────────────────────────────────
echo "[panaroo] Running pangenome analysis (${THREADS} threads, clean-mode=${PANAROO_CLEAN_MODE})"
panaroo \
    -i ${GFFS} \
    -o "${PANAROO_DIR}" \
    --clean-mode "${PANAROO_CLEAN_MODE}" \
    --remove-invalid-genes \
    -a core \
    --core_threshold "${PANAROO_CORE_THRESHOLD}"  \
    -t "${THREADS}"

echo "[panaroo] Done. Pangenome reference: ${PANAROO_DIR}/pan_genome_reference.fa"
