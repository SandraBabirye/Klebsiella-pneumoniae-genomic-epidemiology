#!/usr/bin/env bash
# STEP 08 — eggNOG-mapper functional annotation of a pangenome CDS FASTA
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_EGGNOG}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_EGGNOG}}
export EGGNOG_DATA_PATH="${EGGNOG_DB}"          # must be set before emapper runs
mkdir -p "${EGGNOG_DIR}"

# ── Check databases and input ────────────────────────────────────────────────
for F in "${EGGNOG_DB}/eggnog.db" "${EGGNOG_DB}/eggnog_proteins.dmnd"; do
    if [[ ! -f "${F}" ]]; then
        echo "[eggnog] ERROR: missing DB file ${F} (decompress the .gz in ${EGGNOG_DB})"
        exit 1
    fi
done
if [[ ! -f "${EGGNOG_INPUT_FA}" ]]; then
    echo "[eggnog] ERROR: input FASTA not found: ${EGGNOG_INPUT_FA}"
    exit 1
fi

# ── Run annotation ───────────────────────────────────────────────────────────
echo "[eggnog] annotating $(grep -c '^>' "${EGGNOG_INPUT_FA}") sequences (${THREADS} threads)"
emapper.py \
    -i "${EGGNOG_INPUT_FA}" \
    --itype "${EGGNOG_ITYPE}" \
    --trans_table "${EGGNOG_TRANS_TABLE}" \
    --data_dir "${EGGNOG_DB}" \
    -o "${EGGNOG_PREFIX}" \
    --output_dir "${EGGNOG_DIR}" \
    --cpu "${THREADS}" \
    --override

echo "[eggnog] Done. Outputs in ${EGGNOG_DIR}"
