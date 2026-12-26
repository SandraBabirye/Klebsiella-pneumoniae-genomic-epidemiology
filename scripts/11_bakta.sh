#!/usr/bin/env bash
# STEP 11 — Bakta annotation, one genome at a time
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_BAKTA}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_BAKTA}}
mkdir -p "${BAKTA_DIR}"

if [[ ! -d "${BAKTA_DB}" ]]; then
    echo "[bakta] ERROR: database not found: ${BAKTA_DB}"
    exit 1
fi

# ── Genomes: every .fna in GENOMES_DIR (the dereplicated representatives) ─────
[[ -d "${GENOMES_DIR}" ]] || { echo "[bakta] ERROR: genome directory not found: ${GENOMES_DIR} (run the dereplicate stage first)"; exit 1; }
mapfile -t GENOMES < <(find "${GENOMES_DIR}" -maxdepth 1 -name '*.fna' | sort)
[[ ${#GENOMES[@]} -gt 0 ]] || { echo "[bakta] ERROR: no .fna files in ${GENOMES_DIR}"; exit 1; }
echo "[bakta] ${#GENOMES[@]} genomes from ${GENOMES_DIR}"

# ── Annotate every genome, always re-running (no skip-if-done) ──────────────
for FNA in "${GENOMES[@]}"; do
    [[ -f "${FNA}" ]] || { echo "[bakta] WARNING: missing ${FNA}, skipping"; continue; }
    NAME=$(basename "${FNA}" .fna)
    OUTDIR="${BAKTA_DIR}/${NAME}"

    LOCUS=$(echo "${NAME}" | tr -d '_.-' | tr '[:lower:]' '[:upper:]')
    mkdir -p "${OUTDIR}"

    echo "[bakta] annotating ${NAME}"
    if bakta \
        --db "${BAKTA_DB}" \
        --output "${OUTDIR}" \
        --prefix "${NAME}" \
        --genus "${BAKTA_GENUS}" \
        --species "${BAKTA_SPECIES}" \
        --gram "${BAKTA_GRAM}" \
        --locus-tag "${LOCUS}" \
        --threads "${THREADS}" \
        --force \
        "${FNA}"; then
        echo "[bakta] ok ${NAME}"
    else
        echo "[bakta] FAILED ${NAME} — see ${OUTDIR}/${NAME}.log"
    fi
done

echo "[bakta] Done. Outputs in ${BAKTA_DIR}"