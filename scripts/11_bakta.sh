#!/usr/bin/env bash
# STEP 04 — Bakta annotation, one genome at a time
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD:-}" ]] && module load ${MODULE_LOAD}

unset PYTHONPATH
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_BAKTA}"
set -u

THREADS="${SLURM_CPUS_PER_TASK:-${THREADS_BAKTA}}"
mkdir -p "${BAKTA_DIR}"

if [[ ! -d "${BAKTA_DB}" ]]; then
    echo "[bakta] ERROR: database not found: ${BAKTA_DB}"
    exit 1
fi

# Build an array instead of using mapfile (required for Mac Bash).
GENOMES=()

if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    echo "[bakta] Using QC-passed accession list: ${QC_ANALYSIS_PASS_FILE}"

    while read -r ACCESSION _; do
        [[ -n "${ACCESSION}" ]] &&
            GENOMES+=("${ASSEMBLIES_DIR}/${ACCESSION}.fna")
    done < "${QC_ANALYSIS_PASS_FILE}"
else
    echo "[bakta] WARNING: no QC-passed list found"
    echo "[bakta] Using all genomes"

    while read -r FNA; do
        GENOMES+=("${FNA}")
    done < <(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name "*.fna" | sort)
fi

for FNA in "${GENOMES[@]}"; do
    if [[ ! -f "${FNA}" ]]; then
        echo "[bakta] WARNING: missing ${FNA}, skipping"
        continue
    fi

    NAME="$(basename "${FNA}" .fna)"
    OUTDIR="${BAKTA_DIR}/${NAME}"
    LOCUS="$(echo "${NAME}" | tr -d "_.-" | tr "[:lower:]" "[:upper:]")"

    mkdir -p "${OUTDIR}"

    echo "[bakta] Annotating ${NAME}"

    bakta \
        --db "${BAKTA_DB}" \
        --output "${OUTDIR}" \
        --prefix "${NAME}" \
        --locustag "${LOCUS}" \
        --threads "${THREADS}" \
        "${FNA}"
done

echo "[bakta] Done. Outputs in ${BAKTA_DIR}"