#!/usr/bin/env bash
# STEP 07 — AMRFinderPlus, one genome at a time
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD:-}" ]] && module load ${MODULE_LOAD}

unset PYTHONPATH
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_AMR}"
set -u

mkdir -p "${AMR_DIR}"

DB_FLAG=()

if [[ -n "${AMR_DB:-}" ]]; then
    DB_FLAG=(--database "${AMR_DB}")
elif [[ "${AMR_UPDATE_DB:-false}" == "true" ]]; then
    amrfinder -u ||
        echo "[amrfinder] WARNING: database update failed"
fi

amrfinder -V > "${AMR_DIR}/amrfinder_version.txt" 2>&1 || true

GENOMES=()

if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    while read -r ACCESSION _; do
        [[ -n "${ACCESSION}" ]] &&
            GENOMES+=("${ASSEMBLIES_DIR}/${ACCESSION}.fna")
    done < "${QC_ANALYSIS_PASS_FILE}"
else
    while read -r FNA; do
        GENOMES+=("${FNA}")
    done < <(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name "*.fna" | sort)
fi

RESULT_FILES=()

for FNA in "${GENOMES[@]}"; do
    if [[ ! -f "${FNA}" ]]; then
        echo "[amrfinder] WARNING: missing ${FNA}, skipping"
        continue
    fi

    NAME="$(basename "${FNA}" .fna)"
    OUTPUT="${AMR_DIR}/${NAME}_amrfinder.tsv"

    if [[ -s "${OUTPUT}" ]]; then
        echo "[amrfinder] ${NAME} already processed"
        RESULT_FILES+=("${OUTPUT}")
        continue
    fi

    echo "[amrfinder] Screening ${NAME}"

    amrfinder \
        --nucleotide "${FNA}" \
        "${DB_FLAG[@]}" \
        --output "${OUTPUT}"

    if [[ -s "${OUTPUT}" ]]; then
        RESULT_FILES+=("${OUTPUT}")
    fi
done

if [[ ${#RESULT_FILES[@]} -eq 0 ]]; then
    echo "[amrfinder] ERROR: no AMRFinder results were produced"
    exit 1
fi

MERGED="${AMR_DIR}/all_amrfinder_results.tsv"

awk '
    FNR == 1 && NR != 1 { next }
    { print }
' "${RESULT_FILES[@]}" > "${MERGED}"

echo "[amrfinder] Done. Results: ${MERGED}"