#!/usr/bin/env bash
# STEP 06 — mob_recon, one genome at a time
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD:-}" ]] && module load ${MODULE_LOAD}

unset PYTHONPATH
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_MOB}"
set -u

THREADS="${SLURM_CPUS_PER_TASK:-${THREADS_MOB}}"
mkdir -p "${MOB_DIR}"

GENOMES=()

if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    echo "[mob_recon] Using QC-passed accession list"

    while read -r ACCESSION _; do
        [[ -n "${ACCESSION}" ]] &&
            GENOMES+=("${ASSEMBLIES_DIR}/${ACCESSION}.fna")
    done < "${QC_ANALYSIS_PASS_FILE}"
else
    echo "[mob_recon] WARNING: no QC-passed list found"

    while read -r FNA; do
        GENOMES+=("${FNA}")
    done < <(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name "*.fna" | sort)
fi

for FNA in "${GENOMES[@]}"; do
    if [[ ! -f "${FNA}" ]]; then
        echo "[mob_recon] WARNING: missing ${FNA}, skipping"
        continue
    fi

    NAME="$(basename "${FNA}" .fna)"
    OUTDIR="${MOB_DIR}/${NAME}"

    echo "[mob_recon] Processing ${NAME}"

    mkdir -p "${OUTDIR}"

    mob_recon \
        --in "${FNA}" \
        --out "${OUTDIR}" \
        --threads "${THREADS}"
done

echo "[mob_recon] Done. Outputs in ${MOB_DIR}"