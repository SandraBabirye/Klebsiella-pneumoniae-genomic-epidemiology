#!/usr/bin/env bash
# STEP 09 — AMRFinderPlus screen, one genome at a time, then merge
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_AMR}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_AMR}}
mkdir -p "${AMR_DIR}"

# ── Database: use a pre-downloaded one if given, else update the default DB ──
DB_FLAG=()
if [[ -n "${AMR_DB}" ]]; then
    [[ -d "${AMR_DB}" ]] || { echo "[amrfinder] ERROR: AMR_DB not found: ${AMR_DB}"; exit 1; }
    echo "[amrfinder] using database: ${AMR_DB}"
    DB_FLAG=(--database "${AMR_DB}")
elif [[ "${AMR_UPDATE_DB}" == true ]]; then
    echo "[amrfinder] updating database"
    amrfinder -u || echo "[amrfinder] WARNING: DB update failed, using existing DB"
fi
amrfinder -V > "${AMR_DIR}/amrfinder_version.txt" 2>&1 || true

# ── Genomes: every .fna in GENOMES_DIR (the dereplicated representatives) ─────
[[ -d "${GENOMES_DIR}" ]] || { echo "[amrfinder] ERROR: genome directory not found: ${GENOMES_DIR} (run the dereplicate stage first)"; exit 1; }
mapfile -t GENOMES < <(find "${GENOMES_DIR}" -maxdepth 1 -name '*.fna' | sort)
[[ ${#GENOMES[@]} -gt 0 ]] || { echo "[amrfinder] ERROR: no .fna files in ${GENOMES_DIR}"; exit 1; }
echo "[amrfinder] ${#GENOMES[@]} genomes from ${GENOMES_DIR}"

# ── Screen each genome (skip ones already done) ──────────────────────────────
for FNA in "${GENOMES[@]}"; do
    [[ -f "${FNA}" ]] || { echo "[amrfinder] WARNING: missing ${FNA}, skipping"; continue; }
    BASE=$(basename "${FNA}" .fna)
    OUT="${AMR_DIR}/${BASE}_amrfinder.tsv"

    if [[ -s "${OUT}" ]]; then
        echo "[amrfinder] skip ${BASE} (already done)"
        continue
    fi

    echo "[amrfinder] screening ${BASE}"
    amrfinder \
        -n "${FNA}" \
        --organism "${AMR_ORGANISM}" \
        --plus \
        "${DB_FLAG[@]}" \
        --name "${BASE}" \
        --threads "${THREADS}" \
        -o "${OUT}"
done

# ── Merge the per-sample outputs of the genomes in GENOMES_DIR (keep one header)
# (only these genomes, so outputs left over from earlier runs are not included)
MERGED="${AMR_DIR}/all_amrfinder_results.tsv"
FILES=()
for FNA in "${GENOMES[@]}"; do
    F="${AMR_DIR}/$(basename "${FNA}" .fna)_amrfinder.tsv"
    [[ -s "${F}" ]] && FILES+=("${F}")
done
awk 'FNR==1 && NR!=1 {next} {print}' "${FILES[@]}" > "${MERGED}"
echo "[amrfinder] merged -> ${MERGED} ($(( $(wc -l < "${MERGED}") - 1 )) rows)"

echo "[amrfinder] Done. Outputs in ${AMR_DIR}"