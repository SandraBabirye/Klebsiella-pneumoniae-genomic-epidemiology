#!/usr/bin/env bash
# STEP 07 — AMRFinderPlus screen, one genome at a time, then merge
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

# ── Genome list: QC-passed accessions if qc_analysis has run, else everything
if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    echo "[amrfinder] using QC-passed accession list: ${QC_ANALYSIS_PASS_FILE}"
    mapfile -t GENOMES < <(sed "s|.*|${ASSEMBLIES_DIR}/&.fna|" "${QC_ANALYSIS_PASS_FILE}")
else
    echo "[amrfinder] WARNING: no QC-passed list yet (${QC_ANALYSIS_PASS_FILE}); using all genomes"
    mapfile -t GENOMES < <(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name '*.fna' | sort)
fi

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

# ── Merge all per-sample outputs (keep one header) ───────────────────────────
MERGED="${AMR_DIR}/all_amrfinder_results.tsv"
awk 'FNR==1 && NR!=1 {next} {print}' "${AMR_DIR}"/*_amrfinder.tsv > "${MERGED}"
echo "[amrfinder] merged -> ${MERGED} ($(( $(wc -l < "${MERGED}") - 1 )) rows)"

echo "[amrfinder] Done. Outputs in ${AMR_DIR}"
