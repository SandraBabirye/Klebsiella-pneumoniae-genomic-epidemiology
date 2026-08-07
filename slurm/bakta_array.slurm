#!/usr/bin/env bash
# bakta_array.slurm — Bakta as a SLURM array: one genome per array task.
# Submitted via submit_bakta_array.sh, which computes --array=1-N for you.
#
# --time=UNLIMITED matters: Bakta's PSC lookup step can take hours per
# genome. A job that hits a short default walltime mid-lookup dies with no
# error in the log — it just stops.
#SBATCH --job-name=bakta_array
#SBATCH --output=logs/bakta_array_%A_%a.log
#SBATCH --error=logs/bakta_array_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --partition=shared
#SBATCH --time=UNLIMITED
set -eo pipefail
mkdir -p logs
cd "${SLURM_SUBMIT_DIR:-.}"
source config.sh

module purge
[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_BAKTA}"

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_BAKTA}}
mkdir -p "${BAKTA_DIR}"

if [[ ! -d "${BAKTA_DB}" ]]; then
    echo "[bakta_array] ERROR: database not found: ${BAKTA_DB}"
    exit 1
fi

# ── Same genome list logic as 07_bakta.sh, so both stay in sync ─────────────
echo "[bakta_array] PROJECT_DIR=${PROJECT_DIR}"
echo "[bakta_array] QC_ANALYSIS_PASS_FILE=${QC_ANALYSIS_PASS_FILE}"
echo "[bakta_array] ASSEMBLIES_DIR=${ASSEMBLIES_DIR}"

if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    echo "[bakta_array] using QC-passed accession list"
    mapfile -t GENOMES < <(sed "s|.*|${ASSEMBLIES_DIR}/&.fna|" "${QC_ANALYSIS_PASS_FILE}")
else
    echo "[bakta_array] WARNING: no QC-passed list (empty or missing); using all genomes in ASSEMBLIES_DIR"
    mapfile -t GENOMES < <(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name '*.fna' | sort)
fi
echo "[bakta_array] resolved ${#GENOMES[@]} genome(s)"

# ── Pick this array task's one genome ────────────────────────────────────────
IDX=$((SLURM_ARRAY_TASK_ID - 1))
FNA="${GENOMES[$IDX]:-}"
if [[ -z "${FNA}" || ! -f "${FNA}" ]]; then
    echo "[bakta_array] ERROR: no genome for array index ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

NAME=$(basename "${FNA}" .fna)
LOCUS_TAG=$(echo "${NAME}" | tr -d '_.-' | tr '[:lower:]' '[:upper:]')
OUTDIR="${BAKTA_DIR}/${NAME}"

echo "========================================"
echo "  Array job  : ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "  Sample     : ${NAME}"
echo "  Locus tag  : ${LOCUS_TAG}"
echo "  CPUs       : ${THREADS}"
echo "  Started    : $(date)"
echo "========================================"

mkdir -p "${OUTDIR}"

# No skip-if-already-done: always re-annotates, so a rerun after e.g.
# updating the AMRFinderPlus DB always reflects the current state.
bakta \
    --db "${BAKTA_DB}" \
    --output "${OUTDIR}" \
    --prefix "${NAME}" \
    --genus "${BAKTA_GENUS}" \
    --species "${BAKTA_SPECIES}" \
    --gram "${BAKTA_GRAM}" \
    --locus-tag "${LOCUS_TAG}" \
    --threads "${THREADS}" \
    --force \
    "${FNA}"

echo "========================================"
echo "  Finished   : $(date)"
echo "========================================"

