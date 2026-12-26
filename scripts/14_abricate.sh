#!/usr/bin/env bash
# =============================================================================
# 14_abricate.sh - stage `abricate`
#
# ABRicate screen against VFDB, with combined reports.
#
# Input : <accession>.fna in ASSEMBLIES_DIR, restricted to the accessions in
#         QC_ANALYSIS_PASS_FILE (the representatives once `dereplicate` has run).
#         If no list exists, every genome is screened (with a warning).
# Output: ABRICATE_DIR/vfdb_hits.tsv              combined hits (#FILE = <accession>.fna)
#         ABRICATE_DIR/vfdb_presence_absence.tsv  presence/absence summary
#         ABRICATE_DIR/assemblies.fofn            the assemblies that were screened
# The hits file is the VFDB input of R_scripts/plasmid_replicon_analysis.R.
# =============================================================================
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PROJECT_DIR="${PROJECT_DIR:-${ROOT}}"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

ASSEMBLIES_DIR="${ABRICATE_INPUT_DIR:-${ASSEMBLIES_DIR}}"
THREADS="${SLURM_CPUS_PER_TASK:-${THREADS_ABRICATE}}"

if [[ -n "${MODULE_LOAD:-}" ]]; then
    module load ${MODULE_LOAD}
fi

unset PYTHONPATH
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_ABRICATE}"
set -u

if [[ ! -d "${ASSEMBLIES_DIR}" ]]; then
    echo "[abricate] ERROR: assembly directory not found: ${ASSEMBLIES_DIR}"
    exit 1
fi

if ! command -v abricate >/dev/null 2>&1; then
    echo "[abricate] ERROR: abricate not found in environment '${ENV_ABRICATE}'"
    exit 1
fi

if ! abricate --list | awk 'NR > 1 && $1 == "vfdb" { found=1 } END { exit !found }'; then
    echo "[abricate] ERROR: VFDB database not available."
    echo "[abricate] Run: abricate-get_db --db vfdb"
    exit 1
fi

mkdir -p "${ABRICATE_DIR}"

# -- Select the genomes: accessions in the QC / dereplicated list ---------------
GENOMES=()
if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    echo "[abricate] Accessions from ${QC_ANALYSIS_PASS_FILE}"
    n_missing=0
    while read -r acc _; do
        [[ -z "${acc}" ]] && continue
        f=""
        for ext in fna fa fasta; do
            [[ -f "${ASSEMBLIES_DIR}/${acc}.${ext}" ]] && { f="${ASSEMBLIES_DIR}/${acc}.${ext}"; break; }
        done
        if [[ -n "${f}" ]]; then GENOMES+=("${f}"); else n_missing=$((n_missing + 1)); fi
    done < "${QC_ANALYSIS_PASS_FILE}"
    [[ "${n_missing}" -gt 0 ]] && echo "[abricate] WARNING: ${n_missing} accession(s) have no assembly in ${ASSEMBLIES_DIR}"
else
    echo "[abricate] WARNING: ${QC_ANALYSIS_PASS_FILE} not found - screening every .fna in ${ASSEMBLIES_DIR}"
    shopt -s nullglob
    GENOMES=("${ASSEMBLIES_DIR}"/*.fna)
    shopt -u nullglob
fi

if [[ ${#GENOMES[@]} -eq 0 ]]; then
    echo "[abricate] ERROR: no assemblies to screen in ${ASSEMBLIES_DIR}"
    exit 1
fi

FOFN="${ABRICATE_DIR}/assemblies.fofn"
HITS="${ABRICATE_DIR}/vfdb_hits.tsv"
SUMMARY="${ABRICATE_DIR}/vfdb_presence_absence.tsv"
TMP_HITS="${HITS}.tmp"

printf '%s\n' "${GENOMES[@]}" > "${FOFN}"
echo "[abricate] Screening ${#GENOMES[@]} assemblies against VFDB using ${THREADS} thread(s)"

if ! abricate \
    --fofn "${FOFN}" \
    --db vfdb \
    --nopath \
    --threads "${THREADS}" \
    > "${TMP_HITS}"; then
    rm -f "${TMP_HITS}"
    echo "[abricate] ERROR: screening failed; see ABRicate output above"
    exit 1
fi

mv "${TMP_HITS}" "${HITS}"
abricate --summary "${HITS}" > "${SUMMARY}"

echo "[abricate] Done."
echo "[abricate] Combined hits: ${HITS}"
echo "[abricate] Presence/absence summary: ${SUMMARY}"
