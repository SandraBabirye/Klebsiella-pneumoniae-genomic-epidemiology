#!/usr/bin/env bash
# Stage `dereplicate`: remove near-identical genomes (Assembly-dereplicator, Mash).
# Genomes used: the accession list given as an argument or DEREP_INPUT_LIST, else the
# qc_analysis list, else every genome in ASSEMBLIES_DIR. The dereplicated .fna files are
# written to DEREP_DIR, which the per-genome stages (mob_recon / amrfinder / abricate /
# bakta) read as GENOMES_DIR.
set -euo pipefail; source "${PIPELINE_CONFIG:?run this stage via run_pipeline.sh}"
[[ -n "${MODULE_LOAD:-}" ]] && module load ${MODULE_LOAD}
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${ENV_DEREP}"; set -u

LIST="${1:-${DEREP_INPUT_LIST:-${QC_ANALYSIS_PASS_FILE}}}"; INPUT="${ASSEMBLIES_DIR}"
if [[ -s "${LIST}" ]]; then   # the tool takes a folder, so link just the listed genomes into one
    INPUT="${RESULTS_DIR}/.dereplicate_input"; rm -rf "${INPUT}"; mkdir -p "${INPUT}"
    while read -r acc _; do [[ -f "${ASSEMBLIES_DIR}/${acc}.fna" ]] && ln -s "$(readlink -f "${ASSEMBLIES_DIR}/${acc}.fna")" "${INPUT}/"; done < "${LIST}"
fi
N_IN=$(find "${INPUT}" -maxdepth 1 -name '*.fna' | wc -l)
rm -rf "${DEREP_DIR}"; python "${DEREP_TOOL}" --threads "${SLURM_CPUS_PER_TASK:-${THREADS_DEREP}}" --distance "${DEREP_DISTANCE}" "${INPUT}" "${DEREP_DIR}"
find "${DEREP_DIR}" -maxdepth 1 -name '*.fna' -printf '%f\n' | sed 's/\.fna$//' | sort > "${DEREP_LIST}"
cp "${DEREP_LIST}" "${QC_ANALYSIS_PASS_FILE}"   # transitional: for stages still reading the QC list; delete once they use GENOMES_DIR
[[ "${INPUT}" == "${ASSEMBLIES_DIR}" ]] || rm -rf "${INPUT}"
echo "[dereplicate] ${N_IN} -> $(wc -l < "${DEREP_LIST}") genomes; .fna files in ${DEREP_DIR}"