#!/usr/bin/env bash
# Stage `dereplicate`: keep one genome per cluster of near-identical assemblies
# (Assembly-dereplicator, Mash). Genomes used: the accession list given as an
# argument or DEREP_INPUT_LIST, else the qc_analysis list, else every genome in
# ASSEMBLIES_DIR. The representatives' accessions replace the QC list, which is
# what mob_recon / amrfinder / abricate / bakta read.
set -euo pipefail; source "${PIPELINE_CONFIG:?run this stage via run_pipeline.sh}"
[[ -n "${MODULE_LOAD:-}" ]] && module load ${MODULE_LOAD}
set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${ENV_DEREP}"; set -u

LIST="${1:-${DEREP_INPUT_LIST:-${QC_ANALYSIS_PASS_FILE}}}"; INPUT="${ASSEMBLIES_DIR}"
if [[ -s "${LIST}" ]]; then   # the tool takes a folder, so link just the listed genomes into one
    INPUT="${DEREP_DIR}/input"; rm -rf "${INPUT}"; mkdir -p "${INPUT}"
    while read -r acc _; do [[ -f "${ASSEMBLIES_DIR}/${acc}.fna" ]] && ln -s "$(readlink -f "${ASSEMBLIES_DIR}/${acc}.fna")" "${INPUT}/"; done < "${LIST}"
fi
rm -rf "${DEREP_OUT}"; python "${DEREP_TOOL}" --threads "${SLURM_CPUS_PER_TASK:-${THREADS_DEREP}}" --distance "${DEREP_DISTANCE}" "${INPUT}" "${DEREP_OUT}"
ls "${DEREP_OUT}" | sed 's/\.fna$//' | sort > "${DEREP_LIST}"; cp "${DEREP_LIST}" "${QC_ANALYSIS_PASS_FILE}"
echo "[dereplicate] $(ls "${INPUT}" | wc -l) -> $(wc -l < "${DEREP_LIST}") genomes; list written to ${QC_ANALYSIS_PASS_FILE}"
