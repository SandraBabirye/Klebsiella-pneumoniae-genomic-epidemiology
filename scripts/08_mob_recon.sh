#!/usr/bin/env bash
# STEP 06 — mob_recon plasmid reconstruction, one genome at a time, then merge
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_MOB}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_MOB}}
mkdir -p "${MOB_DIR}"

# ── Genome list: QC-passed accessions if qc_analysis has run, else everything
if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    echo "[mob_recon] using QC-passed accession list: ${QC_ANALYSIS_PASS_FILE}"
    mapfile -t GENOMES < <(sed "s|.*|${ASSEMBLIES_DIR}/&.fna|" "${QC_ANALYSIS_PASS_FILE}")
else
    echo "[mob_recon] WARNING: no QC-passed list yet (${QC_ANALYSIS_PASS_FILE}); using all genomes"
    mapfile -t GENOMES < <(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name '*.fna' | sort)
fi

# ── Run mob_recon per genome (skip ones already done) ────────────────────────
for FNA in "${GENOMES[@]}"; do
    [[ -f "${FNA}" ]] || { echo "[mob_recon] WARNING: missing ${FNA}, skipping"; continue; }
    NAME=$(basename "${FNA}" .fna)
    OUTDIR="${MOB_DIR}/${NAME}"

    if [[ -f "${OUTDIR}/contig_report.txt" ]]; then
        echo "[mob_recon] skip ${NAME} (already done)"
        continue
    fi

    echo "[mob_recon] reconstructing ${NAME}"
    if mob_recon \
        --infile "${FNA}" \
        --outdir "${OUTDIR}" \
        --num_threads "${THREADS}" \
        --force; then
        echo "[mob_recon] ok ${NAME}"
    else
        echo "[mob_recon] FAILED ${NAME}"
    fi
done

# ── Merge per-sample reports into one table each (prefix a 'sample' column) ──
SUMMARY="${MOB_DIR}/summary"
mkdir -p "${SUMMARY}"

for REPORT in contig_report.txt mobtyper_results.txt; do
    OUT="${SUMMARY}/all_${REPORT}"
    HEADER_WRITTEN=false
    for SAMPLE_OUT in "${MOB_DIR}"/*/; do
        SAMPLE=$(basename "${SAMPLE_OUT}")
        F="${SAMPLE_OUT}/${REPORT}"
        [[ -f "${F}" ]] || continue
        if [[ "${HEADER_WRITTEN}" == false ]]; then
            head -1 "${F}" | awk 'BEGIN{OFS="\t"}{print "sample", $0}' > "${OUT}"
            HEADER_WRITTEN=true
        fi
        tail -n +2 "${F}" | awk -v s="${SAMPLE}" 'BEGIN{OFS="\t"}{print s, $0}' >> "${OUT}"
    done
    [[ -f "${OUT}" ]] && echo "[mob_recon] merged $(wc -l < "${OUT}") lines -> ${OUT}"
done

echo "[mob_recon] Done. Outputs in ${MOB_DIR}"
