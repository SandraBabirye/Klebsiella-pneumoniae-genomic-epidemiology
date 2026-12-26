#!/usr/bin/env bash
# STEP 08 — mob_recon plasmid reconstruction, one genome at a time, then merge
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

# ── Genomes: every .fna in GENOMES_DIR (the dereplicated representatives) ─────
[[ -d "${GENOMES_DIR}" ]] || { echo "[mob_recon] ERROR: genome directory not found: ${GENOMES_DIR} (run the dereplicate stage first)"; exit 1; }
mapfile -t GENOMES < <(find "${GENOMES_DIR}" -maxdepth 1 -name '*.fna' | sort)
[[ ${#GENOMES[@]} -gt 0 ]] || { echo "[mob_recon] ERROR: no .fna files in ${GENOMES_DIR}"; exit 1; }
echo "[mob_recon] ${#GENOMES[@]} genomes from ${GENOMES_DIR}"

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
# (only the genomes in GENOMES_DIR, so outputs left over from earlier runs are not included)
SUMMARY="${MOB_DIR}/summary"
mkdir -p "${SUMMARY}"

for REPORT in contig_report.txt mobtyper_results.txt; do
    OUT="${SUMMARY}/all_${REPORT}"
    HEADER_WRITTEN=false
    for FNA in "${GENOMES[@]}"; do
        SAMPLE=$(basename "${FNA}" .fna)
        F="${MOB_DIR}/${SAMPLE}/${REPORT}"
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