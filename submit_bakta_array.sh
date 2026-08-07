#!/usr/bin/env bash
# submit_bakta_array.sh — submit Bakta as a SLURM array (one genome/task).
#
# Usage: bash submit_bakta_array.sh [max_concurrent] [cpus] [mem]
#   max_concurrent : max array tasks running at once (default 10)
#   cpus           : cpus-per-task (default 8)
#   mem            : mem per task (default 16G)
#
# Uses the same genome-selection logic as scripts/07_bakta.sh (QC-passed
# accessions if qc_analysis has run, else every genome in ASSEMBLIES_DIR).
set -euo pipefail
source config.sh

if [[ -s "${QC_ANALYSIS_PASS_FILE}" ]]; then
    N=$(wc -l < "${QC_ANALYSIS_PASS_FILE}")
    echo "[submit_bakta_array] using QC-passed accession list: ${N} genomes"
else
    N=$(find "${ASSEMBLIES_DIR}" -maxdepth 1 -name '*.fna' | wc -l)
    echo "[submit_bakta_array] WARNING: no QC-passed list yet; using all ${N} genomes"
fi

[[ "${N}" -gt 0 ]] || { echo "[submit_bakta_array] ERROR: no genomes found."; exit 1; }

MAX_CONCURRENT="${1:-10}"
CPUS="${2:-8}"
MEM="${3:-16G}"
mkdir -p logs

JOBID=$(sbatch --array=1-${N}%${MAX_CONCURRENT} \
       --cpus-per-task="${CPUS}" --mem="${MEM}" \
       --parsable slurm/bakta_array.slurm)

echo "[submit_bakta_array] Submitted array ${JOBID}: 1-${N}, max ${MAX_CONCURRENT} concurrent"
echo "[submit_bakta_array] Check: squeue -u \$USER"
echo "[submit_bakta_array] Run panaroo/eggnog once ALL tasks finish, e.g.:"
echo "  sbatch --dependency=afterok:${JOBID} --job-name=post_bakta \\"
echo "         --cpus-per-task=64 --mem=80G --partition=exclusive \\"
echo "         slurm/submit.slurm panaroo,eggnog"
