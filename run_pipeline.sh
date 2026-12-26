#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — run one, several, or all pipeline stages.
# Defaults live in config.sh.
#
#   bash run_pipeline.sh --stage checkm
#   bash run_pipeline.sh --stage download,checkm
#   bash run_pipeline.sh --stage dereplicate
#   bash run_pipeline.sh --stage all
# =============================================================================
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
CONFIG="${ROOT}/config.sh"
ALL="download checkm filter_qc kleborate clonal_groups qc_analysis dereplicate mob_recon amrfinder abricate bakta panaroo iqtree eggnog"

usage() {
    echo "Usage: bash run_pipeline.sh --stage <name[,name...]|all> [--config file]"
    echo "Stages (run in this order): ${ALL}"
}

# Map a stage name to its script (empty = invalid stage).
script_for() {
    case "$1" in
        download)      echo "01_download.sh"      ;;
        checkm)        echo "02_checkm.sh"        ;;
        filter_qc)     echo "03_filter_qc.sh"     ;;
        kleborate)     echo "04_kleborate.sh"     ;;
        mob_recon)     echo "05_mob_recon.sh"     ;;
        amrfinder)     echo "06_amrfinder.sh"     ;;
        bakta)         echo "07_bakta.sh"         ;;
        panaroo)       echo "08_panaroo.sh"       ;;
        eggnog)        echo "09_eggnog.sh"        ;;
        clonal_groups) echo "10_clonal_groups.sh" ;;
        qc_analysis)   echo "11_qc_analysis.sh"   ;;
        iqtree)        echo "12_iqtree.sh"        ;;
        dereplicate)   echo "13_dereplicate.sh"   ;;
        abricate)      echo "14_abricate.sh"      ;;
        *)             echo ""                    ;;
    esac
}

# ── Parse arguments ──────────────────────────────────────────────────────────
STAGES=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --stage)  STAGES="$2"; shift 2 ;;
        --config) CONFIG="$2"; shift 2 ;;
        --list)   echo "Stages (in run order): ${ALL}"; exit 0 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1"; usage; exit 1 ;;
    esac
done
[[ -z "${STAGES}" ]] && { usage; exit 1; }

# Heads-up if this looks like a login node (no active SLURM allocation): some
# tools crash with "Illegal instruction" there. See README > Troubleshooting.
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    echo "NOTE: no active SLURM allocation detected. If tools crash with"
    echo "'Illegal instruction', run this inside 'srun --pty bash' or via sbatch."
fi

# ── Load config, prepare dirs ────────────────────────────────────────────────
export PIPELINE_CONFIG="${CONFIG}"
source "${CONFIG}"
mkdir -p "${LOGS_DIR}" "${RESULTS_DIR}"

[[ "${STAGES}" == "all" ]] && STAGES="${ALL// /,}"
IFS=',' read -ra REQUESTED <<< "${STAGES}"

# Validate stage names before running anything.
for s in "${REQUESTED[@]}"; do
    [[ -n "$(script_for "$s")" ]] || { echo "Unknown stage: $s"; usage; exit 1; }
done

# ── Run requested stages in canonical order ──────────────────────────────────
for stage in ${ALL}; do
    for want in "${REQUESTED[@]}"; do
        [[ "${stage}" == "${want}" ]] || continue
        echo "=== [${stage}] $(date '+%F %T') ==="
        bash "${ROOT}/scripts/$(script_for "$stage")"
    done
done
echo "=== Pipeline finished: ${REQUESTED[*]} ==="
