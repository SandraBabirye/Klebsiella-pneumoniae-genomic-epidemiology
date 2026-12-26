#!/usr/bin/env bash
# STEP 12 — IQ-TREE: ML tree from Panaroo's core gene alignment
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_IQTREE}"
set -u

THREADS=${SLURM_CPUS_PER_TASK:-${THREADS_IQTREE}}
mkdir -p "${IQTREE_DIR}"

# ── Resolve alignment (prefer the BMGE-filtered one if present) ──────────────
ALIGNMENT="${PANAROO_DIR}/core_gene_alignment_filtered.aln"
if [[ ! -f "${ALIGNMENT}" ]]; then
    ALIGNMENT="${PANAROO_DIR}/core_gene_alignment.aln"
fi
if [[ ! -f "${ALIGNMENT}" ]]; then
    echo "[iqtree] ERROR: no core gene alignment found in ${PANAROO_DIR}"
    echo "[iqtree] (run 'panaroo' first — it must include '-a core --aligner mafft')"
    exit 1
fi

# ── Bootstrap toggle ──────────────────────────────────────────────────────────
BOOTSTRAP_FLAG=()
if [[ "${IQTREE_BOOTSTRAP}" == true ]]; then
    BOOTSTRAP_FLAG=(-B "${IQTREE_BOOTSTRAP_REPLICATES}")
    BOOTSTRAP_LABEL="${IQTREE_BOOTSTRAP_REPLICATES} (ultrafast, -B)"
else
    BOOTSTRAP_LABEL="OFF"
fi

echo "[iqtree] Alignment: ${ALIGNMENT} ($(grep -c '^>' "${ALIGNMENT}") sequences)"
echo "[iqtree] Model: ${IQTREE_MODEL}  |  Bootstrap: ${BOOTSTRAP_LABEL}  |  Threads: ${THREADS}"

iqtree \
    -s "${ALIGNMENT}" \
    -m "${IQTREE_MODEL}" \
    "${BOOTSTRAP_FLAG[@]}" \
    -T "${THREADS}" \
    --prefix "${IQTREE_DIR}/core_tree" \
    -redo

echo "[iqtree] Done. Tree file: ${IQTREE_DIR}/core_tree.treefile"
