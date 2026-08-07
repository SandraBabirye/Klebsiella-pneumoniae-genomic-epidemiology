#!/usr/bin/env bash
# STEP 01 — Download assemblies from NCBI and rename to <accession>.fna
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

# ── Activate environment ─────────────────────────────────────────────────────
[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_DOWNLOAD}"
set -u

mkdir -p "${ASSEMBLIES_DIR}"

if [[ ! -f "${ACCESSIONS_FILE}" ]]; then
    echo "[download] ERROR: accessions file not found: ${ACCESSIONS_FILE}"
    exit 1
fi

# ── Download ─────────────────────────────────────────────────────────────────
echo "[download] Downloading genomes from ${ACCESSIONS_FILE}"
datasets download genome accession \
    --inputfile "${ACCESSIONS_FILE}" \
    --include genome \
    --filename "${DOWNLOAD_ZIP}"

echo "[download] Unzipping"
unzip -o "${DOWNLOAD_ZIP}" -d "${PROJECT_DIR}/ncbi_tmp"

# ── Rename: ncbi_dataset/data/<accession>/<accession>_genomic.fna ────────────
echo "[download] Renaming to <accession>.fna"
find "${PROJECT_DIR}/ncbi_tmp/ncbi_dataset/data/" -name "*_genomic.fna" | while read -r f; do
    acc=$(basename "$(dirname "$f")")
    [[ -f "${ASSEMBLIES_DIR}/${acc}.fna" ]] || cp "$f" "${ASSEMBLIES_DIR}/${acc}.fna"
done

echo "[download] Done: $(ls "${ASSEMBLIES_DIR}"/*.fna 2>/dev/null | wc -l) genomes"
