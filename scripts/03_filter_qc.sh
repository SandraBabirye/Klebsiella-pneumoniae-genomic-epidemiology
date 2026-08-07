#!/usr/bin/env bash
# STEP 03 — Split genomes into QC pass / fail on CheckM2 thresholds
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
source "${PIPELINE_CONFIG:-${ROOT}/config.sh}"

[[ -n "${MODULE_LOAD}" ]] && module load ${MODULE_LOAD}
unset PYTHONPATH
set +u   # conda's activate/deactivate scripts reference unset vars
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ENV_FILTER}"
set -u

REPORT="${CHECKM_DIR}/quality_report.tsv"
if [[ ! -f "${REPORT}" ]]; then
    echo "[filter_qc] ERROR: ${REPORT} not found (run 'checkm' first)"
    exit 1
fi

mkdir -p "${FILTER_QC_DIR}"
echo "[filter_qc] completeness >= ${COMPLETENESS_THRESHOLD}%, contamination <= ${CONTAMINATION_THRESHOLD}%"

python3 - << PYEOF
import pandas as pd, sys

qc = pd.read_csv("${REPORT}", sep="\t")
comp_min = ${COMPLETENESS_THRESHOLD}
cont_max = ${CONTAMINATION_THRESHOLD}

passed = qc[(qc["Completeness"] >= comp_min) & (qc["Contamination"] <= cont_max)]
failed = qc[~qc.index.isin(passed.index)].copy()

passed["Name"].to_csv("${QC_PASS_FILE}", index=False, header=False)
failed["Name"].to_csv("${QC_FAIL_FILE}", index=False, header=False)
passed.to_csv("${FILTER_QC_DIR}/qc_pass_details.tsv", sep="\t", index=False)
failed.to_csv("${FILTER_QC_DIR}/qc_fail_details.tsv", sep="\t", index=False)

print(f"[filter_qc] total={len(qc)} pass={len(passed)} fail={len(failed)}")
if len(passed) == 0:
    sys.exit("[filter_qc] ERROR: 0 genomes passed QC — check thresholds")
PYEOF

echo "[filter_qc] Done. Pass list: ${QC_PASS_FILE}"
