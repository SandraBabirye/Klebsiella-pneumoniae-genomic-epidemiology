#!/usr/bin/env bash
# export_envs.sh — export every conda env this pipeline uses to Conda_env/*.yml
#
# Usage: bash export_envs.sh [--config file]
#
# Reads the ENV_* variable names straight from config.sh, so it stays in
# sync automatically as environments are added/renamed there.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
CONFIG="${ROOT}/config.sh"
[[ "${1:-}" == "--config" ]] && CONFIG="$2"

source "${CONFIG}"

OUT_DIR="${PROJECT_DIR:-$(pwd)}/Conda_env"
mkdir -p "${OUT_DIR}"

# ── All conda envs the pipeline references, deduplicated ────────────────────
ENVS=$(printf '%s\n' \
    "${ENV_DOWNLOAD}" "${ENV_CHECKM}" "${ENV_FILTER}" "${ENV_KLEBORATE}" \
    "${ENV_MOB}" "${ENV_AMR}" "${ENV_BAKTA}" "${ENV_PANAROO}" \
    "${ENV_EGGNOG}" "${ENV_IQTREE}"  "${ENV_CLONAL}" "${ENV_QC}" \
    | sort -u)

echo "[export_envs] Exporting to ${OUT_DIR}/"
for ENV in ${ENVS}; do
    if ! conda env list | awk '{print $1}' | grep -qx "${ENV}"; then
        echo "[export_envs] WARNING: env '${ENV}' not found, skipping"
        continue
    fi
    echo "[export_envs] ${ENV} -> ${OUT_DIR}/${ENV}.yml"
    conda env export -n "${ENV}" --no-builds > "${OUT_DIR}/${ENV}.yml"
done

echo "[export_envs] Done. $(ls "${OUT_DIR}" | wc -l) file(s) in ${OUT_DIR}/"
