#!/usr/bin/env bash
# =============================================================================
# submit.slurm — one wrapper to run any stage under SLURM. Optional: the plain
# bash pipeline runs fine without SLURM. Override resources on the CLI.
#
#   sbatch --job-name=checkm --cpus-per-task=32 --mem=64G \
#          slurm/submit.slurm checkm
#   sbatch slurm/submit.slurm all
#
# Suggested resources per stage (cpus / mem / time), in run order:
#   download       10 / 50G / 24:00:00      mob_recon  16 / 32G / UNLIMITED
#   checkm         32 / 64G / UNLIMITED     amrfinder  16 / 32G / UNLIMITED
#   filter_qc       4 /  8G / 00:30:00      bakta      16 / 32G / UNLIMITED
#   kleborate      64 / 32G / UNLIMITED     panaroo    32 / 64G / UNLIMITED
#   clonal_groups   4 /  8G / 00:30:00      eggnog     32 / 80G / UNLIMITED
#   qc_analysis     4 / 16G / 01:00:00
#   dereplicate    32 / 64G / UNLIMITED     (run before mob_recon/amrfinder/abricate/bakta;
#                                             slurm/dereplicate.slurm)
#   abricate        4 /  8G / 12:00:00
# kleborate/mob_recon/amrfinder/bakta loop over genomes one at a time. For
# large sets, submit them as a SLURM array (one genome per task) or raise the
# thread count. mob_recon/amrfinder/bakta only process the accessions in
# Results/qc_analysis/qc_passed_accessions.txt once qc_analysis has run;
# dereplicate narrows that list to one genome per cluster, so run it before them.
# =============================================================================
#SBATCH --job-name=kp_stage
#SBATCH --output=logs/%x_%j.log
#SBATCH --error=logs/%x_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --partition=shared         # <-- set to your cluster partition

set -euo pipefail
mkdir -p logs
STAGE="${1:?Usage: sbatch slurm/submit.slurm <stage|all>}"
cd "${SLURM_SUBMIT_DIR:-.}"
bash run_pipeline.sh --stage "${STAGE}"

