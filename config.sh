#!/usr/bin/env bash
# =============================================================================
# config.sh — all pipeline defaults. Edit here, not in the stage scripts.
# =============================================================================

# ── Project layout ───────────────────────────────────────────────────────────
PROJECT_DIR="${PROJECT_DIR:-$(pwd)}"
ASSEMBLIES_DIR="${PROJECT_DIR}/Data/Test_assemblies/renamed"   # input <accession>.fna
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_DIR}/Results}"
LOGS_DIR="${LOGS_DIR:-${PROJECT_DIR}/logs}"

# ── Conda / modules ──────────────────────────────────────────────────────────
# MODULE_LOAD: module(s) to load first (leave empty on clusters without Lmod).
MODULE_LOAD="${MODULE_LOAD:-}"                 # e.g. "anaconda/2024.10"

# Conda environment names (one per tool)
ENV_DOWNLOAD="ncbi_datasets"
ENV_CHECKM="checkm2"
ENV_FILTER="checkm2"
ENV_KLEBORATE="klebsiella_analysis"
ENV_MOB="mob_suite_env"
ENV_AMR="amrfinder"
ENV_BAKTA="bakta_env"
ENV_PANAROO="panaroo"
ENV_EGGNOG="eggnog"
ENV_IQTREE="iqtree2"
ENV_CLONAL="klebsiella_analysis"   # stdlib-only script; any env with python3 works
ENV_QC="klebsiella_analysis"       # needs pandas + matplotlib —
                            # if missing: conda install -n klebsiella_analysis -c conda-forge pandas matplotlib

# ── Threads (SLURM_CPUS_PER_TASK overrides these when set) ────────────────────
THREADS_DOWNLOAD=10
THREADS_CHECKM=32
THREADS_FILTER=4
THREADS_KLEBORATE=64
THREADS_MOB=8
THREADS_AMR=16
THREADS_BAKTA=16
THREADS_PANAROO=32
THREADS_EGGNOG=32
THREADS_IQTREE=64

# ── Stage 01: download ───────────────────────────────────────────────────────
ACCESSIONS_FILE="${PROJECT_DIR}/test_accessions_africa.txt"
DOWNLOAD_ZIP="${PROJECT_DIR}/Data/africa_genomes.zip"

# ── Stage 02: CheckM2 ────────────────────────────────────────────────────────
CHECKM_DIR="${RESULTS_DIR}/checkm2"

# ── Stage 03: QC filter ──────────────────────────────────────────────────────
COMPLETENESS_THRESHOLD=95
CONTAMINATION_THRESHOLD=10
FILTER_QC_DIR="${RESULTS_DIR}/filter_qc"
QC_PASS_FILE="${FILTER_QC_DIR}/qc_pass_accessions.txt"
QC_FAIL_FILE="${FILTER_QC_DIR}/qc_fail_accessions.txt"

# ── Stage 04: Kleborate ──────────────────────────────────────────────────────
KLEBORATE_DIR="${RESULTS_DIR}/kleborate"
KLEBORATE_PREFIX="kpsc"    # NOTE: with preset "kpsc" Kleborate always writes
                            # klebsiella_pneumo_complex_output.txt (fixed name,
                            # not derived from this value) — KLEBORATE_OUTPUT
                            # below assumes that filename.
KLEBORATE_OUTPUT="${KLEBORATE_DIR}/klebsiella_pneumo_complex_output.txt"

# ── Stage 05: mob_recon ──────────────────────────────────────────────────────
MOB_DIR="${RESULTS_DIR}/mob_recon"

# ── Stage 06: AMRFinderPlus ──────────────────────────────────────────────────
AMR_DIR="${RESULTS_DIR}/amrfinder"
AMR_ORGANISM="Klebsiella_pneumoniae"
AMR_DB="${PROJECT_DIR}/Databases/amrfinderplus-db/latest" # path to a pre-downloaded DB (e.g. Databases/amrfinderplus-db);
# leave empty to let amrfinder use/update its own default DB
#AMR_DB=""
AMR_UPDATE_DB=true         # ignored when AMR_DB is set

# ── Stage 07: Bakta ──────────────────────────────────────────────────────────
BAKTA_DB="${PROJECT_DIR}/Databases/db"
BAKTA_DIR="${RESULTS_DIR}/bakta"
BAKTA_GENUS="Klebsiella"
BAKTA_SPECIES="pneumoniae"
BAKTA_GRAM="-"

# ── Stage 08: Panaroo (pangenome, runs on Bakta's .gff3 outputs) ─────────────
PANAROO_DIR="${RESULTS_DIR}/panaroo"
PANAROO_CLEAN_MODE="strict"       # strict | moderate | sensitive
PANAROO_CORE_THRESHOLD="0.98" # Core-genome sample threshold (default=0.95)

# ── Stage 09: eggNOG-mapper (runs on Panaroo's pangenome reference) ──────────
EGGNOG_DB="${PROJECT_DIR}/eggnog_db"
EGGNOG_INPUT_FA="${PANAROO_DIR}/pan_genome_reference.fa"   # Panaroo's output
EGGNOG_DIR="${RESULTS_DIR}/eggnog"
EGGNOG_PREFIX="kp"
EGGNOG_ITYPE="CDS"
EGGNOG_TRANS_TABLE=11

# ── Stage 10: clonal group assignment (runs on Kleborate's output) ───────────
CLONAL_DIR="${RESULTS_DIR}/clonal_groups"
CLONAL_PROFILES="${PROJECT_DIR}/klebsiella_profiles.txt"   # PubMLST profiles
                            # table; leave empty to fall back to profiles
                            # derived from the input data (less accurate)
CLONAL_SLV_RESCUE=true     # false = keep singletons as their own ST; don't
                            # merge single-locus variants into a nearby CG

# ── Stage 11: QC analysis & final dataset curation ────────────────────────────
# Final richer QC (assembly size/contigs/N50/completeness/contamination/
# species) + attrition funnel + curated exports. Runs AFTER filter_qc,
# kleborate, and clonal_groups — it does not gate any other stage.
METADATA_FILE="${PROJECT_DIR}/kpneumo_africa_metadata.tsv"   # your sample metadata
QC_ANALYSIS_DIR="${RESULTS_DIR}/qc_analysis"
QC_ANALYSIS_PASS_FILE="${QC_ANALYSIS_DIR}/qc_passed_accessions.txt"
# ^ distinct from QC_PASS_FILE above (filter_qc's early, cheap list). This is
# the final, richer list — mob_recon/amrfinder/bakta read THIS one and only
# process these accessions once qc_analysis has run (see those stage scripts).

# ── Stage 12: IQ-TREE (ML tree from Panaroo's core gene alignment) ───────────
IQTREE_DIR="${RESULTS_DIR}/iqtree"
IQTREE_MODEL="GTR+G"
IQTREE_BOOTSTRAP=false           # true = ultrafast bootstrap (-B), false = none
IQTREE_BOOTSTRAP_REPLICATES=1000
