# KP-Africa Pipeline

A config-driven, HPC-agnostic pipeline for comparative genomics of *Klebsiella pneumoniae*.
Download assemblies from NCBI, QC them with CheckM2, and run annotation, typing,
plasmid reconstruction, AMR screening, and functional annotation — each as an
independently selectable **stage**.

The pipeline is plain Bash. It runs directly (`bash run_pipeline.sh ...`) on any
machine, or under SLURM via one wrapper. There is no SLURM dependency in the
stage logic, so it ports to other schedulers or a laptop unchanged.

## Stages

| Stage | Tool | Purpose | Conda env |
|-------|------|---------|-----------|
| `download`  | NCBI `datasets` | Fetch assemblies by accession → `<acc>.fna` | `ncbi_datasets` |
| `checkm`    | CheckM2 | Completeness / contamination | `checkm2` |
| `filter_qc` | pandas | Early, cheap pass/fail on thresholds (informational only) | `checkm2` |
| `kleborate` | Kleborate | KpSC typing (MLST, K/O loci, virulence, AMR) — runs on ALL genomes | `klebsiella_analysis` |
| `clonal_groups` | `assign_clonal_groups.py` | Literature-grounded CG assignment from Kleborate's ST calls | `klebsiella_analysis` |
| `qc_analysis`   | `qc_analysis_pipeline.py` | Final multi-criteria QC; writes the accession list every stage below reads | `klebsiella_analysis` |
| `mob_recon` | MOB-suite | Plasmid reconstruction (QC-passed genomes only) | `mob_suite_env` |
| `amrfinder` | AMRFinderPlus | AMR / virulence gene screen (QC-passed genomes only) | `amrfinder` |
| `bakta`     | Bakta | Genome annotation (QC-passed genomes only) | `bakta_env` |
| `panaroo`   | Panaroo | Pangenome analysis + core gene alignment (uses Bakta's `.gff3` outputs) | `panaroo_env` |
| `iqtree`    | IQ-TREE 2 | ML tree from Panaroo's core gene alignment; optional ultrafast bootstrap | `iqtree2` |
| `eggnog`    | eggNOG-mapper | Functional annotation of Panaroo's pangenome reference FASTA | `eggnog` |

Per-genome stages (`mob_recon`, `amrfinder`, `bakta`) loop over genomes one
at a time. `mob_recon` and `amrfinder` skip a genome if its output already
exists, so they're resumable. **`bakta` always re-runs every genome** (no
skip-if-done) — this is deliberate, so a rerun after e.g. updating the
AMRFinderPlus database always reflects the current state rather than a
cached result; delete `Results/bakta/<accession>/` first if you only want to
redo one genome. For large sets, submit these as a SLURM array (one genome
per task — see `submit_bakta_array.sh` below) or raise their thread count in
`config.sh`.

**QC gating.** `kleborate` always runs on every genome in `ASSEMBLIES_DIR` —
its species/ST calls are themselves an input to QC. `clonal_groups` then runs
on Kleborate's output, and `qc_analysis` combines CheckM2 + Kleborate +
`clonal_groups` + your metadata TSV (`METADATA_FILE` in `config.sh`) into a
final multi-criteria pass/fail (assembly size, contigs, N50, completeness,
contamination, species) and writes `Results/qc_analysis/qc_passed_accessions.txt`.
`mob_recon`, `amrfinder`, and `bakta` each check for that file at the start of
their run: **if it exists, they process only those accessions; if it doesn't
exist yet (e.g. you're testing a stage in isolation), they fall back to every
genome in `ASSEMBLIES_DIR` with a warning.** `panaroo` and `eggnog` inherit the
filtering automatically since they only see what `bakta` actually annotated.

`filter_qc` (the early completeness/contamination check right after `checkm`)
is unaffected by any of this — it remains a fast, informational sanity check
and does not gate any stage.

`panaroo` depends on `bakta` (needs its `.gff3` outputs) and runs with
`-a core --aligner mafft`, so it also produces `core_gene_alignment.aln` /
`core_gene_alignment_filtered.aln`, not just the pangenome reference FASTA.
`iqtree` depends on `panaroo`'s alignment; `eggnog` depends separately on
`panaroo`'s `pan_genome_reference.fa`. `iqtree` and `eggnog` don't depend on
each other — both just need `panaroo` done first.

`iqtree`'s bootstrap is a config toggle, not a separate stage:
`IQTREE_BOOTSTRAP=false` (default) runs plain ML with no bootstrap;
`IQTREE_BOOTSTRAP=true` adds ultrafast bootstrap at
`IQTREE_BOOTSTRAP_REPLICATES` (default 1000, via `-B`).

## Requirements

- Bash ≥ 4, `python3` + `pandas` (for `filter_qc`), Conda/Mamba.
- One Conda environment per tool (names configurable in `config.sh`).

### Recommended: recreate the exact tested environments

`Conda_env/` ships one `.yml` per environment, exported directly from the
environments this pipeline was tested with (`bash export_envs.sh` — see
below). Recreate each with:
```bash
conda env create -f Conda_env/ncbi_datasets.yml
conda env create -f Conda_env/checkm2.yml
conda env create -f Conda_env/bakta_env.yml
conda env create -f Conda_env/panaroo_env.yml
conda env create -f Conda_env/klebsiella_analysis.yml
conda env create -f Conda_env/mob_suite_env.yml
conda env create -f Conda_env/amrfinder.yml
conda env create -f Conda_env/eggnog.yml
```
Each `.yml`'s `name:` field matches the env name conda creates it under, which
should already match the `ENV_*` values in `config.sh` — if you rename an env
on creation, update `config.sh` to match.

### Alternative: build fresh from bioconda

If you'd rather not use the shipped ymls (e.g. different OS/architecture),
build each environment yourself:
```bash
mamba create -n checkm2   -c bioconda checkm2
mamba create -n bakta_env -c bioconda bakta
mamba create -n panaroo_env -c bioconda panaroo
mamba create -n klebsiella_analysis -c bioconda kleborate
mamba create -n mob_suite_env -c bioconda mob_suite
mamba create -n amrfinder -c bioconda ncbi-amrfinderplus
mamba create -n eggnog    -c bioconda eggnog-mapper
mamba create -n iqtree2   -c bioconda iqtree
mamba create -n ncbi_datasets -c conda-forge ncbi-datasets-cli
```

`clonal_groups` and `qc_analysis` use the `klebsiella_analysis` env
(`ENV_CLONAL`/`ENV_QC` in `config.sh`). `qc_analysis` needs pandas and
matplotlib there:
```bash
conda install -n klebsiella_analysis -c conda-forge pandas matplotlib
```

`qc_analysis` needs a sample metadata TSV (`METADATA_FILE` in `config.sh`) —
supply your own; the pipeline doesn't generate one. `clonal_groups` optionally
uses a PubMLST Klebsiella profiles table (`CLONAL_PROFILES`) for more accurate
single-locus-variant rescue:
```bash
curl "https://bigsdb.pasteur.fr/api/db/pubmlst_klebsiella_seqdef/schemes/1/profiles_csv" \
     -o klebsiella_profiles.txt
```

### Databases (Bakta, AMRFinderPlus, eggNOG-mapper)

All three are large, external, and not shipped with the pipeline. Download
each once, then point `config.sh` at where you put it.

**Bakta** — official downloader, `light` (~1.3GB compressed / ~4GB
uncompressed) or `full` (~30GB / ~84GB; better annotation coverage,
recommended if you have the space):
```bash
conda activate bakta_env
bakta_db download --output Databases/db --type full
```
Sets `BAKTA_DB="${PROJECT_DIR}/Databases/db/db-full"` (or `db-light`) in
`config.sh`. Bakta also needs its own internal AMRFinderPlus database set up
once, in a subfolder of the same path (see Troubleshooting below for the
version-mismatch issue this can hit later):
```bash
amrfinder_update --force_update --database Databases/db/db-full/amrfinderplus-db
```

**AMRFinderPlus** (the standalone `amrfinder` stage — separate from Bakta's
internal copy above) — by default `amrfinder -u` auto-manages its own DB
inside the conda env, no setup needed. To pin a specific, persistent copy
instead (recommended for reproducibility — matches `AMR_DB` in `config.sh`):
```bash
conda activate amrfinder
amrfinder_update --force_update --database Databases/amrfinderplus-db
```
Then set `AMR_DB="${PROJECT_DIR}/Databases/amrfinderplus-db/latest"` in
`config.sh` (must point at the versioned `latest` symlink, not its parent —
see Troubleshooting).

**eggNOG-mapper** — official downloader, needs outbound internet access
(run on the login node, not a compute node). The target directory must
already exist (the script won't create it):
```bash
conda activate eggnog
mkdir -p Databases/eggnog_db
download_eggnog_data.py --data_dir Databases/eggnog_db -y
```
`-y` answers yes to all three prompts (main annotation DB, taxonomic DB,
DIAMOND DB) so it runs non-interactively. Sets
`EGGNOG_DB="${PROJECT_DIR}/Databases/eggnog_db"` in `config.sh`.

⚠️ eggNOG-mapper's GitHub `main` branch is now **v3**, explicitly marked
"not officially released" — it targets a different, incompatible database
(eggNOG v7, not v5) and no longer bundles DIAMOND. This pipeline is built
against the **stable v2 line** (what `mamba install -c bioconda
eggnog-mapper` actually gives you). If installing via `pip` instead of
conda, pin it explicitly: `pip install eggnog-mapper==2.1.15` — a bare
`pip install eggnog-mapper` may install v3 and silently break compatibility
with `EGGNOG_DB`'s expected file layout and the `09_eggnog.sh` stage's flags.
eggNOG-mapper's own docs confirm this directly: anyone working with eggNOG
v5 databases should stick to the v2 branch or pin `eggnog-mapper==2.1.15`
from PyPI — v5 (what `download_eggnog_data.py` fetches by default on the
stable v2 line) is exactly what this pipeline expects;
`emapper.py --version --data_dir <EGGNOG_DB>` should report matching
`Expected`/`Installed` DB versions once set up.

### Regenerating the shipped ymls

If you change or update an environment, re-export it so `Conda_env/` stays
current before committing:
```bash
bash export_envs.sh
```
Writes one `.yml` per environment to `Conda_env/` (reads env names straight
from `config.sh`, so it stays in sync as environments change). Skips any env
that isn't installed yet rather than failing.

## Quick start

```bash
git clone <your-repo-url> && cd kp-pipeline

# 1. Edit paths, thresholds, thread counts, env names:
nano config.sh

# 2. Run a single stage, several, or all:
bash run_pipeline.sh --stage checkm
bash run_pipeline.sh --stage download,checkm,filter_qc
bash run_pipeline.sh --stage all

bash run_pipeline.sh --list          # show stages
bash run_pipeline.sh --help
```

Stages requested together always execute in canonical order (the table above),
regardless of how you list them.

## Configuration

All defaults live in **`config.sh`** — paths, QC thresholds, thread counts,
Conda env names, and database locations. Nothing needs editing inside the stage
scripts. Point to an alternative config with `--config`:

```bash
bash run_pipeline.sh --config configs/run2.sh --stage all
```

Key settings: `ASSEMBLIES_DIR` (input genomes), `RESULTS_DIR`, the
`COMPLETENESS_THRESHOLD` / `CONTAMINATION_THRESHOLD` QC cutoffs, per-stage
`THREADS_*`, and the `*_DB` / `EGGNOG_INPUT_FA` paths.

On clusters using environment modules, set `MODULE_LOAD="anaconda/2024.10"`;
leave it empty otherwise. `CONDA_BASE` is auto-detected if blank.

## Running under SLURM

`slurm/submit.slurm` runs any stage; override resources on the command line:

```bash
sbatch --job-name=checkm --cpus-per-task=32 --mem=64G slurm/submit.slurm checkm
sbatch slurm/submit.slurm all
```

Per-stage resource suggestions are in the header of that file. `SLURM_CPUS_PER_TASK`
automatically overrides the thread counts from `config.sh` when present.

### Running Bakta as a SLURM array

`bakta` is the slowest per-genome stage. Instead of looping through every
genome inside one job (`slurm/submit.slurm bakta`), you can run it as a SLURM
**array** — one genome per array task, many tasks running concurrently on a
shared partition:
```bash
bash submit_bakta_array.sh [max_concurrent] [cpus] [mem]
bash submit_bakta_array.sh 10 8 16G   # e.g. 10 genomes at once, 8 cpus/16G each
```
This computes the genome count for you (same QC-passed-accessions logic as
`scripts/07_bakta.sh`) and submits `slurm/bakta_array.slurm` with the correct
`--array=1-N%max_concurrent` range — SLURM can't compute that range itself,
so it has to happen at submit time. Each array task independently skips
genomes that already have a completed `.tsv`, so it's safe to resubmit.

`panaroo` and `eggnog` need every Bakta task finished first. Chain them with
a dependency so they only start once the whole array succeeds:
```bash
sbatch --dependency=afterok:<array_job_id> --job-name=post_bakta \
       --cpus-per-task=64 --mem=80G --partition=exclusive \
       slurm/submit.slurm panaroo,eggnog
```
(`submit_bakta_array.sh` prints this command with the job ID already filled
in.) `afterok` requires *all* array tasks to succeed; use `afterany` instead
if you'd rather proceed even if a few individual genomes failed.

## Layout

```
kp-pipeline/
├── config.sh              # all defaults
├── run_pipeline.sh        # driver: --stage / --config / --list
├── export_envs.sh         # export conda envs to Conda_env/*.yml
├── submit_bakta_array.sh  # submit Bakta as a SLURM array job
├── scripts/               # self-contained stage scripts (01–12, run order below)
├── R_scripts/             # independent R analysis suite (see below, not wired into run_pipeline.sh)
├── Python_scripts/        # independent Python analysis scripts (same)
├── slurm/
│   ├── submit.slurm       # generic SLURM wrapper for any stage
│   └── bakta_array.slurm  # array task script (one genome per task)
├── Conda_env/             # exported environment .yml files
└── Results/               # per-stage outputs (created at runtime)
```

## Outputs

Under `RESULTS_DIR`: `checkm2/quality_report.tsv`; `filter_qc/qc_pass_accessions.txt`
+ detail tables; `bakta/<sample>/`; `panaroo/pan_genome_reference.fa` +
`core_gene_alignment_filtered.aln` + gene presence/absence tables; `iqtree/core_tree.treefile`
+ `.iqtree` report; `kleborate/`; `mob_recon/` with a merged `summary/`;
`amrfinder/all_amrfinder_results.tsv`; `eggnog/`; `clonal_groups/cg_assignments.tsv`
+ `cg_summary.tsv`; `qc_analysis/` with `metadata_qc_passed.tsv`,
`kleborate_qc_passed.tsv`, and attrition/species-composition plots.

## Independent analysis scripts

These are **not** wired into `run_pipeline.sh` — they're standalone R/Python
scripts, kept in `R_scripts/` and `Python_scripts/`, that you run manually
after the pipeline has produced its outputs, mainly consuming `qc_analysis`'s
exports (`kleborate_qc_passed.tsv` / `metadata_qc_passed.tsv`) plus the merged
AMRFinder/MOB-suite/eggNOG tables. Several hard-code input paths (e.g.
`Results/QC_results/...`, `Results/Kleborate_analysis/...`) that don't
automatically match this pipeline's own output folder names — check each
script's config block/header and adjust paths or symlink accordingly before
running.

### R vaccine-coverage suite (`R_scripts/`)

Run in order via the master runner, from the project root:
```bash
Rscript R_scripts/run_all.R
```
```r
install.packages(c("dplyr","tidyr","readr","stringr","forcats","scales",
  "purrr","ggplot2","patchwork","VennDiagram","brms","posterior",
  "bayesplot","tidybayes","binom"))
```

| Script | Purpose | Key output |
|---|---|---|
| `R_scripts/00_utils.R` | Shared theme, palettes, save helpers, Region lookup — sourced by every other script | — |
| `R_scripts/01_prep_and_diversity.R` | Cleans Kaptive K/O calls, assigns Region, computes locus diversity | `metadata_clean.rds` |
| `R_scripts/02_coverage_curves.R` | Cumulative K/O-locus coverage curves by clinical subgroup | `K/O_locus_coverage_bootstrap.csv` + figures |
| `R_scripts/03_vaccine_coverage.R` | O/K antigen vaccine-coverage tables and figures | `metadata_with_vaccine_flags.rds`, Fig1–Fig7 |
| `R_scripts/04_bayesian_vaccine_coverage.R` | brms hierarchical models of coverage (by region/lineage/ST/AMR/year) | cached in `models_bayesian/` |
| `R_scripts/05_geographic_analysis.R` | Region/country coverage forests, country-level clonal expansion | `C_*.csv`, FigC1–FigC5 |
| `R_scripts/06_within_type_gene_conservation.R` | Within-locus gene conservation from Kaptive per-gene output | `kaptive_gene_level.rds`, FigF1/FigF2 |
| `R_scripts/07_pangenome_cazy_enrichment.R` | Pangenome diversity under each K/O gene; CAZy enrichment by K-type | needs a `gene_presence_absence.Rtab` |

### Standalone R scripts (`R_scripts/`, run individually — not part of `run_all.R`)

| Script | Purpose | Inputs |
|---|---|---|
| `R_scripts/fig1_geographic_distribution.R` | Africa choropleth + ST/source/AST panel figure (ggprism style) | `metadata_qc_passed.csv`, `kleborate_qc_passed.csv` |
| `R_scripts/Function_analysisv2.R` | Pangenome + eggNOG functional analysis: accessory-vs-core enrichment (COG/CAZy, Fisher + BH/Bonferroni), Heaps' law openness, GT/GH family K-type specificity | Panaroo gene presence/absence, eggNOG annotations, Kleborate metadata |
| `R_scripts/genetic_environmnet_analysis.R` | Genomic neighborhood plots (gggenes) around target AMR genes, using AMRFinder + ISEScan + MOB-suite together | `all_amrfinder_results.tsv`, ISEScan CSV, `all_contig_report.txt` |
| `R_scripts/plasmid_replicon_analysis.R` | Plasmid biology by pathotype, ST×replicon enrichment, replicon co-occurrence network, priority AMR-gene × replicon analysis | `all_mobtyper_results.txt`, `all_contig_report.txt`, `all_amrfinder_results.tsv`, Kleborate metadata |
| `R_scripts/multipanel_figures.R` | Composites pre-rendered PNG panels (e.g. from `Python_scripts/temporal_dynamics.py`) into multi-panel figures | PNGs under `Results/Temporal_dynamics/` |
| `R_scripts/effect_size_temporal.R` | R equivalent of `temporal_dynamics.py`'s effect-size forest plot + drug-class dumbbell chart, plus a spatial companion (resistance/clone/key-resistance by region, region×period heatmap) | Kleborate+metadata TSV, Kleborate hAMRonization AMR report (same two inputs as `temporal_dynamics.py`) |

### Standalone Python scripts (`Python_scripts/`)

| Script | Purpose | Run |
|---|---|---|
| `Python_scripts/kleborate_analysis.py` | Publication figures from Kleborate + metadata: resistance/virulence-by-ST, genotype heatmap, pathotype classification, ST/CG→K→O alluvial diagrams | `python3 Python_scripts/kleborate_analysis.py --kleborate_tsv kleborate_qc_passed.tsv --metadata_tsv metadata_qc_passed.tsv --output_dir <dir>` |
| `Python_scripts/temporal_dynamics.py` | AMR/virulence trends over time-period bins: ARG raincloud, resistance-score trends, drug-class prevalence, virulence-gene carriage | `python3 Python_scripts/temporal_dynamics.py -i metadata_with_pathotype_cg.tsv -a <hAMRonization_report> -o <dir>` (both inputs required) |

## Troubleshooting

**`unbound variable` on a config value (e.g. `AMR_DB: unbound variable`)**
Your `config.sh` is out of date and missing a variable a stage script expects.
Diff it against the version in this repo and add the missing line.

**`conda activate` fails with `CONDA_BACKUP_CXX: unbound variable` or similar**
Conda's own activate/deactivate scripts reference internal variables that
aren't always set, which conflicts with this pipeline's `set -u`. Each stage
script already wraps conda activation in `set +u` / `set -u` for this reason —
if you still hit it, your conda install may need updating.

**Bakta: `PilerCR could not be executed`**
Bakta shells out to PilerCR for CRISPR detection. Either install it into the
Bakta env (`conda install -c bioconda pilercr` inside `bakta_env`), or set
`BAKTA_SKIP_CRISPR=true` in `config.sh` to skip CRISPR detection entirely.

**Bakta fails partway through with `amrfinder error! error code: 1 ... try 'amrfinder_update --force_update'`**
This is Bakta's own *internal* AMRFinderPlus expert-system check (separate
from the pipeline's standalone `amrfinder` stage) — it uses the
`amrfinderplus-db` subfolder inside `BAKTA_DB` (from Bakta's `db.tar.xz`), and
that database can fall out of sync with the AMRFinderPlus binary bundled in
`bakta_env`. Fix, exactly as the error suggests — run from the project root
(reads the DB path straight out of `config.sh`, since `$BAKTA_DB` isn't set
in a plain shell the way it is inside a stage script):
```bash
conda activate bakta_env
amrfinder_update --force_update \
  --database "$(grep '^BAKTA_DB=' config.sh | cut -d'"' -f2)/amrfinderplus-db"
```
Needs outbound internet access to NCBI — run it on the login node, not a
compute node (this is a small download, not compute-heavy, so the login node
is fine here). No `config.sh` changes needed: this DB is auto-detected as a
subfolder of `BAKTA_DB`.

If only specific genomes hit this (rather than all of them), check which
ones before deciding whether to re-run:
```bash
grep -l "AMR expert system failed" Results/bakta/*/*.log
```
A `WARNING` in that log (rather than a full crash/traceback) means Bakta
caught the failure and finished the annotation anyway, just without its own
AMR-expert-system layer for that genome — your dedicated `amrfinder` stage
still covers AMR fully and independently, so this is often safe to leave as
is. To backfill it for a specific genome after updating the database:
```bash
rm -rf Results/bakta/<accession>
bash run_pipeline.sh --stage bakta
```

**`Illegal instruction (core dumped)` running any tool (pilercr, mob_recon, etc.)**
This means the binary was compiled for CPU instructions (commonly AVX2/AVX-512)
that the machine you're on doesn't support. On a cluster, this usually means
**you're running on the login node instead of a compute node** — login nodes
are often older/smaller hardware than what the scheduler allocates. Check:
```bash
lscpu | grep -i flags | tr ' ' '\n' | grep -E 'avx2|avx512'
```
If empty, don't run pipeline stages directly on that shell. Always go through
an interactive allocation or `sbatch`:
```bash
srun --cpus-per-task=8 --mem=16G --time=01:00:00 --partition=shared --pty bash
# or:
sbatch --job-name=bakta --cpus-per-task=16 --mem=32G slurm/submit.slurm bakta
```

**A per-genome stage (`bakta`/`mob_recon`/`amrfinder`) reports `FAILED <sample>`**
Check that sample's own log before assuming a config problem:
```bash
cat Results/<stage>/<sample>/mob_recon.log        # or the stage's own log file
```
The most common cause is the CPU/login-node issue above.

**mob_recon: `shutil.rmtree` traceback failing at `os.rmdir`**
Caused by writing a log file *inside* the same directory mob_recon's `--force`
deletes and recreates. On NFS-mounted shared storage, a file still open for
writing can't be fully unlinked — NFS leaves a hidden `.nfsXXXXXX` placeholder
behind, so the directory looks "not empty" and `rmtree` fails. `mob_recon`'s
output now streams straight to stdout/stderr (captured in the job's own
`logs/mob_recon_<jobid>.log` under SLURM) instead of a file inside the
per-sample output directory.

## Citing the tools

Please cite CheckM2, Bakta, Kleborate, MOB-suite, AMRFinderPlus, eggNOG-mapper,
IQ-TREE, and NCBI Datasets when publishing results produced with this pipeline.
