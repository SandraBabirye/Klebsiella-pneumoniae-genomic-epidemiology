# Klebsiella pneumoniae Pipeline

A config-driven, HPC-agnostic pipeline for genomic epidemiology of *Klebsiella pneumoniae*:
download assemblies, QC them, type them, dereplicate, and run plasmid, AMR, annotation,
pangenome and phylogeny analyses. Each step is an independently selectable **stage**.

The pipeline is plain Bash. It runs directly (`bash run_pipeline.sh ...`) on any machine, or
under SLURM through one wrapper; there is no scheduler dependency in the stage logic.

![Pipeline schematic](docs/pipeline_schematic.png)

*Solid arrows are data flow; dashed arrows are informational or optional. The optional `eggnog`
stage (functional annotation of the pangenome reference) is not drawn. Vector version:
[`docs/pipeline_schematic.svg`](docs/pipeline_schematic.svg).*

## Quick start

```bash
git clone git@github.com:SandraBabirye/Klebsiella-pneumoniae-genomic-epidemiology.git
cd Klebsiella-pneumoniae-genomic-epidemiology

nano config.sh                                  # paths, thresholds, threads, env names
bash run_pipeline.sh --stage checkm             # one stage
bash run_pipeline.sh --stage download,checkm    # several (always run in canonical order)
bash run_pipeline.sh --stage all                # everything
bash run_pipeline.sh --list                     # show stages
```

Use another config with `--config configs/run2.sh`. On clusters with environment modules set
`MODULE_LOAD="anaconda/2024.10"` in `config.sh`; leave it empty otherwise.

## Stages

| Stage | Tool | What it does | Conda env |
|-------|------|--------------|-----------|
| `download` | NCBI `datasets` | Fetch assemblies by accession → `<acc>.fna` | `ncbi_datasets` |
| `checkm` | CheckM2 | Completeness / contamination | `checkm2` |
| `filter_qc` | pandas | Early pass/fail on thresholds (informational only) | `checkm2` |
| `kleborate` | Kleborate | KpSC typing: MLST, K/O loci, virulence, AMR (all genomes) | `klebsiella_analysis` |
| `clonal_groups` | `assign_clonal_groups.py` | Clonal-group assignment from Kleborate's ST calls | `klebsiella_analysis` |
| `qc_analysis` | `qc_analysis_pipeline.py` | Final multi-criteria QC; writes the QC-passed accession list | `klebsiella_analysis` |
| **`dereplicate`** | Assembly-dereplicator (Mash) | Removes near-identical genomes (keeps one per group); the stages below read the dereplicated genomes | `mash` |
| `mob_recon` | MOB-suite | Plasmid reconstruction (dereplicated genomes) | `mob_suite_env` |
| `amrfinder` | AMRFinderPlus | AMR / virulence / stress gene screen (dereplicated genomes) | `amrfinder` |
| `abricate` | ABRicate (VFDB) | Virulence gene screen of the dereplicated genomes | `abricate` |
| `bakta` | Bakta | Genome annotation (dereplicated genomes) | `bakta_env` |
| `panaroo` | Panaroo | Pangenome + core gene alignment (from Bakta `.gff3`) | `panaroo_env` |
| `iqtree` | IQ-TREE 2 | ML tree from the core gene alignment | `iqtree2` |
| `eggnog` | eggNOG-mapper | Functional annotation of the pangenome reference | `eggnog` |

Inputs, outputs and re-run rules for each stage are documented at the top of its
`scripts/NN_*.sh` and in `config.sh`.

## Tools and databases

Several tools need a database before first use. Install the tool, then follow the instructions in
its own repository, which stay current as versions change. Download commands are in the
Databases section under Setup.

| Tool | Used in | Database needed? | Repository |
|------|---------|------------------|------------|
| NCBI Datasets | `download` | No | [ncbi/datasets](https://github.com/ncbi/datasets) |
| CheckM2 | `checkm` | Yes: `checkm2 database --download` | [chklovski/CheckM2](https://github.com/chklovski/CheckM2) |
| Kleborate | `kleborate` | No separate download (ships with the package) | [klebgenomics/Kleborate](https://github.com/klebgenomics/Kleborate) |
| Assembly-dereplicator, Mash | `dereplicate` | No | [rrwick/Assembly-dereplicator](https://github.com/rrwick/Assembly-dereplicator), [marbl/Mash](https://github.com/marbl/Mash) |
| MOB-suite | `mob_recon` | Yes: fetched on first run (`mob_init`) | [phac-nml/mob-suite](https://github.com/phac-nml/mob-suite) |
| AMRFinderPlus | `amrfinder` | Yes: `amrfinder_update` | [ncbi/amr](https://github.com/ncbi/amr) |
| ABRicate | `abricate` | Yes: `abricate-get_db --db vfdb` | [tseemann/abricate](https://github.com/tseemann/abricate) |
| Bakta | `bakta` | Yes: `bakta_db download` | [oschwengers/bakta](https://github.com/oschwengers/bakta) |
| Panaroo | `panaroo` | No | [gtonkinhill/panaroo](https://github.com/gtonkinhill/panaroo) |
| IQ-TREE 2 | `iqtree` | No | [iqtree/iqtree2](https://github.com/iqtree/iqtree2) |
| eggNOG-mapper | `eggnog` | Yes: `download_eggnog_data.py` | [eggnogdb/eggnog-mapper](https://github.com/eggnogdb/eggnog-mapper) |
| fastBAPS | `fastbaps.R` | No | [gtonkinhill/fastbaps](https://github.com/gtonkinhill/fastbaps) |
| ggtree, ggtreeExtra | `ggtree_visualization.R` | No | [YuLab-SMU/ggtree](https://github.com/YuLab-SMU/ggtree), [YuLab-SMU/ggtreeExtra](https://github.com/YuLab-SMU/ggtreeExtra) |

## Setup

**Requirements:** Bash ≥ 4, Conda/Mamba, and `python3` + `pandas`. One Conda environment per tool;
names are set in `config.sh`.

<details>
<summary><b>Create the Conda environments</b></summary>

Recommended: recreate the tested environments from the shipped files
(`Conda_env/*.yml`, written by `bash export_envs.sh`):
```bash
for e in ncbi_datasets checkm2 bakta_env panaroo_env klebsiella_analysis \
         mob_suite_env amrfinder abricate eggnog mash; do
  conda env create -f Conda_env/${e}.yml
done
```
Or build from bioconda:
```bash
mamba create -n checkm2             -c bioconda checkm2
mamba create -n bakta_env           -c bioconda bakta
mamba create -n panaroo_env         -c bioconda panaroo
mamba create -n klebsiella_analysis -c bioconda kleborate
mamba create -n mob_suite_env       -c bioconda mob_suite
mamba create -n amrfinder           -c bioconda ncbi-amrfinderplus
mamba create -n abricate            -c bioconda abricate
mamba create -n eggnog              -c bioconda eggnog-mapper
mamba create -n iqtree2             -c bioconda iqtree
mamba create -n mash                -c bioconda mash python=3
mamba create -n ncbi_datasets       -c conda-forge ncbi-datasets-cli
conda install -n klebsiella_analysis -c conda-forge pandas matplotlib   # for qc_analysis
```
After changing an environment, re-export it with `bash export_envs.sh` before committing.
</details>

<details>
<summary><b>Dereplication tool, metadata and profiles</b></summary>

```bash
git clone https://github.com/rrwick/Assembly-dereplicator      # or set DEREP_TOOL in config.sh
conda activate abricate && abricate-get_db --db vfdb            # VFDB database for the abricate stage
curl "https://bigsdb.pasteur.fr/api/db/pubmlst_klebsiella_seqdef/schemes/1/profiles_csv" \
     -o klebsiella_profiles.txt                                 # optional, for clonal_groups
```
`qc_analysis` needs your own sample metadata TSV (`METADATA_FILE`); the pipeline doesn't create one.
</details>

<details>
<summary><b>Databases (Bakta, AMRFinderPlus, eggNOG-mapper)</b></summary>

All three are large and not shipped. Download once, then point `config.sh` at them.
```bash
# Bakta (full ~30 GB compressed / ~84 GB; light ~1.3 GB / ~4 GB)
conda activate bakta_env
bakta_db download --output Databases/db --type full
amrfinder_update --force_update --database Databases/db/db-full/amrfinderplus-db   # Bakta's own copy

# AMRFinderPlus for the standalone stage (pinned, reproducible copy)
conda activate amrfinder
amrfinder_update --force_update --database Databases/amrfinderplus-db

# eggNOG-mapper (needs internet: run on the login node)
conda activate eggnog
mkdir -p Databases/eggnog_db
download_eggnog_data.py --data_dir Databases/eggnog_db -y
```
Then set `BAKTA_DB`, `AMR_DB="${PROJECT_DIR}/Databases/amrfinderplus-db/latest"` (the versioned
`latest` link, not its parent) and `EGGNOG_DB` in `config.sh`.

eggNOG-mapper's GitHub `main` branch is now v3 (not an official release; different database,
no bundled DIAMOND). This pipeline targets the stable v2 line: with `pip`, pin
`eggnog-mapper==2.1.15`. `emapper.py --version --data_dir <EGGNOG_DB>` should report matching
Expected/Installed database versions.
</details>

## Running under SLURM

```bash
sbatch --job-name=checkm --cpus-per-task=32 --mem=64G slurm/submit.slurm checkm
sbatch slurm/submit.slurm all
sbatch slurm/dereplicate.slurm                          # dedicated dereplicate launcher
DEREP_DISTANCE=0.005 sbatch slurm/dereplicate.slurm     # override a config value for one run
```
Suggested resources per stage are in the header of `slurm/submit.slurm`. `SLURM_CPUS_PER_TASK`
overrides the `THREADS_*` values from `config.sh`.

<details>
<summary><b>Running Bakta as a SLURM array</b></summary>

`bakta` is the slowest per-genome stage. Run it as an array (one genome per task):
```bash
bash submit_bakta_array.sh 10 8 16G     # [max_concurrent] [cpus] [mem]
```
It counts the genomes (same QC-passed logic as `scripts/11_bakta.sh`) and submits
`slurm/bakta_array.slurm`; finished genomes are skipped, so resubmitting is safe. Chain the
downstream stages so they start only after the whole array succeeds:
```bash
sbatch --dependency=afterok:<array_job_id> --cpus-per-task=64 --mem=80G --partition=exclusive \
       slurm/submit.slurm panaroo,eggnog
```
Use `afterany` instead of `afterok` to proceed even if a few genomes failed.
</details>

## Repository layout

```
Klebsiella-pneumoniae-genomic-epidemiology/
├── config.sh                 # all defaults
├── run_pipeline.sh           # driver: --stage / --config / --list
├── export_envs.sh            # export conda envs to Conda_env/*.yml
├── submit_bakta_array.sh     # submit Bakta as a SLURM array
├── scripts/                  # stage scripts 01–14
├── slurm/                    # submit.slurm, dereplicate.slurm, bakta_array.slurm
├── R_scripts/                # standalone R analyses (not run by run_pipeline.sh)
├── Python_scripts/           # standalone Python analyses (same)
├── Conda_env/                # exported environment .yml files
├── docs/                     # pipeline schematic (png, svg)
├── Data/                     # small test inputs
├── Assembly-dereplicator/    # third-party tool for the dereplicate stage (cloned, not tracked)
└── Results/                  # outputs, created at runtime
```

**Test data (`Data/`)** is for trialling the pipeline: `test_accessions_africa.txt` (accessions for
the `download` stage), `klebsiella_profiles.txt` (PubMLST profiles, `CLONAL_PROFILES`),
`test_gff3.tar.gz` (example annotations for `panaroo`; `tar -xzf Data/test_gff3.tar.gz -C Data/`),
and `kpneumo_africa_metadata.tsv` (NCBI Pathogen metadata for African genomes). Try:
`bash run_pipeline.sh --stage download,checkm,kleborate`.

## Outputs

Everything is written under `RESULTS_DIR` (default `Results/`).

| Stage | Main outputs |
|-------|--------------|
| `checkm` | `checkm2/quality_report.tsv` |
| `filter_qc` | `filter_qc/qc_pass_accessions.txt` + detail tables |
| `kleborate` | `kleborate/klebsiella_pneumo_complex_output.txt` |
| `clonal_groups` | `clonal_groups/cg_assignments.tsv`, `cg_summary.tsv` |
| `qc_analysis` | `qc_analysis/metadata_qc_passed.tsv`, `kleborate_qc_passed.tsv`, `qc_passed_accessions.txt` (QC-passed list), attrition and species plots |
| `dereplicate` | `dereplicate/*.fna` (the dereplicated genomes, read by `mob_recon`, `amrfinder`, `abricate` and `bakta` as `GENOMES_DIR`), `dereplicate/dereplicated_accessions.txt` |
| `mob_recon` | `mob_recon/` with a merged `summary/` |
| `amrfinder` | `amrfinder/all_amrfinder_results.tsv` |
| `abricate` | `abricate_vfdb_combined/vfdb_hits.tsv`, `vfdb_presence_absence.tsv`, `assemblies.fofn` |
| `bakta` | `bakta/<sample>/` |
| `panaroo` | `panaroo/pan_genome_reference.fa`, `core_gene_alignment_filtered.aln`, presence/absence tables |
| `iqtree` | `iqtree/core_tree.treefile`, `.iqtree` report |
| `eggnog` | `eggnog/` |

## Analysis scripts

These are standalone scripts in `R_scripts/` and `Python_scripts/`, run manually after the
pipeline (shown on the right of the schematic). They mainly use the `qc_analysis` exports plus
the AMRFinder, MOB-suite and ABRicate tables. Several hard-code input paths that don't
match this pipeline's folder names, so check each script's config block before running.

| Script | Purpose | Main inputs |
|---|---|---|
| `Python_scripts/kleborate_analysis.py` | Typing, pathotype, convergence and K/O figures; `--assembly-dir` restricts to the dereplicated set | `kleborate_qc_passed.tsv`, `metadata_qc_passed.tsv` |
| `Python_scripts/temporal_dynamics.py` | AMR and virulence trends over time periods | metadata TSV, Kleborate hAMRonization report |
| `R_scripts/plasmid_replicon_analysis.R` | Plasmid biology by pathotype, ST × replicon enrichment, replicon and priority-gene networks | `all_mobtyper_results.txt`, `all_contig_report.txt`, `all_amrfinder_results.tsv`, `abricate_vfdb_combined/vfdb_hits.tsv`, metadata |
| `R_scripts/fastbaps.R` | fastBAPS population structure, major clades, monophyly check | core-SNP alignment, core tree |
| `R_scripts/ggtree_visualization.R` | Annotated circular tree plus zoomed views of selected subsets | core tree, annotation table, `FastBAPS_clusters_with_clades.csv`, mob-typer results |
| `R_scripts/multipanel_figures.R` | Composites rendered PNG panels into multi-panel figures | PNGs under `Results/Temporal_dynamics/` |

```bash
python3 Python_scripts/kleborate_analysis.py -k kleborate_qc_passed.tsv -m metadata_qc_passed.tsv \
        -o <dir> [--assembly-dir Results/dereplicate]
python3 Python_scripts/temporal_dynamics.py -i metadata_with_pathotype_cg.tsv -a <hAMRonization_report> -o <dir>
```

<details>
<summary><b>R packages</b></summary>

```r
# plasmid_replicon_analysis.R
install.packages(c("dplyr","ggplot2","purrr","readr","tidyr","tibble","stringr","forcats",
  "ggprism","ggpubr","patchwork","vegan","scales","ggforce","ggnewscale","writexl","igraph","ggraph"))
# fastbaps.R
install.packages(c("ape","dplyr","readr","ggplot2","ggprism"))
remotes::install_github("gtonkinhill/fastbaps")
# ggtree_visualization.R
install.packages(c("ape","dplyr","readr","tidyr","tibble","forcats","ggplot2","ggnewscale","magick","BiocManager"))
BiocManager::install(c("ggtree","ggtreeExtra"))
```
</details>
## Citing the tools

Please cite CheckM2, Bakta, Kleborate, MOB-suite, AMRFinderPlus, ABRicate (and VFDB), eggNOG-mapper,
IQ-TREE, Mash and Assembly-dereplicator, and NCBI Datasets when publishing results produced with this pipeline.