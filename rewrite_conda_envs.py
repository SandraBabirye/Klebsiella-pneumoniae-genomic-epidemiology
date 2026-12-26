from pathlib import Path

env_dir = Path("Conda_env")

environments = {
    "ncbi_datasets.yml": [
        "ncbi-datasets-cli>=18.0",
    ],
    "checkm2.yml": [
        "checkm2=1.1.0",
        "diamond>=2.1,<3",
        "prodigal>=2.6,<3",
    ],
    "klebsiella_analysis.yml": [
        "kleborate=3.2.4",
        "ectyper>=2.0,<3",
        "kaptive>=3.2,<4",
        "mash=2.3",
        "minimap2>=2.31,<3",
        "samtools>=1.23,<2",
        "pandas>=2.3,<3",
        "matplotlib>=3.9,<4",
        "ncbi-amrfinderplus>=4.2,<5",
    ],
    "mob_suite_env.yml": [
        "mob_suite=3.1.9",
        "pandas>=1.5,<2",
        "blast>=2.15,<3",
    ],
    "amrfinder.yml": [
        "ncbi-amrfinderplus=4.2.7",
        "blast>=2.17,<3",
    ],
    "abricate.yml": [
        "abricate>=1.0,<2",
    ],
    "bakta_env.yml": [
        "bakta=1.12.0",
        "diamond>=2.1,<3",
        "hmmer>=3.4,<4",
        "infernal>=1.1,<2",
        "trnascan-se>=2.0,<3",
    ],
    "panaroo.yml": [
        "panaroo=1.6.0",
        "blast>=2.17,<3",
        "mash=2.3",
        "mafft>=7.526",
        "cd-hit>=4.8",
        "prodigal>=2.6,<3",
        "python>=3.9,<3.10",
    ],
    "iqtree2.yml": [
        "iqtree=3.1.2",
    ],
    "mash.yml": [
        "mash=2.3",
    ],
    "eggnog.yml": [
        "eggnog-mapper",
    ],
}

header = """name: {name}
channels:
  - conda-forge
  - bioconda
dependencies:
{dependencies}
"""

for filename, dependencies in environments.items():
    path = env_dir / filename
    name = filename.removesuffix(".yml")

    dependency_lines = "\n".join(
        f"  - {dependency}" for dependency in dependencies
    )

    content = header.format(
        name=name,
        dependencies=dependency_lines,
    )

    path.write_text(content)
    print(f"Updated {path}")
