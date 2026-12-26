#!/usr/bin/env python3
"""
Klebsiella pneumoniae — Genome QC & Dataset Assembly

Usage:
    python qc_analysis_pipeline.py \
        --metadata   	     Data/kpneumo_africa_metadata.tsv \
        --qc_report          Data/quality_report.tsv \
        --kleborate_output   Data/klebsiella_pneumo_complex_output.txt \
        --clonal_groups      Data/cg_assignments.tsv \
        --outdir QC_results
"""

import argparse
import re
from pathlib import Path

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ── CLI ───────────────────────────────────────────────────────────────────────

parser = argparse.ArgumentParser(description="Klebsiella QC pipeline")
parser.add_argument("--metadata",   default="Data/kpneumo_africa_metadata.tsv")
parser.add_argument("--qc_report",    default="Data/quality_report.tsv")
parser.add_argument("--kleborate_output",  default="Data/klebsiella_pneumo_complex_output.txt")
parser.add_argument("--clonal_groups", default="Data/cg_assignments.tsv")
parser.add_argument("--outdir", default="QC_results")
args = parser.parse_args()

## Create output directory if it doesn't exist
OUTDIR = Path(args.outdir)
OUTDIR.mkdir(parents=True, exist_ok=True)

## Validate input files exist
input_files = [
    args.metadata,
    args.qc_report,
    args.kleborate_output,
    args.clonal_groups,
]

for input_file in input_files:
    if not Path(input_file).is_file():
        raise FileNotFoundError(f"Input file not found: {input_file}")

# ── 1  Load raw data ──────────────────────────────────────────────────────────

print("Loading data …")

meta_raw = pd.read_csv(args.metadata, sep="\t", dtype=str, encoding="utf-8")
qc_raw   = pd.read_csv(args.qc_report,  sep="\t", dtype=str, encoding="utf-8")

# keep_default_na=False preserves Kleborate's "-" (absent) sentinel as a string
kleb_raw = pd.read_csv(
    args.kleborate_output, sep="\t", dtype=str, encoding="utf-8",
    keep_default_na=False, na_values=[""]
)

# Curated clonal-group lookup (2208 genomes). Only the columns we need are
# kept, and the strain accession is renamed to "assembly" so it lines up with
# the same key used everywhere else in this script. This table provides the
# `clonal_group` label directly:
#   • "CG258"        — exact ST is a documented clonal-group member (curated)
#   • "ST6341"       — a minor lineage, not the founder/SLV of any major CG
#   • "incomplete_profile" — the 7-gene MLST profile was incomplete
# `basis` records how the call was made (curated / minor_lineage / unassigned)
# and `note` gives the rationale; both (plus the exact ST and allelic profile)
# are carried through, prefixed "clonal_group_*" so they're self-describing in
# the exported metadata and don't clash with Kleborate's own ST column.
CLONAL_KEEP = [
    "strain", "clonal_group", "exact_st", "profile", "basis", "note",
]
clonal_raw = pd.read_csv(args.clonal_groups, sep="\t", dtype=str, encoding="utf-8")
clonal_raw = clonal_raw[[c for c in CLONAL_KEEP if c in clonal_raw.columns]]
clonal_raw = clonal_raw.rename(columns={
    "strain":   "assembly",
    "exact_st": "clonal_group_st",
    "profile":  "clonal_group_profile",
    "basis":    "clonal_group_basis",
    "note":     "clonal_group_note",
})
clonal_raw = clonal_raw.drop_duplicates(subset="assembly")

# Strip Kleborate v3 module prefixes from column headers
# e.g. "klebsiella_pneumo_complex__mlst__ST" → "ST"
# equivalent to: sed -i '1s/[a-zA-Z0-9_]*__//g' kleborate_output.txt
# Works unchanged on Kleborate 3.2.4 output too — any new module columns it
# adds get their prefix stripped the same way and flow through automatically,
# since we never hard-code a Kleborate column list downstream.
old_names        = list(kleb_raw.columns)
kleb_raw.columns = [re.sub(r"^.*__", "", c) for c in old_names]
n_stripped       = sum(o != n for o, n in zip(old_names, kleb_raw.columns))

# Remove duplicate IDs before merging
# Check for duplicate IDs, then keep one row for merging
duplicate_ids = [
    ("metadata", "assembly", meta_raw),
    ("CheckM2", "Name", qc_raw),
    ("Kleborate", "strain", kleb_raw),
    ("clonal groups", "assembly", clonal_raw),
]

for table_name, column, table in duplicate_ids:
    duplicate_count = table[column].duplicated().sum()
    if duplicate_count:
        print(
            f"WARNING: {table_name} contains {duplicate_count} "
            f"duplicate {column} rows."
        )

meta_raw = meta_raw.drop_duplicates(subset="assembly")
qc_raw = qc_raw.drop_duplicates(subset="Name")
kleb_raw = kleb_raw.drop_duplicates(subset="strain")
clonal_raw = clonal_raw.drop_duplicates(subset="assembly")

required_metadata = {"assembly", "length", "contigs", "n50"}
required_qc = {"Name", "Completeness", "Contamination"}
required_kleborate = {"strain", "species", "ST"}
required_clonal = {"assembly", "clonal_group"}

missing = {
    "metadata": required_metadata - set(meta_raw.columns),
    "CheckM2": required_qc - set(qc_raw.columns),
    "Kleborate": required_kleborate - set(kleb_raw.columns),
    "clonal groups": required_clonal - set(clonal_raw.columns),
}

for table_name, missing_columns in missing.items():
    if missing_columns:
        raise ValueError(
            f"{table_name} is missing required columns: "
            f"{sorted(missing_columns)}"
        )


print(f"Kleborate: stripped prefixes from {n_stripped}/{len(old_names)} columns.")

print(f"Raw counts — metadata: {len(meta_raw)}  CheckM2: {len(qc_raw)}  "
      f"Kleborate: {len(kleb_raw)}  Clonal groups: {len(clonal_raw)}")

# ── 2  Coerce numeric columns ─────────────────────────────────────────────────

meta_num = meta_raw.copy()
for col in ["length", "contigs", "n50"]:
    meta_num[col] = pd.to_numeric(meta_num[col], errors="coerce")
meta_num["collection_year"] = pd.to_numeric(
    meta_num["collection_year"], errors="coerce"
).astype("Int64")  # nullable integer — preserves NaN

qc_num = qc_raw.copy()
for col in ["Completeness", "Contamination", "Genome_Size", "Contig_N50", "Total_Contigs"]:
    qc_num[col] = pd.to_numeric(qc_num[col], errors="coerce")

# ── 3  Merge ──────────────────────────────────────────────────────────────────
# CheckM2 is the backbone: left-join metadata then Kleborate onto it.
# Samples absent from Kleborate (or metadata) get NaN in those columns.

working = (
    qc_num
    .merge(meta_num, left_on="Name", right_on="assembly", how="left")
    .merge(kleb_raw, left_on="Name", right_on="strain",   how="left")
)

no_kleb = working.loc[
    working["species"].isna(),
    ["Name", "collection_year", "country", "length", "contigs", "n50",
     "Completeness", "Contamination"]
]
print(f"\nSamples in CheckM2 but absent from Kleborate (n = {len(no_kleb)}):")
print(no_kleb.to_string(index=False))

# ── 4  QC attrition ──────────────────────────────────────────────────────────

attrition_rows = []

def record(step, label, df_prev, df_curr):
    attrition_rows.append({
        "step": step, "filter": label,
        "n": len(df_curr), "n_lost": len(df_prev) - len(df_curr)
    })


# Step 0 — all genomes with CheckM2 and metadata/Kleborate merge results
step0 = working.copy()
n0 = len(step0)
attrition_rows.append({
    "step": "0",
    "filter": "Initial merged CheckM2 dataset",
    "n": n0,
    "n_lost": 0,
})

step1 = step0[step0["length"].between(4_800_000, 6_800_000)]
record("1", "Assembly size 4.8–6.8 Mb", step0, step1)

step2 = step1[step1["contigs"] <= 500]
record("2", "Contig count ≤ 500", step1, step2)

step3 = step2[step2["n50"] >= 50_000]
record("3", "N50 ≥ 50,000 bp", step2, step3)

step4 = step3[step3["Completeness"] >= 95]
record("4", "CheckM2 completeness ≥ 95%", step3, step4)

step5 = step4[step4["Contamination"] <= 5]
record("5", "CheckM2 contamination ≤ 5%", step4, step5)

# NaN species = absent from Kleborate → excluded here
step6 = step5[step5["species"] == "Klebsiella pneumoniae"]
record("6", "Species = K. pneumoniae", step5, step6)

final = step6.copy()
attrition = pd.DataFrame(attrition_rows)

print("\nAttrition summary:")
print(attrition.to_string(index=False))
print(f"\nFinal QC-passed isolates : {len(final)}")
print(f"Total CheckM2 genomes    : {len(working)}")

# ── 5  Attrition diagram ──────────────────────────────────────────────────────

LABEL_MAP = {
    "Initial merged CheckM2 dataset": "Initial merged\nCheckM2 dataset",
    "Assembly size 4.8–6.8 Mb":  "Assembly\n4.8–6.8 Mb",
    "Contig count ≤ 500":        "Contigs\n≤ 500",
    "N50 ≥ 50,000 bp":           "N50\n≥ 50 kb",
    "CheckM2 completeness ≥ 95%": "Completeness\n≥ 95%",
    "CheckM2 contamination ≤ 5%": "Contamination\n≤ 5%",
    "Species = K. pneumoniae":    "K. pneumoniae\nonly",
}
STEP_COLORS = {"0": "#2980B9", "6": "#E67E22"}

att = attrition.copy()
att["label"]    = att["filter"].map(LABEL_MAP)
att["pct_lost"] = (100 * att["n_lost"] / att["n"].shift(1, fill_value=n0)).round(1)
att["color"]    = att["step"].map(lambda s: STEP_COLORS.get(s, "#2C3E50"))

y = list(range(len(att)))[::-1]   # step 0 at top

fig, ax = plt.subplots(figsize=(10, 5))
ax.barh(y, n0,        height=0.55, color="#ECF0F1", zorder=1)   # grey background

for row, yp in zip(att.itertuples(), y):
    ax.barh(yp, row.n, height=0.55, color=row.color, zorder=2)
    ax.text(row.n - n0 * 0.01, yp, f"{row.n:,}",
            ha="right", va="center", color="white", fontsize=8.5, fontweight="bold")
    if row.n_lost > 0:
        ax.text(row.n + n0 * 0.01, yp, f"−{row.n_lost:,}  ({row.pct_lost:.1f}%)",
                ha="left", va="center", color="#E74C3C", fontsize=8, fontweight="bold")

ax.set_yticks(y)
ax.set_yticklabels(att["label"].tolist(), fontsize=8.5)
ax.set_xlabel("Number of isolates", fontsize=10)
ax.set_title("Genome QC Attrition", fontsize=12, fontweight="bold", loc="left")
ax.set_xlim(0, n0 * 1.38)
ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{int(x):,}"))
ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()
fig.savefig(OUTDIR / "fig_attrition_funnel.png", dpi=300, bbox_inches="tight")
plt.close(fig)
print("\nSaved: fig_attrition_funnel.png")

# ── 6  Species composition (pre-QC) ──────────────────────────────────────────

SPECIES_PAL = {
    "K. pneumoniae":         "#2980B9",
    "K. variicola v.":       "#E74C3C",
    "K. quasipneumoniae s.": "#E67E22",
    "K. quasipneumoniae q.": "#8E44AD",
    "K. variicola t.":       "#27AE60",
    "Unassigned":            "#BDC3C7",
}

def shorten_species(val):
    if not isinstance(val, str) or val in ("-", ""):
        return "Unassigned"
    patterns = [
        (r"Klebsiella pneumoniae$",            "K. pneumoniae"),
        (r"Klebsiella variicola.*variicola",   "K. variicola v."),
        (r"Klebsiella variicola.*tropica",     "K. variicola t."),
        (r"Klebsiella quasipneumoniae.*simil", "K. quasipneumoniae s."),
        (r"Klebsiella quasipneumoniae.*quasi", "K. quasipneumoniae q."),
    ]
    for pattern, label in patterns:
        if re.search(pattern, val):
            return label
    return "Unassigned"

sp = (
    working["species"].apply(shorten_species)
    .value_counts()
    .rename_axis("species_short").reset_index(name="n")
)
species_total = sp["n"].sum()
sp["pct"] = (
    100 * sp["n"] / species_total
    if species_total
    else 0.0
)
sp = sp.sort_values("n")   # ascending so longest bar is at top in barh

fig2, ax2 = plt.subplots(figsize=(8, 4))
ax2.barh(sp["species_short"], sp["n"], height=0.45,
         color=[SPECIES_PAL.get(s, "#BDC3C7") for s in sp["species_short"]])

for _, row in sp.iterrows():
    ax2.text(row["n"] + sp["n"].max() * 0.01, row["species_short"],
             f"{row['pct']:.1f}% (n = {row['n']:,})", va="center", fontsize=8.5)

ax2.set_xlabel("Count (n)", fontsize=10)
ax2.set_title("Klebsiella pneumoniae Complex — Species Composition (Pre-QC)",
              fontsize=11, fontweight="bold", loc="left")
ax2.set_xlim(0, sp["n"].max() * 1.3)
ax2.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f"{int(x):,}"))
ax2.tick_params(axis="y", labelsize=9)
for label in ax2.get_yticklabels():
    label.set_fontstyle("italic")
ax2.spines[["top", "right"]].set_visible(False)
plt.tight_layout()
fig2.savefig(OUTDIR / "fig_species_composition.png", dpi=300, bbox_inches="tight")
plt.close(fig2)
print("Saved: fig_species_composition.png")

# ── 7  Build final datasets ───────────────────────────────────────────────────

final_ids = set(final["Name"])

META_KEEP = [
    # Identifiers
    'assembly', 'strain', 'isolate_identifiers',  'bioproject', 'biosample',
    'wgs_accession', 'lat_lon',


    # Geography & time
   'location', 'country', 'collected_by', 'collection_year', 'submission_year',
    'sra_release_date', 'sra_center', 'outbreak',

    # Genome assembly stats
    'contigs', 'length', 'n50', 'assembly_method',

    # AMR / phenotype
    'ast_phenotypes', 'amr_genotypes_core','stress_genotypes',
       'virulence_genotypes',

    # Host  & disease 
    'host_clean', 'host_broad', 'isolation_source_clean',
    'host_disease_clean', 'Neonatal_sepsis_grouped', 'Sepsis_grouped',
]

QC_KEEP = [
    "Name", "Completeness", "Contamination", "Genome_Size",
    "Contig_N50", "Total_Contigs", "GC_Content", "Coding_Density", "Total_Coding_Sequences",
]

# Filter to QC-passed IDs and keep only defined columns (skip any absent)
meta_passed = meta_raw[meta_raw["assembly"].isin(final_ids)].copy()
meta_passed = meta_passed[[c for c in META_KEEP if c in meta_passed.columns]]
for col in ["collection_year", "length", "contigs", "n50", "lat", "lon"]:
    if col in meta_passed.columns:
        meta_passed[col] = pd.to_numeric(meta_passed[col], errors="coerce")

qc_sub = qc_raw[qc_raw["Name"].isin(final_ids)].copy()
qc_sub = qc_sub[[c for c in QC_KEEP if c in qc_sub.columns]]
for col in ["Completeness", "Contamination", "Genome_Size", "Contig_N50",
            "Total_Contigs", "GC_Content", "Coding_Density", "Total_Coding_Sequences"]:
    if col in qc_sub.columns:
        qc_sub[col] = pd.to_numeric(qc_sub[col], errors="coerce")

metadata  = meta_passed.merge(qc_sub, left_on="assembly", right_on="Name", how="left")

# Add curated clonal-group info (from the 2208 genomes) by assembly accession
metadata = metadata.merge(clonal_raw, on="assembly", how="left")
n_with_cg = metadata["clonal_group"].notna().sum()
print(f"\nClonal group matched for {n_with_cg}/{len(metadata)} QC-passed isolates.")
n_missing_cg = len(metadata) - n_with_cg
print(f"QC-passed isolates absent from clonal-group table: {n_missing_cg}")

# Breakdown of how those calls were made (curated CG member vs minor lineage
# vs incomplete/unassigned), so it's obvious at a glance how much of the
# dataset falls into documented clonal groups.
if "clonal_group_basis" in metadata.columns:
    basis_counts = metadata["clonal_group_basis"].value_counts(dropna=False)
    print("  Clonal-group call basis:")
    for basis, n in basis_counts.items():
        label = "unmatched (not in table)" if pd.isna(basis) else basis
        print(f"    {label:<24} {n:>6}")
    n_curated = int((metadata["clonal_group_basis"] == "curated").sum())
    print(f"  Documented CG members (basis == 'curated'): "
          f"{n_curated}/{len(metadata)} isolates.")

# No column allow-list here on purpose: kleb_raw already carries every module
# Kleborate produced (including any new ones in the 3.2.4 output), so all of
# them pass straight through into the QC-passed export untouched.
kleborate = kleb_raw[kleb_raw["strain"].isin(final_ids)].rename(columns={"strain": "assembly"}).copy()

# ── 8  ST reporting ───────────────────────────────────────────────────────────
# ST is kept exactly as Kleborate calls it — "-#LV" locus-variant suffixes
# (e.g. "15-1LV") are NOT stripped from the raw column. We report BOTH:
#   (a) full-resolution unique ST labels (LV suffix intact, e.g. "48" and
#       "48-1LV" count as two different labels)
#   (b) unique ST labels collapsed to parent ST (LV suffix stripped), plus
#       how many of the "full resolution" labels are LV calls and whether
#       their parent STs also appear as exact matches elsewhere.

if "ST" in kleborate.columns:
    is_lv     = kleborate["ST"].str.contains(r"-\d+LV$", regex=True, na=False)
    lv_parent = kleborate.loc[is_lv, "ST"].str.replace(r"-\d+LV$", "", regex=True)

    # -- full-resolution count (LV suffixes intact) --
    n_st_full   = kleborate["ST"].nunique()
    n_lv_calls  = int(is_lv.sum())
    n_lv_parent = lv_parent.nunique()

    # -- collapsed count (LV suffix stripped) --
    st_collapsed   = kleborate["ST"].str.replace(r"-\d+LV$", "", regex=True)
    n_st_collapsed = st_collapsed.nunique()

    # -- overlap check: do LV parent STs also occur as exact matches? --
    exact_sts   = set(kleborate.loc[~is_lv, "ST"])
    lv_parents  = set(lv_parent)
    overlap     = exact_sts & lv_parents
    n_overlap   = len(overlap)
    n_lv_only   = n_lv_parent - n_overlap   # parent STs seen ONLY as LV calls

    # -- singleton ST stats (STs represented by exactly one genome) --
    st_counts          = kleborate["ST"].value_counts()   # full-resolution labels
    n_singleton_st      = int((st_counts == 1).sum())
    n_singleton_genomes = int(st_counts[st_counts == 1].sum())
    pct_singleton_st = (
    100 * n_singleton_st / n_st_full
    if n_st_full
    else 0.0
      )

    pct_singleton_genome = (
    100 * n_singleton_genomes / len(kleborate)
    if len(kleborate)
    else 0.0
        )
    print(f"\nDistinct STs (full resolution, incl. -LV as separate labels): {n_st_full}")
    print(f"Distinct STs (collapsed, LV merged into parent ST):            {n_st_collapsed}")
    print(f"Locus-variant (-LV) calls: {n_lv_calls}  (spanning {n_lv_parent} distinct parent STs)")
    print(f"  of which {n_overlap} parent STs also appear as exact matches elsewhere,")
    print(f"  and {n_lv_only} parent STs appear ONLY as LV calls (no exact match in dataset)")
    print(f"\nSingleton STs (full resolution, n=1 genome): {n_singleton_st} "
          f"({pct_singleton_st:.1f}% of {n_st_full} STs), "
          f"accounting for {n_singleton_genomes} genomes "
          f"({pct_singleton_genome:.1f}% of all {len(kleborate)} genomes)")

    if n_lv_calls:
        lv_counts = (
            kleborate.loc[is_lv, "ST"].value_counts()
            .rename_axis("ST").reset_index(name="n")
        )
        print("── LV call breakdown ──")
        print(lv_counts.to_string(index=False))

# ── 9  Export ─────────────────────────────────────────────────────────────────
# utf-8-sig adds a BOM so Greek letters (α, β) in Kaptive columns survive Excel.

kleborate.to_csv(OUTDIR / "kleborate_qc_passed.tsv", sep="\t", index=False, encoding="utf-8-sig")
kleborate.to_csv(OUTDIR / "kleborate_qc_passed.csv",            index=False, encoding="utf-8-sig")
metadata .to_csv(OUTDIR / "metadata_qc_passed.tsv",  sep="\t", index=False, encoding="utf-8-sig")
metadata .to_csv(OUTDIR / "metadata_qc_passed.csv",             index=False, encoding="utf-8-sig")

# Plain accession list (one per line, matching <accession>.fna basenames) for
# pipeline stages downstream of Kleborate to filter their genome set against.
accessions_path = OUTDIR / "qc_passed_accessions.txt"
with open(accessions_path, "w") as fh:
    for acc in sorted(final_ids):
        fh.write(f"{acc}\n")

# ── Summary ───────────────────────────────────────────────────────────────────

print("\n── metadata ──────────────────────────────────────────────────────")
print(f"  Isolates: {len(metadata)}   Columns: {len(metadata.columns)}")
if "country" in metadata.columns:
    print(f"  Countries: {metadata['country'].nunique()}")
if "collection_year" in metadata.columns:
    yr = metadata["collection_year"].dropna()
    print(f"  Year range: {int(yr.min())}–{int(yr.max())}")

print("\n── kleborate ─────────────────────────────────────────────────────")
print(f"  Isolates: {len(kleborate)}   Columns: {len(kleborate.columns)}")
if "ST" in kleborate.columns:
    print(f"  Distinct STs (full resolution, incl. -LV): {kleborate['ST'].nunique()}")

print(f"\n── Exported to {OUTDIR} ──────────────────────────────────────────")
print("  kleborate_qc_passed.tsv / .csv")
print("  metadata_qc_passed.tsv  / .csv")
print(f"  qc_passed_accessions.txt  ({len(final_ids)} accessions)")
print("  fig_attrition_funnel.png")
print("  fig_species_composition.png")
