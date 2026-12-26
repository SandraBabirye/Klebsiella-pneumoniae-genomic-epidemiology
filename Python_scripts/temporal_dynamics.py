#!/usr/bin/env python3
"""
Temporal dynamics of AMR and virulence in Klebsiella pneumoniae
=================================================================

Generates the temporal AMR and virulence figures from a Kleborate + metadata table.

  AMR panels
    a) Raincloud plot: number of ARGs per genome, by period
    b) Boxplot: Kleborate AMR/resistance score, by period
    c) Streamgraph: prevalence of MDR STs vs hypervirulent STs over time
    d) Line plot: % resistance per drug class over time
    e) Dual heatmap: ARG prevalence (blue) + abundance-within-category (green)

  Virulence panels
    a) Grouped bar: carriage rate of virulence gene clusters, by period
    b) Stacked bar: distribution of siderophore-system counts per isolate
    c) Heatmap: mean virulence score per ST (top 24 STs) x period
    d) Stacked bar: ST prevalence (top 24 STs) by period

Time periods (edit PERIOD_BINS / PERIOD_LABELS to change):
    Before 2010 | 2010-2019 | 2020 onwards

Inputs (both required):
  1) A TSV combining Kleborate output + sample metadata (collection_year,
     ST_clean, is_MDR_ST, is_HV_ST, amr__*, vir__*, amr_genotypes_core, ...).
  2) A Kleborate hAMRonization AMR report (v3.2.0+). All drug-class calls
     (panel d's line plot, panel e's gene categories) come only from this
     file's CARD "Drug_class" field - there is no hand-maintained drug-class
     mapping anywhere in this script. Rows from any non-CARD database, and
     hits with no CARD class assigned ("-"), are dropped before plotting.

Output: PNGs + summary_stats.txt written to OUT_DIR.
"""

import os
import re
import argparse
import warnings
from collections import Counter

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import image as mpimg
import matplotlib.colors as mcolors
import seaborn as sns
from scipy import stats

warnings.filterwarnings("ignore")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Temporal AMR/virulence dynamics from a Kleborate + metadata TSV."
    )
    parser.add_argument("-i", "--input", default="metadata_with_pathotype_cg.tsv",
                         help="Path to the input TSV (Kleborate output + metadata). "
                              "Default: %(default)s")
    parser.add_argument("-o", "--output", default="figures",
                         help="Output directory for figures + summary_stats.txt. "
                              "Default: %(default)s")
    parser.add_argument("-a", "--hamronization", required=True,
                         help="Path to the Kleborate hAMRonization AMR report (v3.2.0+). "
                              "Required. Only CARD-database hits with a real Drug_class "
                              "value are used to build the drug-class panels.")
    return parser.parse_args()


# ----------------------------------------------------------------------
# CONFIG
# ----------------------------------------------------------------------
INPUT_FILE = "metadata_with_pathotype_cg.tsv"  # overridden by --input at runtime
OUT_DIR = "figures"                             # overridden by --output at runtime
HAMRONIZATION_FILE = None                       # set by the required --hamronization arg

# Minimum %identity / %coverage for a hAMRonization gene hit to count toward
# a drug-class call. 0 = no filtering (matches Kleborate's own behaviour,
# which doesn't filter on identity either). Raise these if you want
# only high-confidence hits to count.
MIN_SEQ_IDENTITY = 0
MIN_COVERAGE = 0

# Name of the database column in the hAMRonization file and the value that
# marks a CARD hit. Only rows matching this are used - other databases
# reported in the same file (e.g. NCBI/ResFinder) are ignored.
DB_COLUMN = "Reference_database_name"
DB_VALUE = "card"

PERIOD_BINS = [-np.inf, 2009, 2019, np.inf]
PERIOD_LABELS = ["Before 2010", "2010-2019", "2020 onwards"]
PERIOD_ORDER = PERIOD_LABELS

PERIOD_COLORS = {
    "Before 2010": "#4472A8",
    "2010-2019": "#F0C27B",
    "2020 onwards": "#B23A48",
}

# Drug classes that should always render in a specific colour, overriding
# whatever the automatic colormap would otherwise assign. Applied in both
# the line plot (panel d) and the heatmap category swatch/legend (panel e)
# so a class like Carbapenem is the same colour in every figure.
FIXED_CLASS_COLORS = {
    "Carbapenem": "#E41A1C",  # red
}


ARG_PREVALENCE_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "arg_prevalence", ["#ffffff", "#2C5F8C"]   # white -> navy blue
)
ARG_ABUNDANCE_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "arg_abundance", ["#ffffff", "#A8724C"]    # white -> warm brown
)

# 13 distinguishable colours (no reds, which are reserved for Carbapenem) for the
# non-Carbapenem CARD classes in panels d/e; assigned in label order.
DISTINCT_CLASS_PALETTE = [
    "#377EB8",  # blue
    "#4DAF4A",  # green
    "#984EA3",  # purple
    "#FF7F00",  # orange
    "#FFD700",  # gold
    "#A65628",  # brown
    "#F781BF",  # pink
    "#999999",  # grey
    "#17BECF",  # teal/cyan
    "#8DD3C7",  # mint
    "#BC80BD",  # mauve
    "#003C30",  # dark teal
    "#B3B300",  # olive
]

def assign_class_colors(labels, fixed=None):
    """Build a {label: RGBA color} map for a set of categorical labels.
    Non-fixed labels each get one colour from DISTINCT_CLASS_PALETTE, in
    the order they're first seen. Falls back to an evenly spaced HSV sweep
    only if there are more labels than palette entries (>13).
    """
    fixed = fixed or {}
    labels = list(dict.fromkeys(labels))  # de-dupe, preserve order
    remaining = [l for l in labels if l not in fixed]

    color_map = {}
    if remaining:
        if len(remaining) <= len(DISTINCT_CLASS_PALETTE):
            for label, hexcolor in zip(remaining, DISTINCT_CLASS_PALETTE):
                color_map[label] = mcolors.to_rgb(hexcolor)
        else:
            n = len(remaining)
            hues = np.linspace(0, 1, n, endpoint=False)
            val_cycle = [0.55, 0.88, 0.70, 0.97]
            sat_cycle = [0.90, 0.62, 0.98, 0.75]
            for i, (label, h) in enumerate(zip(remaining, hues)):
                color_map[label] = mcolors.hsv_to_rgb(
                    (h, sat_cycle[i % 4], val_cycle[i % 4])
                )

    color_map.update(fixed)
    return color_map


TOP_N_STS = 24          # for panels c/d in the virulence figure
GENE_PREVALENCE_MIN = 5  # % - minimum prevalence in any one period to be shown in the ARG heatmap

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.size": 10.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

summary_lines = []


def log(msg=""):
    print(msg)
    summary_lines.append(str(msg))


def sig_stars(p):
    if p < 0.0001:
        return "****"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


# ----------------------------------------------------------------------
# LOAD + PREP
# ----------------------------------------------------------------------
# Raw Kleborate export columns this loader translates into the amr__* / vir__* / ST_clean /
# num_resistance_genes / amr_genotypes_core columns used downstream. Files that already
# have these derived columns are left untouched.
ACQUIRED_COLS = [
    "AGly_acquired", "Col_acquired", "Fcyn_acquired", "Flq_acquired", "Gly_acquired",
    "MLS_acquired", "Phe_acquired", "Rif_acquired", "Sul_acquired", "Tet_acquired",
    "Tgc_acquired", "Tmt_acquired", "Bla_acquired", "Bla_inhR_acquired",
    "Bla_ESBL_acquired", "Bla_ESBL_inhR_acquired", "Bla_Carb_acquired",
]

AMR_BOOL_FROM_RAW = {
    "amr__AGly": "AGly_acquired", "amr__Col": "Col_acquired", "amr__Fcyn": "Fcyn_acquired",
    "amr__Flq": "Flq_acquired", "amr__Gly": "Gly_acquired", "amr__MLS": "MLS_acquired",
    "amr__Phe": "Phe_acquired", "amr__Rif": "Rif_acquired", "amr__Sul": "Sul_acquired",
    "amr__Tet": "Tet_acquired", "amr__Tgc": "Tgc_acquired", "amr__Tmt": "Tmt_acquired",
    "amr__Bla": "Bla_acquired", "amr__inhR": "Bla_inhR_acquired",
    "amr__ESBL": "Bla_ESBL_acquired", "amr__ESBL_inhR": "Bla_ESBL_inhR_acquired",
    "amr__Carb": "Bla_Carb_acquired",
    "amr__SHV": "SHV_mutations", "amr__Omp": "Omp_mutations",
    "amr__Col_mut": "Col_mutations", "amr__Flq_mut": "Flq_mutations",
}

VIR_BOOL_FROM_RAW = {
    "vir__Ybt": "Yersiniabactin", "vir__Clb": "Colibactin", "vir__Iuc": "Aerobactin",
    "vir__Iro": "Salmochelin", "vir__Rmp": "RmpADC", "vir__RmpA2": "rmpA2",
}


def _present(series):
    """Kleborate uses '-' as its 'not detected' placeholder; anything else means present."""
    return series.fillna("-").astype(str).str.strip().ne("-")


def _clean_gene_token(tok):
    """Strip Kleborate allele-version suffixes (.v1) and inexact-match markers (^ * ?)
    from a single gene call so it matches cleanly across rows/periods."""
    tok = tok.strip()
    if tok in ("", "-"):
        return None
    tok = re.sub(r"[\^\*\?]+$", "", tok)   # strip trailing inexact-match markers first ...
    tok = re.sub(r"\.v\d+$", "", tok)      # ... then strip the allele-version suffix
    return tok or None


def _normalize_gene_key(name):
    """Turn a cleaned gene name into a case/typography-insensitive lookup key.

    Kleborate's own gene naming (e.g. "aac(6')-Ib") and the hAMRonization/CARD
    Gene_symbol for that same gene are usually identical apart from things like
    letter case, or which unicode character was used for the apostrophe/prime
    in names like aac(6')-Ib (straight apostrophe ' vs curly ' vs prime ' vs
    backtick). A plain dict lookup on the raw string misses these and the gene
    silently falls into "Other" even though it has a perfectly good CARD class.
    This collapses all of those variants down to one consistent key so the two
    files line up.
    """
    if name is None:
        return None
    s = str(name).strip()
    for ch in ("\u2019", "\u2018", "\u2032", "\u00b4", "`"):
        s = s.replace(ch, "'")
    s = re.sub(r"\s+", "", s)
    return s.lower()


def _row_acquired_genes(row, cols):
    genes = set()
    for col in cols:
        val = row.get(col)
        if pd.isna(val) or val == "-":
            continue
        for tok in str(val).split(";"):
            g = _clean_gene_token(tok)
            if g:
                genes.add(g)
    return genes


def _clean_drug_class_label(raw):
    """'aminoglycoside antibiotic' -> 'Aminoglycoside'. Just trims the
    redundant ' antibiotic' suffix CARD adds to some (not all) drug class
    names and capitalises the first letter -- no other rewriting, so
    whatever CARD calls a class is what shows up in the legend."""
    s = str(raw).strip()
    s = re.sub(r"\s+antibiotic$", "", s, flags=re.IGNORECASE)
    return s[:1].upper() + s[1:] if s else s


def _load_card_hits(path, min_identity=None, min_coverage=None):
    """Read a Kleborate hAMRonization AMR report and return only the CARD
    gene hits that carry a real (non '-') drug class, cleaned and ready to
    group. This is the single place the raw file is read and filtered --
    both panel d (per-genome drug-class prevalence) and panel e (per-gene
    drug-class categories) are built from this same filtered table, so
    there is no separate hand-written mapping anywhere else in the script.

    Filters applied, in order:
      1) database == CARD (DB_COLUMN / DB_VALUE) -- ignores hits reported
         from any other database in the same file (e.g. NCBI, ResFinder).
      2) %identity / %coverage >= min_identity / min_coverage.
      3) Drug_class is not missing/"-" -- CARD leaves this blank for a
         handful of genes (e.g. some efflux components), and that's not an
         informative category, so those hits are excluded rather than
         plotted as a "-" class.
    """
    if min_identity is None:
        min_identity = MIN_SEQ_IDENTITY
    if min_coverage is None:
        min_coverage = MIN_COVERAGE

    h = pd.read_csv(path, sep="\t", low_memory=False)
    required = {"Input_file_name", "Drug_class", "Sequence_identity", "Coverage"}
    missing = required - set(h.columns)
    if missing:
        raise KeyError(f"hAMRonization file is missing expected column(s): {sorted(missing)}")

    # --- 1) keep CARD hits only ---
    if DB_COLUMN in h.columns:
        n_before = len(h)
        h = h.loc[h[DB_COLUMN].astype(str).str.strip().str.lower() == DB_VALUE].copy()
        if h.empty and n_before:
            seen = sorted(pd.read_csv(path, sep="\t", usecols=[DB_COLUMN])[DB_COLUMN]
                           .dropna().astype(str).str.strip().unique())
            raise ValueError(
                f"No rows matched database '{DB_VALUE}' in column '{DB_COLUMN}'. "
                f"Values actually present in the file: {seen}. "
                f"Update DB_VALUE near the top of this script to match."
            )
        log(f"  hAMRonization: kept {len(h)}/{n_before} hit(s) from the CARD database")
    else:
        log(f"  hAMRonization: no '{DB_COLUMN}' column found -- assuming the whole "
            f"file is already CARD-only")

    # --- 2) identity / coverage filtering ---
    def _pct(series):
        return pd.to_numeric(series.astype(str).str.rstrip("%"), errors="coerce")

    identity = _pct(h["Sequence_identity"])
    coverage = _pct(h["Coverage"])
    # an unparseable identity/coverage value is kept, not dropped, since '-'
    # in these fields means "not applicable" (e.g. some mutation calls)
    # rather than "low confidence"
    keep = identity.fillna(100).ge(min_identity) & coverage.fillna(100).ge(min_coverage)
    dropped = (~keep).sum()
    if dropped:
        log(f"  hAMRonization: dropped {dropped} gene hit(s) below "
            f"{min_identity}% identity / {min_coverage}% coverage")
    h = h.loc[keep].copy()

    # --- 3) drop hits with no informative CARD drug class ---
    h["drug_class_clean"] = h["Drug_class"].apply(_clean_drug_class_label)
    no_class = h["drug_class_clean"].isin(["", "-"]) | h["drug_class_clean"].isna()
    if no_class.any():
        log(f"  hAMRonization: excluding {no_class.sum()} hit(s) with no CARD "
            f"drug class assigned ('-')")
    h = h.loc[~no_class].rename(columns={"Input_file_name": "assembly"})

    return h


def load_hamronization_drug_classes(path):
    """Pivot filtered CARD hits into one boolean column per drug class,
    one row per genome (assembly) -- used for panel d's per-genome
    drug-class prevalence over time."""
    h = _load_card_hits(path)
    pivot = (
        h.groupby(["assembly", "drug_class_clean"])
         .size().unstack(fill_value=0).astype(bool)
    )
    pivot.columns = [f"cardclass__{c}" for c in pivot.columns]
    log(f"  hAMRonization: {len(pivot)} genomes, {len(pivot.columns)} CARD drug classes "
        f"({', '.join(c.replace('cardclass__', '') for c in pivot.columns)})")
    return pivot.reset_index()


def load_gene_drug_class_map(path):
    """Build a {gene_symbol: drug_class} lookup from the same filtered CARD
    hits -- used for panel e to colour/group individual ARGs by their real
    CARD drug class (replaces the old hand-written classify_gene() regex
    rules). Gene_symbol values are cleaned with _clean_gene_token() (same
    as parse_acquired_genes) so e.g. 'qnrB1.v2' lines up with 'qnrB1'.
    Genes are grouped for the lookup by a normalized key
    (_normalize_gene_key: casefolded, with curly/prime apostrophe variants
    collapsed to a plain '), so CARD Gene_symbol values like "aac(6')-Ib"
    reliably match Kleborate's own naming for the same gene even if case or
    apostrophe character differs between the two files. If a gene has
    multiple CARD class calls across hits, the most frequent one is used."""
    h = _load_card_hits(path)
    gene_col = "Gene_symbol" if "Gene_symbol" in h.columns else "Gene_name"
    if gene_col not in h.columns:
        raise KeyError("hAMRonization file needs a 'Gene_symbol' or 'Gene_name' "
                        "column to build the per-gene drug-class map for panel e.")
    h["gene_clean"] = h[gene_col].apply(_clean_gene_token)
    h = h.dropna(subset=["gene_clean"])
    h["gene_key"] = h["gene_clean"].apply(_normalize_gene_key)
    top_class = (
        h.groupby("gene_key")["drug_class_clean"]
         .agg(lambda s: s.value_counts().idxmax())
    )
    return top_class.to_dict()


def attach_card_drug_classes(df, hamronization_path):
    """Merge the per-genome CARD drug-class booleans onto the main
    dataframe by assembly, and also return the per-gene drug-class map.
    Genomes present in df but missing from the hAMRonization file (e.g. a
    genome with zero AMR hits at all, which never appears as a row in a
    long-format report) get False for every class rather than NaN, since
    'no rows for this genome' correctly means 'no acquired resistance
    detected', not 'unknown'.
    """
    pivot = load_hamronization_drug_classes(hamronization_path)
    class_cols = [c for c in pivot.columns if c != "assembly"]
    df = df.merge(pivot, on="assembly", how="left")
    df[class_cols] = df[class_cols].fillna(False)
    unmatched = set(pivot["assembly"]) - set(df["assembly"])
    if unmatched:
        log(f"  Note: {len(unmatched)} assembly ID(s) in the hAMRonization file "
            f"had no match in the main table: {sorted(unmatched)[:5]}"
            f"{' ...' if len(unmatched) > 5 else ''}")

    gene_class_map = load_gene_drug_class_map(hamronization_path)
    return df, gene_class_map


def load_data(path):
    df = pd.read_csv(path, sep="\t", low_memory=False)

    # --- ST_clean: raw Kleborate output just calls this column 'ST' ---
    if "ST_clean" not in df.columns:
        if "ST" in df.columns:
            df["ST_clean"] = df["ST"]
        else:
            raise KeyError("Could not find an 'ST' or 'ST_clean' column in the input file.")

    # --- amr__* booleans: derive from raw '*_acquired' / '*_mutations' columns if absent ---
    for bool_col, raw_col in AMR_BOOL_FROM_RAW.items():
        if bool_col not in df.columns:
            df[bool_col] = _present(df[raw_col]) if raw_col in df.columns else False

    # --- vir__* booleans: derive from the raw virulence-locus columns ---
    for bool_col, raw_col in VIR_BOOL_FROM_RAW.items():
        if bool_col not in df.columns:
            df[bool_col] = _present(df[raw_col]) if raw_col in df.columns else False

    df["amr__Flq_combo"] = df[["amr__Flq", "amr__Flq_mut"]].any(axis=1, skipna=True)
    df["amr__Col_combo"] = df[["amr__Col", "amr__Col_mut"]].any(axis=1, skipna=True)
    df["amr__ESBL_combo"] = df[["amr__ESBL", "amr__ESBL_inhR"]].any(axis=1, skipna=True)

    # --- num_resistance_genes: count individual acquired-gene calls if not already provided ---
    if "num_resistance_genes" not in df.columns:
        present_cols = [c for c in ACQUIRED_COLS if c in df.columns]
        if present_cols:
            df["num_resistance_genes"] = df.apply(
                lambda r: len(_row_acquired_genes(r, present_cols)), axis=1
            )
        else:
            df["num_resistance_genes"] = np.nan

    # --- amr_genotypes_core: synthesize a 'gene=COMPLETE,...' string for fig_amr_e if absent ---
    if "amr_genotypes_core" not in df.columns:
        present_cols = [c for c in ACQUIRED_COLS if c in df.columns]
        if present_cols:
            df["amr_genotypes_core"] = df.apply(
                lambda r: ",".join(f"{g}=COMPLETE" for g in sorted(_row_acquired_genes(r, present_cols))),
                axis=1,
            )
        else:
            df["amr_genotypes_core"] = ""

    df["period"] = pd.cut(df["collection_year"], bins=PERIOD_BINS, labels=PERIOD_LABELS, right=True)
    df["siderophore_system_count"] = df[["vir__Ybt", "vir__Iuc", "vir__Iro"]].sum(axis=1)

    return df


def parse_acquired_genes(genotype_str):
    """Parse a Kleborate amr_genotypes_core-style string into a set of acquired-
    gene names, excluding point mutations (which contain '_'). Used by the
    gene x clonal-group heatmap (fig_amr_f_gene_clone_heatmap)."""
    if pd.isna(genotype_str) or genotype_str == "-":
        return set()
    genes = set()
    for item in str(genotype_str).split(","):
        name = item.split("=")[0].strip()
        if not name or "_" in name:
            continue
        cleaned = _clean_gene_token(name)
        if cleaned:
            genes.add(cleaned)
    return genes


# ----------------------------------------------------------------------
# FIGURE A: panel f — gene x clonal-group association heatmap  (v2)
# ----------------------------------------------------------------------
# ----------------------------------------------------------------------

# Filtering knobs -- raise these if the figure is still too tall/dense.
CG_HEATMAP_MIN_GENOMES = 10   # drop clonal groups with fewer genomes than this
CG_HEATMAP_GENE_MIN_PREV = 5  # % a gene must reach ...
CG_HEATMAP_GENE_MIN_CGS = 2   # ... in at least this many clonal groups to be shown
CG_HEATMAP_TOP_N_GENES = None # optional hard cap on rows (keep the N genes with
                              # the highest peak prevalence); None = no cap


def _prepare_gene_clone_data(df, gene_class_map,
                             min_cg_genomes=CG_HEATMAP_MIN_GENOMES,
                             gene_min_prev=CG_HEATMAP_GENE_MIN_PREV,
                             gene_min_cgs=CG_HEATMAP_GENE_MIN_CGS,
                             top_n_genes=CG_HEATMAP_TOP_N_GENES):
    """Build the gene x clonal-group prevalence matrix behind panel f.

    Returns a tuple, or None if nothing survives filtering:
      prev_mat   genes x CGs DataFrame, values = % of that CG's genomes
                 carrying the gene
      gene_cat   {gene: CARD drug class}  ("Other" where CARD gives none)
      gene_order genes sorted by drug class, then name
      cg_order   CGs ordered MDR -> Other -> HV, size-desc within each block
      cg_spans   [(block_label, start_col, end_col_exclusive), ...] for brackets
      cat_colors {drug class: colour}
      cg_counts  Series: genome count per CG, indexed by cg_order
    """
    def _as_bool(s):
        return s.astype(str).str.strip().str.lower().isin({"true", "1", "yes"})

    # real clonal groups only -- drop the "Unassigned" catch-all
    work = df[df["clonal_group"].notna()].copy()
    work = work[work["clonal_group"].astype(str).str.strip().ne("Unassigned")]
    if work.empty:
        return None

    cg_size = work["clonal_group"].value_counts()
    keep_cgs = cg_size[cg_size >= min_cg_genomes].index.tolist()
    if not keep_cgs:
        return None
    work = work[work["clonal_group"].isin(keep_cgs)]

    # per-genome acquired-gene sets -> presence matrix
    gene_sets = work["amr_genotypes_core"].apply(parse_acquired_genes)
    all_genes = sorted(set().union(*gene_sets)) if len(gene_sets) else []
    if not all_genes:
        return None
    presence = pd.DataFrame(
        {g: gene_sets.apply(lambda s, g=g: g in s) for g in all_genes},
        index=work.index,
    )
    presence["clonal_group"] = work["clonal_group"].values

    # % of each CG's genomes carrying each gene  (CG x gene)
    prevalence = presence.groupby("clonal_group")[all_genes].mean() * 100

    # keep a gene only if it clears gene_min_prev in >= gene_min_cgs clonal
    # groups -- this is what removes the many near-empty single-clone rows
    n_cgs_above = (prevalence >= gene_min_prev).sum(axis=0)  # per gene
    keep_genes = [g for g in all_genes if n_cgs_above[g] >= gene_min_cgs]
    if not keep_genes:
        return None

    # optional hard cap: keep the N genes with the highest peak prevalence
    if top_n_genes is not None and len(keep_genes) > top_n_genes:
        peak = prevalence[keep_genes].max(axis=0).sort_values(ascending=False)
        keep_genes = peak.head(top_n_genes).index.tolist()

    # gene -> CARD drug class (same rule as panel e)
    gene_cat = {g: gene_class_map.get(_normalize_gene_key(g), "Other")
                for g in keep_genes}
    categories = sorted(set(gene_cat.values()) - {"Other"})
    cat_colors = assign_class_colors(categories, fixed=FIXED_CLASS_COLORS)
    if "Other" in gene_cat.values():
        categories.append("Other")
        cat_colors["Other"] = (0.6, 0.6, 0.6, 1.0)  # grey, always last
    gene_order = sorted(keep_genes,
                        key=lambda g: (categories.index(gene_cat[g]), g))

    # classify each CG as MDR / HV / Other from the flags already in the data
    if "is_MDR_ST" in work.columns:
        mdr_by_cg = _as_bool(work["is_MDR_ST"]).groupby(work["clonal_group"]).any()
    else:
        mdr_by_cg = pd.Series(False, index=keep_cgs)
    if "is_HV_ST" in work.columns:
        hv_by_cg = _as_bool(work["is_HV_ST"]).groupby(work["clonal_group"]).any()
    else:
        hv_by_cg = pd.Series(False, index=keep_cgs)

    def _cat(cg):
        if bool(mdr_by_cg.get(cg, False)):
            return "MDR"
        if bool(hv_by_cg.get(cg, False)):
            return "HV"
        return "Other"

    blocks = {"MDR": [], "Other": [], "HV": []}
    for cg in keep_cgs:
        blocks[_cat(cg)].append(cg)
    for k in blocks:
        blocks[k] = sorted(blocks[k], key=lambda cg: -cg_size[cg])

    labelmap = {"MDR": "MDR clones", "HV": "hvKp clones"}
    cg_order, cg_spans = [], []
    for k in ("MDR", "Other", "HV"):
        members = blocks[k]
        if not members:
            continue
        start = len(cg_order)
        cg_order.extend(members)
        # Only create brackets/spans for the two major groups
        if k != "Other":
            cg_spans.append((labelmap[k], start, len(cg_order)))


    prev_mat = prevalence.T.reindex(index=gene_order, columns=cg_order)
    cg_counts = cg_size.reindex(cg_order)
    return prev_mat, gene_cat, gene_order, cg_order, cg_spans, cat_colors, cg_counts


 
def fig_amr_f_gene_clone_heatmap(df, gene_class_map,
                                 min_cg_genomes=CG_HEATMAP_MIN_GENOMES,
                                 gene_min_prev=CG_HEATMAP_GENE_MIN_PREV,
                                 gene_min_cgs=CG_HEATMAP_GENE_MIN_CGS,
                                 top_n_genes=CG_HEATMAP_TOP_N_GENES,
                                 cmap="Reds", vmax=100,
                                 filename="amr_f_gene_clone_heatmap.png"):
    """vmax<100 clips the colour scale to spread contrast into the low
    cells; cmap can be any colormap or a custom LinearSegmentedColormap."""
    log("\n=== AMR fig f: gene x clonal-group association heatmap ===")
    if "clonal_group" not in df.columns:
        log("  [skip] no 'clonal_group' column in the input -- cannot build "
            "the gene-clone heatmap")
        return
 
    prepared = _prepare_gene_clone_data(df, gene_class_map, min_cg_genomes,
                                        gene_min_prev, gene_min_cgs, top_n_genes)
    if prepared is None:
        log(f"  [skip] nothing left after filtering "
            f"(CG >= {min_cg_genomes} genomes; gene >= {gene_min_prev}% in "
            f">= {gene_min_cgs} CGs)")
        return
    prev_mat, gene_cat, gene_order, cg_order, cg_spans, cat_colors, cg_counts = prepared
 
    n_genes, n_cg = len(gene_order), len(cg_order)
    log(f"  {n_genes} genes x {n_cg} clonal groups (CGs shown: {cg_order})")
 
    tsv_path = f"{OUT_DIR}/gene_clone_prevalence.tsv"
    prev_mat.round(1).to_csv(tsv_path, sep="\t")
    log(f"  Saved: {tsv_path}")

    log("\n  Gene prevalence (%) by ST/clonal group:")
    log(prev_mat.round(1).to_string())
 
    # slightly larger canvas so the bigger labels have room
    fig_w = min(34, max(10, 0.50 * n_cg + 4.5))
    fig_h = min(40, max(7, 0.26 * n_genes + 2.6))
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(1, 3, width_ratios=[max(n_cg, 1), 0.35, 0.5], wspace=0.04)
    ax = fig.add_subplot(gs[0, 0])                 # heatmap
    ax_cat = fig.add_subplot(gs[0, 1], sharey=ax)  # gene drug-class swatch strip
    cax = fig.add_subplot(gs[0, 2])                # colourbar
 
    sns.heatmap(prev_mat, ax=ax, cmap=cmap, vmin=0, vmax=vmax,
                cbar_ax=cax,
                cbar_kws={"label": "Prevalence within clonal group (%)"},
                linewidths=0, linecolor="white")
    ax.set_xlabel("")
    ax.set_ylabel("")
 
    # --- gene + clonal-group tick labels: bigger, bold, black ---
    ax.set_yticks([i + 0.5 for i in range(n_genes)])
    ax.set_yticklabels(gene_order, rotation=0, fontsize=12,
                       fontweight="bold", color="black")
    ax.set_xticks([i + 0.5 for i in range(n_cg)])
    ax.set_xticklabels([f"{cg}" for cg in cg_order],
                       rotation=90, fontsize=12, fontweight="bold", color="black")
 
    # colourbar label: bold black
    cbar = ax.collections[0].colorbar
    cbar.set_label("Prevalence within clonal group (%)", fontsize=12,
                   fontweight="bold", color="black")
    cbar.ax.tick_params(labelsize=9)
 
    # grey separators BETWEEN drug-class blocks only
    prev_c = None
    for i, g in enumerate(gene_order):
        c = gene_cat[g]
        if prev_c is not None and c != prev_c:
            ax.axhline(i, color="#9a9a9a", lw=0.8, zorder=5)
        prev_c = c
 
    # drug-class colour strip on the right, aligned to the heatmap rows
    ax_cat.set_xlim(0, 1)
    ax_cat.axis("off")
    for i, g in enumerate(gene_order):
        ax_cat.add_patch(Rectangle((0, i), 1, 1, color=cat_colors[gene_cat[g]]))
 
    # --- clonal-group brackets: bigger, bold, black ---
    trans = ax.get_xaxis_transform()
    for label, start, end in cg_spans:
        ax.plot([start + 0.05, end - 0.05], [1.012, 1.012], transform=trans,
                color="black", lw=1.6, clip_on=False)
        ax.text((start + end) / 2, 1.025, label, transform=trans, ha="center",
                va="bottom", fontsize=12, fontweight="bold", color="black",
                clip_on=False)
 
    # --- legend anchored to the colourbar (not the figure edge); lower the 3.0 to move it closer ---
    seen, handles = set(), []
    for g in gene_order:
        c = gene_cat[g]
        if c not in seen:
            handles.append(plt.Line2D([0], [0], marker="s", color="w",
                                       markerfacecolor=cat_colors[c],
                                       markersize=12, label=c))
            seen.add(c)
    leg = fig.legend(handles=handles, loc="center left",
                     bbox_to_anchor=(3.4, 0.5), bbox_transform=cax.transAxes,
                     fontsize=13, title="Drug class (CARD)", title_fontsize=14)
    leg.get_title().set_fontweight("bold")
 
 
    plt.savefig(f"{OUT_DIR}/{filename}", bbox_inches="tight")
    plt.close()
    log(f"  Saved: {OUT_DIR}/{filename}")
# ----------------------------------------------------------------------
# FIGURE B: panel a — carriage rate of virulence gene clusters, by period
# ----------------------------------------------------------------------
VIR_GENE_CLUSTER_ROWS = [
    ("header", "Siderophore systems", None),
    ("cat", "Aerobactin", "vir__Iuc"),
    ("cat", "Salmochelin", "vir__Iro"),
    ("cat", "Yersiniabactin", "vir__Ybt"),
    ("header", "Capsule upregulation", None),
    ("cat", "rmpADC", "vir__Rmp"),
    ("cat", "rmpA2", "vir__RmpA2"),
    ("header", "Genotoxin", None),
    ("cat", "Colibactin", "vir__Clb"),
]
# Note: Kleborate does not score enterobactin (it is an intrinsic, near-universal
# K. pneumoniae siderophore), so it cannot be reproduced from this table.


def _draw_gene_clusters(ax, df, verbose=True, legend_kw=None):
    _l = log if verbose else (lambda *a, **k: None)
    _l("\n=== Virulence fig a: carriage rate of virulence gene clusters, by period ===")

    rows_data = {}
    for kind, label, col in VIR_GENE_CLUSTER_ROWS:
        if kind == "cat":
            g = df.groupby("period")[col].mean().reindex(PERIOD_ORDER)
            rows_data[label] = g.values
            _l(f"  {label}: " + ", ".join(f"{p}={v:.3f}" for p, v in zip(PERIOD_ORDER, g.values)))

    n_rows = len(VIR_GENE_CLUSTER_ROWS)
    y = np.arange(n_rows)[::-1]  # top-to-bottom in listed order
    h = 0.8 / len(PERIOD_ORDER)

    for i, p in enumerate(PERIOD_ORDER):
        y_vals, widths = [], []
        for row_idx, (kind, label, col) in enumerate(VIR_GENE_CLUSTER_ROWS):
            if kind != "cat":
                continue
            y_vals.append(y[row_idx] + i * h)
            widths.append(rows_data[label][PERIOD_ORDER.index(p)])
        ax.barh(y_vals, widths, height=h, color=PERIOD_COLORS[p], label=p)

    center_offset = h * (len(PERIOD_ORDER) - 1) / 2
    yticks = [y[i] + center_offset if kind == "cat" else y[i]
              for i, (kind, _, _) in enumerate(VIR_GENE_CLUSTER_ROWS)]
    ax.set_yticks(yticks)
    yticklabels = ax.set_yticklabels([label for _, label, _ in VIR_GENE_CLUSTER_ROWS])
    for tick, (kind, label, _) in zip(yticklabels, VIR_GENE_CLUSTER_ROWS):
        if kind == "header":
            tick.set_fontstyle("italic")
            tick.set_fontweight("bold")

    ax.set_xlabel("Carriage rate")
    ax.legend(**(legend_kw or dict(title="Time Period",title_fontsize=12,  fontsize=11, loc="lower right")))


def fig_vir_a_gene_clusters(df):
    fig, ax = plt.subplots(figsize=(8, 6.5))
    _draw_gene_clusters(ax, df)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_a_gene_cluster_carriage.png")
    plt.close()


# ----------------------------------------------------------------------
# FIGURE B: panel b — distribution of siderophore-system counts per isolate
# ----------------------------------------------------------------------
def fig_vir_b_siderophore_dist(df):
    log("\n=== Virulence fig b: distribution of siderophore-system counts per isolate ===")
    # Note: proxy uses the 3 acquired systems tracked by Kleborate (Ybt, Iuc, Iro);
    # the paper's 0-4 scale also counts intrinsic enterobactin, which Kleborate
    # does not score, so our scale here runs 0-3.
    tab = pd.crosstab(df["period"], df["siderophore_system_count"]).reindex(PERIOD_ORDER)
    prop = tab.div(tab.sum(axis=1), axis=0)
    n_per_period = tab.sum(axis=1)
    log(prop.round(3).to_string())

    max_count = int(prop.columns.max())
    sider_colors = {0: "#D9D9D9", 1: "#E8B4B5", 2: "#C0504D", 3: "#A6261D", 4: "#5C0A0A"}

    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    bottom = np.zeros(len(PERIOD_ORDER))
    # stack bottom -> top in descending count order (matches reference: highest counts at the
    # bottom, "0 systems" band at the top)
    for col in sorted(prop.columns, reverse=True):
        vals = prop[col].values
        ax.bar(PERIOD_ORDER, vals, bottom=bottom, color=sider_colors.get(int(col), "grey"),
               label=f"{int(col)}", edgecolor="white", linewidth=0.6)
        bottom += vals

    xticklabels = [f"{p}\n(n={n_per_period[p]})" for p in PERIOD_ORDER]
    ax.set_xticklabels(xticklabels)
    ax.set_ylabel("Rate")
    ax.set_ylim(0, 1)
    # legend ordered 0 (top) -> max (bottom), matching the visual stack
    handles, labels = ax.get_legend_handles_labels()
    order = sorted(range(len(labels)), key=lambda i: int(labels[i]))
    ax.legend([handles[i] for i in order], [labels[i] for i in order],
               title="No. of siderophore\nsystems present", bbox_to_anchor=(1.02, 1),
               loc="upper left", fontsize=12)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_b_siderophore_count_distribution.png")
    plt.close()


# ----------------------------------------------------------------------
# FIGURE B: panel c — heatmap of mean virulence score per ST (top N) x period
#            panel d — stacked bar of ST prevalence (top N) x period
# ----------------------------------------------------------------------
def fig_vir_c_d_st_panels(df, top_n=TOP_N_STS, top_n_heatmap=30):
    log(
        f"\n=== Virulence fig c/d: top {top_n_heatmap} STs (heatmap) "
        f"/ top {top_n} STs (prevalence) ==="
    )

    # Restrict both panels to genomes assigned to a collection-time period.
    df_period = df[df["period"].notna()].copy()
    n_period = (
        df_period["period"]
        .value_counts()
        .reindex(PERIOD_ORDER, fill_value=0)
    )
    period_labels = [
        f"{period}\n(N={int(n_period[period])})"
        for period in PERIOD_ORDER
    ]
    st_counts = df_period["ST_clean"].value_counts()

    def _group_sts(n):
        sts = st_counts.head(n).index.tolist()

        is_mdr = {
            st: bool(
                df_period.loc[df_period["ST_clean"] == st, "is_MDR_ST"].iloc[0]
            )
            for st in sts
        }
        is_hv = {
            st: bool(
                df_period.loc[df_period["ST_clean"] == st, "is_HV_ST"].iloc[0]
            )
            for st in sts
        }

        mdr = sorted(
            [st for st in sts if is_mdr[st]],
            key=lambda st: -st_counts[st],
        )
        hv = sorted(
            [st for st in sts if is_hv[st] and not is_mdr[st]],
            key=lambda st: -st_counts[st],
        )
        other = sorted(
            [st for st in sts if not is_mdr[st] and not is_hv[st]],
            key=lambda st: -st_counts[st],
        )
        return mdr, other, hv, mdr + other + hv

    # Panel c: mean virulence score by period for the most frequent dated STs.
    mdr_group, other_group, hv_group, ordered_sts = _group_sts(top_n_heatmap)

    log(f"  [heatmap] MDR STs: {mdr_group}")
    log(f"  [heatmap] Other prevalent STs: {other_group}")
    log(f"  [heatmap] Hypervirulent STs: {hv_group}")

    score_data = df_period[df_period["ST_clean"].isin(ordered_sts)]
    score_mat = score_data.pivot_table(
        index="period",
        columns="ST_clean",
        values="virulence_score",
        aggfunc="mean",
    ).reindex(index=PERIOD_ORDER, columns=ordered_sts)

    # Dated genomes with a non-missing virulence score, per displayed ST.
    n_per_st = (
        score_data.groupby("ST_clean")["virulence_score"]
        .count()
        .reindex(ordered_sts, fill_value=0)
    )

    log("Mean virulence score by ST x period:")
    log(score_mat.round(2).to_string())

    fig, ax = plt.subplots(figsize=(max(12, 0.5 * len(ordered_sts)), 4.6))
    sns.heatmap(
        score_mat,
        ax=ax,
        cmap="Reds",
        vmin=0,
        cbar_kws={"label": "Virulence score", "shrink": 0.6},
        linewidths=0.4,
        linecolor="white",
        annot=False,
    )
    ax.set_xlabel("")
    ax.set_ylabel("")

    # ST labels above; period labels and period sample sizes on the y-axis.
    ax.xaxis.set_ticks_position("top")
    ax.xaxis.set_label_position("top")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="left", rotation_mode="anchor")
    ax.set_yticklabels(period_labels, rotation=0, va="center")

    # Total dated sample count under each displayed ST.
    for i, st in enumerate(ordered_sts):
        ax.text(
            i + 0.5,
            len(PERIOD_ORDER) + 0.3,
            str(int(n_per_st[st])),
            ha="center",
            va="top",
            fontsize=8,
        )
    ax.text(
        -0.3,
        len(PERIOD_ORDER) + 0.3,
        "n=",
        ha="right",
        va="top",
        fontsize=8,
        fontweight="bold",
    )

    # Group brackets above the ST labels.
    trans = ax.get_xaxis_transform()
    n_mdr = len(mdr_group)
    n_other = len(other_group)
    n_hv = len(hv_group)
    y_line, y_text = 1.32, 1.36

    if n_mdr:
        ax.plot(
            [0, n_mdr],
            [y_line, y_line],
            transform=trans,
            color="black",
            lw=1.2,
            clip_on=False,
        )
        ax.text(
            n_mdr / 2,
            y_text,
            "MDR STs",
            transform=trans,
            ha="center",
            va="bottom",
            fontsize=11,
            fontweight="bold",
        )
    if n_hv:
        ax.plot(
            [n_mdr + n_other, n_mdr + n_other + n_hv],
            [y_line, y_line],
            transform=trans,
            color="black",
            lw=1.2,
            clip_on=False,
        )
        ax.text(
            n_mdr + n_other + n_hv / 2,
            y_text,
            "Hypervirulent STs",
            transform=trans,
            ha="center",
            va="bottom",
            fontsize=11,
            fontweight="bold",
        )

    plt.tight_layout()
    plt.savefig(
        f"{OUT_DIR}/vir_c_st_virulence_score_heatmap.png",
        bbox_inches="tight",
    )
    plt.close()

    # Panel d: ST prevalence by period, using the same dated cohort.
    mdr_group_d, other_group_d, hv_group_d, ordered_sts_d = _group_sts(top_n)

    log(f"  [prevalence] MDR STs: {mdr_group_d}")
    log(f"  [prevalence] Other prevalent STs: {other_group_d}")
    log(f"  [prevalence] Hypervirulent STs: {hv_group_d}")

    tab = pd.crosstab(
        df_period["period"],
        df_period["ST_clean"],
    ).reindex(index=PERIOD_ORDER, fill_value=0)

    prop = tab.div(tab.sum(axis=1), axis=0) * 100
    prop_top = prop.reindex(columns=ordered_sts_d, fill_value=0)
    prop_top["Others"] = 100 - prop_top.sum(axis=1)

    log("\nST prevalence (%) by period:")
    log(prop_top.round(2).to_string())

    colors = (
        list(plt.cm.tab20(np.linspace(0, 1, 20)))
        + list(plt.cm.tab20b(np.linspace(0, 1, 20)))
    )
    color_map = {
        st: colors[i % len(colors)]
        for i, st in enumerate(ordered_sts_d)
    }
    color_map["Others"] = "lightgrey"

    fig, ax = plt.subplots(figsize=(10, 5))
    left = np.zeros(len(PERIOD_ORDER))
    yy = np.arange(len(PERIOD_ORDER))

    for st in prop_top.columns:
        vals = prop_top[st].values
        ax.barh(
            yy,
            vals,
            left=left,
            color=color_map[st],
            label=st,
            edgecolor="white",
            linewidth=0.3,
        )
        left += vals

    ax.set_yticks(yy)
    ax.set_yticklabels(period_labels)
    ax.set_xlabel("Prevalence (%)")
    ax.set_title(
        f"ST prevalence over time (top {top_n} STs)",
        loc="left",
        fontweight="bold",
    )
    ax.legend(
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        fontsize=7.5,
        ncol=1,
    )
    plt.tight_layout()
    plt.savefig(
        f"{OUT_DIR}/vir_d_st_prevalence_stacked.png",
        bbox_inches="tight",
    )
    plt.close()
    
def fig_genomes_by_year_and_country(df, top_n=12):
    """Plot annual genome counts by country; less frequent countries are grouped."""
    log("\n=== Genome counts by collection year and country ===")

    if "collection_year" not in df.columns or COUNTRY_COL not in df.columns:
        log("  [skip] collection_year or country column is missing")
        return

    work = df[["collection_year", COUNTRY_COL]].copy()
    work["collection_year"] = pd.to_numeric(
        work["collection_year"], errors="coerce"
    )
    work = work.dropna(subset=["collection_year"])
    work = work[work["collection_year"] % 1 == 0].copy()

    if work.empty:
        log("  [skip] no valid integer collection years")
        return

    work["collection_year"] = work["collection_year"].astype(int)
    work["country_std"] = (
        work[COUNTRY_COL]
        .fillna("Unknown / not reported")
        .astype(str)
        .str.split(":")
        .str[0]
        .str.strip()
        .replace("", "Unknown / not reported")
    )

    country_totals = work["country_std"].value_counts()
    top_countries = country_totals.head(top_n).index.tolist()

    work["country_group"] = np.where(
        work["country_std"].isin(top_countries),
        work["country_std"],
        "Other countries",
    )

    counts = (
        pd.crosstab(work["collection_year"], work["country_group"])
        .sort_index()
    )

    country_order = [
        country for country in top_countries if country in counts.columns
    ]
    if "Other countries" in counts.columns:
        country_order.append("Other countries")
    counts = counts.reindex(columns=country_order, fill_value=0)

    # Include years with no sampled genomes so the x-axis remains continuous.
    all_years = range(counts.index.min(), counts.index.max() + 1)
    counts = counts.reindex(all_years, fill_value=0)
    counts.index.name = "collection_year"

    country_n = work["country_group"].value_counts()
    labels = [
        f"{country} (n={int(country_n[country])})"
        for country in country_order
    ]

    fig, ax = plt.subplots(figsize=(14, 7))
    colors = plt.cm.tab20(np.linspace(0, 1, len(country_order)))

    ax.stackplot(
        counts.index,
        *[counts[country].values for country in country_order],
        labels=labels,
        colors=colors,
        alpha=0.9,
    )

    ax.set_xlabel("Collection year", fontsize=15, fontweight="bold")
    ax.set_ylabel("Number of genomes", fontsize=15, fontweight="bold")
    ax.tick_params(axis="both", labelsize=12)

    for tick_label in ax.get_xticklabels() + ax.get_yticklabels():
        tick_label.set_fontweight("bold")

    ax.set_xlim(counts.index.min(), counts.index.max())
    ax.set_xticks(list(counts.index)[::2])

    legend = ax.legend(
    title="Country (total genomes)",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    fontsize=12,
    title_fontsize=13,
    )

    legend.get_title().set_fontweight("bold")
    for label in legend.get_texts():
        label.set_fontweight("normal")

    ax.grid(axis="y", color="0.9", linewidth=0.6)
    plt.tight_layout()

    output = f"{OUT_DIR}/genomes_by_year_and_country.png"
    plt.savefig(output, dpi=600, bbox_inches="tight")
    plt.close()

    counts.to_csv(
        f"{OUT_DIR}/genomes_by_year_and_country.tsv",
        sep="\t",
    )
    log(f"  Saved: {output}")
    log(f"  Included {len(work)} genomes with valid collection years")
    
# ======================================================================
# GEOGRAPHIC (SUB-REGION) + VIRULENCE-CI ADD-ON  for temporal_dynamics.py
# ----------------------------------------------------------------------
# Self-contained section reusing load_data(), parse_acquired_genes(), PERIOD_ORDER /
# PERIOD_COLORS, OUT_DIR and log(). Colours are colourblind-safe: Okabe-Ito for small
# categorical sets and Paul Tol 'muted' for larger ones. The 4-class geo panel is built from
# Kleborate class booleans (amr__Carb / amr__ESBL / amr__Flq / amr__AGly), so this section
# runs on the metadata TSV alone, except geo panel e, which needs the hAMRonization CARD report.
# ======================================================================

# ---- column constants (change here if your TSV names them differently) ----
COUNTRY_COL = "country"      # free-text country; ":subregion" suffixes are trimmed
REGION_COL  = "region"       # UN M49 sub-region; auto-derived from COUNTRY_COL if absent/blank
CG_COL      = "clonal_group" # clonal-group label used for geo panel c

MIN_N_PER_GROUP = 10         # a region x period (or country x period) cell is only
                             # drawn where it has at least this many genomes

REGION_ORDER = [
    "Northern Africa",
    "Western Africa",
    "Middle Africa",
    "Eastern Africa",
    "Southern Africa",
]


REGION_COLORS = {
    "Northern Africa": "#EE6677",
    "Western Africa":  "#CCBB44",
    "Middle Africa":   "#999933",
    "Eastern Africa":  "#44AA99",
    "Southern Africa": "#332288",
    "Other/unknown":   "#BBBBBB",
}

# The 4 main drug classes for geo panel d, mapped to Kleborate class booleans
# created in load_data(). Carbapenem is pinned red (matches the rest of the
# figures); the other three take Okabe-Ito colours.
GEO_DRUG_CLASSES = {
    "Carbapenem":                     "amr__Carb",
    "Third-generation cephalosporin": "amr__ESBL_combo",
    "Fluoroquinolone":                "amr__Flq_combo",
    "Aminoglycoside":                 "amr__AGly",
}
# ColorBrewer "Dark2" — colourblind-safe, widely used in publications
GEO_DRUG_CLASS_COLORS = {
    "Carbapenem":                     "#E69F00",  # orange
    "Third-generation cephalosporin": "#56B4E9",  # sky blue
    "Fluoroquinolone":                "#009E73",  # bluish green
    "Aminoglycoside":                 "#CC79A7",  # reddish purple
}

TOP_N_CG_GEO = 18   # clonal groups shown individually in geo panel c (rest -> "Others")

# Virulence gene clusters (label, vir__ boolean column) for the CI / country /
# region virulence figures. Matches the vir__ columns made in load_data().
VIR_CI_CLUSTERS = [
    ("Aerobactin",     "vir__Iuc"),
    ("Salmochelin",    "vir__Iro"),
    ("Yersiniabactin", "vir__Ybt"),
    ("rmpADC",         "vir__Rmp"),
    ("rmpA2",          "vir__RmpA2"),
    ("Colibactin",     "vir__Clb"),
]

# ---- colourblind-safe qualitative palettes ----
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442",
             "#0072B2", "#D55E00", "#CC79A7", "#000000"]
TOL_MUTED = ["#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE",
             "#882255", "#44AA99", "#999933", "#AA4499"]

_COUNTRY_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*", ">", "<", "h", "p", "d", "H"]


# Distinct, white-readable qualitative palette for the per-country line plots
# (matplotlib tab10 + tab20b darks; no pale yellows that wash out on white).
COUNTRY_PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
    "#17becf", "#bcbd22", "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173",
]


def _country_colors(n):
    reps = -(-n // len(COUNTRY_PALETTE))          # ceil division; cycle if >14 countries
    return [mcolors.to_rgb(c) for c in (COUNTRY_PALETTE * reps)[:n]]


def get_qualitative_colors(n):
    """n distinct, colourblind-friendlier colours: Okabe-Ito (minus black) then
    Tol 'muted', interpolated only if more than the ~15 are needed. Used by the
    clonal-group composition panel (geo c)."""
    base = [c for c in OKABE_ITO if c != "#000000"]
    for c in TOL_MUTED:
        if c not in base:
            base.append(c)
    if n <= len(base):
        return [mcolors.to_rgb(c) for c in base[:n]]
    cmap = mcolors.LinearSegmentedColormap.from_list("qual", base)
    return [cmap(i / (n - 1)) for i in range(n)]


# ---- confidence-interval helpers ----
def wilson_ci(k, n, z=1.96):
    """Wilson 95% CI for a proportion. Returns (point_estimate, lo, hi)."""
    if n == 0:
        return np.nan, np.nan, np.nan
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = (z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2))) / denom
    lo = max(0.0, centre - half)
    hi = min(1.0, centre + half)
    # guarantee lo <= p <= hi so error bars (p-lo, hi-p) are never negative
    # (floating-point rounding at the clamp can otherwise nudge hi just below p=1)
    return p, min(lo, p), max(hi, p)


def mean_ci(vals, z=1.96):
    """Normal-approximation 95% CI for a mean. Returns (mean, lo, hi)."""
    vals = np.asarray(vals, dtype=float)
    vals = vals[~np.isnan(vals)]
    n = len(vals)
    if n == 0:
        return np.nan, np.nan, np.nan
    m = float(np.mean(vals))
    if n == 1:
        return m, m, m
    se = float(np.std(vals, ddof=1)) / np.sqrt(n)
    return m, m - z * se, m + z * se

def attach_region(df):
    if REGION_COL not in df.columns:
        raise KeyError(f"Input file must contain a '{REGION_COL}' column.")

    df[REGION_COL] = df[REGION_COL].fillna("Other/unknown").astype(str).str.strip()

    log("  [geo] genomes per sub-region:")
    log(df[df[REGION_COL].isin(REGION_ORDER)][REGION_COL]
        .value_counts().reindex(REGION_ORDER, fill_value=0).to_string())
    return df

# ======================================================================
# GEO PANEL a / b : resistance burden (AMR score, ARG count) by sub-region
# ======================================================================
def _region_boxplot(df, value_col, ylabel, filename, decimals=2):
    sub = df[df[REGION_COL].isin(REGION_ORDER)]
    data = [
        sub.loc[sub[REGION_COL] == region, value_col].dropna().to_numpy()
        for region in REGION_ORDER
    ]
    ns = [len(values) for values in data]
    positions = np.arange(len(REGION_ORDER))
    rng = np.random.default_rng(0)

    fig, ax = plt.subplots(figsize=(8, 5.8))

    # Draw boxplots first so the sample points remain visible on top.
    boxes = ax.boxplot(
        data,
        positions=positions,
        widths=0.55,
        patch_artist=True,
        showfliers=False,
        showmeans=True,
        meanprops={
            "marker": "o",
            "markerfacecolor": "white",
            "markeredgecolor": "black",
            "markersize": 5,
        },
        zorder=3,
    )

    for box, region in zip(boxes["boxes"], REGION_ORDER):
        box.set_facecolor(REGION_COLORS[region])
        box.set_edgecolor("black")
        box.set_alpha(0.9)
        box.set_linewidth(0.8)

    # Keep boxplot outlines and mean markers visible above the points.
    for element in ("whiskers", "caps", "medians", "means"):
        for artist in boxes[element]:
            artist.set_color("black")
            artist.set_linewidth(0.8)
            artist.set_zorder(5)

    # Horizontally jitter points to reduce overlap; preserve their true values.
    for position, values in zip(positions, data):
        if len(values):
            jitter = rng.uniform(-0.18, 0.18, size=len(values))
            ax.scatter(
                position + jitter,
                values,
                s=8,
                color="black",
                alpha=0.25,
                linewidths=0,
                zorder=4,
            )

    for position, values in zip(positions, data):
        if len(values):
            mean_value = float(np.mean(values))
            ax.text(
                position + 0.28,
                mean_value,
                f"{mean_value:.{decimals}f}",
                va="center",
                fontsize=9,
                fontweight="bold",
            )

    ax.set_xticks(positions)
    ax.set_xticklabels(
        [f"{region}\n(n={n})" for region, n in zip(REGION_ORDER, ns)],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
        fontweight="bold",
    )
    ax.set_ylabel(ylabel, fontweight="bold")
    ax.grid(axis="y", color="0.9", linewidth=0.6)
    ax.set_axisbelow(True)

    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/{filename}", dpi=600, bbox_inches="tight")
    plt.close()

def fig_geo_a_amr_score(df):
    log("\n=== Geo a: AMR score by sub-region ===")
    _region_boxplot(df, "resistance_score", "AMR score",
                    "geo_a_amr_score_by_region.png", decimals=2)


def fig_geo_b_arg_count(df):
    log("\n=== Geo b: number of ARGs by sub-region ===")
    _region_boxplot(df, "num_resistance_genes", "Number of ARGs",
                    "geo_b_arg_count_by_region.png", decimals=2)


# ======================================================================
# GEO PANEL c : clonal-group composition by sub-region
# ======================================================================
def _cg_group_tag(df, cg):
    """MDR-associated / HV-associated / other, from is_MDR_ST / is_HV_ST."""
    rows = df[df[CG_COL] == cg]
    is_mdr = rows["is_MDR_ST"].astype(str).str.strip().str.lower().isin({"true", "1", "yes"}).any()
    is_hv = rows["is_HV_ST"].astype(str).str.strip().str.lower().isin({"true", "1", "yes"}).any()
    if is_mdr:
        return "MDR-associated CG"
    if is_hv:
        return "HV-associated CG"
    return "other CG"


def fig_geo_c_cg_composition(df, top_n=TOP_N_CG_GEO):
    log("\n=== Geo c: clonal-group composition by sub-region ===")
    if CG_COL not in df.columns:
        log(f"  [skip] no '{CG_COL}' column")
        return
    sub = df[df[REGION_COL].isin(REGION_ORDER) & df[CG_COL].notna()].copy()
    sub = sub[sub[CG_COL].astype(str).str.strip().ne("Unassigned")]
    if sub.empty:
        log("  [skip] no clonal-group data after filtering")
        return

    # top-N CGs overall; everything else -> "Others"; order MDR -> other -> HV
    cg_counts = sub[CG_COL].value_counts()
    top_cgs = cg_counts.head(top_n).index.tolist()
    tags = {cg: _cg_group_tag(sub, cg) for cg in top_cgs}
    rank = {"MDR-associated CG": 0, "other CG": 1, "HV-associated CG": 2}
    ordered = sorted(top_cgs, key=lambda cg: (rank[tags[cg]], -cg_counts[cg]))

    sub["cg_bucket"] = np.where(sub[CG_COL].isin(ordered), sub[CG_COL], "Others")
    tab = pd.crosstab(sub[REGION_COL], sub["cg_bucket"]).reindex(REGION_ORDER, fill_value=0)
    prop = tab.div(tab.sum(axis=1), axis=0) * 100
    region_n = tab.sum(axis=1)

    stack_order = ordered + ["Others"]
    colors = get_qualitative_colors(len(ordered))
    cg_color = {cg: colors[i] for i, cg in enumerate(ordered)}
    cg_color["Others"] = (0.83, 0.83, 0.83)

    log("CG composition (%) by sub-region:")
    log(prop.reindex(columns=stack_order, fill_value=0).round(1).to_string())

    fig, ax = plt.subplots(figsize=(11, 5.6))
    yy = np.arange(len(REGION_ORDER))[::-1]
    left = np.zeros(len(REGION_ORDER))
    for cg in stack_order:
        vals = prop.get(cg, pd.Series(0, index=REGION_ORDER)).reindex(REGION_ORDER, fill_value=0).values
        ax.barh(yy, vals, left=left, color=cg_color[cg], edgecolor="white", linewidth=0.3,
                label=cg)   # CG name only; category shown via brackets, not repeated text
        left += vals

    ax.set_yticks(yy)
    ax.set_yticklabels([f"{r}\n(n={region_n[r]})" for r in REGION_ORDER], fontweight="bold")
    ax.set_xlabel("Composition within sub-region (%)")
    ax.set_xlim(0, 100)

    # --- legend with CG names only, grouped by category using side brackets ---
    leg = ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8.5, ncol=1,
                    title="Clonal group", title_fontsize=10, borderaxespad=0.0)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    text_by_label = {t.get_text(): t for t in leg.get_texts()}

    # contiguous category blocks among the ordered CGs (ordered is MDR -> other -> HV)
    cat_short = {"MDR-associated CG": "MDR", "other CG": "Other", "HV-associated CG": "hvKp"}
    groups = []
    for cg in ordered:
        s = cat_short[tags[cg]]
        if groups and groups[-1][0] == s:
            groups[-1][1].append(cg)
        else:
            groups.append([s, [cg]])

    x_right = inv.transform((leg.get_window_extent(renderer).x1, 0))[0]
    bx, tick = x_right + 0.012, 0.008   # vertical bar + left-pointing ticks (toward legend)
    for short, cgs in groups:
        ys = []
        for cg in cgs:
            t = text_by_label.get(cg)
            if t is None:
                continue
            ext = t.get_window_extent(renderer)
            ys += [inv.transform((0, ext.y0))[1], inv.transform((0, ext.y1))[1]]
        if not ys:
            continue
        y0, y1 = min(ys), max(ys)
        fig.add_artist(plt.Line2D([bx - tick, bx, bx, bx - tick], [y0, y0, y1, y1],
                                  transform=fig.transFigure, color="black", lw=1.3, clip_on=False))
        fig.text(bx + 0.004, (y0 + y1) / 2, short, rotation=90, va="center", ha="left",
                 fontsize=10, fontweight="bold")

    plt.savefig(f"{OUT_DIR}/geo_c_cg_composition_by_region.png", dpi=600, bbox_inches="tight")
    plt.close()
    
# ======================================================================
# GEO PANEL d : 4-class drug-resistance prevalence by sub-region
# ======================================================================
def fig_geo_d_drugclass(df):
    log("\n=== Geo d: drug-class resistance prevalence by sub-region ===")
    sub = df[df[REGION_COL].isin(REGION_ORDER)]
    classes = [c for c in GEO_DRUG_CLASSES if GEO_DRUG_CLASSES[c] in df.columns]
    missing = [c for c in GEO_DRUG_CLASSES if GEO_DRUG_CLASSES[c] not in df.columns]
    if missing:
        log(f"  [note] class booleans not found, skipped: {missing}")
    if not classes:
        log("  [skip] none of the drug-class columns are present")
        return

    pct = pd.DataFrame(
        {c: sub.groupby(REGION_COL)[GEO_DRUG_CLASSES[c]].mean().reindex(REGION_ORDER) * 100
         for c in classes}
    )
    region_n = sub[sub[REGION_COL].isin(REGION_ORDER)].groupby(REGION_COL).size().reindex(REGION_ORDER)
    log("Resistance prevalence (%) by sub-region:")
    log(pct.round(1).to_string())

    fig, ax = plt.subplots(figsize=(10, 5.6))
    x = np.arange(len(REGION_ORDER))
    w = 0.8 / len(classes)
    for i, c in enumerate(classes):
        vals = pct[c].values
        bars = ax.bar(x + i * w, vals, width=w, color=GEO_DRUG_CLASS_COLORS.get(c, "grey"),
                      edgecolor="black", linewidth=0.4, label=c)
        for b, v in zip(bars, vals):
            if not np.isnan(v):
                ax.text(b.get_x() + b.get_width() / 2, v + 1, f"{v:.1f}",
                        ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    ax.set_xticks(x + w * (len(classes) - 1) / 2)
    ax.set_xticklabels([f"{r}\n(n={region_n[r]})" for r in REGION_ORDER],
                       rotation=45, ha="right", rotation_mode="anchor", fontweight="bold")
    ax.set_ylabel("Prevalence (%)")
    ax.set_ylim(0, 105)
    ax.legend(title="Drug class", title_fontsize=10, fontsize=9,
              bbox_to_anchor=(1.01, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/geo_d_drugclass_by_region.png", dpi=600, bbox_inches="tight")
    plt.close()


# ======================================================================
# GEO PANEL e : clonal group / ST  x  country dot-plot, coloured by
# carbapenemase, with top (per CG/ST) and right (per country) marginal
# stacked-bar counts. Needs the hAMRonization CARD report (the -a file):
# the per-genome carbapenemase class is read from CARD carbapenem hits.
# ======================================================================
CARB_ORDER = ["KPC", "NDM", "OXA", "VIM", "other", "multiple", "none"]
CARB_COLORS = {            # Paul Tol 'muted' (colourblind-safe) + grey for none
    "KPC":      "#117733",
    "NDM":      "#332288",
    "OXA":      "#CC6677",
    "VIM":      "#88CCEE",
    "other":    "#DDCC77",
    "multiple": "#882255",
    "none":     "#D9D9D9",
}
TOP_N_X_GEO_E = 35   # how many CG/ST columns to show individually (rest -> "Other")


def carbapenemase_class_map(hamronization_path):
    """{assembly: carbapenemase class} from CARD carbapenem-class hits.
    A gene maps to KPC/NDM/OXA/VIM by name, else 'other'; a genome with two
    different families is 'multiple'. Genomes with no carbapenem hit are absent
    from the dict (treated as 'none' by the caller)."""
    h = _load_card_hits(hamronization_path)
    carb = h[h["Drug_class"].astype(str).str.contains("carbapenem", case=False, na=False)].copy()
    gene_col = "Gene_symbol" if "Gene_symbol" in carb.columns else "Gene_name"

    def _family(g):
        u = str(g).upper()
        for fam in ("KPC", "NDM", "VIM", "OXA"):
            if fam in u:
                return fam
        return "other"

    carb["fam"] = carb[gene_col].apply(_family)

    def _cls(fams):
        fams = set(fams)
        if not fams:
            return "none"
        return next(iter(fams)) if len(fams) == 1 else "multiple"

    return carb.groupby("assembly")["fam"].apply(_cls).to_dict()


def fig_geo_e_carbapenemase(df, hamronization_path, top_n_x=TOP_N_X_GEO_E):
    log("\n=== Geo e: CG/ST x country dot-plot coloured by carbapenemase ===")
    xcol = CG_COL if CG_COL in df.columns else "ST_clean"
    if COUNTRY_COL not in df.columns:
        log(f"  [skip] no '{COUNTRY_COL}' column")
        return

    sub = df[df[REGION_COL].isin(REGION_ORDER)].copy()
    sub["carb_class"] = sub["assembly"].map(carbapenemase_class_map(hamronization_path)).fillna("none")
    sub["country_std"] = sub[COUNTRY_COL].apply(
        lambda c: "Unknown" if pd.isna(c) else str(c).split(":")[0].strip())
    sub = sub[sub["country_std"] != "Unknown"]
    if sub.empty:
        log("  [skip] nothing to plot after filtering")
        return

    # x: top-N CG/ST by count, rest -> "Other"
    x_counts = sub[xcol].astype(str).value_counts()
    top_x = x_counts.head(top_n_x).index.tolist()
    sub["x_bucket"] = np.where(sub[xcol].astype(str).isin(top_x), sub[xcol].astype(str), "Other")
    x_order = top_x + ["Other"]
    x_idx = {x: i for i, x in enumerate(x_order)}

    # y: countries grouped by region (region order; alpha within region)
    country_order, spans = [], []
    for region in REGION_ORDER:
        cs = sorted(sub.loc[sub[REGION_COL] == region, "country_std"].unique())
        if not cs:
            continue
        start = len(country_order)
        country_order += cs
        spans.append((region, start, len(country_order)))
    y_idx = {c: i for i, c in enumerate(country_order)}

    nx, ny = len(x_order), len(country_order)
    fig = plt.figure(figsize=(max(14, 0.34 * nx + 4), max(8, 0.34 * ny + 3)))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.16], height_ratios=[0.16, 1],
                          hspace=0.02, wspace=0.02)
    ax = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax)

    # --- main dot-plot: 'none' first (grey background), coloured on top ---
    rng = np.random.default_rng(0)
    for cls_name in ["none"] + [c for c in CARB_ORDER if c != "none"]:
        d = sub[sub["carb_class"] == cls_name]
        if d.empty:
            continue
        xs = d["x_bucket"].map(x_idx).to_numpy(float) + rng.uniform(-0.34, 0.34, len(d))
        ys = d["country_std"].map(y_idx).to_numpy(float) + rng.uniform(-0.34, 0.34, len(d))
        ax.scatter(xs, ys, s=9, color=CARB_COLORS[cls_name], linewidths=0,
                   alpha=0.35 if cls_name == "none" else 0.85, zorder=2 if cls_name == "none" else 3)

    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(-0.5, ny - 0.5)
    ax.invert_yaxis()                                   # first country at top
    ax.set_xticks(range(nx))
    x_n = sub["x_bucket"].value_counts()                     # genomes per CG/ST column
    ax.set_xticklabels([f"{xb} (n={int(x_n.get(xb, 0))})" for xb in x_order],
                       rotation=90, fontsize=12)
    ax.set_yticks(range(ny))
    ax.set_yticklabels(country_order, fontsize=12)
    ax.set_xlabel("Clonal groups / sequence types", fontsize=15)
    ax.grid(True, color="0.9", lw=0.4, zorder=0)

    # --- top marginal: genomes per CG/ST, stacked by carbapenemase ---
    topc = (pd.crosstab(sub["x_bucket"], sub["carb_class"])
              .reindex(index=x_order, columns=CARB_ORDER, fill_value=0))
    bottom = np.zeros(nx)
    for cls_name in CARB_ORDER:
        ax_top.bar(range(nx), topc[cls_name].values, bottom=bottom, width=0.8,
                   color=CARB_COLORS[cls_name], linewidth=0)
        bottom += topc[cls_name].values
    ax_top.set_ylabel("Number of\ngenomes", fontsize=12)
    ax_top.tick_params(labelbottom=False, labelsize=10)

    # --- right marginal: genomes per country, stacked by carbapenemase ---
    rightc = (pd.crosstab(sub["country_std"], sub["carb_class"])
                .reindex(index=country_order, columns=CARB_ORDER, fill_value=0))
    left = np.zeros(ny)
    for cls_name in CARB_ORDER:
        ax_right.barh(range(ny), rightc[cls_name].values, left=left, height=0.8,
                      color=CARB_COLORS[cls_name], linewidth=0)
        left += rightc[cls_name].values
    ax_right.set_xlabel("Number of\ngenomes", fontsize=12)
    ax_right.tick_params(labelleft=False, labelsize=10)

    # --- region brackets down the left side, grouping the countries ---
    # labels are horizontal (left of the brackets) so short regions don't collide
    trans = ax.get_yaxis_transform()   # x in axes fraction, y in data coords
    for region, start, end in spans:
        ax.plot([-0.10, -0.13, -0.13, -0.10], [start - 0.4, start - 0.4, end - 0.6, end - 0.6],
                transform=trans, color="black", lw=1.2, clip_on=False)
        ax.text(-0.15, (start + end - 1) / 2, region, transform=trans, rotation=0,
                va="center", ha="right", fontsize=13, fontweight="bold")

    # --- carbapenemase legend (top-right corner) ---
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=CARB_COLORS[c],
                          markersize=13, label=c) for c in CARB_ORDER]
    fig.legend(handles=handles, title="Carbapenemase", loc="upper right",
               bbox_to_anchor=(0.995, 0.995), fontsize=14, title_fontsize=15, frameon=True)

    plt.savefig(f"{OUT_DIR}/geo_e_carbapenemase_cg_country.png", dpi=600, bbox_inches="tight")
    plt.close()
    log(f"  carbapenemase classes: "
        + ", ".join(f"{c}={int((sub['carb_class'] == c).sum())}" for c in CARB_ORDER))
# ======================================================================
# VIRULENCE fig a (CI version): gene-cluster carriage by period + Wilson CI
# ======================================================================
def fig_vir_a_ci(df):
    log("\n=== Virulence a (CI): gene-cluster carriage by period with Wilson 95% CI ===")
    period_n = df["period"].value_counts().reindex(PERIOD_ORDER, fill_value=0)

    # Use the grouped-row layout (with the italic 'Siderophore systems' /
    # 'Capsule upregulation' / 'Genotoxin' section headers) from the plain
    # version, but draw Wilson-CI error bars on each bar.
    n_rows = len(VIR_GENE_CLUSTER_ROWS)
    y = np.arange(n_rows)[::-1]           # listed order, top -> bottom
    h = 0.8 / len(PERIOD_ORDER)

    # precompute carriage + Wilson CI per (cat row, period)
    rows_ci = {}
    for kind, label, col in VIR_GENE_CLUSTER_ROWS:
        if kind != "cat":
            continue
        rows_ci[label] = {}
        for p in PERIOD_ORDER:
            d = df.loc[df["period"] == p, col]
            k, n = int(d.sum()), int(d.notna().sum())
            rows_ci[label][p] = wilson_ci(k, n)
            est, lo, hi = rows_ci[label][p]
            log(f"  {label} [{p}]: {k}/{n} = {0 if np.isnan(est) else est:.3f} "
                f"(95% CI {lo:.3f}-{hi:.3f})")

    fig, ax = plt.subplots(figsize=(9.5, 7))
    for i, p in enumerate(PERIOD_ORDER):
        y_vals, widths, lo_err, hi_err = [], [], [], []
        for row_idx, (kind, label, col) in enumerate(VIR_GENE_CLUSTER_ROWS):
            if kind != "cat":
                continue
            est, lo, hi = rows_ci[label][p]
            y_vals.append(y[row_idx] + i * h)
            widths.append(0 if np.isnan(est) else est)
            lo_err.append(0 if np.isnan(est) else est - lo)
            hi_err.append(0 if np.isnan(est) else hi - est)
        ax.barh(y_vals, widths, height=h, color=PERIOD_COLORS[p], edgecolor="none",
                label=f"{p} (n={period_n[p]})",
                xerr=[lo_err, hi_err],
                error_kw=dict(ecolor="black", lw=0.9, capsize=2))

    center_offset = h * (len(PERIOD_ORDER) - 1) / 2
    yticks = [y[i] + center_offset if kind == "cat" else y[i]
              for i, (kind, _, _) in enumerate(VIR_GENE_CLUSTER_ROWS)]
    ax.set_yticks(yticks)
    yticklabels = ax.set_yticklabels([label for _, label, _ in VIR_GENE_CLUSTER_ROWS],
                                     fontsize=14)
    for tick, (kind, label, _) in zip(yticklabels, VIR_GENE_CLUSTER_ROWS):
        if kind == "header":                 # only the major categories are bold (+ italic)
            tick.set_fontweight("bold")
            tick.set_fontstyle("italic")

    ax.set_xlabel("Carriage rate (95% Wilson CI)", fontsize=15)
    ax.set_xlim(0, 1)
    ax.tick_params(axis="x", labelsize=13)
    ax.legend(title="Time period", title_fontsize=15, fontsize=14, loc="lower right")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_a_gene_cluster_carriage_CI.png", dpi=600, bbox_inches="tight")
    plt.close()


# ======================================================================
# VIRULENCE within-country trends: aerobactin carriage + mean virulence score
# ======================================================================
def fig_vir_within_country_trends(df, carriage_col="vir__Iuc", carriage_label="Aerobactin",
                                  min_n=MIN_N_PER_GROUP):
    log(f"\n=== Virulence within-country trends: {carriage_label} carriage + virulence score ===")
    if COUNTRY_COL not in df.columns:
        log(f"  [skip] no '{COUNTRY_COL}' column")
        return
    work = df.copy()
    work["country_std"] = work[COUNTRY_COL].apply(
        lambda c: "Unknown" if pd.isna(c) else str(c).split(":")[0].strip())

    # countries with >= min_n in at least one period
    cp = work.groupby(["country_std", "period"]).size().unstack(fill_value=0).reindex(columns=PERIOD_ORDER, fill_value=0)
    keep = [c for c in cp.index if c != "Unknown" and (cp.loc[c] >= min_n).any()]
    keep = sorted(keep)
    if not keep:
        log(f"  [skip] no country reaches n>={min_n} in any period")
        return
    log(f"  countries shown (n>={min_n} in >=1 period): {keep}")

    colors = get_qualitative_colors(len(keep))
    x = np.arange(len(PERIOD_ORDER))

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for ci, country in enumerate(keep):
        sub = work[work["country_std"] == country]
        marker = _COUNTRY_MARKERS[ci % len(_COUNTRY_MARKERS)]

        # left: carriage (Wilson CI)
        xs, ys, los, his = [], [], [], []
        for pi, p in enumerate(PERIOD_ORDER):
            d = sub.loc[sub["period"] == p, carriage_col]
            n = int(d.notna().sum())
            if n < min_n:
                continue
            est, lo, hi = wilson_ci(int(d.sum()), n)
            xs.append(pi); ys.append(est); los.append(est - lo); his.append(hi - est)
        if xs:
            axes[0].errorbar(xs, ys, yerr=[los, his], marker=marker, color=colors[ci],
                             lw=1.6, capsize=2, label=country)

        # right: mean virulence score (normal CI)
        xs, ys, los, his = [], [], [], []
        for pi, p in enumerate(PERIOD_ORDER):
            vals = sub.loc[sub["period"] == p, "virulence_score"].dropna().values
            if len(vals) < min_n:
                continue
            m, lo, hi = mean_ci(vals)
            xs.append(pi); ys.append(m); los.append(m - lo); his.append(hi - m)
        if xs:
            axes[1].errorbar(xs, ys, yerr=[los, his], marker=marker, color=colors[ci],
                             lw=1.6, capsize=2, label=country)

    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels(PERIOD_ORDER)
    axes[0].set_title(f"{carriage_label} carriage", fontweight="bold")
    axes[0].set_ylabel("Carriage rate (95% CI)")
    axes[0].set_ylim(0, 1)
    axes[1].set_title("Virulence score (mean)", fontweight="bold")
    axes[1].set_ylabel("Mean virulence score (95% CI)")
    axes[1].set_ylim(bottom=0)
    axes[1].legend(title=f"Country (shown where n>={min_n}/period)", fontsize=9,
                   loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_within_country_trends.png", dpi=600, bbox_inches="tight")
    plt.close()


# ======================================================================
# VIRULENCE by region x period: aerobactin, rmpADC carriage + virulence score
# ======================================================================
def fig_vir_by_region_period(df, min_n=MIN_N_PER_GROUP):
    log("\n=== Virulence by region x period: aerobactin, rmpADC, virulence score ===")
    sub = df[df[REGION_COL].isin(REGION_ORDER)]
    panels = [
        ("Aerobactin carriage", "vir__Iuc", "carriage"),
        ("rmpADC carriage",     "vir__Rmp", "carriage"),
        ("Virulence score (mean)", "virulence_score", "score"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6))
    x = np.arange(len(PERIOD_ORDER))
    w = 0.8 / len(REGION_ORDER)

    for ax, (title, col, kind) in zip(axes, panels):
        for ri, region in enumerate(REGION_ORDER):
            rsub = sub[sub[REGION_COL] == region]
            ys, los, his, xpos, labels = [], [], [], [], []
            for pi, p in enumerate(PERIOD_ORDER):
                d = rsub[rsub["period"] == p]
                if kind == "carriage":
                    n = int(d[col].notna().sum())
                    if n < min_n:
                        continue
                    est, lo, hi = wilson_ci(int(d[col].sum()), n)
                else:
                    vals = d[col].dropna().values
                    n = len(vals)
                    if n < min_n:
                        continue
                    est, lo, hi = mean_ci(vals)
                xpos.append(pi + ri * w); ys.append(est)
                los.append(est - lo); his.append(hi - est); labels.append(n)
            if xpos:
                bars = ax.bar(xpos, ys, width=w, color=REGION_COLORS[region],
                              edgecolor="black", linewidth=0.3, label=region,
                              yerr=[los, his], error_kw=dict(ecolor="black", lw=0.8, capsize=2))
                for b, nlab in zip(bars, labels):
                    ax.text(b.get_x() + b.get_width() / 2, b.get_height() + max(his) * 0.02 + 0.01,
                            str(nlab), ha="center", va="bottom", fontsize=6.5)
        ax.set_title(title, fontweight="bold")
        ax.set_xticks(x + w * (len(REGION_ORDER) - 1) / 2)
        ax.set_xticklabels(PERIOD_ORDER)
        if kind == "carriage":
            ax.set_ylabel("Carriage rate (95% CI)"); ax.set_ylim(0, 1)
        else:
            ax.set_ylabel("Mean virulence score (95% CI)"); ax.set_ylim(bottom=0)

    axes[-1].legend(title="Region", fontsize=9, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.text(0.5, -0.02, f"Bars shown only where region x period n >= {min_n}; "
             f"number above each bar = n.", ha="center", fontsize=9, style="italic")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_carriage_by_region_period.png", dpi=600, bbox_inches="tight")
    plt.close()


# ======================================================================
# INDIVIDUAL (single-panel) virulence trend plots -- one file each, so the
# panels can be mixed and merged later. No titles / subtitles; the metric is
# carried by the y-axis label. kind="carriage" -> Wilson-CI carriage of `col`;
# kind="score" -> mean of `col` (e.g. virulence_score).
# (The multi-panel fig_vir_within_country_trends / fig_vir_by_region_period
#  above are kept but no longer called from main().)
# ======================================================================
def vir_country_plot(df, col, label, kind="carriage", min_n=MIN_N_PER_GROUP,
                     ylabel=None, filename=None):
    """Within-country temporal trend, one metric, one file. Lines per country,
    shown only where that country has n>=min_n in the period."""
    log(f"\n=== Virulence within-country ({label}, {kind}) ===")
    if COUNTRY_COL not in df.columns:
        log(f"  [skip] no '{COUNTRY_COL}' column")
        return
    work = df.copy()
    work["country_std"] = work[COUNTRY_COL].apply(
        lambda c: "Unknown" if pd.isna(c) else str(c).split(":")[0].strip())
    cp = (work.groupby(["country_std", "period"]).size()
              .unstack(fill_value=0).reindex(columns=PERIOD_ORDER, fill_value=0))
    keep = sorted([c for c in cp.index if c != "Unknown" and (cp.loc[c] >= min_n).any()])
    if not keep:
        log(f"  [skip] no country reaches n>={min_n} in any period")
        return

    colors = _country_colors(len(keep))        
    period_n = work["period"].value_counts().reindex(PERIOD_ORDER, fill_value=0)  # per-period N
    x = np.arange(len(PERIOD_ORDER))
    fig, ax = plt.subplots(figsize=(11, 6))
    for ci, country in enumerate(keep):
        sub = work[work["country_std"] == country]
        marker = _COUNTRY_MARKERS[ci % len(_COUNTRY_MARKERS)]
        xs, ys, los, his = [], [], [], []
        for pi, p in enumerate(PERIOD_ORDER):
            d = sub[sub["period"] == p]
            if kind == "carriage":
                n = int(d[col].notna().sum())
                if n < min_n:
                    continue
                est, lo, hi = wilson_ci(int(d[col].sum()), n)
            else:
                vals = d[col].dropna().values
                if len(vals) < min_n:
                    continue
                est, lo, hi = mean_ci(vals)
            xs.append(pi); ys.append(est); los.append(est - lo); his.append(hi - est)
        if xs:
            ax.errorbar(xs, ys, yerr=[los, his], marker=marker, color=colors[ci],
                        lw=1.6, capsize=2, label=f"{country} (n={int(cp.loc[country].sum())})")

    ax.set_xticks(x)
    ax.set_xticklabels([f"{p}\n(N={int(period_n[p])})" for p in PERIOD_ORDER], fontsize=13)
    ax.set_xlabel("Time period", fontsize=15)
    ax.set_ylabel(ylabel or (f"{label} carriage rate (95% CI)" if kind == "carriage"
                             else "Mean virulence score (95% CI)"), fontsize=14)
    ax.tick_params(axis="y", labelsize=12)
    ax.set_ylim(0, 1) if kind == "carriage" else ax.set_ylim(bottom=0)
    ax.legend(title=f"Country (n per country; shown where n>={min_n}/period)",
              fontsize=12, title_fontsize=12, bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/{filename}", dpi=600, bbox_inches="tight")
    plt.close()


def vir_region_plot(df, col, label, kind="carriage", min_n=MIN_N_PER_GROUP,
                    ylabel=None, filename=None):
    """By region x period, one metric, one file. Grouped bars per region, shown
    only where region x period n>=min_n; the n is printed above each bar."""
    log(f"\n=== Virulence by region ({label}, {kind}) ===")
    sub = df[df[REGION_COL].isin(REGION_ORDER)]
    period_n = sub["period"].value_counts().reindex(PERIOD_ORDER, fill_value=0)     # per-period N
    # per-region N counts only genomes that HAVE a period (i.e. a collection year),
    # so it matches what is actually plotted -- genomes with no period are excluded
    region_n = (sub[sub["period"].notna()][REGION_COL]
                .value_counts().reindex(REGION_ORDER, fill_value=0))
    x = np.arange(len(PERIOD_ORDER))
    w = 0.8 / len(REGION_ORDER)
    fig, ax = plt.subplots(figsize=(10, 6))
    bar_labels = []   # (x_center, top_of_upper_whisker, n) -- drawn after ylim is set
    for ri, region in enumerate(REGION_ORDER):
        rsub = sub[sub[REGION_COL] == region]
        ys, los, his, xpos, labels = [], [], [], [], []
        for pi, p in enumerate(PERIOD_ORDER):
            d = rsub[rsub["period"] == p]
            if kind == "carriage":
                n = int(d[col].notna().sum())
                if n < min_n:
                    continue
                est, lo, hi = wilson_ci(int(d[col].sum()), n)
            else:
                vals = d[col].dropna().values
                n = len(vals)
                if n < min_n:
                    continue
                est, lo, hi = mean_ci(vals)
            xpos.append(pi + ri * w); ys.append(est)
            los.append(est - lo); his.append(hi - est); labels.append(n)
        if xpos:
            bars = ax.bar(xpos, ys, width=w, color=REGION_COLORS[region],
                          edgecolor="black", linewidth=0.3,
                          label=f"{region} (n={int(region_n[region])})",
                          yerr=[los, his], error_kw=dict(ecolor="black", lw=0.8, capsize=2))
            for b, nlab, hi_e, yv in zip(bars, labels, his, ys):
                bar_labels.append((b.get_x() + b.get_width() / 2, yv + hi_e, nlab))

    ax.set_xticks(x + w * (len(REGION_ORDER) - 1) / 2)
    ax.set_xticklabels([f"{p}\n(N={int(period_n[p])})" for p in PERIOD_ORDER], fontsize=13)
    ax.set_xlabel("Time period", fontsize=15)
    ax.set_ylabel(ylabel or (f"{label} carriage rate (95% CI)" if kind == "carriage"
                             else "Mean virulence score (95% CI)"), fontsize=14)
    ax.tick_params(axis="y", labelsize=12)
    ax.set_ylim(0, 1) if kind == "carriage" else ax.set_ylim(bottom=0)
    # n printed just above each upper CI whisker, so the error bars never cross it
    off = 0.012 * ax.get_ylim()[1]
    for xc, top, nlab in bar_labels:
        ax.text(xc, top + off, str(nlab), ha="center", va="bottom", fontsize=11)
    ax.legend(title="Region", fontsize=13, title_fontsize=14,
              bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/{filename}", dpi=600, bbox_inches="tight")
    plt.close()
    
    
# ======================================================================
# Sampling tables, within-ST trends and adjusted regression
# ----------------------------------------------------------------------
# ======================================================================
LINEAGE_COL   = "ST_clean"     # lineage adjuster for the regression + within-lineage
STUDY_COL     = "bioproject"   # study/outbreak clustering variable (must exist in the input TSV)
                               # trends; set to "clonal_group" to work at CG level
TOP_N_LINEAGE = 15             # keep the N most frequent lineages; rest -> "Other"
REG_MIN_N     = 10             # min n per (ST, period) cell for within-ST trend lines
VIR_DETERMINANTS = VIR_CI_CLUSTERS   # (label, vir__ column) pairs to model


def report_sampling_tables(df):
    """Write period x {country, ST, clonal_group, region} genome-count tables
    (TSV) so the sampling imbalance is documented explicitly (reviewer point 1).
    Study is omitted (no reliable study/BioProject column)."""
    log("\n=== Sampling tables: genomes per period, stratified ===")
    strata = {"country": COUNTRY_COL, "ST": "ST_clean",
              "clonal_group": CG_COL, "region": REGION_COL, "BioProject": STUDY_COL}
    for name, col in strata.items():
        if col not in df.columns:
            log(f"  [skip] no '{col}' column for period x {name} table")
            continue
        tab = pd.crosstab(df[col], df["period"]).reindex(columns=PERIOD_ORDER, fill_value=0)
        tab["Total"] = tab.sum(axis=1)
        tab = tab.sort_values("Total", ascending=False)
        path = f"{OUT_DIR}/counts_period_by_{name}.tsv"
        tab.to_csv(path, sep="\t")
        log(f"  Saved: {path}  ({len(tab)} {name} x {len(PERIOD_ORDER)} periods)")
    log("  Genomes per period (overall):")
    log(df["period"].value_counts().reindex(PERIOD_ORDER, fill_value=0).to_string())


def _lineage_collapsed(series, top_n=TOP_N_LINEAGE):
    """Keep the top_n most frequent lineages; collapse the rest to 'Other' so a
    fixed-effect model stays estimable instead of exploding into hundreds of levels."""
    top = series.value_counts().head(top_n).index
    return series.where(series.isin(top), "Other")


def fig_vir_within_st(df, col, label, min_n=REG_MIN_N, min_periods=2,
                      top_n_st=12, filename=None):
    """Within-ST temporal trend of a determinant's carriage, restricted to STs
    with n>=min_n in >=min_periods periods (reviewer point 3). Wilson CIs, one
    file. This isolates temporal change from shifts in ST composition."""
    log(f"\n=== Within-ST trend ({label}): STs with n>={min_n} in >={min_periods} periods ===")
    work = df[df["ST_clean"].notna()].copy()
    cp = (work.groupby(["ST_clean", "period"]).size()
              .unstack(fill_value=0).reindex(columns=PERIOD_ORDER, fill_value=0))
    eligible = cp.index[(cp >= min_n).sum(axis=1) >= min_periods].tolist()
    if not eligible:
        log(f"  [skip] no ST reaches n>={min_n} in >={min_periods} periods")
        return
    eligible = cp.loc[eligible].sum(axis=1).sort_values(ascending=False).head(top_n_st).index.tolist()
    log(f"  STs shown: {eligible}")

    colors = _country_colors(len(eligible))
    period_n = work["period"].value_counts().reindex(PERIOD_ORDER, fill_value=0)
    x = np.arange(len(PERIOD_ORDER))
    fig, ax = plt.subplots(figsize=(10, 6))
    for i, st in enumerate(eligible):
        sub = work[work["ST_clean"] == st]
        marker = _COUNTRY_MARKERS[i % len(_COUNTRY_MARKERS)]
        xs, ys, los, his = [], [], [], []
        for pi, p in enumerate(PERIOD_ORDER):
            d = sub[sub["period"] == p][col]
            n = int(d.notna().sum())
            if n < min_n:
                continue
            est, lo, hi = wilson_ci(int(d.sum()), n)
            xs.append(pi); ys.append(est); los.append(est - lo); his.append(hi - est)
        if xs:
            ax.errorbar(xs, ys, yerr=[los, his], marker=marker, color=colors[i],
                        lw=1.6, capsize=2, label=f"{st} (n={int(cp.loc[st].sum())})")

    ax.set_xticks(x)
    ax.set_xticklabels([f"{p}\n(N={int(period_n[p])})" for p in PERIOD_ORDER], fontsize=13)
    ax.set_xlabel("Time period", fontsize=15)
    ax.set_ylabel(f"{label} carriage rate (95% CI)", fontsize=14)
    ax.set_ylim(0, 1)
    ax.tick_params(axis="y", labelsize=12)
    ax.legend(title=f"Sequence type (n; shown where n>={min_n} in >={min_periods} periods)",
              fontsize=12, title_fontsize=12, bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/{filename}", dpi=600, bbox_inches="tight")
    plt.close()


def regression_adjusted_virulence(df, determinants=None, lineage_col=LINEAGE_COL,
                                  top_n_lineage=TOP_N_LINEAGE, ref_period=None,
                                  periods=None, cluster_col=STUDY_COL, tag=""):
    """carriage ~ period + region + lineage, standard errors clustered by study."""
    log("\n=== Adjusted logistic regression: carriage ~ period + region + lineage ===")
    try:
        import statsmodels.formula.api as smf
    except ImportError:
        log("  [skip] statsmodels not installed (pip install statsmodels)")
        return
    determinants = determinants or VIR_DETERMINANTS
    keep_periods = periods or PERIOD_ORDER
    ref = ref_period or keep_periods[0]

    d0 = df[df[REGION_COL].isin(REGION_ORDER)].copy()
    d0 = d0[d0["period"].notna() & d0[lineage_col].notna()]
    d0["period"] = d0["period"].astype(str)
    d0 = d0[d0["period"].isin(keep_periods)]
    d0["region"] = d0[REGION_COL].astype(str)
    # keep only regions present in every compared period (otherwise region absorbs the period effect)
    nper = d0.groupby("region")["period"].nunique()
    d0 = d0[d0["region"].isin(nper[nper == len(keep_periods)].index)]
    d0["lineage"] = _lineage_collapsed(d0[lineage_col].astype(str), top_n_lineage)

    use_cluster = cluster_col in d0.columns and d0[cluster_col].notna().any()
    if use_cluster:
        g = d0[cluster_col].astype("object")
        fill = pd.Series(["unk_%d" % i for i in range(len(d0))], index=d0.index)
        d0["_grp"] = pd.factorize(g.where(g.notna(), fill))[0]
    log(f"  periods={keep_periods}; reference='{ref}'; regions={sorted(d0['region'].unique())}; "
        f"n={len(d0)}; lineages=top {top_n_lineage}+Other; "
        f"clustered by {cluster_col if use_cluster else 'NONE (column missing)'}")

    rows = []
    for label, col in determinants:
        if col not in d0.columns:
            continue
        d = d0.copy()
        d["y"] = d[col].astype(str).str.strip().str.lower().isin({"true", "1", "yes"}).astype(int)
        events = d.groupby("period")["y"].sum().to_dict()
        log(f"  [{label}] positives per period: {events}")
        if d["y"].nunique() < 2:
            log(f"  [{label}] skipped: no variation"); continue
        formula = f"y ~ C(period, Treatment('{ref}')) + C(region) + C(lineage)"
        kw = dict(disp=0, maxiter=200)
        if use_cluster:
            kw.update(cov_type="cluster", cov_kwds={"groups": d["_grp"]})
        try:
            res = smf.logit(formula, data=d).fit(**kw)
        except Exception as e:
            log(f"  [{label}] did not converge ({type(e).__name__}); use Firth (R logistf) or fewer lineages")
            continue
        params, cis, pvals = res.params, res.conf_int(), res.pvalues
        for p in [x for x in keep_periods if x != ref]:
            key = f"C(period, Treatment('{ref}'))[T.{p}]"
            if key not in params.index:
                continue
            orr, lo, hi = np.exp(params[key]), np.exp(cis.loc[key, 0]), np.exp(cis.loc[key, 1])
            rows.append(dict(determinant=label, comparison=f"{p} vs {ref}",
                             adj_OR=round(float(orr), 3), CI_low=round(float(lo), 3),
                             CI_high=round(float(hi), 3), p_value=float(pvals[key]),
                             n=int(len(d)), events=int(d["y"].sum())))
            log(f"  {label}: {p} vs {ref}  adjOR={orr:.2f} (95% CI {lo:.2f}-{hi:.2f}), p={pvals[key]:.3g}")
    if not rows:
        return None
    out = pd.DataFrame(rows)
    path = f"{OUT_DIR}/virulence_adjusted_regression{tag}.tsv"
    out.to_csv(path, sep="\t", index=False)
    log(f"  Saved: {path}")
    return out

def fig_vir_regression_forest(results, filename="vir_regression_forest.png"):
    """Forest plot of the adjusted period ORs (95% CI) from
    regression_adjusted_virulence(): one marker per determinant x period-contrast,
    reference line at OR=1 (log x-axis). Points right of 1 = higher odds of
    carriage in the later period after adjusting for region + lineage."""
    log("\n=== Regression forest plot ===")
    if results is None or len(results) == 0:
        log("  [skip] no regression results to plot")
        return
    comparisons = list(dict.fromkeys(results["comparison"]))
    palette = [PERIOD_COLORS[p] for p in PERIOD_ORDER[1:]] + list(COUNTRY_PALETTE)
    comp_colors = {c: palette[i % len(palette)] for i, c in enumerate(comparisons)}
    res_idx = {(r.determinant, r.comparison): r for r in results.itertuples()}

    # group the determinants under the same italic category headers as the
    # CI carriage plot (Siderophore systems / Capsule upregulation / Genotoxin)
    group_rows = VIR_GENE_CLUSTER_ROWS
    n_rows, n_comp = len(group_rows), len(comparisons)
    y = np.arange(n_rows)[::-1]
    h = 0.8 / max(n_comp, 1)

    fig, ax = plt.subplots(figsize=(9.5, max(6, 0.75 * n_rows + 1.0)))
    for ci, comp in enumerate(comparisons):
        xs, ys, lo_err, hi_err = [], [], [], []
        for row_idx, (kind, label, _col) in enumerate(group_rows):
            if kind != "cat":
                continue
            r = res_idx.get((label, comp))
            if r is None:
                continue
            xs.append(r.adj_OR)
            ys.append(y[row_idx] + (ci - (n_comp - 1) / 2) * h)
            lo_err.append(max(0.0, r.adj_OR - r.CI_low))
            hi_err.append(max(0.0, r.CI_high - r.adj_OR))
        if xs:
            ax.errorbar(xs, ys, xerr=[lo_err, hi_err], fmt="o", color=comp_colors[comp],
                        capsize=3, lw=1.6, ms=8, label=comp)

    ax.axvline(1.0, ls="--", color="black", lw=1)
    ax.set_xscale("log")
    ax.set_yticks(y)
    yticklabels = ax.set_yticklabels([label for _, label, _ in group_rows], fontsize=13)
    for tick, (kind, label, _) in zip(yticklabels, group_rows):
        if kind == "header":                 # only the category headers are bold + italic
            tick.set_fontweight("bold")
            tick.set_fontstyle("italic")
    ax.set_ylim(-0.6, n_rows - 0.4)
    ax.set_xlabel("Adjusted odds ratio (95% CI), log scale", fontsize=14)
    ax.tick_params(axis="x", labelsize=12)
    ax.legend(title="Period vs reference", fontsize=12, title_fontsize=13,
              bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/{filename}", dpi=600, bbox_inches="tight")
    plt.close()
    log(f"  Saved: {OUT_DIR}/{filename}")


# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------
# ======================================================================
# COMPOSITE MULTI-PANEL FIGURES
# ----------------------------------------------------------------------
# Tile the already-saved high-res panel PNGs onto one figure, preserving
# each panel's aspect ratio. This reuses the exact individual panels
# (brackets, marginal bars and legends included) rather than re-plotting,
# so the composites match the standalone files one-for-one.
# ======================================================================
def assemble_image_panels(rows, outfile, fig_width=14.0, wspace=0.015, hspace=0.03,
                          label_fontsize=22, label_xy=(0.005, 0.995), dpi=600, bg="white"):
    """rows = list of rows; each entry is (png_path, label) or
    (png_path, label, (x, y)) to override the label position for that panel."""
    from matplotlib.gridspec import GridSpecFromSubplotSpec

    loaded, asp_sum = [], []
    for row in rows:
        imgs = []
        for entry in row:
            path, lab, *opt = entry
            xy = opt[0] if opt else label_xy
            im = mpimg.imread(path)
            imgs.append((im, lab, im.shape[1] / im.shape[0], xy))
        loaded.append(imgs)
        asp_sum.append(sum(a for _, _, a, _ in imgs))
    row_h = [1.0 / s for s in asp_sum]
    fig = plt.figure(figsize=(fig_width, fig_width * sum(row_h)), facecolor=bg)
    outer = fig.add_gridspec(len(rows), 1, height_ratios=row_h, hspace=hspace)
    for r, imgs in enumerate(loaded):
        inner = GridSpecFromSubplotSpec(1, len(imgs), subplot_spec=outer[r],
                                        width_ratios=[a for _, _, a, _ in imgs], wspace=wspace)
        for c, (im, lab, _, xy) in enumerate(imgs):
            ax = fig.add_subplot(inner[0, c])
            ax.imshow(im, aspect="auto")
            ax.axis("off")
            if lab:
                ax.text(*xy, lab, transform=ax.transAxes, fontsize=label_fontsize,
                        va="top", ha="left")
    fig.savefig(outfile, dpi=dpi, bbox_inches="tight", facecolor=bg)
    plt.close(fig)

def fig_virulence_composite(filename="PANEL_virulence_composite.png"):
    """a) region virulence score | b) adjusted regression forest; c) ST x period
    virulence-score heatmap spanning the full width below a) and b)."""
    log("\n=== Composite: virulence multi-panel ===")
    rows = [
        [(f"{OUT_DIR}/vir_region_virulence_score.png", "a)"),
         (f"{OUT_DIR}/vir_a_gene_cluster_carriage_CI.png", "b)",(-0.06, 0.995)),
         (f"{OUT_DIR}/vir_regression_forest.png", "c)")],
        [(f"{OUT_DIR}/vir_c_st_virulence_score_heatmap.png", "d)")],
    ]
    assemble_image_panels(rows, f"{OUT_DIR}/{filename}", fig_width=13.0,
                          wspace=0.05, hspace=0.06,
                          label_fontsize=9, dpi=600)
    log(f"  Saved: {OUT_DIR}/{filename}")


def fig_geo_composite(filename="PANEL_geo_composite.png"):
    """Figure-3 style: a) AMR score | b) ARG count | c) CG composition;
    d) drug-class prevalence | e) carbapenemase by CG/ST x country."""
    log("\n=== Composite: geographic multi-panel (Figure 3 layout) ===")
    rows = [
        [(f"{OUT_DIR}/geo_a_amr_score_by_region.png", "a)"),
         (f"{OUT_DIR}/geo_b_arg_count_by_region.png", "b)"),
         (f"{OUT_DIR}/geo_c_cg_composition_by_region.png", "c)")],
        [(f"{OUT_DIR}/geo_d_drugclass_by_region.png", "d)"),
         (f"{OUT_DIR}/geo_e_carbapenemase_cg_country.png", "e)")],
    ]
    assemble_image_panels(rows, f"{OUT_DIR}/{filename}", fig_width=17.0,
    wspace=0.05,               # Slightly wider horizontal gap for labels
        hspace=0.06,label_fontsize=9, dpi=600)
    log(f"  Saved: {OUT_DIR}/{filename}")


def main():
    df = load_data(INPUT_FILE)
    log(f"Input file: {INPUT_FILE}")
    log(f"Output directory: {OUT_DIR}")
    log(f"Loaded {len(df)} K. pneumoniae genomes")
    log(f"Collection years range: {df['collection_year'].min():.0f}-{df['collection_year'].max():.0f}")
    log("Strains per period:")
    log(df["period"].value_counts().reindex(PERIOD_ORDER).to_string())
    country_clean = (
        df[COUNTRY_COL]
        .astype("string")
        .str.split(":")
        .str[0]
        .str.strip()
    )

    missing_country = (
        country_clean.isna()
        | country_clean.str.casefold().isin(
            ["", "-", "nan", "unknown", "other/unknown"]
        )
    )
    country_counts = country_clean[~missing_country].value_counts().sort_index()

    log(f"Distinct reported countries: {len(country_counts)}")
    log(f"Genomes with missing/unknown country: {int(missing_country.sum())}")
    log("Genome counts by country:")
    log(country_counts.to_string())

    log(f"\nhAMRonization file: {HAMRONIZATION_FILE}")
    df, gene_class_map = attach_card_drug_classes(df, HAMRONIZATION_FILE)

    # --- Virulence figure panels ---
    fig_vir_a_gene_clusters(df)
    fig_vir_b_siderophore_dist(df)
    fig_vir_c_d_st_panels(df)

    # --- Geographic sub-region panels (Figure 3: a-d) ---
    df = attach_region(df)
    excluded = df.loc[~df[REGION_COL].isin(REGION_ORDER)]
    print("Excluded from geographic panels:", len(excluded))
    print(excluded.groupby([REGION_COL, COUNTRY_COL], dropna=False).size()
          .sort_values(ascending=False))
    fig_genomes_by_year_and_country(df)
    fig_geo_a_amr_score(df)
    fig_geo_b_arg_count(df)
    fig_geo_c_cg_composition(df)
    fig_geo_d_drugclass(df)
    fig_geo_e_carbapenemase(df, HAMRONIZATION_FILE)

    # --- Virulence CI figure (by period) ---
    fig_vir_a_ci(df)

    # --- Virulence trends as individual plots (mix/merge later) ---
    vir_country_plot(df, "vir__Iuc", "Aerobactin", kind="carriage",
                     filename="vir_country_aerobactin_carriage.png")
    vir_country_plot(df, "vir__Rmp", "rmpADC", kind="carriage",
                     filename="vir_country_rmpADC_carriage.png")
    vir_country_plot(df, "virulence_score", "Virulence score", kind="score",
                     filename="vir_country_virulence_score.png")
    vir_region_plot(df, "vir__Iuc", "Aerobactin", kind="carriage",
                    filename="vir_region_aerobactin_carriage.png")
    vir_region_plot(df, "vir__Rmp", "rmpADC", kind="carriage",
                    filename="vir_region_rmpADC_carriage.png")
    vir_region_plot(df, "virulence_score", "Virulence score", kind="score",
                    filename="vir_region_virulence_score.png")

    # --- Sampling documentation + confounder-aware analyses ---
    report_sampling_tables(df)
    fig_vir_within_st(df, "vir__Rmp", "rmpADC",
                      filename="vir_within_st_rmpADC_carriage.png")
    fig_vir_within_st(df, "vir__Iuc", "Aerobactin",
                      filename="vir_within_st_aerobactin_carriage.png")
    fig_vir_within_st(df, "vir__Ybt", "Yersiniabactin",
                      filename="vir_within_st_yersiniabactin_carriage.png")
    # main model: 2020 onwards vs 2010-2019 (adequate reference group), study-clustered
    reg = regression_adjusted_virulence(df, ref_period="2010-2019",
                                        periods=["2010-2019", "2020 onwards"],
                                        top_n_lineage=5, tag="_2010plus")
    
    fig_vir_regression_forest(reg, filename="vir_regression_forest.png")
    # sensitivity: all three periods, original reference (before 2010)
    reg_all = regression_adjusted_virulence(df, tag="_all_periods")
    fig_vir_regression_forest(reg_all, filename="vir_regression_forest_all_periods.png")

    # --- Composite multi-panel figures (built from the saved panel PNGs above) ---
    fig_virulence_composite()
    fig_geo_composite()

    with open(f"{OUT_DIR}/summary_stats.txt", "w") as f:
        f.write("\n".join(summary_lines))

    log(f"\nAll figures + summary_stats.txt written to: {OUT_DIR}/")

if __name__ == "__main__":
    args = parse_args()
    INPUT_FILE = args.input
    OUT_DIR = args.output
    HAMRONIZATION_FILE = args.hamronization
    os.makedirs(OUT_DIR, exist_ok=True)
    main()
