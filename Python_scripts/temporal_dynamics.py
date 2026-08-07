#!/usr/bin/env python3
"""
Temporal dynamics of AMR and virulence in Klebsiella pneumoniae
=================================================================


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

# 13 hand-picked, maximally distinguishable colours (no reds/red-oranges,
# so nothing competes visually with the fixed Carbapenem red above).
# Covers exactly the current 13 non-Carbapenem CARD classes in panel d/e;
# order doesn't matter, colors are handed out in label order.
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
# Raw Kleborate export columns this loader knows how to translate into the
# amr__* / vir__* / ST_clean / num_resistance_genes / amr_genotypes_core
# columns the rest of the script relies on. If your file already has those
# derived columns (e.g. from an earlier processed export), they are left
# untouched - this is just a fallback for plain Kleborate output.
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

    # --- amr__* booleans: derive from the raw '*_acquired' / '*_mutations' columns
    #     if this export doesn't already ship the pre-computed booleans ---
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

    # --- amr_genotypes_core: synthesize a 'gene=COMPLETE,...' string for the gene-level
    #     heatmap (fig_amr_e) if this export doesn't already have a combined genotype string ---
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


# ----------------------------------------------------------------------
# FIGURE A: panel a — raincloud-style plot of ARGs per genome
#            panel b — boxplot of AMR scores
# ----------------------------------------------------------------------
# Each panel's plotting logic lives in a _draw_*(ax, df) helper that draws
# onto a caller-supplied axis. The standalone fig_* wrappers make their own
# figure and save a PNG (unchanged output); the master panel calls the same
# _draw_* helpers to render natively into its own subplots, so those panels
# lay out to fit their cell instead of being stretched from a saved image.
def _draw_raincloud(ax, df, verbose=True):
    _l = log if verbose else (lambda *a, **k: None)
    _l("\n=== AMR fig a: ARGs per genome, by period (raincloud) ===")

    data_a = [df.loc[df["period"] == p, "num_resistance_genes"].dropna().values for p in PERIOD_ORDER]
    y_pos = np.arange(len(PERIOD_ORDER))[::-1]  # top row = first period

    vp = ax.violinplot(data_a, positions=y_pos, vert=False, widths=0.8,
                        showextrema=False, showmedians=False)
    for body, p in zip(vp["bodies"], PERIOD_ORDER):
        body.set_facecolor(PERIOD_COLORS[p])
        body.set_alpha(0.45)
        body.set_edgecolor("black")
        body.set_linewidth(0.6)

    bp = ax.boxplot(data_a, positions=y_pos, vert=False, widths=0.18,
                     patch_artist=True, showfliers=False)
    for patch, p in zip(bp["boxes"], PERIOD_ORDER):
        patch.set_facecolor("white")
        patch.set_edgecolor("black")
    for median in bp["medians"]:
        median.set_color("black")

    rng = np.random.default_rng(0)
    for y, vals, p in zip(y_pos, data_a, PERIOD_ORDER):
        jitter = rng.normal(0, 0.07, size=len(vals))
        ax.scatter(vals, np.full(len(vals), y) - 0.32 + jitter, s=5, alpha=0.35,
                   color=PERIOD_COLORS[p], linewidths=0)

    means_a = [np.mean(v) for v in data_a]
    for y, m in zip(y_pos, means_a):
        ax.text(max(df["num_resistance_genes"]) * 0.78, y + 0.28, f"{m:.1f}",
                fontsize=12, fontweight="bold")

    # pairwise Mann-Whitney between successive periods, brackets on the right
    xmax = df["num_resistance_genes"].max()
    x0 = xmax * 1.05
    dx = xmax * 0.12
    for k in range(len(PERIOD_ORDER) - 1):
        v1, v2 = data_a[k], data_a[k + 1]
        u, p = stats.mannwhitneyu(v1, v2, alternative="two-sided")
        x = x0 + k * dx
        y1, y2 = y_pos[k], y_pos[k + 1]
        ax.plot([x, x], [y1, y2], color="black", lw=1)
        ax.plot([x - dx * 0.15, x], [y1, y1], color="black", lw=1)
        ax.plot([x - dx * 0.15, x], [y2, y2], color="black", lw=1)
        label = f"P={p:.2g}\n{sig_stars(p)}" if p >= 0.0001 else f"P<0.0001\n{sig_stars(p)}"
        ax.text(x + dx * 0.08, (y1 + y2) / 2, label, fontsize=8.5, va="center")
        _l(f"  ARGs: {PERIOD_ORDER[k]} vs {PERIOD_ORDER[k+1]}: Mann-Whitney p={p:.3g}")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(PERIOD_ORDER, fontweight="bold")
    ax.set_xlabel("Number of ARGs")
    ax.set_ylabel("Group")
    ax.set_xlim(left=-2)
    #ax.set_title("Number of ARGs", loc="left", fontweight="bold", fontsize=14)

    for p, m, n in zip(PERIOD_ORDER, means_a, [len(v) for v in data_a]):
        _l(f"  ARGs {p}: mean={m:.2f} (n={n})")


def fig_amr_a_raincloud(df):
    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    _draw_raincloud(ax, df)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/amr_a_args_raincloud.png")
    plt.close()


def _draw_boxplot(ax, df, verbose=True):
    _l = log if verbose else (lambda *a, **k: None)
    _l("\n=== AMR fig b: AMR/resistance score, by period (boxplot) ===")

    y_pos = np.arange(len(PERIOD_ORDER))[::-1]  # top row = first period
    data_b = [df.loc[df["period"] == p, "resistance_score"].dropna().values for p in PERIOD_ORDER]

    bp = ax.boxplot(data_b, positions=y_pos, vert=False, widths=0.55,
                     patch_artist=True, showfliers=True,
                     flierprops=dict(marker="o", markersize=4, alpha=0.6))
    for patch, p in zip(bp["boxes"], PERIOD_ORDER):
        patch.set_facecolor(PERIOD_COLORS[p])
        patch.set_alpha(0.85)
        patch.set_edgecolor("black")
    for median in bp["medians"]:
        median.set_color("black")
    for flier, p in zip(bp["fliers"], PERIOD_ORDER):
        flier.set_markerfacecolor(PERIOD_COLORS[p])
        flier.set_markeredgecolor(PERIOD_COLORS[p])

    means_b = [np.mean(v) for v in data_b]
    for y, m in zip(y_pos, means_b):
        ax.text(max(df["resistance_score"]) * 0.55, y + 0.32, f"{m:.2f}",
                fontsize=12, fontweight="bold")

    xmax = df["resistance_score"].max()
    x0 = xmax * 1.15
    dx = xmax * 0.22
    for k in range(len(PERIOD_ORDER) - 1):
        v1, v2 = data_b[k], data_b[k + 1]
        u, p = stats.mannwhitneyu(v1, v2, alternative="two-sided")
        x = x0 + k * dx
        y1, y2 = y_pos[k], y_pos[k + 1]
        ax.plot([x, x], [y1, y2], color="black", lw=1)
        ax.plot([x - dx * 0.15, x], [y1, y1], color="black", lw=1)
        ax.plot([x - dx * 0.15, x], [y2, y2], color="black", lw=1)
        label = f"P={p:.2g}\n{sig_stars(p)}" if p >= 0.0001 else f"P<0.0001\n{sig_stars(p)}"
        ax.text(x + dx * 0.08, (y1 + y2) / 2, label, fontsize=8.5, va="center")
        _l(f"  AMR score: {PERIOD_ORDER[k]} vs {PERIOD_ORDER[k+1]}: Mann-Whitney p={p:.3g}")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(PERIOD_ORDER, fontweight="bold")
    ax.set_xlabel("AMR score")
    ax.set_ylabel("Group")
    ax.set_xlim(left=-0.3)
    #ax.set_title("resistance score", loc="left", fontweight="bold", fontsize=14)

    for p, m, n in zip(PERIOD_ORDER, means_b, [len(v) for v in data_b]):
        _l(f"  AMR score {p}: mean={m:.2f} (n={n})")


def fig_amr_b_boxplot(df):
    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    _draw_boxplot(ax, df)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/amr_b_amr_score_boxplot.png")
    plt.close()




def _draw_streamgraph(ax, df, top_mdr=10, label_min_pct=3.0, verbose=True, legend_kw=None):
    _l = log if verbose else (lambda *a, **k: None)
    _l("\n=== AMR fig c: streamgraph of MDR / hypervirulent ST prevalence ===")
 
    total_per_period = df.groupby("period").size().reindex(PERIOD_ORDER)
 
    mdr_sts = (df.loc[df["is_MDR_ST"] == True, "ST_clean"].value_counts().head(top_mdr).index.tolist())
    hv_sts = df.loc[df["is_HV_ST"] == True, "ST_clean"].value_counts().index.tolist()
 
    _l(f"  MDR STs tracked (top {top_mdr} by count): {mdr_sts}")
    _l(f"  Hypervirulent STs tracked: {hv_sts}")
 
    def pct_series(st_list):
        rows = []
        for st in st_list:
            s = df[df["ST_clean"] == st].groupby("period").size().reindex(PERIOD_ORDER, fill_value=0)
            rows.append(s / total_per_period * 100)
        return pd.DataFrame(rows, index=st_list) if st_list else pd.DataFrame(columns=PERIOD_ORDER)
 
    mdr_df = pct_series(mdr_sts)
    hv_df = pct_series(hv_sts)
 
    _l("MDR ST prevalence (%):")
    _l(mdr_df.round(2).to_string())
    _l("Hypervirulent ST prevalence (%):")
    _l(hv_df.round(2).to_string())
 
    x = np.arange(len(PERIOD_ORDER))
 
    hv_colors = plt.cm.Set3(np.linspace(0, 1, max(len(hv_sts), 1)))
    mdr_colors = plt.cm.tab20(np.linspace(0, 1, max(len(mdr_sts), 1)))
 
    label_specs = []  # (x_idx, y_center, text) for in-band white labels
 
    # ----- stack order (bottom -> top): MDR STs, then "Other STs", then HV STs -----
    bottom = np.zeros(len(PERIOD_ORDER))
    for i, st in enumerate(mdr_sts):
        vals = mdr_df.loc[st].values
        bottom_before = bottom.copy()
        ax.fill_between(x, bottom, bottom + vals, color=mdr_colors[i], label=f"{st} (MDR)",
                         edgecolor="white", linewidth=0.3)
        bottom += vals
        j = int(np.argmax(vals))
        if vals[j] >= label_min_pct:
            label_specs.append((j, bottom_before[j] + vals[j] / 2, st))
    mdr_top = bottom.copy()
 
    hv_total = hv_df.sum(axis=0).values if len(hv_sts) else np.zeros(len(PERIOD_ORDER))
    other_top = 100 - hv_total
    ax.fill_between(x, mdr_top, other_top, color="lightgrey", label="Other STs")
 
    bottom = other_top.copy()
    for i, st in enumerate(hv_sts):
        vals = hv_df.loc[st].values
        bottom_before = bottom.copy()
        ax.fill_between(x, bottom, bottom + vals, color=hv_colors[i], label=f"{st} (hvKp)",
                         edgecolor="white", linewidth=0.3)
        bottom += vals
        j = int(np.argmax(vals))
        if vals[j] >= label_min_pct:
            label_specs.append((j, bottom_before[j] + vals[j] / 2, st))
 
    n_periods = len(PERIOD_ORDER)
    for j, y_c, txt in label_specs:
        if j == 0:
            ax.text(j + 0.04, y_c, txt, ha="left", va="center", fontsize=7, color="white", fontweight="bold")
        elif j == n_periods - 1:
            ax.text(j - 0.04, y_c, txt, ha="right", va="center", fontsize=7, color="white", fontweight="bold")
        else:
            ax.text(j, y_c, txt, ha="center", va="center", fontsize=7, color="white", fontweight="bold")
 
    # ----- curly-bracket-style group annotations to the right of the plot -----
    def add_bracket(ax, x0, y0, y1, label, tick=0.12, lw=1.5):
        if y1 - y0 < 1e-6:
            return
        ax.plot([x0, x0 + tick, x0 + tick, x0], [y0, y0, y1, y1], color="black", lw=lw, clip_on=False)
        ax.text(x0 + tick + 0.06, (y0 + y1) / 2, label, va="center", ha="left",
                fontsize=12, fontweight="bold", color="black", clip_on=False)
 
    x_bracket = len(PERIOD_ORDER) - 1 + 0.45
    add_bracket(ax, x_bracket, 0, mdr_top[-1], "MDR STs")
    add_bracket(ax, x_bracket, mdr_top[-1], other_top[-1], "Other STs")
    add_bracket(ax, x_bracket, other_top[-1], 100, "Hypervirulent STs")
 
    ax.set_xticks(x)
    ax.set_xticklabels(PERIOD_ORDER, fontweight="bold", color="black")
    # trimmed right padding (was +1.6) so the empty strip before the legend shrinks
    ax.set_xlim(-0.3, len(PERIOD_ORDER) - 1 + 1.55)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Prevalence (%)")
    #ax.set_title("MDR & hypervirulent ST prevalence over time", loc="left", fontweight="bold")
    # legend pulled to the axes edge (was 1.05). Nudge the 1.0 up if the ST
    # legend ever touches the "Hypervirulent STs" bracket label.
    ax.legend(**(legend_kw or dict(bbox_to_anchor=(1.0, 0.95), loc="upper left", fontsize=10.5, ncol=1)))
    
def fig_amr_c_streamgraph(df, top_mdr=10, label_min_pct=3.0):
    fig, ax = plt.subplots(figsize=(9, 6.5))
    _draw_streamgraph(ax, df, top_mdr=top_mdr, label_min_pct=label_min_pct)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/amr_c_st_prevalence_streamgraph.png", bbox_inches="tight")
    plt.close()


# ----------------------------------------------------------------------
# FIGURE A: panel d — line plot of % resistance per drug class over time
# ----------------------------------------------------------------------
# Runs entirely off the cardclass__* columns attached by
# attach_card_drug_classes() (real CARD Drug_class values from the
# required --hamronization report).
def _draw_lineplot(ax, df, verbose=True, legend_kw=None):
    _l = log if verbose else (lambda *a, **k: None)
    _l("\n=== AMR fig d: % resistance per drug class, by period (line plot) ===")
    class_cols = [c for c in df.columns if c.startswith("cardclass__")]
    if not class_cols:
        _l("  [skip] no CARD drug-class columns found in the hAMRonization file")
        return

    rows = []
    for col in class_cols:
        label = col.replace("cardclass__", "")
        g = df.groupby("period")[col].mean().reindex(PERIOD_ORDER) * 100
        rows.append(pd.Series(g.values, index=PERIOD_ORDER, name=label))
    table = pd.concat(rows, axis=1).T.sort_index()
    _l(table.round(1).to_string())

    color_map = assign_class_colors(table.index.tolist(), fixed=FIXED_CLASS_COLORS)
    # for label, row in table.iterrows():
    #     ax.plot(PERIOD_ORDER, row.values, marker="o", lw=2, color=color_map[label], label=label)
    for label, row in table.iterrows():
        # Break the long label into two lines at the '+' sign
        display_label = label.replace(" + ", " +\n")
        ax.plot(PERIOD_ORDER, row.values, marker="o", lw=2, color=color_map[label], label=display_label)


    ax.set_ylim(0, 105)
    ax.set_ylabel("Prevalence of resistance (%)")
    #ax.set_title("Temporal changes in AMR by drug class (CARD)", loc="left", fontweight="bold")
    ax.legend(**(legend_kw or dict(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=10)))


def fig_amr_d_lineplot(df):
    fig, ax = plt.subplots(figsize=(6, 6))
    _draw_lineplot(ax, df)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/amr_d_class_resistance_lineplot.png")
    plt.close()


# ----------------------------------------------------------------------
# FIGURE A: panel e — dual heatmap of ARG prevalence + abundance-within-category
# ----------------------------------------------------------------------
# Gene categories/colours for this panel come entirely from the CARD
# drug-class map built in load_gene_drug_class_map() (see gene_class_map
# threaded through _prepare_arg_heatmap_data below) -- there is no
# hand-written gene-name-pattern mapping in this script.

def parse_acquired_genes(genotype_str):
    """Parse a Kleborate amr_genotypes_core-style string into a set of
    acquired-gene names, excluding point mutations (which contain '_').
    Names are run through _clean_gene_token() to strip Kleborate's allele-
    version suffixes (.v1, .v2, ...) and inexact-match markers (^ * ?), so
    they match the Gene_symbol values in the hAMRonization file (e.g.
    'qnrB1.v2' in that file lines up with 'qnrB1' here)."""
    if pd.isna(genotype_str) or genotype_str == "-":
        return set()
    genes = set()
    for item in genotype_str.split(","):
        name = item.split("=")[0].strip()
        if not name or "_" in name:  # drop point mutations e.g. gyrA_S83I, ompK36_D135DGD
            continue
        cleaned = _clean_gene_token(name)
        if cleaned:
            genes.add(cleaned)
    return genes


def analyze_arg_gene_counts(df):
    """Count the number of distinct ARG (acquired resistance gene) genes present
    in the dataset and identify the single most prevalent gene overall, plus the
    top-10 most prevalent genes and the most prevalent gene within each period."""
    log("\n=== ARG gene counts: distinct genes detected & most prevalent gene ===")

    gene_sets = df["amr_genotypes_core"].apply(parse_acquired_genes)
    all_genes = sorted(set().union(*gene_sets)) if len(gene_sets) else []
    n_distinct_genes = len(all_genes)
    log(f"  Total distinct ARG genes detected across dataset: {n_distinct_genes}")

    n_total = len(df)
    n_with_arg = int(sum(1 for s in gene_sets if len(s) > 0))
    pct_with_arg = (n_with_arg / n_total * 100) if n_total else 0.0
    log(f"  Genomes carrying >=1 ARG: {n_with_arg}/{n_total} ({pct_with_arg:.1f}%)")

    if not all_genes:
        log("  No ARG genes detected in dataset - skipping prevalence ranking.")
        return {"n_distinct_genes": 0, "gene_counts": {}, "most_prevalent_gene": None}

    # --- frequency of each gene across all genomes ---
    gene_counter = Counter()
    for s in gene_sets:
        gene_counter.update(s)

    gene_freq = pd.Series(gene_counter).sort_values(ascending=False)
    gene_prevalence_pct = (gene_freq / n_total * 100).round(2)

    top_gene = gene_freq.index[0]
    top_gene_count = int(gene_freq.iloc[0])
    top_gene_pct = gene_prevalence_pct.iloc[0]
    log(f"  Most prevalent ARG overall: {top_gene} "
        f"(present in {top_gene_count}/{n_total} genomes, {top_gene_pct:.1f}%)")

    log("\n  Prevalence (%) of all ARGs in the dataset:")
    all_genes_table = pd.DataFrame({
        "n_genomes": gene_freq.astype(int),
        "prevalence_%": gene_prevalence_pct,
    })
    log(all_genes_table.to_string())
    gene_prev_tsv_path = f"{OUT_DIR}/gene_prevalence.tsv"
    all_genes_table.to_csv(gene_prev_tsv_path, sep="\t")
    log(f"  Saved: {gene_prev_tsv_path}")

    log("\n  Top 10 most prevalent ARGs overall:")
    top10 = pd.DataFrame({
        "n_genomes": gene_freq.head(10).astype(int),
        "prevalence_%": gene_prevalence_pct.head(10),
    })
    log(top10.to_string())

    # --- most prevalent gene within each time period ---
    presence = pd.DataFrame(
        {g: gene_sets.apply(lambda s, g=g: g in s) for g in all_genes}, index=df.index
    )
    presence["period"] = df["period"]

    log("\n  Most prevalent ARG by period:")
    most_prevalent_by_period = {}
    for p in PERIOD_ORDER:
        sub = presence.loc[presence["period"] == p, all_genes]
        n_p = len(sub)
        if n_p == 0:
            log(f"    {p}: no genomes")
            continue
        counts_p = sub.sum().sort_values(ascending=False)
        top_p_gene = counts_p.index[0]
        top_p_count = int(counts_p.iloc[0])
        most_prevalent_by_period[p] = top_p_gene
        log(f"    {p}: {top_p_gene} ({top_p_count}/{n_p} genomes, {top_p_count / n_p * 100:.1f}%)")

    return {
        "n_distinct_genes": n_distinct_genes,
        "gene_counts": gene_counter,
        "gene_freq": gene_freq,                      # Series, sorted desc, all genes
        "gene_prevalence_pct": gene_prevalence_pct,   # Series, % of genomes, all genes
        "presence": presence,                         # genomes x genes bool matrix + 'period' col
        "most_prevalent_gene": top_gene,
        "most_prevalent_gene_count": top_gene_count,
        "most_prevalent_gene_pct": top_gene_pct,
        "most_prevalent_by_period": most_prevalent_by_period,
    }


def _prepare_arg_top_genes_data(df, results, top_n=10):
    """Shared data prep for the top-ARG bar chart / temporal line plot below.
    Returns (top_genes, overall_pct, period_pct) or None if no ARGs are available."""
    gene_freq = results.get("gene_freq")
    presence = results.get("presence")
    if gene_freq is None or presence is None or len(gene_freq) == 0:
        return None

    top_genes = gene_freq.head(top_n).index.tolist()
    n_total = len(df)
    overall_pct = gene_freq.loc[top_genes] / n_total * 100
    period_pct = presence.groupby("period")[top_genes].mean().reindex(PERIOD_ORDER) * 100
    return top_genes, overall_pct, period_pct


def fig_arg_top1_overall_bar(gene_freq, overall_pct, top_gene, top_n=10):
    """Standalone: horizontal bar chart of the top-N most prevalent ARGs overall."""
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    order = overall_pct.sort_values().index.tolist()  # ascending so largest bar ends up on top
    bar_colors = plt.cm.viridis(np.linspace(0.15, 0.9, len(order)))
    bars = ax.barh(order, overall_pct.loc[order].values, color=bar_colors, edgecolor="black", linewidth=0.4)
    for bar, gene in zip(bars, order):
        n = int(gene_freq[gene])
        ax.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height() / 2,
                f"{overall_pct[gene]:.1f}% (n={n})", va="center", fontsize=8.5)

    ax.set_xlabel("Prevalence across all genomes (%)")
    ax.set_xlim(0, max(overall_pct.values) * 1.25)
    ax.set_title(f"Most prevalent ARGs overall (top {top_n})", fontweight="bold")

    if top_gene in order:
        idx = order.index(top_gene)
        bars[idx].set_edgecolor("red")
        bars[idx].set_linewidth(1.8)

    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/arg_top1_overall_prevalence_bar.png", bbox_inches="tight")
    plt.close()
    return order


def fig_arg_top2_temporal_dynamics(top_genes, period_pct, top_gene, top_n=10):
    """Standalone: line plot of temporal dynamics (prevalence % by period) for the top-N ARGs."""
    fig, ax = plt.subplots(figsize=(8, 5.5))
    colors = plt.cm.tab10(np.linspace(0, 1, len(top_genes)))
    for gene, c in zip(top_genes, colors):
        lw = 2.8 if gene == top_gene else 1.6
        ls = "-" if gene == top_gene else "--"
        ax.plot(PERIOD_ORDER, period_pct[gene].values, marker="o", lw=lw, ls=ls,
                color=c, label=gene)

    ax.set_ylim(bottom=0)
    ax.set_ylabel("Prevalence within period (%)")
    ax.set_title(f"Temporal dynamics of top {top_n} ARGs", fontweight="bold")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8, title="Gene")

    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/arg_top2_temporal_dynamics_line.png", bbox_inches="tight")
    plt.close()


def fig_arg_top_genes_overview(df, results, top_n=10):
    """Builds the standalone bar + line images above, then a combined two-panel figure:
        a) horizontal bar chart - the top-N most prevalent ARGs overall
        b) line plot - temporal dynamics (prevalence %) of those same top-N genes
    """
    log(f"\n=== ARG fig: top {top_n} most prevalent genes & their temporal dynamics ===")

    prepped = _prepare_arg_top_genes_data(df, results, top_n=top_n)
    if prepped is None:
        log("  No ARG genes available to plot - skipping figure.")
        return
    top_genes, overall_pct, period_pct = prepped
    gene_freq = results["gene_freq"]
    top_gene = results.get("most_prevalent_gene")

    log("Prevalence (%) of top genes by period:")
    log(period_pct.round(1).to_string())

    # ---------- standalone images first ----------
    fig_arg_top1_overall_bar(gene_freq, overall_pct, top_gene, top_n=top_n)
    fig_arg_top2_temporal_dynamics(top_genes, period_pct, top_gene, top_n=top_n)

    # ---------- then the combined panel ----------
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

    ax = axes[0]
    order = overall_pct.sort_values().index.tolist()
    bar_colors = plt.cm.viridis(np.linspace(0.15, 0.9, len(order)))
    bars = ax.barh(order, overall_pct.loc[order].values, color=bar_colors, edgecolor="black", linewidth=0.4)
    for bar, gene in zip(bars, order):
        n = int(gene_freq[gene])
        ax.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height() / 2,
                f"{overall_pct[gene]:.1f}% (n={n})", va="center", fontsize=8.5)
    ax.set_xlabel("Prevalence across all genomes (%)")
    ax.set_xlim(0, max(overall_pct.values) * 1.25)
    ax.set_title("a. Most prevalent ARGs overall", loc="left", fontweight="bold")
    if top_gene in order:
        idx = order.index(top_gene)
        bars[idx].set_edgecolor("red")
        bars[idx].set_linewidth(1.8)

    ax = axes[1]
    colors = plt.cm.tab10(np.linspace(0, 1, len(top_genes)))
    for gene, c in zip(top_genes, colors):
        lw = 2.8 if gene == top_gene else 1.6
        ls = "-" if gene == top_gene else "--"
        ax.plot(PERIOD_ORDER, period_pct[gene].values, marker="o", lw=lw, ls=ls,
                color=c, label=gene)
    ax.set_ylim(bottom=0)
    ax.set_ylabel("Prevalence within period (%)")
    ax.set_title(f"b. Temporal dynamics of top {top_n} ARGs", loc="left", fontweight="bold")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8, title="Gene")

    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/arg_top_genes_overview.png", bbox_inches="tight")
    plt.close()


def _prepare_arg_heatmap_data(df, gene_class_map):
    """Shared data prep for the ARG prevalence/abundance heatmaps below.
    Returns (prev_mat, abund_mat, gene_cat, order, cat_colors) - all genes x
    periods, genes x periods, {gene: CARD drug class}, the ordered gene list
    (sorted by category, then by name), and {category: colour}.

    gene_class_map comes from load_gene_drug_class_map() (real CARD Drug_class
    per gene). A retained gene with no CARD class call is labelled "Other"
    and kept (grey), rather than dropped, so it isn't silently removed from
    the heatmap.
    """
    gene_sets = df["amr_genotypes_core"].apply(parse_acquired_genes)
    all_genes = sorted(set().union(*gene_sets))
    log(f"  Total distinct acquired genes parsed: {len(all_genes)}")

    presence = pd.DataFrame(
        {g: gene_sets.apply(lambda s: g in s) for g in all_genes}, index=df.index
    )
    presence["period"] = df["period"]

    prevalence = presence.groupby("period")[all_genes].mean().reindex(PERIOD_ORDER) * 100
    keep_genes = [g for g in all_genes if prevalence[g].max() >= GENE_PREVALENCE_MIN]
    log(f"  Genes retained (>= {GENE_PREVALENCE_MIN}% prevalence in >=1 period): {len(keep_genes)}")

    gene_cat = {g: gene_class_map.get(_normalize_gene_key(g), "Other") for g in keep_genes}
    other_genes = [g for g in keep_genes if gene_cat[g] == "Other"]
    if other_genes:
        log(f"  {len(other_genes)} retained gene(s) have no CARD drug-class call "
            f"and are shown under 'Other': {other_genes}")
    log(f"  Genes plotted in heatmap: {len(keep_genes)}")

    # category order: alphabetical by real CARD class name, "Other" always last
    categories = sorted(set(gene_cat.values()) - {"Other"})
    has_other = "Other" in gene_cat.values()
    cat_colors = assign_class_colors(categories, fixed=FIXED_CLASS_COLORS)
    if has_other:
        categories.append("Other")
        cat_colors["Other"] = (0.6, 0.6, 0.6, 1.0)  # grey, regardless of colormap position

    order = sorted(keep_genes, key=lambda g: (categories.index(gene_cat[g]), g))

    prev_mat = prevalence[order].T  # genes x periods

    # abundance within category: gene_count / total_calls_in_(category, period) * 100
    counts = presence.groupby("period")[order].sum().reindex(PERIOD_ORDER)  # periods x genes
    cat_totals = pd.DataFrame({g: counts[[gg for gg in order if gene_cat[gg] == gene_cat[g]]].sum(axis=1)
                                for g in order})
    abundance = (counts / cat_totals.replace(0, np.nan) * 100).fillna(0)
    abund_mat = abundance[order].T  # genes x periods

    return prev_mat, abund_mat, gene_cat, order, cat_colors


def _category_legend_handles(gene_cat, cat_colors):
    handles = []
    seen = set()
    for cat in gene_cat.values():
        if cat not in seen:
            handles.append(plt.Line2D([0], [0], marker="s", color="w",
                                       markerfacecolor=cat_colors[cat], markersize=10, label=cat))
            seen.add(cat)
    return handles


def fig_amr_e1_prevalence_heatmap(prev_mat, order):
    """Standalone: ARG prevalence (%) heatmap, genes x periods."""
    fig, ax = plt.subplots(figsize=(7, max(9, 0.22 * len(order) + 1.2)))
    sns.heatmap(prev_mat, ax=ax, cmap=ARG_PREVALENCE_CMAP, vmin=0, vmax=100,
                cbar_kws={"label": "Prevalence (%)", "shrink": 0.6},
                linewidths=0.3, linecolor="white")
    ax.set_title("ARG prevalence", fontsize=12, fontweight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/amr_e1_arg_prevalence_heatmap.png", bbox_inches="tight")
    plt.close()


def fig_amr_e2_abundance_heatmap(abund_mat, order):
    """Standalone: ARG abundance-within-category (%) heatmap, genes x periods."""
    fig, ax = plt.subplots(figsize=(7, max(9, 0.22 * len(order) + 1.2)))
    sns.heatmap(abund_mat, ax=ax, cmap=ARG_ABUNDANCE_CMAP, vmin=0, vmax=100,
                cbar_kws={"label": "Abundance within category (%)", "shrink": 0.6},
                linewidths=0.3, linecolor="white")
    ax.set_title("ARG abundance within category", fontsize=12, fontweight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/amr_e2_arg_abundance_heatmap.png", bbox_inches="tight")
    plt.close()



def fig_amr_e_dual_heatmap(df, gene_class_map):
    log("\n=== AMR fig e: dual heatmap of ARG prevalence + abundance-within-category ===")
 
    prev_mat, abund_mat, gene_cat, order, cat_colors = _prepare_arg_heatmap_data(df, gene_class_map)
 
    log("Gene prevalence (%) by period, all genes:")
    log(prev_mat.round(1).to_string())
    temporal_gene_prev_tsv_path = f"{OUT_DIR}/temporal_gene_prevalence.tsv"
    prev_mat.round(1).to_csv(temporal_gene_prev_tsv_path, sep="\t")
    log(f"  Saved: {temporal_gene_prev_tsv_path}")
 
    # ---------- standalone images first ----------
    fig_amr_e1_prevalence_heatmap(prev_mat, order)
    fig_amr_e2_abundance_heatmap(abund_mat, order)
 
    # ---------- then the combined dual panel ----------
    fig = plt.figure(figsize=(11, max(9, 0.22 * len(order) + 1.2)))
    gs = fig.add_gridspec(2, 3, width_ratios=[5, 5, 0.4], height_ratios=[20, 0.7],
                           hspace=0.052, wspace=0.12)
 
    ax1 = fig.add_subplot(gs[0, 0])
    sns.heatmap(prev_mat, ax=ax1, cmap=sns.light_palette("navy", as_cmap=True),
                vmin=0, vmax=100, cbar=False, linewidths=0.3, linecolor="white")
    #ax1.set_title("ARG prevalence", fontsize=12, fontweight="bold", color="black")
    ax1.set_xlabel("")
    ax1.set_ylabel("")
    ax1.xaxis.set_ticks_position("bottom")
    plt.setp(ax1.get_yticklabels(), fontsize=9, fontweight="bold", color="black")
    plt.setp(ax1.get_xticklabels(), fontweight="bold", color="black")
 
    ax2 = fig.add_subplot(gs[0, 1])
    sns.heatmap(abund_mat, ax=ax2, cmap=sns.light_palette("saddlebrown", as_cmap=True),
                vmin=0, vmax=100, cbar=False, linewidths=0.3, linecolor="white",
                yticklabels=False)
    #ax2.set_title("ARG abundance within category", fontsize=12, fontweight="bold", color="black")
    ax2.set_xlabel("")
    plt.setp(ax2.get_xticklabels(), fontweight="bold", color="black")
 
    cax1 = fig.add_subplot(gs[1, 0])
    cb1 = fig.colorbar(ax1.collections[0], cax=cax1, orientation="horizontal")
    cb1.set_label("Prevalence (%)", fontsize=10, fontweight="bold", color="black")
 
    cax2 = fig.add_subplot(gs[1, 1])
    cb2 = fig.colorbar(ax2.collections[0], cax=cax2, orientation="horizontal")
    cb2.set_label("Abundance within category (%)", fontsize=10, fontweight="bold", color="black")
 
    ax3 = fig.add_subplot(gs[0, 2])
    ax3.set_xlim(0, 1)
    ax3.set_ylim(0, len(order))
    ax3.invert_yaxis()
    ax3.axis("off")
    for i, g in enumerate(order):
        ax3.add_patch(Rectangle((0, i), 1, 1, color=cat_colors[gene_cat[g]]))
 
    # legend anchored to the swatch strip (ax3), not the figure edge -> no gap.
    # Lower the 2.0 to move it closer, raise it to add space.
    leg = fig.legend(handles=_category_legend_handles(gene_cat, cat_colors),
                     loc="center left", bbox_to_anchor=(2.0, 0.5),
                     bbox_transform=ax3.transAxes, fontsize=10,
                     title="Category (CARD)", title_fontsize=12)
    leg.get_title().set_fontweight("bold")
 
    plt.savefig(f"{OUT_DIR}/amr_e_arg_heatmap_dual.png", bbox_inches="tight")
    plt.close()
 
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

    # labelmap = {"MDR": "MDR clones", "Other": "Other",
    #             "HV": "hvKp clones"}
    # cg_order, cg_spans = [], []
    # for k in ("MDR", "Other", "HV"):
    #     members = blocks[k]
    #     if not members:
    #         continue
    #     start = len(cg_order)
    #     cg_order.extend(members)
    #     cg_spans.append((labelmap[k], start, len(cg_order)))  # end exclusive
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
    # ax.set_xticklabels([f"{cg}\n(n={int(cg_counts[cg])})" for cg in cg_order],
    #                    rotation=90, fontsize=9, fontweight="bold", color="black")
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
 
    # --- legend anchored to the COLOURBAR (not the figure edge), so it sits
    #     right beside it. Lower the 3.0 to move it even closer, raise it to
    #     add space. ---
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
 
    # ax.set_title("Resistance gene carriage by clonal group", loc="left",
    #              fontweight="bold", color="black", fontsize=15, y=1.07)
 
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
    #ax.set_title("Virulence gene cluster carriage over time", loc="left", fontweight="bold")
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
    #ax.set_title("Siderophore-system count per isolate", loc="left", fontweight="bold")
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
    log(f"\n=== Virulence fig c/d: top {top_n_heatmap} STs (heatmap) / top {top_n} STs (prevalence) ===")

    st_counts = df["ST_clean"].value_counts()

    def _group_sts(n):
        sts = st_counts.head(n).index.tolist()
        is_mdr_ = {st: bool(df.loc[df["ST_clean"] == st, "is_MDR_ST"].iloc[0]) for st in sts}
        is_hv_ = {st: bool(df.loc[df["ST_clean"] == st, "is_HV_ST"].iloc[0]) for st in sts}
        mdr_ = sorted([st for st in sts if is_mdr_[st]], key=lambda s: -st_counts[s])
        hv_ = sorted([st for st in sts if is_hv_[st] and not is_mdr_[st]], key=lambda s: -st_counts[s])
        other_ = sorted([st for st in sts if not is_mdr_[st] and not is_hv_[st]], key=lambda s: -st_counts[s])
        return mdr_, other_, hv_, mdr_ + other_ + hv_

    # ---------- grouping for panel c (heatmap, top_n_heatmap STs) ----------
    mdr_group, other_group, hv_group, ordered_sts = _group_sts(top_n_heatmap)

    log(f"  [heatmap] MDR STs: {mdr_group}")
    log(f"  [heatmap] Other prevalent STs: {other_group}")
    log(f"  [heatmap] Hypervirulent STs: {hv_group}")

    # ---------- panel c: heatmap of mean virulence score ----------
    score_mat = df[df["ST_clean"].isin(ordered_sts)].pivot_table(
        index="period", columns="ST_clean", values="virulence_score", aggfunc="mean"
    ).reindex(index=PERIOD_ORDER, columns=ordered_sts)
    n_per_st = df[df["ST_clean"].isin(ordered_sts)].groupby("ST_clean").size().reindex(ordered_sts)

    log("Mean virulence score by ST x period:")
    log(score_mat.round(2).to_string())

    fig, ax = plt.subplots(figsize=(max(12, 0.5 * len(ordered_sts)), 4.6))
    sns.heatmap(score_mat, ax=ax, cmap="Reds", vmin=0, cbar_kws={"label": "Virulence score", "shrink": 0.6},
                linewidths=0.4, linecolor="white", annot=False)
    ax.set_xlabel("")
    ax.set_ylabel("")

    # Put ST labels on TOP of the heatmap (rotated), leaving the bottom free for n= counts
    ax.xaxis.set_ticks_position("top")
    ax.xaxis.set_label_position("top")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="left", rotation_mode="anchor")
    plt.setp(ax.get_yticklabels(), rotation=0, va="center")

    # n= counts below the heatmap (bottom is now free of tick labels)
    for i, st in enumerate(ordered_sts):
        ax.text(i + 0.5, len(PERIOD_ORDER) + 0.3, str(n_per_st[st]), ha="center", va="top", fontsize=8)
    ax.text(-0.3, len(PERIOD_ORDER) + 0.3, "n=", ha="right", va="top", fontsize=8, fontweight="bold")

    # Group brackets ABOVE the rotated ST labels (blended data-x / axes-y transform)
    trans = ax.get_xaxis_transform()
    n_mdr, n_other, n_hv = len(mdr_group), len(other_group), len(hv_group)
    y_line, y_text = 1.32, 1.36
    if n_mdr:
        ax.plot([0, n_mdr], [y_line, y_line], transform=trans, color="black", lw=1.2, clip_on=False)
        ax.text(n_mdr / 2, y_text, "MDR STs", transform=trans, ha="center", va="bottom",
                fontsize=11, fontweight="bold")
    if n_hv:
        ax.plot([n_mdr + n_other, n_mdr + n_other + n_hv], [y_line, y_line], transform=trans,
                color="black", lw=1.2, clip_on=False)
        ax.text(n_mdr + n_other + n_hv / 2, y_text, "Hypervirulent STs", transform=trans,
                ha="center", va="bottom", fontsize=11, fontweight="bold")

    #ax.set_title(f"Virulence score by ST (top {top_n_heatmap} STs)", loc="left", fontweight="bold", y=1.5)

    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_c_st_virulence_score_heatmap.png", bbox_inches="tight")
    plt.close()

    # ---------- grouping for panel d (prevalence, top_n STs) ----------
    mdr_group_d, other_group_d, hv_group_d, ordered_sts_d = _group_sts(top_n)

    log(f"  [prevalence] MDR STs: {mdr_group_d}")
    log(f"  [prevalence] Other prevalent STs: {other_group_d}")
    log(f"  [prevalence] Hypervirulent STs: {hv_group_d}")

    # ---------- panel d: stacked bar of ST prevalence ----------
    tab = pd.crosstab(df["period"], df["ST_clean"]).reindex(PERIOD_ORDER)
    prop = tab.div(tab.sum(axis=1), axis=0) * 100
    prop_top = prop.reindex(columns=ordered_sts_d, fill_value=0)
    prop_top["Others"] = 100 - prop_top.sum(axis=1)

    log("\nST prevalence (%) by period:")
    log(prop_top.round(2).to_string())

    colors = list(plt.cm.tab20(np.linspace(0, 1, 20))) + list(plt.cm.tab20b(np.linspace(0, 1, 20)))
    color_map = {st: colors[i % len(colors)] for i, st in enumerate(ordered_sts_d)}
    color_map["Others"] = "lightgrey"

    fig, ax = plt.subplots(figsize=(10, 5))
    left = np.zeros(len(PERIOD_ORDER))
    yy = np.arange(len(PERIOD_ORDER))
    for st in list(prop_top.columns):
        vals = prop_top[st].values
        ax.barh(yy, vals, left=left, color=color_map[st], label=st, edgecolor="white", linewidth=0.3)
        left += vals
    ax.set_yticks(yy)
    ax.set_yticklabels(PERIOD_ORDER)
    ax.set_xlabel("Prevalence (%)")
    ax.set_title(f"ST prevalence over time (top {top_n} STs)", loc="left", fontweight="bold")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7.5, ncol=1)
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/vir_d_st_prevalence_stacked.png", bbox_inches="tight")
    plt.close()



# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------
def main():
    df = load_data(INPUT_FILE)
    log(f"Input file: {INPUT_FILE}")
    log(f"Output directory: {OUT_DIR}")
    log(f"Loaded {len(df)} K. pneumoniae genomes")
    log(f"Collection years range: {df['collection_year'].min():.0f}-{df['collection_year'].max():.0f}")
    log("Strains per period:")
    log(df["period"].value_counts().reindex(PERIOD_ORDER).to_string())

    log(f"\nhAMRonization file: {HAMRONIZATION_FILE}")
    df, gene_class_map = attach_card_drug_classes(df, HAMRONIZATION_FILE)

    # --- ARG gene counts & most prevalent gene ---
    arg_gene_results = analyze_arg_gene_counts(df)
    fig_arg_top_genes_overview(df, arg_gene_results)

    # --- AMR figure panels ---
    fig_amr_a_raincloud(df)
    fig_amr_b_boxplot(df)
    fig_amr_c_streamgraph(df)
    fig_amr_d_lineplot(df)
    fig_amr_e_dual_heatmap(df, gene_class_map)
    fig_amr_f_gene_clone_heatmap(df, gene_class_map)   # <-- NEW: gene x clone

    # --- Virulence figure panels ---
    fig_vir_a_gene_clusters(df)
    fig_vir_b_siderophore_dist(df)
    fig_vir_c_d_st_panels(df)
   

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
