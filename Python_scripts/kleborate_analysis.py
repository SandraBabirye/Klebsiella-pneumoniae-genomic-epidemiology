"""
Kleborate visualization suite for K. pneumoniae surveillance data.

Generates individual, publication-quality (600 dpi) figures from a
Kleborate results table + matching metadata table (joined on the first
column of each file, the assembly/genome accession). Edit KLEBORATE_TSV,
METADATA_TSV, and OUTPUT_DIR below (or pass them as CLI args).

Key derived columns (see prepare()):
    ST_group      ST, with rare STs (< MIN_GENOMES_PER_ST genomes) pooled
                  into "Other" -- used by most by-ST figures.
    pathotype     Convergent / hvKp / MDR / Unassigned, from Kleborate's
                  own resistance_score/virulence_score fields (Wyres 2019 /
                  Lam 2021 framework) -- see classify_pathotype().
    clonal_group  "CG" + clonal_group_number from the metadata (e.g.
                  258 -> "CG258"), or "Unassigned" if missing -- see
                  format_cg()/assign_clonal_group(). cg_category /
                  is_MDR_ST / is_HV_ST flag whether that CG is in the
                  literature-curated MDR_CGS / HV_CGS lists below.

Figures produced: resistance/virulence score-by-ST bars, the combined
genotype heatmap (region/pathotype/K/O/host + AMR & virulence gene
heatmaps), carbapenemase & ESBL distribution strip plots, K/O-locus
composition-by-ST bars and top-N bar charts, ST distribution waffle/bar
charts, pathotype-by-clonal-group bars, and ST/CG -> K type -> O type
alluvial (Sankey) diagrams (top 20 ST/CG, top 20 K type, top 10 O type,
no "Other" node -- see the ALLUVIAL section below).
"""

import os
import re
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.colors as mcolors
from matplotlib.path import Path


# ============================================================================
# CONFIG -- edit these for your own run
# ============================================================================
# These are defaults. Override at run time with command-line arguments, e.g.:
#   python kleborate_viz.py --kleborate path/to/kleborate.tsv --metadata path/to/metadata.tsv --output-dir results/
KLEBORATE_TSV = "kleborate_qc_passed.tsv"
METADATA_TSV = "metadata_qc_passed.tsv"
OUTPUT_DIR = "Kleborate_Overview3"

DPI = 300
MIN_GENOMES_PER_ST = 10  # STs with fewer genomes than this -> "Other"
TOP_N_STS = 20  # number of individual STs to show in the ST waffle/bar plots
                # below (everything else collapses into "Other") -- this is
                # independent of MIN_GENOMES_PER_ST/ST_group used elsewhere
TOP_N_LOCI = 20  # number of individual K/O locus calls shown in the top-locus
                # summary bar charts below (everything else rolls into
                # "other"/"untypeable") -- independent of the top_n=20 cut
                # used in the by-ST composition stacked bars.
TOP_N_O = 10  # number of O types shown in the alluvial diagrams (the ST/CG
              # column there uses TOP_N_STS, the K-type column uses
              # TOP_N_LOCI) -- see the ALLUVIAL section further down.

# ---- K/O-locus-by-ST bubble plot (see plot_k_o_locus_by_st_bubble) --------
TOP_N_K_LOCUS_BUBBLE = 20  # individual K loci shown as their own column;
                           # everything else -> "unknown"
TOP_N_O_LOCUS_BUBBLE = 10  # individual O loci shown as their own column

# ---- serotype-by-isolation-source composition (see plot_serotype_by_source)
TOP_N_O_SEROTYPE = 8    # individual O types shown; rest -> "other"
TOP_N_K_SEROTYPE = 10   # individual K types shown; rest -> "other"
TOP_N_SOURCES = 15      # number of isolation_source_clean categories shown
MIN_SOURCE_N = 15       # isolation_source_clean categories smaller than this
                        # are dropped entirely (too few genomes to be meaningful)

# ---- siderophore/mucosity-by-serotype bar chart ----------------------------
TOP_N_SEROTYPE_VIR = 10  # top O types / top K types shown (typed calls only,
                        # "unknown (KLxx)"/"unknown (OLxx)" excluded)

# ---- Kleborate column names (legacy/short format) -------------------------
COL_ST = "ST"
COL_VIR_SCORE = "virulence_score"
COL_RES_SCORE = "resistance_score"
COL_CARB = "Bla_Carb_acquired"
COL_K_LOCUS = "K_locus"
COL_K_TYPE="K_type"
COL_O_LOCUS = "O_locus"
COL_O_TYPE="O_type"
COL_ESBL = "Bla_ESBL_acquired"

# ---- K/O-locus confidence-call columns -------------------------------------
# Kleborate's own per-genome call quality for the K/O locus typing (e.g.
# "Typeable" vs "Untypeable", or the finer "Very high"/"High"/"Good"/"Low"/
# "None" scale on some Kleborate versions). Used for the "how many genomes
# gave a confident K/O locus call" summary -- see summarize_locus_confidence().
COL_K_CONF = "K_locus_confidence"
COL_O_CONF = "O_locus_confidence"

# ---- host/source-type column name ------------------------------------------
# Current name in the metadata table. If your metadata still uses the old
# name below (HOST_COL_LEGACY), load_data() renames it automatically.
COL_HOST = "host_broad"
HOST_COL_LEGACY = "updated_source_type"

# ---- clonal-group-number column name (from metadata) -----------------------
COL_CG_NUMBER = "clonal_group"

# ---- NEW in Kleborate v3.2.0+: ciprofloxacin resistance prediction module -
# Four columns added by the cipro_prediction module (Tsang et al. 2025).
# Not present in v3.1.3 output -- every function below checks for their
# presence before using them, so this script still runs fine on older files.
#   Ciprofloxacin_prediction        categorical phenotype call,
#                                    e.g. "wildtype S" / "nonwildtype R"
#   Ciprofloxacin_profile_support   % identity + n/N support for that call,
#                                    e.g. "99.22% R (N=2424/2443)"
#   Ciprofloxacin_profile           QRDR/PMQR mechanism summary,
#                                    e.g. ">0 QRDR, >0 PMQR, * aac(6`)-Ib-cr"
#   Ciprofloxacin_MIC_prediction    predicted MIC + range,
#                                    e.g. "4 mg/L [4-4]"
COL_CIPRO_PRED = "Ciprofloxacin_prediction"
COL_CIPRO_SUPPORT = "Ciprofloxacin_profile_support"
COL_CIPRO_PROFILE = "Ciprofloxacin_profile"
COL_CIPRO_MIC = "Ciprofloxacin_MIC_prediction"

CIPRO_COLORS = {
    "wildtype S": "#a6a6a6",
    "nonwildtype R": "#a50f15",
    "nonwildtype I": "#f4a582",
    "unknown": "#dddddd",
}

VIR_COLS = {
    "Ybt": "Yersiniabactin", "Clb": "Colibactin", "Iuc": "Aerobactin",
    "Iro": "Salmochelin", "Rmp": "RmpADC", "RmpA2": "rmpA2",
}
AMR_COLS = {
    "AGly": "AGly_acquired", "Col": "Col_acquired", "Fcyn": "Fcyn_acquired",
    "Flq": "Flq_acquired", "Gly": "Gly_acquired", "MLS": "MLS_acquired",
    "Phe": "Phe_acquired", "Rif": "Rif_acquired", "Sul": "Sul_acquired",
    "Tet": "Tet_acquired", "Tgc": "Tgc_acquired", "Tmt": "Tmt_acquired",
    "Bla": "Bla_acquired", "inhR": "Bla_inhR_acquired", "ESBL": "Bla_ESBL_acquired",
    "ESBL_inhR": "Bla_ESBL_inhR_acquired", "Carb": "Bla_Carb_acquired",
    "Bla_chr": "Bla_chr", "SHV": "SHV_mutations", "Omp": "Omp_mutations",
    "Col_mut": "Col_mutations", "Flq_mut": "Flq_mutations",
}

# ---- colour schemes ---------------------------------------------------
REGION_MAP = {
    "Tunisia": "Northern Africa", "Egypt": "Northern Africa",
    "Libya": "Northern Africa", "Morocco": "Northern Africa",
    "Algeria": "Northern Africa", "Sudan": "Northern Africa",
    "Ghana": "Western Africa", "Nigeria": "Western Africa", "Senegal": "Western Africa",
    "Tanzania": "Eastern Africa", "Ethiopia": "Eastern Africa",
    "Madagascar": "Eastern Africa", "Kenya": "Eastern Africa",
    "Uganda": "Eastern Africa", "Rwanda": "Eastern Africa",
    "Malawi": "Eastern Africa", "Zambia": "Eastern Africa",
    "Cameroon": "Middle Africa",
    "South Africa": "Southern Africa", "Botswana": "Southern Africa",
}
REGION_COLORS = {
    "Northern Africa": "#ee2e3d", "Western Africa": "#f08a6c",
    "Eastern Africa": "#7a5a19", "Middle Africa": "#bfa14a",
    "Southern Africa": "#1f5fa0", "Other/unknown": "#bbbbbb",
}
HOST_COLORS = {
    "human": "#000000", "environmental": "#3a8fd1", "animal": "#f2a6c1",
    "food": "#6a1b8a", "unknown": "#bbbbbb",
}

PATHOTYPE_COLORS = {
    "hvKp": "#1f5fd8", "MDR": "#9e1b1b",
    "Convergent": "#7b2d8e", "Unassigned": "#bbbbbb",
}

RES_LABELS = {0: "0: ESBL-, Carb-", 1: "1: ESBL+, Carb-", 2: "2: Carb+", 3: "3: Carb+, Col+"}
RES_COLORS = {
    "0: ESBL-, Carb-": "#a6a6a6",
    "1: ESBL+, Carb-": "#feca5d",
    "2: Carb+": "#ed7215",
    "3: Carb+, Col+": "#862e05",
}

VIR_LABELS = {
    0: "0: None", 1: "1: ybt", 2: "2: ybt + clb", 3: "3: iuc (VP)",
    4: "4: ybt + iuc (VP)", 5: "5: ybt + clb + iuc (VP)",
}
VIR_SCORE_COLORS = {
    "0: None": "#a6a6a6",
    "1: ybt": "#c0c9e2",
    "2: ybt + clb": "#66a9cf",
    "3: iuc (VP)": "#1e89a7",
    "4: ybt + iuc (VP)": "#017165",
    "5: ybt + clb + iuc (VP)": "#014e3e",
}
CARB_COLORS = {
    "KPC": "#3f9684", "multiple": "#3a6c9a", "NDM": "#473b78", "other": "#f4c01e",
    "OXA": "#ec4899", "VIM": "#9cd2ec", "none": "#c9c9c9",
}
CARB_ORDER = ["KPC", "multiple", "NDM", "other", "OXA", "VIM", "none"]
KNOWN_FAMILIES = {"KPC", "NDM", "OXA", "VIM", "IMP", "GES"}

# ---- K/O-locus-by-ST bubble plot colours -----------------------------------
BUBBLE_K_COLOR = "#f0724a"   # orange (K locus panel)
BUBBLE_O_COLOR = "#4a90d9"   # blue (O locus panel)

# ---- serotype-by-source stacked bars: palette styled after the reference
# figure (light blue -> warm tan -> deeper blue -> greens -> ... -> grey
# "other"), assigned in descending-frequency order rather than tied to a
# specific serotype number, since this dataset's O-typing nomenclature
# (e.g. "O1\u03b1\u03b2,2\u03b1") doesn't map 1:1 onto the reference's O1/O2/... labels.
O_SEROTYPE_PALETTE = [
    "#aed4e8", "#e8c894", "#2f6f9e", "#7fbf7f", "#a8d5a2",
    "#7a3030", "#c98fb0", "#e8a37a", "#d9c76a", "#5a5a8a",
]
K_SEROTYPE_PALETTE = [
    "#f2c14e", "#3fae9e", "#d9548c", "#f28c28", "#7fbf4d",
    "#2f7d32", "#8a3030", "#3f6fae", "#8a4fae", "#c77fc7",
]
OTHER_SEROTYPE_COLOR = "#555555"

# ---- siderophore/mucosity-by-serotype bar chart: palette echoes the
# reference "virulence gene cluster carriage" figure's saturated
# blue/orange/brick-red triad, extended with 3 more distinct hues for the
# extra genes (that figure only needed 3 colours, for 3 time periods).
SIDEROPHORE_COLORS = {
    "Yersiniabactin": "#2f6fad",  # blue
    "Colibactin": "#e8a33d",      # marigold / orange
    "Aerobactin": "#b5342c",      # brick red
    "Salmochelin": "#4f9d69",     # green
    "RmpADC": "#8e6bb0",          # purple
    "rmpA2": "#8c6350",           # brown
}


# ============================================================================
# LOAD + SHARED PREP
# ============================================================================
def load_data():
    kl = pd.read_csv(KLEBORATE_TSV, sep="\t", low_memory=False)
    md = pd.read_csv(METADATA_TSV, sep="\t", low_memory=False)
    kl = kl.rename(columns={kl.columns[0]: "assembly"})
    md = md.rename(columns={md.columns[0]: "assembly"})
    merged = kl.merge(md, on="assembly", how="inner", suffixes=("", "_md"))

    # ---- rmpA2 column: auto-detect + rename to canonical 'rmpA2' ----------
    # Some QC/filtering pipelines mangle this header (seen in the wild as
    # e.g. "rmpa2rmpA2" -- looks like two copies of the header glued
    # together with no separator). Rather than crashing deep inside
    # prepare() with a bare KeyError, find whatever column is clearly the
    # rmpA2 one and rename it to the exact name VIR_COLS expects.
    if "rmpA2" not in merged.columns:
        rmpa2_candidates = [c for c in merged.columns
                             if "rmpa2" in c.lower().replace(" ", "")]
        if len(rmpa2_candidates) == 1:
            found = rmpa2_candidates[0]
            merged = merged.rename(columns={found: "rmpA2"})
            print(f"Note: renamed Kleborate column '{found}' -> 'rmpA2'")
        elif len(rmpa2_candidates) > 1:
            raise ValueError(
                f"Multiple columns look like 'rmpA2': {rmpa2_candidates}. "
                f"Rename the correct one to 'rmpA2' in the input TSV and rerun."
            )
        else:
            print("Warning: no 'rmpA2' column found in Kleborate output -- "
                  "filling 'rmpA2' with '-' (i.e. not detected) for every genome.")
            merged["rmpA2"] = "-"

    # ---- host/source-type column: auto-detect + rename to COL_HOST --------
    # Handles the case where the metadata file still uses the old column
    # name (HOST_COL_LEGACY), or where the merge appended a "_md" suffix
    # because both tables happened to define a column with that name.
    if COL_HOST not in merged.columns:
        candidates = [
            HOST_COL_LEGACY,
            f"{HOST_COL_LEGACY}_md",
            f"{COL_HOST}_md",
        ]
        found = next((c for c in candidates if c in merged.columns), None)
        if found is not None:
            merged = merged.rename(columns={found: COL_HOST})
            print(f"Note: renamed metadata column '{found}' -> '{COL_HOST}'")
        else:
            print(f"Warning: no '{COL_HOST}' (or legacy '{HOST_COL_LEGACY}') "
                  f"column found in metadata -- filling '{COL_HOST}' with 'unknown'.")
            merged[COL_HOST] = "unknown"

    return merged


def classify_pathotype(row):
    v, r = row[COL_VIR_SCORE], row[COL_RES_SCORE]
    if v >= 3 and r >= 1:
        return "Convergent"
    if v >= 3 and r == 0:
        return "hvKp"
    if v < 3 and r >= 1:
        return "MDR"
    return "Unassigned"


def detected(series):
    """Boolean Series: True where Kleborate called a hit (not '-' / NaN)."""
    return series.notna() & (series.astype(str).str.strip() != "-")


def add_st_groups(df, min_n=MIN_GENOMES_PER_ST):
    """Group any ST with fewer than min_n genomes into 'Other'.

    NOTE: ST is already a clean string column with no missing values in
    this dataset (verified: 0 NaNs, already prefixed e.g. 'ST15'), so we
    use COL_ST directly instead of creating a redundant 'ST_clean' copy.
    """
    df = df.copy()
    counts = df[COL_ST].value_counts()
    keep = counts[counts >= min_n].index.tolist()
    df["ST_group"] = np.where(df[COL_ST].isin(keep), df[COL_ST], "Other")
    order = sorted(keep, key=lambda s: -counts[s])
    if (df["ST_group"] == "Other").any():
        order = order + ["Other"]
    return df, order


def parse_cipro_mic(value):
    """Extract the point-estimate MIC (mg/L, float) from strings like
    '4 mg/L [4-4]' or '0.25 mg/L [0.25-0.25]'. Returns NaN if unparseable
    or missing (e.g. running on a v3.1.3 file with no cipro module)."""
    if pd.isna(value) or str(value).strip() in ("", "-"):
        return np.nan
    m = re.match(r"\s*([\d.]+)\s*mg/L", str(value))
    return float(m.group(1)) if m else np.nan


def parse_cipro_qrdr_pmqr(value):
    """Extract (qrdr_count, pmqr_count) as ints from a Ciprofloxacin_profile
    string, e.g. '>0 QRDR, >0 PMQR, * aac(6`)-Ib-cr' -> (1, 1) (treating
    '>0' as 'at least one', since Kleborate doesn't give an exact count
    above 0) and '0^ QRDR, 0 PMQR, 0 aac(6`)-Ib-cr' -> (0, 0)."""
    if pd.isna(value) or str(value).strip() in ("", "-"):
        return (np.nan, np.nan)
    s = str(value)
    qrdr_m = re.search(r"(>?\d+)\^?\s*QRDR", s)
    pmqr_m = re.search(r"(>?\d+)\^?\s*PMQR", s)
    def _to_int(m):
        if not m:
            return np.nan
        return int(m.group(1).lstrip(">")) if m.group(1) != ">0" else 1
    return (_to_int(qrdr_m), _to_int(pmqr_m))


def classify_carbapenemase(value):
    if pd.isna(value) or str(value).strip() in ("", "-"):
        return "none"
    genes = [g.strip() for g in re.split(r"[;,]", str(value)) if g.strip() and g.strip() != "-"]
    families = set()
    for g in genes:
        fam = re.split(r"[-_ ]", g)[0].upper()
        families.add(fam if fam in KNOWN_FAMILIES else "other")
    families.discard("")
    if not families:
        return "none"
    if len(families) > 1:
        return "multiple"
    fam = next(iter(families))
    return fam if fam in CARB_ORDER else "other"



def build_locus_palette(series, top_n=20):
    """Top_n most frequent locus calls -> distinct tab20 colours; any other
    typeable call -> dark grey 'other'; untypeable ('-') -> light grey."""
    s = series.astype(str).str.strip()
    typeable = s[(s != "-") & (s != "nan")]
    top = typeable.value_counts().head(top_n).index.tolist()
    cmap = plt.get_cmap("tab20")
    color_map = {lab: cmap(i % cmap.N) for i, lab in enumerate(top)}
    color_map["other"] = "#555555"
    color_map["untypeable"] = "#dddddd"
    group = np.where(s.isin(top), s, np.where((s == "-") | (s == "nan"), "untypeable", "other"))
    return color_map, pd.Series(group, index=series.index)


def prepare(df):
    """Host information is read directly from COL_HOST ("host_broad"),
    which load_data() guarantees exists (auto-renamed / auto-detected /
    defaulted to 'unknown' if missing) before this function ever runs."""
    df = df.copy()
    df, st_order = add_st_groups(df)
    df["pathotype"] = df.apply(classify_pathotype, axis=1)
    df["res_label"] = df[COL_RES_SCORE].map(RES_LABELS)
    df["vir_label"] = df[COL_VIR_SCORE].map(VIR_LABELS)
    df["carbapenemase"] = df[COL_CARB].apply(classify_carbapenemase)
    df["region"] = df["country"].map(REGION_MAP).fillna("Other/unknown")
    for label, col in VIR_COLS.items():
        df[f"vir__{label}"] = detected(df[col])
    for label, col in AMR_COLS.items():
        df[f"amr__{label}"] = detected(df[col])

    # ---- ICEKp / yersiniabactin ------------------------------------------
    # The VIR_COLS loop above collapses the Yersiniabactin/Colibactin
    # columns to booleans, which throws away the ICEKp structural variant
    # Kleborate encodes in the same cell ("ybt 9; ICEKp3"). Recover it.
    df = annotate_icekp(df)

    # ---- v3.2.0+ ciprofloxacin module (absent entirely on v3.1.3 files) ---
    # NOTE: all four columns are required (parse_cipro_mic/parse_cipro_qrdr_pmqr
    # use COL_CIPRO_MIC/COL_CIPRO_PROFILE below) -- checking COL_CIPRO_PRED
    # alone crashes on files that only carry a subset of the module's columns.
    df.attrs["has_cipro_module"] = all(
        c in df.columns for c in (COL_CIPRO_PRED, COL_CIPRO_SUPPORT, COL_CIPRO_PROFILE, COL_CIPRO_MIC)
    )
    if df.attrs["has_cipro_module"]:
        df["cipro_mic"] = df[COL_CIPRO_MIC].apply(parse_cipro_mic)
        qrdr_pmqr = df[COL_CIPRO_PROFILE].apply(parse_cipro_qrdr_pmqr)
        df["cipro_qrdr_count"] = [q for q, p in qrdr_pmqr]
        df["cipro_pmqr_count"] = [p for q, p in qrdr_pmqr]
    else:
        print("Note: no ciprofloxacin-module columns found (this looks like "
              "a pre-v3.2.0 Kleborate export) -- skipping cipro figures.")

    return df, st_order


def savefig(fig, filename):
    path = os.path.join(OUTPUT_DIR, filename)
    w_in, h_in = fig.get_size_inches()
    # px = w_in * DPI * h_in * DPI
    dpi = DPI
    # if px > 120_000_000:  # safety cap to avoid OOM on very tall/wide figures
    #     dpi = int(DPI * (120_000_000 / px) ** 0.5)
    #     print(f"  (figure is {w_in:.0f}x{h_in:.0f}in; reducing dpi {DPI}->{dpi} to avoid OOM)")
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ============================================================================
# FIGURE 1 / 2 -- resistance & virulence score by ST (separate images)
# ============================================================================
def plot_score_by_st(df, st_order, score_col, color_map, title, score_word, filename):
    n = len(st_order)
    fig, ax = plt.subplots(figsize=(9, 0.34 * n + 1.6))

    for i, st in enumerate(st_order):
        sub = df[df["ST_group"] == st]
        total = len(sub)
        left = 0
        for cat, color in color_map.items():
            frac = (sub[score_col] == cat).sum() / total if total else 0
            if frac > 0:
                ax.barh(i, frac, left=left, color=color, height=0.85)
                left += frac

    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(0, 1)
    ax.invert_yaxis()
    ax.set_yticks(range(n))
    ax.set_yticklabels(st_order, fontweight="bold")
    ax.set_xlabel("Proportion of isolates")
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    # ax.set_title(title, loc="left", fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    handles = [mpatches.Patch(color=c, label=l) for l, c in color_map.items()]
    ax.legend(handles=handles, title=f"{score_word} score", loc="upper left",
              bbox_to_anchor=(1.02, 1.0), fontsize=9, title_fontsize=10, frameon=False)

    fig.tight_layout()
    savefig(fig, filename)

## Combine the resistance and virulence plots

def plot_resistance_virulence_scores(df, st_order):
    n = len(st_order)
    fig_h = 0.34 * n + 1.6
    fig, (ax_res, ax_vir) = plt.subplots(
        1, 2, figsize=(18, fig_h), sharey=True
    )

    panels = [
        (ax_res, "res_label", RES_COLORS, "Resistance Scores"),
        (ax_vir, "vir_label", VIR_SCORE_COLORS, "Virulence Scores"),
    ]
    for ax, score_col, color_map, title in panels:
        for i, st in enumerate(st_order):
            sub = df[df["ST_group"] == st]
            total = len(sub)
            left = 0
            for cat, color in color_map.items():
                frac = (sub[score_col] == cat).sum() / total if total else 0
                if frac > 0:
                    ax.barh(i, frac, left=left, color=color, height=0.85)
                    left += frac
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xticklabels(["0", "0.25", "0.50", "0.75", "1.0"])
        ax.tick_params(axis="x", length=0)  # removes the small tick-mark dashes
        ax.set_xlabel("Proportion of isolates")
        # ax.set_title(title, loc="left", fontsize=15, fontweight="bold", pad=14)
        ax.tick_params(axis="y", length=0)  # removes the small tick marks
        for spine in ["top", "right", "left"]:
            ax.spines[spine].set_visible(False)

    ax_res.set_ylim(-0.6, n - 0.4)
    ax_res.invert_yaxis()
    ax_res.set_yticks(range(n))
    ax_res.set_yticklabels(st_order, fontweight="bold")
    ax_res.tick_params(axis="y", length=0)

    fig.subplots_adjust(wspace=0.06, right=0.78, top=0.93)  # panels close together

    fig.text(0.005, 0.97, "a", fontsize=19, fontweight="bold")
    fig.text(ax_vir.get_position().x0 - 0.025, 0.97, "b", fontsize=19, fontweight="bold")

    vir_handles = [mpatches.Patch(color=c, label=l) for l, c in VIR_SCORE_COLORS.items()]
    res_handles = [mpatches.Patch(color=c, label=l) for l, c in RES_COLORS.items()]

    # legend spacing computed in INCHES, then converted to figure-fraction --
    # keeps the gap between the two legends visually constant no matter how
    # tall the figure gets (more ST rows = taller figure)
    title_in = 0.32
    row_in = 0.24
    vir_block_in = title_in + len(vir_handles) * row_in

    top_y = 0.93
    leg_vir = fig.legend(
        handles=vir_handles, title="Virulence Scores", loc="upper left",
        bbox_to_anchor=(0.80, top_y), bbox_transform=fig.transFigure,
        fontsize=10, title_fontsize=12.5, frameon=False,
    )
    fig.add_artist(leg_vir)

    fig.legend(
        handles=res_handles, title="Resistance Scores", loc="upper left",
        bbox_to_anchor=(0.80, top_y - vir_block_in / fig_h),
        bbox_transform=fig.transFigure,
        fontsize=10, title_fontsize=12.5, frameon=False,
    )

    savefig(fig, "resistance_virulence_scores_by_ST.png")


def grey_to_color_gradient(n, end_hex, start_hex="#bdbdbd"):
    """n evenly-spaced hex colours running from grey (score 0) to end_hex
    (highest score) -- used for the score-distribution bar plots below,
    deliberately separate from RES_COLORS/VIR_SCORE_COLORS (the categorical
    palette used in the by-ST stacked bars) since this is a literal
    grey->blue / grey->red ramp keyed to score magnitude, not a categorical
    scheme."""
    if n <= 1:
        return [end_hex]
    cmap = LinearSegmentedColormap.from_list("grad", [start_hex, end_hex])
    return [mcolors.to_hex(cmap(i / (n - 1))) for i in range(n)]


def plot_score_distribution_bar(df, score_col, label_map, gradient_end,
                                 title, xlabel, filename):
    """Single bar plot of how many genomes fall at EACH integer score value
    (0, 1, 2, ...) across the WHOLE dataset (not split by ST/CG) -- bars
    coloured on a grey (score 0) -> gradient_end ramp, so darker/more
    saturated = higher score, at a glance.

    label_map: {0: "0: ...", 1: "1: ...", ...} (RES_LABELS / VIR_LABELS)
    gradient_end: hex colour for the highest score, e.g. "#08306b" (blue)
                  for virulence, "#a50f15" (red) for resistance/AMR.
    """
    scores_present = sorted(s for s in label_map if (df[score_col] == s).any())
    counts = [(df[score_col] == s).sum() for s in scores_present]
    total = len(df)
    pcts = [100 * c / total if total else 0 for c in counts]
    colors = grey_to_color_gradient(len(scores_present), gradient_end)
    xlabels = [label_map[s] for s in scores_present]

    n = len(scores_present)
    fig, ax = plt.subplots(figsize=(max(6, 1.1 * n), 4.5))
    bars = ax.bar(range(n), counts, color=colors, width=0.7, edgecolor="white", linewidth=0.8)
    for i, (c, p) in enumerate(zip(counts, pcts)):
        ax.text(i, c + max(counts) * 0.02, f"n={c}\n({p:.1f}%)",
                 ha="center", va="bottom", fontsize=9)

    ax.set_xticks(range(n))
    ax.set_xticklabels(xlabels, rotation=20, ha="right", fontsize=9.5)
    ax.set_xlabel(xlabel, fontweight="bold")
    ax.set_ylabel("# genomes")
    ax.set_ylim(0, max(counts) * 1.25)
    # ax.set_title(title, loc="left", fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    savefig(fig, filename)


def plot_pathotype_distribution(df, filename="pathotype_distribution.png"):
    """Bar plot of the overall pathotype breakdown (hvKp / MDR / Convergent
    / Unassigned) across the WHOLE dataset -- counts + % labelled above
    each bar, coloured with the same PATHOTYPE_COLORS used everywhere else
    in this script so it's visually consistent with the heatmap/legend."""
    order = [p for p in ["hvKp", "Convergent", "MDR", "Unassigned"] if p in df["pathotype"].unique()]
    counts = df["pathotype"].value_counts().reindex(order).fillna(0).astype(int)
    total = len(df)
    pcts = counts / total * 100
    colors = [PATHOTYPE_COLORS[p] for p in order]

    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    ax.bar(range(len(order)), counts.values, color=colors, width=0.6, edgecolor="white")
    for i, (c, p) in enumerate(zip(counts.values, pcts.values)):
        ax.text(i, c + total * 0.012, f"n={c}\n({p:.1f}%)", ha="center", va="bottom", fontsize=9.5)

    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, fontweight="bold", fontsize=11)
    ax.set_ylabel("# genomes")
    ax.set_ylim(0, counts.max() * 1.25)
    # ax.set_title("Pathotype distribution", loc="left", fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    savefig(fig, filename)


# ============================================================================
# TOP-N K/O LOCUS SUMMARY BAR CHARTS (whole-dataset, not split by ST)
# Companion to plot_k/o_locus_diversity_stacked() further down, which show
# locus composition PER ST. These instead answer "which loci dominate the
# dataset overall": a single bar per one of the TOP_N_LOCI most frequent
# locus calls, plus roll-up bars for every other typeable call ("other")
# and untypeable genomes ("untypeable"). Reuses build_locus_palette() so
# colours/definitions of "top", "other", "untypeable" match the stacked
# by-ST composition plots exactly.
# ============================================================================
def plot_locus_top_bar(df, locus_col, title, filename, top_n=TOP_N_LOCI):
    color_map, group_series = build_locus_palette(df[locus_col], top_n=top_n)
    counts = group_series.value_counts().reindex(color_map.keys()).dropna().astype(int)
    total = len(df)
    pcts = counts / total * 100
    colors = [color_map[c] for c in counts.index]

    fig, ax = plt.subplots(figsize=(max(5, 1.3 * len(counts)), 4.5))
    ax.bar(range(len(counts)), counts.values, color=colors, width=0.6, edgecolor="white")
    for i, (c, p) in enumerate(zip(counts.values, pcts.values)):
        ax.text(i, c + total * 0.012, f"n={c}\n({p:.1f}%)", ha="center", va="bottom", fontsize=9.5)

    ax.set_xticks(range(len(counts)))
    ax.set_xticklabels(counts.index, fontweight="bold", fontsize=11)
    ax.set_ylabel("# genomes")
    ax.set_ylim(0, counts.max() * 1.25)
    # ax.set_title(title, loc="left", fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    savefig(fig, filename)


def plot_k_locus_top_bar(df, top_n=TOP_N_LOCI):
    plot_locus_top_bar(df, COL_K_LOCUS, f"Top {top_n} K loci (whole dataset)",
                        "k_locus_top_bar.png", top_n=top_n)


def plot_o_locus_top_bar(df, top_n=TOP_N_LOCI):
    plot_locus_top_bar(df, COL_O_LOCUS, f"Top {top_n} O loci (whole dataset)",
                        "o_locus_top_bar.png", top_n=top_n)


# ============================================================================
# NEW FIGURES -- ciprofloxacin resistance prediction module (v3.2.0+ only)
# Both are no-ops (print a skip message, return) if the input file predates
# the module, so this script still runs end-to-end on v3.1.3 exports.
# ============================================================================
def plot_cipro_prediction_by_st(df, st_order, filename="cipro_prediction_by_ST.png"):
    """Stacked bar of Ciprofloxacin_prediction (wildtype S / nonwildtype R /
    nonwildtype I) per ST lineage -- same layout as plot_score_by_st, so it
    reads consistently alongside the resistance/virulence score panels."""
    if not df.attrs.get("has_cipro_module"):
        print(f"  [skip] {filename} -- no ciprofloxacin module columns in this file")
        return

    n = len(st_order)
    fig, ax = plt.subplots(figsize=(9, 0.34 * n + 1.6))
    cats_present = [c for c in CIPRO_COLORS if (df[COL_CIPRO_PRED] == c).any()]

    for i, st in enumerate(st_order):
        sub = df[df["ST_group"] == st]
        total = len(sub)
        left = 0
        for cat in cats_present:
            frac = (sub[COL_CIPRO_PRED] == cat).sum() / total if total else 0
            if frac > 0:
                ax.barh(i, frac, left=left, color=CIPRO_COLORS[cat], height=0.85)
                left += frac

    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(0, 1)
    ax.invert_yaxis()
    ax.set_yticks(range(n))
    ax.set_yticklabels(st_order, fontweight="bold")
    ax.set_xlabel("Proportion of isolates")
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    # ax.set_title("Ciprofloxacin resistance prediction by ST", loc="left",
                 # fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    handles = [mpatches.Patch(color=CIPRO_COLORS[c], label=c) for c in cats_present]
    ax.legend(handles=handles, title="Prediction", loc="upper left",
              bbox_to_anchor=(1.02, 1.0), fontsize=9, title_fontsize=10, frameon=False)

    fig.tight_layout()
    savefig(fig, filename)


def plot_cipro_mic_distribution(df, filename="cipro_mic_distribution.png"):
    """Boxplot of predicted ciprofloxacin MIC (mg/L, log2 axis -- standard
    for MIC data) split by the wildtype/nonwildtype prediction call, so you
    can see whether the categorical call and the underlying MIC estimate
    agree with each other."""
    if not df.attrs.get("has_cipro_module"):
        print(f"  [skip] {filename} -- no ciprofloxacin module columns in this file")
        return

    sub = df.dropna(subset=["cipro_mic"])
    if sub.empty:
        print(f"  [skip] {filename} -- no parseable MIC values")
        return

    cats_present = [c for c in CIPRO_COLORS if (sub[COL_CIPRO_PRED] == c).any()]
    data = [sub.loc[sub[COL_CIPRO_PRED] == c, "cipro_mic"].values for c in cats_present]

    fig, ax = plt.subplots(figsize=(max(5, 1.4 * len(cats_present)), 4.5))
    bp = ax.boxplot(data, patch_artist=True, widths=0.5)
    for patch, cat in zip(bp["boxes"], cats_present):
        patch.set_facecolor(CIPRO_COLORS[cat])
    ax.set_yscale("log", base=2)
    ax.set_xticks(range(1, len(cats_present) + 1))
    ax.set_xticklabels(cats_present, fontweight="bold")
    ax.set_ylabel("Predicted MIC (mg/L, log2 scale)")
    # ax.set_title("Predicted ciprofloxacin MIC by prediction call", loc="left",
                 # fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    savefig(fig, filename)


# ============================================================================
# FIGURE 3 -- genotype heatmap summary (region / pathotype / K / O / host
# stacked bars + virulence & AMR gene heatmaps), one image, legends laid
# out in clearly separated rows to avoid overlap.
# ============================================================================
def stacked_bar(ax, df, st_order, group_col, color_map, title, show_labels=False):
    n = len(st_order)
    for i, st in enumerate(st_order):
        sub = df[df["ST_group"] == st]
        total = len(sub)
        if total == 0:
            continue
        left = 0
        for cat, color in color_map.items():
            frac = (sub[group_col] == cat).sum() / total
            if frac > 0:
                ax.barh(i, frac, left=left, color=color, height=0.75)
                left += frac
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_xlim(0, 1)
    ax.set_yticks(range(n))
    ax.set_yticklabels(st_order, fontsize=10.5, fontweight="bold") if show_labels else ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)  # removes the small tick-mark dashes
    ax.spines["left"].set_visible(False)
    ax.invert_yaxis()
    ax.set_xticks([])
    # rotated title (like the heatmap's column headers) -- avoids horizontal
    # collisions between adjacent narrow columns that a left-aligned
    # horizontal title would cause
    ax.text(0.5, 1.01, title, rotation=90, ha="left", va="bottom",
             fontsize=11, fontweight="bold", transform=ax.transAxes)
    for spine in ax.spines.values():
        spine.set_visible(False)


def heatmap(ax, df, st_order, col_labels, prefix, cmap, totals_row=None):
    n_rows, n_cols = len(st_order), len(col_labels)
    mat = np.zeros((n_rows, n_cols))
    for i, st in enumerate(st_order):
        sub = df[df["ST_group"] == st]
        total = len(sub)
        for j, label in enumerate(col_labels):
            mat[i, j] = sub[f"{prefix}__{label}"].mean() if total else np.nan

    ax.imshow(mat, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(col_labels, rotation=90, ha="center", fontsize=11, fontweight="bold")
    ax.xaxis.set_ticks_position("top")
    ax.xaxis.set_label_position("top")
    ax.tick_params(axis="x", which="major", length=0, pad=2)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)  # removes the small tick-mark dashes
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#888888")
        spine.set_linewidth(0.5)
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color="#888888", linewidth=0.5)
    ax.tick_params(which="minor", length=0)

    if totals_row is not None:
        for j, label in enumerate(col_labels):
            totals_row.append((label, int(df[f"{prefix}__{label}"].sum())))


def locus_legend(fig, color_map, anchor_xy, title, ncol):
    handles = [mpatches.Patch(color=c, label=l) for l, c in color_map.items()]
    fig.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=anchor_xy,
               ncol=ncol, fontsize=10.5, title_fontsize=12.5, frameon=False,
               columnspacing=1.0, handlelength=1.4, handletextpad=0.5)



def order_sts_by_clonal_group(df, st_order):
    """Reorder st_order (as produced by add_st_groups) so that STs sharing
    the same clonal group (per the metadata-derived "clonal_group" column
    set by assign_clonal_group()) sit on adjacent rows -- e.g. ST23/ST57/
    ST260 all under CG23 -- exactly like the row grouping in the reference
    figure.

    CGs are ordered by their total genome count (descending); within a CG,
    member STs are ordered by their own genome count (descending). Any ST
    with no clonal_group assignment in the data falls into a single shared
    "Unassigned" bucket (mirrors assign_clonal_group()'s fallback) rather
    than getting its own named row.

    The "Other" bucket (STs below MIN_GENOMES_PER_ST, pooled by
    add_st_groups) is DROPPED here entirely -- it never gets its own row in
    the heatmap. Only STs/CGs with >= MIN_GENOMES_PER_ST genomes are shown.

    IMPORTANT -- the (n=, %) shown for each CG is the FULL, unfiltered
    genome count for that clonal group across the WHOLE dataset (read from
    df["clonal_group"], set by assign_clonal_group()), not just the sum of
    the member STs that happen to clear MIN_GENOMES_PER_ST and get their
    own row here. E.g. if CG258 = ST11 + ST258 + ST340, and only ST11/ST258
    are frequent enough to be shown as rows, the bracket still reports
    CG258's TRUE total (ST11 + ST258 + ST340 genomes), matching
    report_clonal_group_summary()'s unfiltered numbers -- requires
    assign_clonal_group(df) to have been run before this.

    Returns
    -------
    new_st_order : list[str]
        st_order, reordered so CG members are contiguous, with "Other" removed.
    cg_spans : list[tuple[str, int, int, int]]
        (cg_label, start_row_index, end_row_index, genome_count) for each
        CG, indices referring to positions in new_st_order, count being the
        CG's TRUE total genome count (unfiltered) -- used to draw the
        grouping brackets + "(n=, %)" annotation alongside the heatmap.
    """
    real_sts = [st for st in st_order if st != "Other"]
    counts = df[COL_ST].value_counts()  # per-ST row counts, just for ordering members within a CG

    # Per-ST clonal group, read straight from the data (each genome already
    # carries its own "clonal_group" from assign_clonal_group()). STs with
    # no clonal_group assignment all share the single "Unassigned" bucket.
    st_to_cg = df.groupby(COL_ST)["clonal_group"].first().to_dict()
    cg_of = {st: st_to_cg.get(st, "Unassigned") for st in real_sts}

    # Full/unfiltered count per CG (or "Unassigned") -- every genome in
    # the WHOLE dataset whose ST maps to this CG, regardless of whether all
    # of that CG's member STs individually clear MIN_GENOMES_PER_ST.
    cg_total = {cg: int((df["clonal_group"] == cg).sum()) for cg in set(cg_of.values())}

    cgs_sorted = sorted(set(cg_of.values()), key=lambda cg: -cg_total[cg])

    new_order, cg_spans = [], []
    for cg in cgs_sorted:
        members = sorted((st for st in real_sts if cg_of[st] == cg),
                          key=lambda st: -counts.get(st, 0))
        start = len(new_order)
        new_order.extend(members)
        cg_spans.append((cg, start, len(new_order) - 1, cg_total[cg]))

    return new_order, cg_spans


def draw_st_and_cg_labels(ax, st_order, cg_spans, n_rows, total_genomes):
    """Draw the ST row labels AND the CG bracket + '(n=, %)' label on one
    dedicated axis, laid out as two non-overlapping columns:

        CG258  (n=83, 27.7%)  ]----  ST11
                               ]----  ST258

    i.e. CG name+count on the far left, then the bracket, then the ST name
    sitting immediately next to the heatmap -- closing the gap that
    appeared when the ST labels were left to matplotlib's automatic
    (and much further-left) y-tick label placement on ax_region.
    Single-ST groups (start==end) get a short tick instead of a tall
    bracket so they don't look like they span multiple rows.
    """
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.5, n_rows - 0.5)
    ax.invert_yaxis()
    ax.axis("off")

    # ST names: right-aligned, flush against the heatmap's left edge
    for i, st in enumerate(st_order):
        ax.text(0.97, i, st, ha="right", va="center", fontsize=10.5, fontweight="bold")

    # CG brackets + "(n=, %)" labels, sitting just to the left of the ST names.
    # ("Other" never reaches this function -- order_sts_by_clonal_group()
    # drops it before the heatmap is drawn -- so every span here is a real
    # CG or the shared "Unassigned" bucket.)
    x_line = 0.80
    tick = 0.10
    for label, start, end, count in cg_spans:
        pct = 100 * count / total_genomes if total_genomes else 0
        text = f"{label}  (n={count}, {pct:.1f}%)"
        y0, y1 = start - 0.38, end + 0.38
        if start == end:
            # single-member group (incl. "Other"): short tick, no vertical bar
            ax.plot([x_line - tick, x_line], [start, start], color="black",
                     linewidth=1.0, clip_on=False)
        else:
            ax.plot([x_line, x_line], [y0, y1], color="black", linewidth=1.0, clip_on=False)
            ax.plot([x_line - tick, x_line], [y0, y0], color="black", linewidth=1.0, clip_on=False)
            ax.plot([x_line - tick, x_line], [y1, y1], color="black", linewidth=1.0, clip_on=False)
        y_mid = (y0 + y1) / 2
        ax.text(x_line - tick - 0.03, y_mid, text, ha="right", va="center",
                fontsize=11, fontweight="bold", clip_on=False)


def plot_genotype_heatmap(df, st_order):
    # Re-order rows so STs belonging to the same clonal group are adjacent,
    # and get the (label, start, end) spans needed to draw grouping brackets
    # alongside the ST labels -- e.g. "CG23" bracketing ST23/ST57/ST260 rows.
    st_order, cg_spans = order_sts_by_clonal_group(df, st_order)
    n_rows = len(st_order)
    # k_color_map, df["K_locus_group"] = build_locus_palette(df[COL_K_LOCUS], top_n=20)
    # o_color_map, df["O_locus_group"] = build_locus_palette(df[COL_O_LOCUS], top_n=20)

    # ---- figure layout budget (inches) ------------------------------
    top_margin_in = 1.55
    heatmap_in = 0.26 * n_rows + 1.1
    legend_gap_in = 0.35
    row1_in = 1.35   # region / virulence colourbar / pathotype / host / AMR colourbar
                     # -- all one row now that the K/O locus panels (and
                     # their row-2 legends) are removed above
    # row2_in = 1.05   # was: K-locus + O-locus legends -- restore this (and
                       # add its height back into legend_block_in below) if
                       # the K/O locus panels come back
    bottom_margin_in = 0.2

    legend_block_in = row1_in
    fig_h = top_margin_in + heatmap_in + legend_gap_in + legend_block_in + bottom_margin_in
    fig = plt.figure(figsize=(20, fig_h))

    y_top = 1 - top_margin_in / fig_h
    y_heatmap_bottom = y_top - heatmap_in / fig_h
    y_row0 = y_heatmap_bottom - legend_gap_in / fig_h           # top of legend row

    # ---- heatmap block: region | pathotype | host | vir | amr
    # (K locus / O locus panels removed -- that diversity is now shown in
    # the ST/CG -> K -> O alluvial diagrams instead. To bring the panels
    # back: swap the GridSpec/ax_* lines below for the commented originals,
    # and un-comment the k_color_map/o_color_map, ax_kloc/ax_oloc,
    # stacked_bar(...), and locus_legend(...) lines further down.)
    cg_margin = 0.19  # left margin reserved for CG brackets + "(n=, %)" labels
    gs = GridSpec(
        2, 5, width_ratios=[1.3, 1.3, 1.1, len(VIR_COLS), len(AMR_COLS)],
        # 2, 7, width_ratios=[1.3, 1.3, 1.3, 1.3, 1.1, len(VIR_COLS), len(AMR_COLS)],  # with K/O locus columns
        height_ratios=[n_rows, 0.5], hspace=0.02, wspace=0.07,
        left=cg_margin, right=0.985, top=y_top, bottom=y_heatmap_bottom,
    )
    ax_region = fig.add_subplot(gs[0, 0])
    ax_path = fig.add_subplot(gs[0, 1])
    # ax_kloc = fig.add_subplot(gs[0, 2])
    # ax_oloc = fig.add_subplot(gs[0, 3])
    ax_host = fig.add_subplot(gs[0, 2])
    ax_vir = fig.add_subplot(gs[0, 3])
    ax_amr = fig.add_subplot(gs[0, 4])

    # CG-bracket axis spans exactly up to the heatmap's left edge (cg_margin).
    # IMPORTANT: its y-range must match ax_region's actual row band -- NOT
    # the full y_top..y_heatmap_bottom span, which also includes the thin
    # 0.5-weighted totals-annotation row reserved below the data rows. Using
    # the full span here was the bug causing labels (esp. "Other", the very
    # last row) to drift visibly below their actual heatmap row.
    region_pos = ax_region.get_position()
    ax_cg = fig.add_axes([0.0, region_pos.y0, cg_margin, region_pos.height])
    draw_st_and_cg_labels(ax_cg, st_order, cg_spans, n_rows, total_genomes=len(df))

    stacked_bar(ax_region, df, st_order, "region", REGION_COLORS, "Geographical region", show_labels=False)
    stacked_bar(ax_path, df, st_order, "pathotype", PATHOTYPE_COLORS, "Pathotype")
    # stacked_bar(ax_kloc, df, st_order, "K_locus_group", k_color_map, "K locus")
    # stacked_bar(ax_oloc, df, st_order, "O_locus_group", o_color_map, "O locus")
    # reads COL_HOST ("host_broad") directly -- guaranteed present by load_data()
    stacked_bar(ax_host, df, st_order, COL_HOST, HOST_COLORS, "Host")

    blue_cmap = LinearSegmentedColormap.from_list("vir", ["#ffffff", "#08306b"])
    red_cmap = LinearSegmentedColormap.from_list("amr", ["#ffffff", "#67000d"])
    vir_totals, amr_totals = [], []
    heatmap(ax_vir, df, st_order, list(VIR_COLS.keys()), "vir", blue_cmap, vir_totals)
    heatmap(ax_amr, df, st_order, list(AMR_COLS.keys()), "amr", red_cmap, amr_totals)

    ax_vir_tot = fig.add_subplot(gs[1, 3])
    ax_amr_tot = fig.add_subplot(gs[1, 4])
    for ax_tot, totals in [(ax_vir_tot, vir_totals), (ax_amr_tot, amr_totals)]:
        ax_tot.axis("off")
        ax_tot.set_xlim(-0.5, len(totals) - 0.5)
        ax_tot.set_ylim(0, 1)
        for j, (label, n) in enumerate(totals):
            ax_tot.text(j, 0.95, str(n), ha="right", va="top", fontsize=11.5,
                        rotation=45, rotation_mode="anchor")

    # ---- legend block (single row) ----
    # region (wrapped into columns) / virulence colourbar (moved up here --
    # there's room beside the region legend now that the K/O locus row-2
    # legends are gone) / pathotype / host / AMR colourbar
    region_handles = [mpatches.Patch(color=c, label=r) for r, c in REGION_COLORS.items()]
    path_handles = [mpatches.Patch(color=c, label=p) for p, c in PATHOTYPE_COLORS.items()]
    host_handles = [mpatches.Patch(color=c, label=h) for h, c in HOST_COLORS.items()]

    fig.legend(handles=region_handles, title="Geographical region", loc="upper left",
               bbox_to_anchor=(0.02, y_row0), ncol=3,
               fontsize=12, title_fontsize=14, frameon=False, columnspacing=1.2)
    fig.legend(handles=path_handles, title="Pathotype", loc="upper left",
               bbox_to_anchor=(0.33, y_row0), ncol=2, fontsize=12, title_fontsize=14, frameon=False)
    fig.legend(handles=host_handles, title="Host", loc="upper left",
               bbox_to_anchor=(0.50, y_row0), ncol=2, fontsize=12, title_fontsize=14, frameon=False)

    cbar_h = 0.016
    caption_y = y_row0 - 0.18 * row1_in / fig_h
    cbar_y0 = y_row0 - 0.55 * row1_in / fig_h

    # virulence colourbar -- sits beside the region legend, in the space
    # freed up by removing the K/O locus row-2 legends
    vir_x0, vir_w = 0.70, 0.14
    cbar_ax_v = fig.add_axes([vir_x0, cbar_y0, vir_w, cbar_h])
    fig.colorbar(plt.cm.ScalarMappable(cmap=blue_cmap), cax=cbar_ax_v, orientation="horizontal")
    fig.text(vir_x0, caption_y, "Virulence-gene prevalence",
              fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # AMR colourbar, top right of the row
    amr_x0, amr_w = 0.87, 0.11
    cbar_ax_r = fig.add_axes([amr_x0, cbar_y0, amr_w, cbar_h])
    fig.colorbar(plt.cm.ScalarMappable(cmap=red_cmap), cax=cbar_ax_r, orientation="horizontal")
    fig.text(amr_x0, caption_y, "AMR-gene prevalence",
              fontsize=10.5, fontweight="bold", ha="left", va="bottom")

    # row 2 (K-locus + O-locus legends) removed along with the K/O locus
    # panels above -- restore both, plus row2_in/y_row1 in the layout
    # section above, if those panels come back:
    # locus_legend(fig, k_color_map, (0.19, y_row1), "K locus (top 20 + other/untypeable)", ncol=9)
    # locus_legend(fig, o_color_map, (0.53, y_row1), "O locus (top 20 + other/untypeable)", ncol=7)

    savefig(fig, "genotype_heatmap_summary.png")



# ============================================================================
# FIGURE 4 -- carbapenemase distribution: country x ST strip plot
# ============================================================================
def plot_carbapenemase_distribution(df, st_order):
    country_order = sorted(df["country"].dropna().unique())

    fig = plt.figure(figsize=(18, 0.30 * len(country_order) + 3))
    gs = GridSpec(
        2, 2, width_ratios=[6, 1.3], height_ratios=[1, 4],
        wspace=0.05, hspace=0.03, left=0.10, right=0.80, top=0.95, bottom=0.10,
    )
    ax_main = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_main)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax_main)

    x_pos = {st: i for i, st in enumerate(st_order)}
    y_pos = {c: i for i, c in enumerate(country_order)}

    rng = np.random.default_rng(0)
    plot_df = df.assign(_z=(df["carbapenemase"] != "none").astype(int)).sort_values("_z")
    for _, row in plot_df.iterrows():
        if row["country"] not in y_pos or row["ST_group"] not in x_pos:
            continue
        x = x_pos[row["ST_group"]] + rng.uniform(-0.35, 0.35)
        y = y_pos[row["country"]] + rng.uniform(-0.35, 0.35)
        ax_main.scatter(x, y, s=10, color=CARB_COLORS[row["carbapenemase"]], alpha=0.85, linewidths=0)

    ax_main.set_xlim(-0.6, len(st_order) - 0.4)
    ax_main.set_ylim(-0.6, len(country_order) - 0.4)
    ax_main.set_xticks(range(len(st_order)))
    ax_main.set_xticklabels(st_order, rotation=45, ha="right", fontweight="bold")
    ax_main.set_yticks(range(len(country_order)))
    ax_main.set_yticklabels(country_order)
    ax_main.set_xlabel("K. pneumoniae ST lineages")
    for x in range(len(st_order) + 1):
        ax_main.axvline(x - 0.5, color="#e5e5e5", lw=0.5, zorder=0)
    for y in range(len(country_order) + 1):
        ax_main.axhline(y - 0.5, color="#e5e5e5", lw=0.5, zorder=0)

    counts_top = (
        df.groupby(["ST_group", "carbapenemase"]).size().unstack(fill_value=0)
        .reindex(index=st_order, columns=CARB_ORDER, fill_value=0)
    )
    bottom = np.zeros(len(st_order))
    for fam in CARB_ORDER:
        ax_top.bar(range(len(st_order)), counts_top[fam], bottom=bottom, color=CARB_COLORS[fam], width=0.7)
        bottom += counts_top[fam].values
    ax_top.set_ylabel("Number of\ngenomes")
    plt.setp(ax_top.get_xticklabels(), visible=False)

    counts_right = (
        df.groupby(["country", "carbapenemase"]).size().unstack(fill_value=0)
        .reindex(index=country_order, columns=CARB_ORDER, fill_value=0)
    )
    left = np.zeros(len(country_order))
    for fam in CARB_ORDER:
        ax_right.barh(range(len(country_order)), counts_right[fam], left=left, color=CARB_COLORS[fam], height=0.7)
        left += counts_right[fam].values
    ax_right.set_xlabel("Number of genomes")
    plt.setp(ax_right.get_yticklabels(), visible=False)

    legend_handles = [mpatches.Patch(color=CARB_COLORS[f], label=f) for f in CARB_ORDER]
    ax_right.legend(handles=legend_handles, title="Carbapenemase", loc="upper left",
                     bbox_to_anchor=(1.05, 1), frameon=False)

    savefig(fig, "carbapenemase_distribution.png")


def plot_locus_composition_by_st(df, st_order, locus_col, title, filename, top_n=20):
    """Stacked bar chart: for each ST, the proportion of genomes carrying
    each of the top_n most common locus types (+ 'other'/'untypeable'),
    coloured distinctly per type -- shows composition, not just a count,
    so you can see WHICH loci dominate each lineage, not just how many."""
    n = len(st_order)
    color_map, group_series = build_locus_palette(df[locus_col], top_n=top_n)
    df = df.copy()
    df["_locus_group"] = group_series

    n_genomes = [len(df[df["ST_group"] == st]) for st in st_order]

    fig, ax = plt.subplots(figsize=(11, 0.30 * n + 1.6))
    for i, st in enumerate(st_order):
        sub = df[df["ST_group"] == st]
        total = len(sub)
        left = 0
        for cat, color in color_map.items():
            frac = (sub["_locus_group"] == cat).sum() / total if total else 0
            if frac > 0:
                ax.barh(i, frac, left=left, color=color, height=0.82)
                left += frac

    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(0, 1)
    ax.invert_yaxis()
    ax.set_yticks(range(n))
    ax.set_yticklabels([f"{st} (n={n_genomes[i]})" for i, st in enumerate(st_order)],
                        fontweight="bold")
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Proportion of isolates", fontweight="bold")
    # ax.set_title(title, loc="left", fontsize=15, fontweight="bold", pad=12)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    handles = [mpatches.Patch(color=c, label=l) for l, c in color_map.items()]
    fig.legend(handles=handles, title=title.split(" ")[0] + " type", loc="upper left",
               bbox_to_anchor=(1.01, 1.0), ncol=2, fontsize=8.5, title_fontsize=10.5,
               frameon=False, columnspacing=1.0, handlelength=1.3)

    fig.tight_layout(rect=[0, 0, 0.85, 1])
    savefig(fig, filename)


def plot_k_locus_diversity_stacked(df, st_order):
    plot_locus_composition_by_st(df, st_order, COL_K_LOCUS,
                                  "K-locus composition by ST lineage",
                                  "k_locus_composition_by_ST.png", top_n=20)


def plot_o_locus_diversity_stacked(df, st_order):
    plot_locus_composition_by_st(df, st_order, COL_O_LOCUS,
                                  "O-locus composition by ST lineage",
                                  "o_locus_composition_by_ST.png", top_n=20)


# ============================================================================
# ESBL gene-family classification (mirrors classify_carbapenemase)
# ============================================================================
ESBL_COLORS = {
    "CTX-M": "#3f9684", "SHV": "#473b78", "TEM": "#ec4899",
    "OXA": "#9cd2ec", "VEB": "#f4c01e", "multiple": "#3a6c9a",
    "other": "#888888", "none": "#c9c9c9",
}
ESBL_ORDER = ["CTX-M", "SHV", "TEM", "OXA", "VEB", "multiple", "other", "none"]
KNOWN_ESBL_FAMILIES = {"CTX": "CTX-M", "SHV": "SHV", "TEM": "TEM", "OXA": "OXA", "VEB": "VEB"}


def classify_esbl(value):
    """Collapse a raw Kleborate Bla_ESBL_acquired string into one of
    CTX-M / SHV / TEM / OXA / VEB / multiple / other / none."""
    if pd.isna(value) or str(value).strip() in ("", "-"):
        return "none"
    genes = [g.strip() for g in re.split(r"[;,]", str(value)) if g.strip() and g.strip() != "-"]
    families = set()
    for g in genes:
        code = re.split(r"[-_ ]", g)[0].upper()
        families.add(KNOWN_ESBL_FAMILIES.get(code, "other"))
    families.discard("")
    if not families:
        return "none"
    if len(families) > 1:
        return "multiple"
    return next(iter(families))


# ============================================================================
# FIGURE -- ESBL gene distribution: country x ST strip plot (same layout
# as plot_carbapenemase_distribution, just for ESBL gene families)
# ============================================================================
def plot_esbl_distribution(df, st_order):
    df = df.copy()
    df["esbl_family"] = df[COL_ESBL].apply(classify_esbl)

    country_order = sorted(df["country"].dropna().unique())

    fig = plt.figure(figsize=(15, 0.30 * len(country_order) + 3))
    gs = GridSpec(
        2, 2, width_ratios=[6, 1.3], height_ratios=[1, 4],
        wspace=0.05, hspace=0.03, left=0.10, right=0.80, top=0.95, bottom=0.10,
    )
    ax_main = fig.add_subplot(gs[1, 0])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_main)
    ax_right = fig.add_subplot(gs[1, 1], sharey=ax_main)

    x_pos = {st: i for i, st in enumerate(st_order)}
    y_pos = {c: i for i, c in enumerate(country_order)}

    rng = np.random.default_rng(0)
    plot_df = df.assign(_z=(df["esbl_family"] != "none").astype(int)).sort_values("_z")
    for _, row in plot_df.iterrows():
        if row["country"] not in y_pos or row["ST_group"] not in x_pos:
            continue
        x = x_pos[row["ST_group"]] + rng.uniform(-0.35, 0.35)
        y = y_pos[row["country"]] + rng.uniform(-0.35, 0.35)
        ax_main.scatter(x, y, s=10, color=ESBL_COLORS[row["esbl_family"]], alpha=0.85, linewidths=0)

    ax_main.set_xlim(-0.6, len(st_order) - 0.4)
    ax_main.set_ylim(-0.6, len(country_order) - 0.4)
    ax_main.set_xticks(range(len(st_order)))
    ax_main.set_xticklabels(st_order, rotation=45, ha="right", fontweight="bold")
    ax_main.set_yticks(range(len(country_order)))
    ax_main.set_yticklabels(country_order)
    ax_main.set_xlabel("K. pneumoniae ST lineages")
    for x in range(len(st_order) + 1):
        ax_main.axvline(x - 0.5, color="#e5e5e5", lw=0.5, zorder=0)
    for y in range(len(country_order) + 1):
        ax_main.axhline(y - 0.5, color="#e5e5e5", lw=0.5, zorder=0)

    counts_top = (
        df.groupby(["ST_group", "esbl_family"]).size().unstack(fill_value=0)
        .reindex(index=st_order, columns=ESBL_ORDER, fill_value=0)
    )
    bottom = np.zeros(len(st_order))
    for fam in ESBL_ORDER:
        ax_top.bar(range(len(st_order)), counts_top[fam], bottom=bottom, color=ESBL_COLORS[fam], width=0.7)
        bottom += counts_top[fam].values
    ax_top.set_ylabel("Number of\ngenomes")
    plt.setp(ax_top.get_xticklabels(), visible=False)

    counts_right = (
        df.groupby(["country", "esbl_family"]).size().unstack(fill_value=0)
        .reindex(index=country_order, columns=ESBL_ORDER, fill_value=0)
    )
    left = np.zeros(len(country_order))
    for fam in ESBL_ORDER:
        ax_right.barh(range(len(country_order)), counts_right[fam], left=left, color=ESBL_COLORS[fam], height=0.7)
        left += counts_right[fam].values
    ax_right.set_xlabel("Number of genomes")
    plt.setp(ax_right.get_yticklabels(), visible=False)

    legend_handles = [mpatches.Patch(color=ESBL_COLORS[f], label=f) for f in ESBL_ORDER]
    ax_right.legend(handles=legend_handles, title="ESBL gene", loc="upper left",
                     bbox_to_anchor=(1.05, 1), frameon=False)

    savefig(fig, "esbl_distribution.png")

# ── Literature-curated Clonal Group (CG) -> category mapping ────────────
# Sources: Wyres & Holt 2019; Lam et al. 2021; Rodrigues et al. 2022 (CG147);
#          Brisse et al. 2023 (CG14/15); Navon-Venezia et al. 2017 (CG258);
#          Thorpe et al. 2022 (CG307); Munoz-Price 2013 (CG101)
# These lists classify a CG NAME as MDR-associated or hypervirulence-
# associated. CG membership itself comes from the metadata's
# clonal_group_number column (see assign_clonal_group() below), not from
# these lists.
MDR_CGS = ["CG258", "CG147", "CG15", "CG14", "CG101", "CG307", "CG17", "CG45",
           "CG13", "CG16", "CG152", "CG231", "CG278", "CG383", "CG395"]
HV_CGS = ["CG23", "CG86", "CG65", "CG29", "CG380", "CG57", "CG66", "CG373"]


def format_cg(x):
    """Format a raw clonal_group value.

    The metadata's clonal_group column now already comes pre-labeled
    (curated CG membership, e.g. "CG258") rather than as a bare number,
    and singletons that aren't part of any named CG are left as their
    own ST label (e.g. "ST39") instead of being folded into a CG. This
    function normalizes whatever comes through without corrupting either
    case:
      - a genuinely missing value                        -> "Unassigned"
      - already "CG"-prefixed, e.g. "CG258"               -> "CG258"
        (left as-is rather than double-prefixed)
      - already "ST"-prefixed singleton, e.g. "ST39"      -> "ST39"
        (left as-is -- must NOT get a "CG" prefix stuck on it)
      - a bare number/numeric string, e.g. 258 or "258.0" -> "CG258"
        (covers older-style metadata that still gives a raw CG number;
        any numeric column with >=1 NaN gets upcast to float64 by
        pandas, hence the int(float(...)) round-trip)
      - any other non-numeric, unprefixed label           -> left as-is
    """
    if pd.isna(x) or str(x).strip() == "":
        return "Unassigned"
    s = str(x).strip()
    if s.upper().startswith("CG"):
        return "CG" + s[2:].strip()
    if s.upper().startswith("ST"):
        return s.upper()
    try:
        # covers ints, floats (258.0 -> 258), and numeric strings ("258.0")
        return f"CG{int(float(s))}"
    except ValueError:
        # non-numeric, non-"CG"/"ST"-prefixed label -- keep as given
        return s


def assign_clonal_group(df):
    """Build the clonal_group column directly from the metadata's
    clonal_group_number column (already computed upstream from the clean
    2208-genome NCBI clonal-group reference, merged into metadata by
    assembly accession) -- "CG" + clonal_group_number, e.g. 258 -> "CG258".
    Genomes with no clonal_group_number (not present in that reference
    set) are classified as "Unassigned".

    Also assigns a high-level cg_category ('MDR clonal groups' /
    'Hypervirulent clonal groups' / 'Other') and is_MDR_ST / is_HV_ST
    boolean flags, based on whether a genome's clonal_group is a member
    of MDR_CGS / HV_CGS.
    """
    df = df.copy()

    if COL_CG_NUMBER not in df.columns:
        print(f"Warning: '{COL_CG_NUMBER}' column not found in metadata -- "
              f"every genome will be classified as clonal_group='Unassigned'.")
        df["clonal_group"] = "Unassigned"
    else:
        df["clonal_group"] = df[COL_CG_NUMBER].apply(format_cg)

    df["cg_category"] = df["clonal_group"].map(
        lambda cg: "MDR clonal groups" if cg in MDR_CGS
        else "Hypervirulent clonal groups" if cg in HV_CGS
        else "Other"
    )
    df["is_MDR_ST"] = df["clonal_group"].isin(MDR_CGS)
    df["is_HV_ST"] = df["clonal_group"].isin(HV_CGS)
    return df


def report_clonal_group_summary(df):
    """Print + save a full accounting of every clonal group in the dataset,
    and the overall MDR / hypervirulent prevalence -- independent of the
    MIN_GENOMES_PER_ST row-thinning used later for the heatmap figure.

    Why this is separate from the heatmap: plot_genotype_heatmap() groups
    rare STs into one "Other" ROW purely so the figure stays readable --
    that thinning has nothing to do with whether a genome's ST is a known
    MDR/HV clonal-group member. This function reads the clonal_group /
    cg_category / is_MDR_ST / is_HV_ST columns added by assign_clonal_group()
    directly, so every genuine literature-defined CG is counted in full,
    and every ST with no defined CG is counted under the single
    "Unassigned" bucket, regardless of its own frequency.

    Returns the summary DataFrame (also written to
    <OUTPUT_DIR>/clonal_group_summary.tsv), so other code -- e.g.
    plot_cg_genome_counts_bar() -- can reuse it without recomputing.
    """
    total = len(df)

    cg_counts = df["clonal_group"].value_counts()
    summary = pd.DataFrame({
        "clonal_group": cg_counts.index,
        "n_genomes": cg_counts.values,
    })
    summary["pct_of_total"] = (summary["n_genomes"] / total * 100).round(2)
    summary["category"] = summary["clonal_group"].map(
        lambda cg: "MDR clonal group" if cg in MDR_CGS
        else "Hypervirulent clonal group" if cg in HV_CGS
        else "Other/unassigned"
    )
    summary = summary.sort_values(["category", "n_genomes"], ascending=[True, False]).reset_index(drop=True)

    print(f"\n=== Clonal group summary -- ALL {len(summary)} groups, total N={total} (unfiltered by MIN_GENOMES_PER_ST) ===")
    print(summary.to_string(index=False))

    cat_counts = df["cg_category"].value_counts()
    print("\n=== MDR / Hypervirulent clonal-group prevalence (whole dataset) ===")
    for cat in ["MDR clonal groups", "Hypervirulent clonal groups", "Other"]:
        n = int(cat_counts.get(cat, 0))
        print(f"  {cat:30s}: n={n:5d}  ({100 * n / total:5.1f}%)")

    mdr_n, hv_n = int(df["is_MDR_ST"].sum()), int(df["is_HV_ST"].sum())
    print(f"\n  is_MDR_ST (direct ST membership, any genome): n={mdr_n:5d}  ({100 * mdr_n / total:5.1f}%)")
    print(f"  is_HV_ST  (direct ST membership, any genome): n={hv_n:5d}  ({100 * hv_n / total:5.1f}%)")

    path = os.path.join(OUTPUT_DIR, "clonal_group_summary.tsv")
    summary.to_csv(path, sep="\t", index=False)
    print(f"\nSaved: {path}")
    return summary


# ============================================================================
# MANUSCRIPT SUMMARY STATS -- overall acquired-AMR prevalence + per-locus
# virulence/AMR determinant n (%), for reporting in text/tables.
# ============================================================================
ACQUIRED_AMR_LABELS = [
    label for label, col in AMR_COLS.items() if col.endswith("_acquired")
]  # excludes intrinsic/mutation columns: Bla_chr, SHV/Omp/Col/Flq_mutations


def summarize_loci(df, col_dict, labels=None):
    """n / % of genomes with each {label: column} detected, sorted by n."""
    total = len(df)
    labels = labels if labels is not None else list(col_dict.keys())
    rows = []
    for label in labels:
        col = col_dict[label]
        n = int(detected(df[col]).sum())
        pct = 100 * n / total if total else 0.0
        rows.append({"determinant": label, "column": col, "n": n,
                     "pct_of_genomes": round(pct, 1)})
    out = pd.DataFrame(rows).sort_values("n", ascending=False).reset_index(drop=True)
    return out, total


def summarize_any_acquired_amr(df):
    """n / % of genomes with >=1 acquired AMR determinant detected."""
    total = len(df)
    cols = [AMR_COLS[label] for label in ACQUIRED_AMR_LABELS]
    any_detected = pd.concat([detected(df[c]) for c in cols], axis=1).any(axis=1)
    n = int(any_detected.sum())
    pct = 100 * n / total if total else 0.0
    return n, pct, total


def report_amr_virulence_summary(df):
    """Print + save n (%) tables for virulence loci and acquired AMR
    determinants, plus the overall 'any acquired AMR determinant' stat
    (the '90.5%'-style headline number for the manuscript).

    Returns (vir_summary, amr_summary, mut_summary, n_any, pct_any, total)
    so callers can reuse the tables without recomputing.
    """
    n_any, pct_any, total = summarize_any_acquired_amr(df)
    print("=" * 70)
    print("OVERALL ACQUIRED AMR DETERMINANT PREVALENCE")
    print("=" * 70)
    print(f"Genomes with >=1 acquired AMR determinant detected: "
          f"n={n_any}/{total} ({pct_any:.1f}%)\n")

    vir_summary, _ = summarize_loci(df, VIR_COLS)
    print("=" * 70)
    print("VIRULENCE LOCI -- n (%) of genomes with each locus detected")
    print("=" * 70)
    for _, row in vir_summary.iterrows():
        print(f"  {row['determinant']:12s} ({row['column']:20s}): "
              f"n={row['n']:5d}  ({row['pct_of_genomes']:.1f}%)")
    print()

    amr_summary, _ = summarize_loci(df, AMR_COLS, labels=ACQUIRED_AMR_LABELS)
    print("=" * 70)
    print("ACQUIRED AMR DETERMINANTS -- n (%) of genomes with each detected")
    print("=" * 70)
    for _, row in amr_summary.iterrows():
        print(f"  {row['determinant']:12s} ({row['column']:26s}): "
              f"n={row['n']:5d}  ({row['pct_of_genomes']:.1f}%)")
    print()

    mutation_labels = [l for l in AMR_COLS if l not in ACQUIRED_AMR_LABELS]
    mut_summary, _ = summarize_loci(df, AMR_COLS, labels=mutation_labels)
    print("=" * 70)
    print("INTRINSIC / MUTATION-BASED DETERMINANTS (reported separately -- "
          "not counted in the 'acquired AMR' headline stat)")
    print("=" * 70)
    for _, row in mut_summary.iterrows():
        print(f"  {row['determinant']:12s} ({row['column']:20s}): "
              f"n={row['n']:5d}  ({row['pct_of_genomes']:.1f}%)")
    print()

    vir_summary.to_csv(os.path.join(OUTPUT_DIR, "virulence_locus_summary.tsv"), sep="\t", index=False)
    amr_summary.to_csv(os.path.join(OUTPUT_DIR, "acquired_amr_determinant_summary.tsv"), sep="\t", index=False)
    mut_summary.to_csv(os.path.join(OUTPUT_DIR, "intrinsic_mutation_determinant_summary.tsv"), sep="\t", index=False)
    pd.DataFrame([{"n_with_any_acquired_amr": n_any, "total_genomes": total,
                   "pct": round(pct_any, 1)}]).to_csv(
        os.path.join(OUTPUT_DIR, "overall_acquired_amr_prevalence.tsv"), sep="\t", index=False)

    return vir_summary, amr_summary, mut_summary, n_any, pct_any, total


# ============================================================================
# K/O LOCUS CONFIDENCE CALL SUMMARY -- n (%) of genomes falling into each
# Kleborate confidence category for the K-locus / O-locus typing call
# (e.g. "Typeable" vs "Untypeable", or the finer "Very high"/"High"/
# "Good"/"Low"/"None" scale on some Kleborate versions). Complements
# report_amr_virulence_summary(): that reports gene/mutation detection,
# this reports typing CALL QUALITY, i.e. how many genomes got a confident
# K/O locus assignment at all.
# ============================================================================
def summarize_locus_confidence(df, conf_col, label):
    """n / % of genomes in each confidence category of `conf_col`
    (K_locus_confidence or O_locus_confidence). Missing/blank/'-' values
    are grouped under 'Untypeable' so every genome is accounted for."""
    if conf_col not in df.columns:
        print(f"  [skip] {label} confidence summary -- '{conf_col}' column not found")
        return pd.DataFrame(columns=["confidence", "n", "pct_of_genomes"])

    total = len(df)
    s = df[conf_col].astype(str).str.strip()
    s = s.replace({"": "Untypeable", "-": "Untypeable", "nan": "Untypeable"})
    counts = s.value_counts()

    out = pd.DataFrame({
        "confidence": counts.index,
        "n": counts.values,
    })
    out["pct_of_genomes"] = (out["n"] / total * 100).round(1)
    out = out.sort_values("n", ascending=False).reset_index(drop=True)
    return out


def report_locus_confidence_summary(df):
    """Print + save n (%) tables for K-locus and O-locus typing confidence
    (Typeable/Untypeable or the finer Kleborate confidence scale), plus a
    quick 'any confident call' headline stat for each -- i.e. what
    fraction of genomes got a usable K/O locus typing result at all,
    independent of which specific locus was called."""
    k_conf = summarize_locus_confidence(df, COL_K_CONF, "K locus")
    o_conf = summarize_locus_confidence(df, COL_O_CONF, "O locus")
    total = len(df)

    print("=" * 70)
    print("K-LOCUS TYPING CONFIDENCE -- n (%) of genomes per confidence call")
    print("=" * 70)
    for _, row in k_conf.iterrows():
        print(f"  {row['confidence']:20s}: n={int(row['n']):5d}  ({row['pct_of_genomes']:.1f}%)")
    if not k_conf.empty:
        n_untypeable = int(k_conf.loc[k_conf["confidence"] == "Untypeable", "n"].sum())
        n_typeable = total - n_untypeable
        print(f"\n  Any confident K-locus call (not 'Untypeable'): "
              f"n={n_typeable}/{total} ({100 * n_typeable / total:.1f}%)")
    print()

    print("=" * 70)
    print("O-LOCUS TYPING CONFIDENCE -- n (%) of genomes per confidence call")
    print("=" * 70)
    for _, row in o_conf.iterrows():
        print(f"  {row['confidence']:20s}: n={int(row['n']):5d}  ({row['pct_of_genomes']:.1f}%)")
    if not o_conf.empty:
        n_untypeable = int(o_conf.loc[o_conf["confidence"] == "Untypeable", "n"].sum())
        n_typeable = total - n_untypeable
        print(f"\n  Any confident O-locus call (not 'Untypeable'): "
              f"n={n_typeable}/{total} ({100 * n_typeable / total:.1f}%)")
    print()

    if not k_conf.empty:
        k_conf.to_csv(os.path.join(OUTPUT_DIR, "k_locus_confidence_summary.tsv"), sep="\t", index=False)
    if not o_conf.empty:
        o_conf.to_csv(os.path.join(OUTPUT_DIR, "o_locus_confidence_summary.tsv"), sep="\t", index=False)

    return k_conf, o_conf


# ============================================================================
# PANEL B -- "# genomes per clonal group" bar chart, grouped into Hvir /
# Unassigned / MDR category blocks (mirrors the reference figure's panel b).
# Uses the FULL, unfiltered clonal-group counts from report_clonal_group_
# summary() above -- every literature-defined CG gets its own bar no matter
# how small, since this is meant to show what the heatmap's MIN_GENOMES_
# PER_ST thinning hides, not repeat it.
# ============================================================================
CG_CATEGORY_COLORS = {
    "Hypervirulent clonal group": "#2C6FBB",   # blue
    "Other/unassigned": "#8c8c8c",             # grey
    "MDR clonal group": "#c0392b",             # red
}
CG_CATEGORY_ORDER = ["Hypervirulent clonal group", "Other/unassigned", "MDR clonal group"]
CG_CATEGORY_LABELS = {
    "Hypervirulent clonal group": "hvKp clones",
    "Other/unassigned": "Unassigned",
    "MDR clonal group": "MDR clones",
}


def expand_unassigned_by_st(df, min_n=None):
    """Break the single 'Unassigned' clonal-group bucket (every genome with
    no clonal_group_number in the metadata) down into its constituent STs, so the
    CG bar chart can show e.g. 'ST39' as its own bar instead of hiding it
    inside one lumped 'Unassigned' total.

    Any ST with >= min_n genomes (defaults to MIN_GENOMES_PER_ST, same
    threshold used everywhere else in this script) gets its own row, labeled
    'ST<n>'. Every rarer ST is summed into a single 'Other (rare STs)' row,
    so the chart doesn't sprout dozens of singleton bars.

    Returns a DataFrame with the same columns as report_clonal_group_summary()
    (clonal_group, n_genomes, pct_of_total, category), all rows tagged
    category="Other/unassigned" -- i.e. they replace the one "Unassigned"
    row and sit in the same bracket/block on the chart.
    """
    if min_n is None:
        min_n = MIN_GENOMES_PER_ST
    total = len(df)
    unassigned = df.loc[df["clonal_group"] == "Unassigned", COL_ST]
    st_counts = unassigned.value_counts()

    big_sts = st_counts[st_counts >= min_n]
    rare_n = int(st_counts[st_counts < min_n].sum())

    rows = [{"clonal_group": f"ST{st}", "n_genomes": int(n)} for st, n in big_sts.items()]
    if rare_n > 0:
        rows.append({"clonal_group": "Other (rare STs)", "n_genomes": rare_n})

    out = pd.DataFrame(rows, columns=["clonal_group", "n_genomes"])
    out["pct_of_total"] = (out["n_genomes"] / total * 100).round(2)
    out["category"] = "Other/unassigned"
    return out.sort_values("n_genomes", ascending=False).reset_index(drop=True)


def plot_cg_genome_counts_bar(df, summary=None, break_low=None, break_high=None,
                               expand_unassigned=True, unassigned_min_n=None,
                               filename="cg_genome_counts_bar.png"):
    """Bar chart of genome count per clonal group, grouped into Hvir /
    Unassigned / MDR blocks with a category bracket+label above each block
    (panel b in the reference figure). All literature-defined CGs are
    shown, regardless of size -- this deliberately bypasses the heatmap's
    MIN_GENOMES_PER_ST row-thinning so small clonal groups are still
    visible here.

    expand_unassigned : if True (default), the single lumped "Unassigned"
        total is replaced by its constituent STs -- any ST with
        >= unassigned_min_n genomes (defaults to MIN_GENOMES_PER_ST) gets
        its own bar (e.g. "ST39"), and every rarer ST is summed into one
        "Other (rare STs)" bar. Set False to restore the old single-bar
        "Unassigned" behaviour.

    If the largest bar would dwarf the rest, the y-axis is automatically
    broken into two stacked panels (with diagonal "cut" marks, like the
    reference figure's dashed-line break) -- pass break_low/break_high
    yourself to control exactly where the break sits, otherwise it's
    picked automatically from the data.
    """
    if summary is None:
        summary = report_clonal_group_summary(df)

    plot_df = summary.copy()
    if expand_unassigned:
        expanded = expand_unassigned_by_st(df, min_n=unassigned_min_n)
        plot_df = pd.concat(
            [plot_df[plot_df["clonal_group"] != "Unassigned"], expanded],
            ignore_index=True,
        )
    plot_df["category"] = pd.Categorical(plot_df["category"], categories=CG_CATEGORY_ORDER, ordered=True)
    plot_df = plot_df.sort_values(["category", "n_genomes"], ascending=[True, False]).reset_index(drop=True)

    labels = plot_df["clonal_group"].tolist()
    values = plot_df["n_genomes"].tolist()
    colors = [CG_CATEGORY_COLORS[c] for c in plot_df["category"]]
    n = len(labels)

    # auto-pick a break range if the tallest bar is much bigger than the
    # rest of the distribution (otherwise every other bar gets squashed flat)
    sorted_vals = sorted(values)
    second_max = sorted_vals[-2] if len(sorted_vals) > 1 else 0
    needs_break = max(values) > max(20, second_max * 1.6)
    if needs_break and break_low is None:
        break_low = second_max * 1.15
    if needs_break and break_high is None:
        break_high = max(values) * 0.88

    if needs_break:
        fig, (ax_top, ax_bot) = plt.subplots(
            2, 1, sharex=True, figsize=(0.45 * n + 2.5, 6.5),
            gridspec_kw={"height_ratios": [1, 3], "hspace": 0.08},
        )
        for ax in (ax_top, ax_bot):
            ax.bar(range(n), values, color=colors, width=0.7)
        ax_bot.set_ylim(0, break_low)
        ax_top.set_ylim(break_high, max(values) * 1.08)
        ax_top.spines["bottom"].set_visible(False)
        ax_bot.spines["top"].set_visible(False)
        ax_top.tick_params(axis="x", which="both", bottom=False, top=False)
        # diagonal break marks at the cut, drawn in axes-fraction coords
        d = 0.012
        kwargs = dict(transform=ax_top.transAxes, color="black", clip_on=False, linewidth=1)
        ax_top.plot((-d, +d), (-d, +d), **kwargs)
        ax_top.plot((1 - d, 1 + d), (-d, +d), **kwargs)
        kwargs.update(transform=ax_bot.transAxes)
        ax_bot.plot((-d, +d), (1 - d, 1 + d), **kwargs)
        ax_bot.plot((1 - d, 1 + d), (1 - d, 1 + d), **kwargs)
        main_ax, label_ax = ax_bot, ax_top
    else:
        fig, ax_bot = plt.subplots(figsize=(0.45 * n + 2.5, 5.5))
        ax_bot.bar(range(n), values, color=colors, width=0.7)
        ax_bot.set_ylim(0, max(values) * 1.15)
        main_ax, label_ax = ax_bot, ax_bot

    main_ax.set_xlim(-0.6, n - 0.4)
    main_ax.set_xticks(range(n))
    main_ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=9)
    main_ax.set_ylabel("# genomes", fontweight="bold")
    for ax in {main_ax, label_ax}:
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)

    # category brackets + labels along the top of the figure
    y_line = label_ax.get_ylim()[1] * 1.05
    for cat in CG_CATEGORY_ORDER:
        idx = [i for i, c in enumerate(plot_df["category"]) if c == cat]
        if not idx:
            continue
        x0, x1 = min(idx) - 0.35, max(idx) + 0.35
        label_ax.plot([x0, x1], [y_line, y_line], color="black", linewidth=1.2, clip_on=False)
        label_ax.text((x0 + x1) / 2, y_line * 1.04, CG_CATEGORY_LABELS[cat],
                       ha="center", va="bottom", fontsize=12, fontweight="bold", clip_on=False)

    # subplots_adjust instead of tight_layout: the diagonal break-mark lines
    # above (drawn with transform=ax.transAxes, clip_on=False) confuse
    # tight_layout's bbox auto-measurement and trigger a harmless
    # "Axes not compatible with tight_layout" warning. subplots_adjust sets
    # margins directly instead of trying to auto-measure every artist, so
    # it avoids the warning while giving the same layout.
    fig.subplots_adjust(left=0.12, right=0.97, bottom=0.28, top=0.90)
    savefig(fig, filename)


PATHOTYPE_CG_COLORS = {
    "hvKp": "#c0392b", "Convergent": "#8e44ad",
    "MDR": "#2980b9", "Unassigned": "#a6a6a6",
}
PATHOTYPE_CG_ORDER = ["hvKp", "Convergent", "MDR", "Unassigned"]

def plot_pathotype_by_clonal_group(df, min_group_n=10):
    """Stacked bar chart of pathotype composition per clonal group,
    grouped under MDR / Hypervirulent / Other category brackets --
    requires assign_clonal_group(df) to have been run first so that
    df has a 'clonal_group' column."""
    counts = df["clonal_group"].value_counts()

    def ordered(cgs):
        present = [cg for cg in cgs if cg in counts.index]
        return sorted(present, key=lambda cg: -counts[cg])

    mdr_order = ordered(MDR_CGS)
    hv_order = ordered(HV_CGS)
    other_groups = [cg for cg in counts.index if cg not in MDR_CGS and cg not in HV_CGS
                    and cg != "Unassigned" and counts[cg] >= min_group_n]
    other_order = sorted(other_groups, key=lambda cg: -counts[cg])
    if "Unassigned" in counts.index:
        other_order = other_order + ["Unassigned"]

    cg_order = mdr_order + hv_order + other_order
    n = len(cg_order)

    prop = (
        df[df["clonal_group"].isin(cg_order)]
        .groupby(["clonal_group", "pathotype"]).size().unstack(fill_value=0)
        .reindex(index=cg_order, columns=PATHOTYPE_CG_ORDER, fill_value=0)
    )
    prop_pct = prop.div(prop.sum(axis=1), axis=0) * 100

    fig, ax = plt.subplots(figsize=(0.45 * n + 3, 9))
    bottom = np.zeros(n)
    for cat in PATHOTYPE_CG_ORDER:
        vals = prop_pct[cat].values
        ax.bar(range(n), vals, bottom=bottom, color=PATHOTYPE_CG_COLORS[cat],
               width=0.72, label=cat)
        for i, v in enumerate(vals):
            if v >= 6:
                ax.text(i, bottom[i] + v / 2, f"{v:.1f}%", ha="center", va="center",
                        fontsize=8, color="white", fontweight="bold")
        bottom += vals

    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(0, 112)
    ax.set_xticks(range(n))
    ax.set_xticklabels(cg_order, rotation=45, ha="right", fontweight="bold")
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_ylabel("Proportion (%)", fontweight="bold", fontsize=12)
    ax.set_xlabel("Clonal group", fontweight="bold", fontsize=12)
    # ax.set_title("Pathotype Distribution across Clonal Groups", loc="left",
                 # fontsize=16, fontweight="bold", pad=40)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="x", length=0)

    # ---- category brackets above the bars ------------------------------
    def bracket(x0, x1, label, color):
        if x0 is None:
            return
        y_line, y_tick = 104, 2
        ax.plot([x0, x0, x1, x1], [y_line - y_tick, y_line, y_line, y_line - y_tick],
                color=color, linewidth=1.2, clip_on=False)
        ax.text((x0 + x1) / 2, y_line + 2, label, ha="center", va="bottom",
                fontsize=11, fontweight="bold", color=color, clip_on=False)

    if mdr_order:
        bracket(-0.4, len(mdr_order) - 0.6, "MDR clonal groups", "#2980b9")
    if hv_order:
        x0 = len(mdr_order) - 0.4
        bracket(x0, x0 + len(hv_order) - 0.2, "Hypervirulent clonal groups", "#c0392b")
    if other_order:
        x0 = len(mdr_order) + len(hv_order) - 0.4
        bracket(x0, x0 + len(other_order) - 0.2, "Other", "#888888")

    handles = [mpatches.Patch(color=c, label=l) for l, c in PATHOTYPE_CG_COLORS.items()]
    ax.legend(handles=handles, title="Pathotype", loc="upper left",
              bbox_to_anchor=(1.01, 1.0), fontsize=10, title_fontsize=11.5, frameon=False)

    fig.tight_layout(rect=[0, 0, 0.88, 0.95])
    savefig(fig, "pathotype_by_clonal_group.png")


# ============================================================================
# ST DISTRIBUTION -- "top N sequence types" waffle (pie-grid) + bar chart
#
# NOTE: this uses the RAW ST column (COL_ST), not the ST_group column built
# by add_st_groups()/MIN_GENOMES_PER_ST -- those two groupings answer
# different questions and are kept independent:
#   ST_group  -> "any ST with < MIN_GENOMES_PER_ST genomes is Other"
#                (used for the lineage-axis figures elsewhere in this script,
#                where every kept ST gets its own row/column)
#   this code -> "the TOP_N_STS most common STs, full stop, everything else
#                is Other" (used only for this summary figure, mirroring the
#                uploaded reference figure's "Top 20 sequence types" panel)
# ============================================================================
def compute_top_st_distribution(df, top_n=TOP_N_STS, st_col=COL_ST):
    """Return (labels, values, pcts, total) for the top_n most frequent STs
    plus an 'Other' bucket for everything else, sorted by descending count
    (so 'Other' lands wherever its own size puts it -- first, if it happens
    to be the single biggest bucket, exactly as in the reference figure)."""
    total = len(df)
    counts = df[st_col].value_counts()
    top = counts.head(top_n)
    other_count = int(total - top.sum())

    labels = list(top.index)
    values = [int(v) for v in top.values]
    if other_count > 0:
        labels.append("Other")
        values.append(other_count)

    order = np.argsort(values)[::-1]
    labels = [labels[i] for i in order]
    values = [values[i] for i in order]
    pcts = [v / total * 100 for v in values]
    return labels, values, pcts, total


def get_st_palette(labels):
    """Deterministic colour per ST label: 'Other' is always the same grey
    used elsewhere in this script (RES_COLORS/VIR_SCORE_COLORS '0' category);
    every other label is drawn from tab20/tab20b in the order given, the
    same two-colormap-stacking trick used by build_locus_palette() above."""
    cmap1, cmap2 = plt.get_cmap("tab20"), plt.get_cmap("tab20b")
    color_map, i = {}, 0
    for lab in labels:
        if lab == "Other":
            color_map[lab] = "#a6a6a6"
            continue
        cmap, idx = (cmap1, i) if i < 20 else (cmap2, i - 20)
        color_map[lab] = cmap(idx % cmap.N)
        i += 1
    return color_map


def plot_st_distribution_waffle(df, top_n=TOP_N_STS,
                                 filename="ST_distribution_waffle.png",
                                 grid_dim=10):
    """100-cell pie-grid ('waffle') chart: each of the grid_dim x grid_dim
    cells = 1% of the total. Categories are laid out in reading order (row
    by row, left to right) along that continuous 0-100% ribbon, so most
    cells render as a single full-colour circle, and the 1-2 cells that
    happen to straddle a category boundary render as a split pie -- exactly
    the look of the uploaded reference figure."""
    labels, values, pcts, total = compute_top_st_distribution(df, top_n)
    colors = get_st_palette(labels)
    n_cells = grid_dim * grid_dim
    assert n_cells == 100, "waffle math below assumes a 10x10 (100-cell) grid"

    boundaries = np.cumsum([0.0] + pcts)  # length len(labels)+1, runs 0 -> ~100

    fig, ax = plt.subplots(figsize=(7, 7.5))
    r = 0.42
    for cell in range(n_cells):
        row, col = divmod(cell, grid_dim)
        cx, cy = col, grid_dim - 1 - row  # row 0 at the top
        lo_cell, hi_cell = cell, cell + 1

        start_angle = 180  # matches the decorative radial line drawn below
        for lab, lo, hi in zip(labels, boundaries[:-1], boundaries[1:]):
            ov_lo, ov_hi = max(lo, lo_cell), min(hi, hi_cell)
            if ov_hi <= ov_lo:
                continue
            frac = ov_hi - ov_lo  # fraction of this 1%-wide cell, in [0,1]
            sweep = frac * 360
            ax.add_patch(mpatches.Wedge((cx, cy), r, start_angle - sweep,
                                         start_angle, facecolor=colors[lab],
                                         edgecolor="white", linewidth=0.6))
            start_angle -= sweep
        # decorative radial reference line (3-9 o'clock), as in the reference fig
        ax.plot([cx - r * 0.92, cx], [cy, cy], color="white", linewidth=1.0, zorder=5)

    ax.set_xlim(-0.7, grid_dim - 0.3)
    ax.set_ylim(-0.7, grid_dim - 0.3)
    ax.set_aspect("equal")
    ax.axis("off")
    # ax.set_title(f"Top {top_n} sequence types", fontsize=15, fontweight="bold")

    handles = [mpatches.Patch(color=colors[l], label=f"{p:.2f}% {l}")
               for l, p in zip(labels, pcts)]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.05, 0.5),
              fontsize=9.5, frameon=False, ncol=1, handlelength=1.2)

    fig.tight_layout()
    savefig(fig, filename)


def plot_st_distribution_barchart(df, top_n=TOP_N_STS,
                                   filename="ST_distribution_barchart.png"):
    """Same top-N-STs-plus-Other breakdown as the waffle above, as a simple
    horizontal bar chart -- easier to read exact values off of than the
    waffle, useful for deciding which version to use in the final figure."""
    labels, values, pcts, total = compute_top_st_distribution(df, top_n)
    colors_map = get_st_palette(labels)
    colors = [colors_map[l] for l in labels]

    fig, ax = plt.subplots(figsize=(8, 0.35 * len(labels) + 1.5))
    y = np.arange(len(labels))
    ax.barh(y, pcts, color=colors, height=0.75)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, max(pcts) * 1.18)
    ax.set_xlabel("Percentage of isolates (%)")
    # ax.set_title(f"Top {top_n} sequence types", loc="left", fontsize=14, fontweight="bold")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="y", length=0)
    for yi, v, p in zip(y, values, pcts):
        ax.text(p + max(pcts) * 0.015, yi, f"{p:.2f}% (n={v})", va="center", fontsize=9)

    fig.tight_layout()
    savefig(fig, filename)


# ============================================================================
# SAVE METADATA -- slim table for downstream AMR/virulence temporal
# dynamics analysis (NOT the full Kleborate+metadata merge -- everything
# below is either an identifier/timestamp, the new pathotype/CG calls,
# or a genotype summary field; all the plotting-only intermediate columns
# (ST_group, res_label, vir_label, carbapenemase, region, K_locus_group,
# O_locus_group, vir__*, amr__*) are dropped here)
# ============================================================================
KEEP_COLUMNS_FOR_ANALYSIS = [
    "assembly",
    "collected_by",
    "lat_lon",
    "collection_year",
    "country",
    "region",
    "ST", "gapA","infB","mdh","pgi","phoE","rpoB","tonB",
    "pathotype",
    "clonal_group",
    "cg_category",
    "is_MDR_ST",
    "is_HV_ST",
    'host_clean', 'host_broad', 'isolation_source_clean',
    'host_disease_clean', 'Neonatal_sepsis_grouped', 'Sepsis_grouped',
    "virulence_score",
    "Yersiniabactin",
    "Colibactin",
    "Aerobactin",
    "Salmochelin",
    "RmpADC",
    "rmpA2",
    "YbST",
    "CbST",
    "AbST",
    "SmST",
    "RmST",
    "resistance_score",
    "num_resistance_genes",
    "num_resistance_classes",
    "AGly_acquired",
    "Col_acquired",
    "Fcyn_acquired",
    "Flq_acquired",
    "Gly_acquired",
    "MLS_acquired",
    "Phe_acquired",
    "Rif_acquired",
    "Sul_acquired",
    "Tet_acquired",
    "Tgc_acquired",
    "Tmt_acquired",
    "Bla_acquired",
    "Bla_inhR_acquired",
    "Bla_ESBL_acquired",
    "Bla_ESBL_inhR_acquired",
    "Bla_Carb_acquired",
    "Bla_chr",
    "SHV_mutations",
    "Omp_mutations",
    "Col_mutations",
    "Flq_mutations",
    "K_locus",
    "K_type",
    "O_locus",
    "O_type",
    # v3.2.0+ ciprofloxacin module -- absent (silently skipped, see
    # save_updated_metadata's "missing columns" warning) on v3.1.3 input
    "Ciprofloxacin_prediction",
    "Ciprofloxacin_MIC_prediction",
    "cipro_mic",
    "cipro_qrdr_count",
    "cipro_pmqr_count",
]


def save_updated_metadata(df, filename="Merged_kleborate_metadata.tsv",
                           keep_cols=None):
    """Write a slim table for temporal dynamics analysis of AMR/virulence:
    genome ID + collection year/country, ST, the new pathotype/clonal_group/
    cg_category/is_MDR_ST/is_HV_ST columns, host type, AMR/virulence
    score+genotype summaries, and K/O locus typing. Everything else
    (plotting-only intermediate columns) is dropped.

    Pass keep_cols=[...] to override the default column list, e.g. to add
    'lat'/'lon' or drop ones you don't need.
    """
    cols = keep_cols if keep_cols is not None else KEEP_COLUMNS_FOR_ANALYSIS
    present = [c for c in cols if c in df.columns]
    missing = [c for c in cols if c not in df.columns]
    if missing:
        print(f"Warning: requested columns not found in df, skipping: {missing}")

    out_df = df[present]
    path = os.path.join(OUTPUT_DIR, filename)
    out_df.to_csv(path, sep="\t", index=False)
    print(f"Saved updated metadata: {path}  ({len(out_df)} rows, {len(out_df.columns)} columns)")

# ============================================================================
# ALLUVIAL / SANKEY DIAGRAMS -- K type -> O type diversity by ST lineage or
# clonal group
#
# Three-column flow diagram: (ST or clonal group) -> K type -> O type.
#
# Only the most frequent categories are drawn in each column: top TOP_N_STS
# ST lineages/clonal groups, top TOP_N_LOCI K types, top TOP_N_O O types.
# There is NO "Other" node -- any genome whose ST/CG, K type, or O type
# falls outside its column's top-N cut is simply left out of the diagram,
# so every ribbon drawn connects real, well-represented categories.
#
# Each column gets its own distinct tab20/tab20b colour palette
# (_alluvial_palette). Ribbons are coloured by the node they flow INTO (K
# type for the left link, O type for the right link), so the diagram reads
# as "which lineages feed which K type" then "which K type pairs with
# which O type".
# ============================================================================

def _alluvial_keep_top_n(df, col, n):
    """Keep only rows whose value in `col` is one of the n most common
    values in that column -- everything else is dropped from the diagram
    rather than pooled into an 'Other' node."""
    top_values = df[col].astype(str).value_counts().head(n).index
    return df[df[col].astype(str).isin(top_values)]


def _alluvial_palette(labels):
    """Distinct tab20/tab20b colour per label, in the order given (same
    two-colormap-stacking trick used by get_st_palette())."""
    cmap1, cmap2 = plt.get_cmap("tab20"), plt.get_cmap("tab20b")
    color_map = {}
    for i, lab in enumerate(labels):
        cmap, idx = (cmap1, i) if i < 20 else (cmap2, i - 20)
        color_map[lab] = cmap(idx % cmap.N)
    return color_map


def _alluvial_node_positions(counts_ordered, gap=0.012):
    """counts_ordered: [(label, count), ...] sorted top-to-bottom. Returns
    {label: (y_top, y_bottom)}, stacked from y=1.0 down to ~0, with `gap`
    of empty space between each node."""
    total = sum(c for _, c in counts_ordered)
    n = len(counts_ordered)
    avail = 1.0 - gap * max(n - 1, 0)
    positions, y = {}, 1.0
    for label, count in counts_ordered:
        h = avail * (count / total) if total else 0.0
        positions[label] = (y, y - h)
        y = y - h - gap
    return positions


def _sankey_ribbon(ax, x0, y0_top, y0_bot, x1, y1_top, y1_bot, color, alpha=0.55):
    """One smooth Sankey ribbon between a left node's (x0, y0_top..y0_bot)
    slice and a right node's (x1, y1_top..y1_bot) slice."""
    xm = (x0 + x1) / 2
    verts = [
        (x0, y0_top), (xm, y0_top), (xm, y1_top), (x1, y1_top),
        (x1, y1_bot), (xm, y1_bot), (xm, y0_bot), (x0, y0_bot),
        (x0, y0_top),
    ]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.CLOSEPOLY]
    patch = mpatches.PathPatch(Path(verts, codes), facecolor=color,
                                edgecolor="none", alpha=alpha, lw=0)
    ax.add_patch(patch)


def _draw_alluvial_column_pair(ax, df, col_a, col_b, order_a, order_b,
                                pos_a, pos_b, x_a, x_b, ribbon_color_map):
    """Draw every ribbon linking column-a nodes to column-b nodes,
    coloured by the column-b (destination) palette. Each node's slots are
    filled in the other column's top-to-bottom order -- the usual trick
    for minimising ribbon crossings."""
    ct = pd.crosstab(df[col_a], df[col_b])
    left_used = {a: 0.0 for a in order_a}
    right_used = {b: 0.0 for b in order_b}

    for a in order_a:
        if a not in ct.index or ct.loc[a].sum() == 0:
            continue
        total_a = ct.loc[a].sum()
        ay_top, ay_bot = pos_a[a]
        a_height = ay_top - ay_bot

        for b in order_b:
            if b not in ct.columns:
                continue
            count = int(ct.loc[a, b])
            if count <= 0:
                continue
            by_top, by_bot = pos_b[b]
            b_height = by_top - by_bot
            total_b = ct[b].sum()

            a_h = a_height * (count / total_a)
            b_h = b_height * (count / total_b) if total_b else 0.0

            y0_top = ay_top - left_used[a]
            y0_bot = y0_top - a_h
            left_used[a] += a_h

            y1_top = by_top - right_used[b]
            y1_bot = y1_top - b_h
            right_used[b] += b_h

            _sankey_ribbon(ax, x_a, y0_top, y0_bot, x_b, y1_top, y1_bot,
                           ribbon_color_map[b])


def _draw_alluvial_nodes(ax, positions, x, color_map, counts, total,
                          label_side="left", width=0.045, fontsize=8.5,
                          text_bbox=False):
    """Draw one column of node rectangles + 'label (n=, %)' text labels.
    text_bbox=True adds a translucent white box behind the label -- use
    this for the MIDDLE column, since its labels sit on top of ribbons on
    both sides."""
    for label, (y_top, y_bot) in positions.items():
        color = color_map.get(label, "#999999")
        ax.add_patch(mpatches.Rectangle(
            (x - width / 2, y_bot), width, y_top - y_bot,
            facecolor=color, edgecolor="white", linewidth=0.6, zorder=3,
        ))
        n = counts.get(label, 0)
        pct = 100 * n / total if total else 0
        text = f"{label}  (n={n}, {pct:.1f}%)"
        ha = "right" if label_side == "left" else "left"
        dx = -width * 0.9 if label_side == "left" else width * 0.9
        kwargs = {}
        if text_bbox:
            kwargs["bbox"] = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7)
        ax.text(x + dx, (y_top + y_bot) / 2, text, ha=ha, va="center",
                fontsize=fontsize, fontweight="bold", zorder=4, **kwargs)


def plot_locus_alluvial(df, group_col, group_label, filename,
                         k_col=COL_K_TYPE, o_col=COL_O_TYPE, col_kind="type",
                         top_n_group=TOP_N_STS, top_n_k=TOP_N_LOCI,
                         top_n_o=TOP_N_O, gap=0.012):
    """Three-column alluvial/Sankey diagram: group_col (ST or clonal
    group) -> K column -> O column.

    group_col    : "ST" or "clonal_group" -- the leftmost node column.
    group_label  : human-readable column header, e.g. "ST lineage" or
                   "clonal group".
    k_col/o_col  : which Kleborate columns to use for the middle/right
                   columns -- COL_K_TYPE/COL_O_TYPE (K/O antigen type) or
                   COL_K_LOCUS/COL_O_LOCUS (K/O locus, e.g. "KL1"/"O1v1").
    col_kind     : "type" or "locus" -- just controls the column headers
                   and title text ("K type"/"O type" vs "K locus"/"O locus").
    top_n_group  : max distinct group_col categories shown.
    top_n_k/o    : max distinct K-column / O-column categories shown.
    Genomes outside any of these top-N cuts are dropped -- no "Other".
    """
    work = df.copy()
    work[group_col] = work[group_col].astype(str)
    work = _alluvial_keep_top_n(work, group_col, top_n_group)
    work = _alluvial_keep_top_n(work, k_col, top_n_k)
    work = _alluvial_keep_top_n(work, o_col, top_n_o)
    if work.empty:
        print(f"  [skip] {filename} -- no genomes left after top-N filtering")
        return

    group_counts = work[group_col].value_counts()
    k_counts = work[k_col].astype(str).value_counts()
    o_counts = work[o_col].astype(str).value_counts()

    order_group = list(group_counts.index)
    order_k = list(k_counts.index)
    order_o = list(o_counts.index)

    group_color_map = _alluvial_palette(order_group)
    k_color_map = _alluvial_palette(order_k)
    o_color_map = _alluvial_palette(order_o)

    pos_group = _alluvial_node_positions(list(group_counts.items()), gap=gap)
    pos_k = _alluvial_node_positions(list(k_counts.items()), gap=gap)
    pos_o = _alluvial_node_positions(list(o_counts.items()), gap=gap)

    n_rows_max = max(len(order_group), len(order_k), len(order_o))
    fig_h = max(7, 0.34 * n_rows_max + 2.2)
    fig, ax = plt.subplots(figsize=(15, fig_h))

    x_group, x_k, x_o = 0.0, 1.0, 2.0
    node_w = 0.045
    k_header, o_header = f"K {col_kind}", f"O {col_kind}"

    # ribbons first (so nodes + labels draw on top of them)
    _draw_alluvial_column_pair(ax, work, group_col, k_col, order_group, order_k,
                                pos_group, pos_k, x_group, x_k, k_color_map)
    _draw_alluvial_column_pair(ax, work, k_col, o_col, order_k, order_o,
                                pos_k, pos_o, x_k, x_o, o_color_map)

    total = len(work)
    _draw_alluvial_nodes(ax, pos_group, x_group, group_color_map, group_counts, total,
                          label_side="left", width=node_w, fontsize=9)
    _draw_alluvial_nodes(ax, pos_k, x_k, k_color_map, k_counts, total,
                          label_side="right", width=node_w, fontsize=8, text_bbox=True)
    _draw_alluvial_nodes(ax, pos_o, x_o, o_color_map, o_counts, total,
                          label_side="right", width=node_w, fontsize=8)

    for x, label in [(x_group, group_label), (x_k, k_header), (x_o, o_header)]:
        ax.text(x, 1.035, label, ha="center", va="bottom", fontsize=13, fontweight="bold")

    # ax.set_title(f"K/O-{col_kind} diversity across {group_label}s", loc="left",
                 # fontsize=15, fontweight="bold", pad=18)
    ax.set_xlim(-1.5, 3.4)
    ax.set_ylim(-0.02, 1.08)
    ax.axis("off")

    fig.tight_layout()
    savefig(fig, filename)


def plot_st_locus_alluvial(df):
    """ST -> K type -> O type alluvial diagram: top 20 STs, top 20 K
    types, top 10 O types, no 'Other' node."""
    plot_locus_alluvial(df, COL_ST, "Sequence type", "ST_KO_type_alluvial.png",
                         k_col=COL_K_TYPE, o_col=COL_O_TYPE, col_kind="type")


def plot_cg_locus_alluvial(df):
    """Clonal group -> K type -> O type alluvial diagram: top 20 clonal
    groups, top 20 K types, top 10 O types, no 'Other' node."""
    plot_locus_alluvial(df, "clonal_group", "clonal group", "CG_KO_type_alluvial.png",
                         k_col=COL_K_TYPE, o_col=COL_O_TYPE, col_kind="type")


def plot_st_klocus_alluvial(df):
    """ST -> K locus -> O locus alluvial diagram: top 20 STs, top 20 K
    loci, top 10 O loci, no 'Other' node."""
    plot_locus_alluvial(df, COL_ST, "Sequence type", "ST_KO_locus_alluvial.png",
                         k_col=COL_K_LOCUS, o_col=COL_O_LOCUS, col_kind="locus")


def plot_cg_klocus_alluvial(df):
    """Clonal group -> K locus -> O locus alluvial diagram: top 20 clonal
    groups, top 20 K loci, top 10 O loci, no 'Other' node."""
    plot_locus_alluvial(df, "clonal_group", "clonal group", "CG_KO_locus_alluvial.png",
                         k_col=COL_K_LOCUS, o_col=COL_O_LOCUS, col_kind="locus")


# ============================================================================
# NEW FIGURE -- K locus / O locus composition by ST (bubble plot)
# STs with < MIN_GENOMES_PER_ST genomes are excluded entirely (same filter
# used for the resistance/virulence-by-ST panels). One row per ST, one
# column per individual locus call (top N by frequency; everything else
# rolled into "unknown"), bubble area proportional to genome count.
#
# _draw_locus_bubble_panel() takes a `group_col` argument (default
# "ST_group") so the exact same drawing logic is shared between the
# ST-level plot (plot_k_o_locus_by_st_bubble) and the clonal-group-level
# plot (plot_k_o_locus_by_clonal_group_bubble) further below.
# ============================================================================
def _nice_bubble_legend_values(max_n):
    """Pick human-friendly legend values that top out near max_n, the same
    way the reference figure's 'Counts:' legend does -- always anchored
    with a small '10' dot first so low-count bubbles stay readable/
    calibratable, plus up to 3 larger, evenly-spaced nice numbers."""
    step = max(max_n, 1) / 3
    magnitude = 10 ** np.floor(np.log10(step)) if step >= 1 else 1
    nice_steps = [1, 2, 2.5, 5, 10]
    step_norm = step / magnitude
    nice = min(nice_steps, key=lambda x: abs(x - step_norm))
    step_nice = max(1, round(nice * magnitude))
    vals = [step_nice, step_nice * 2, step_nice * 3]
    if vals[0] > 15:
        vals = [10] + vals
    return vals


def _locus_sort_key(label):
    m = re.match(r"[A-Za-z]+(\d+)", str(label))
    return int(m.group(1)) if m else 10 ** 9


def _draw_locus_bubble_panel(ax, sub, locus_col, y_order, color, top_n, title,
                              group_col="ST_group"):
    s = sub[locus_col].astype(str).str.strip()
    # value_counts() is already sorted descending by frequency -- keep that
    # order as-is (rather than re-sorting numerically by KL/OL number) so
    # the most common loci appear first/left, with "unknown" always last.
    top = s.value_counts().head(top_n).index.tolist()
    group = np.where(s.isin(top), s, "unknown")
    has_other = (group == "unknown").any()
    x_order = top + (["unknown"] if has_other else [])

    counts = (pd.DataFrame({group_col: sub[group_col].values, "locus_group": group})
              .groupby([group_col, "locus_group"]).size().reset_index(name="n"))
    max_n = int(counts["n"].max()) if len(counts) else 1
    size_scale = 900 / max_n

    for _, row in counts.iterrows():
        x = x_order.index(row["locus_group"])
        y = y_order.index(row[group_col])
        ax.scatter(x, y, s=row["n"] * size_scale, color=color, alpha=0.85,
                   edgecolor="white", linewidth=0.6, zorder=3)

    # n= totals per locus category (summed across every group shown), so
    # the K-locus/O-locus axis reads how many genomes carry each call, not
    # just its relative bubble sizes.
    locus_totals = counts.groupby("locus_group")["n"].sum()
    x_labels = [f"{lab}  (n={int(locus_totals.get(lab, 0))})" for lab in x_order]

    ax.set_xticks(range(len(x_order)))
    ax.set_xticklabels(x_labels, rotation=90, fontsize=13.5, fontweight="bold")
    ax.tick_params(axis="both", labelsize=13.5)
    ax.set_xlim(-0.6, len(x_order) - 0.4)
    ax.set_ylim(-0.6, len(y_order) - 0.4)
    ax.invert_yaxis()
    ax.grid(axis="both", color="#eeeeee", linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    # ax.set_title(title, loc="left", fontsize=11, fontweight="bold")

    legend_vals = _nice_bubble_legend_values(max_n)
    handles = [plt.scatter([], [], s=v * size_scale, color=color, alpha=0.85,
                            edgecolor="white", linewidth=0.6, label=str(v))
               for v in legend_vals]
    ax.legend(handles=handles, title="Counts:", loc="lower left",
              bbox_to_anchor=(0.0, 1.02), ncol=len(handles), frameon=False,
              fontsize=14, title_fontsize=15, handletextpad=1.0,
              columnspacing=1.8, borderaxespad=0)


def plot_k_o_locus_by_st_bubble(df, st_order, min_n=MIN_GENOMES_PER_ST,
                                 filename="k_o_locus_by_ST_bubble.png"):
    """Two-panel bubble plot: K locus (left, orange) and O locus (right,
    blue) composition per ST, restricted to STs with >= min_n genomes.
    Mirrors the reference figure's layout (one row per ST shared across
    both panels, bubble area = genome count, top-of-panel 'Counts:' size
    legend).

    Only genomes with a confident ("Typeable") K_locus_confidence AND
    O_locus_confidence call are included -- untypeable/low-confidence
    ("unknown (KLxx)"/"unknown (OLxx)", blank, '-', etc.) calls are
    dropped before plotting, so bubble sizes/positions reflect only
    high-confidence locus assignments. ST rows are then re-ordered by
    descending genome count WITHIN this typeable-only subset (not the
    unfiltered ST_group counts), and any ST left with zero typeable
    genomes after filtering is dropped from the plot entirely.
    """
    sts = [s for s in st_order if s != "Other"]
    if not sts:
        print(f"  [skip] {filename} -- no ST has >= {min_n} genomes")
        return
    sub_all = df[df["ST_group"].isin(sts)].copy()

    # Keep only genomes with a confident (Typeable) call for BOTH loci,
    # so the same subset/row order is used consistently in both panels.
    k_conf = sub_all[COL_K_CONF].astype(str).str.strip() if COL_K_CONF in sub_all.columns else pd.Series("", index=sub_all.index)
    o_conf = sub_all[COL_O_CONF].astype(str).str.strip() if COL_O_CONF in sub_all.columns else pd.Series("", index=sub_all.index)
    sub = sub_all[(k_conf == "Typeable") & (o_conf == "Typeable")].copy()
    if sub.empty:
        print(f"  [skip] {filename} -- no genomes with Typeable K and O locus calls")
        return

    # Descending order by genome count WITHIN the typeable-only subset
    # (value_counts() already sorts descending) -- STs with 0 typeable
    # genomes are simply absent from this index, i.e. dropped.
    y_order = list(sub["ST_group"].value_counts().index)

    n_k = min(TOP_N_K_LOCUS_BUBBLE, sub[COL_K_LOCUS].nunique())
    n_o = min(TOP_N_O_LOCUS_BUBBLE, sub[COL_O_LOCUS].nunique())
    # width ratio roughly proportional to number of x categories on each side
    width_k = max(5.5, 0.5 * (n_k + 1))
    width_o = max(3.6, 0.5 * (n_o + 1))
    fig_h = max(5.5, 0.4 * len(y_order) + 2.4)

    fig, (ax_k, ax_o) = plt.subplots(
        1, 2, figsize=(width_k + width_o, fig_h), sharey=True,
        gridspec_kw={"width_ratios": [width_k, width_o], "wspace": 0.08},
    )

    _draw_locus_bubble_panel(ax_k, sub, COL_K_LOCUS, y_order, BUBBLE_K_COLOR,
                              TOP_N_K_LOCUS_BUBBLE, "", group_col="ST_group")
    _draw_locus_bubble_panel(ax_o, sub, COL_O_LOCUS, y_order, BUBBLE_O_COLOR,
                              TOP_N_O_LOCUS_BUBBLE, "", group_col="ST_group")

    # n= totals per ST (genomes shown in this plot), appended to the
    # y-axis sequence-type labels.
    y_counts = sub["ST_group"].value_counts()
    y_labels = [f"{st}  (n={int(y_counts.get(st, 0))})" for st in y_order]

    ax_k.set_yticks(range(len(y_order)))
    ax_k.set_yticklabels(y_labels, fontweight="bold", fontsize=13)
    ax_k.set_ylabel("Sequence type", fontsize=14, fontweight="bold")
    ax_k.set_xlabel("K locus", fontsize=14, fontweight="bold")
    ax_o.set_xlabel("O locus", fontsize=14, fontweight="bold")
    ax_o.tick_params(axis="y", left=False)

    # fig.suptitle(f"K and O locus composition by ST (ST\u2265{min_n} genomes, Typeable calls only)",
                 # x=0.01, ha="left", fontsize=16, fontweight="bold", y=0.96)
    fig.subplots_adjust(top=0.88, bottom=0.30, wspace=0.08)
    savefig(fig, filename)


def plot_k_o_locus_by_clonal_group_bubble(df, min_n=MIN_GENOMES_PER_ST,
                                           filename="k_o_locus_by_clonal_group_bubble.png"):
    """Two-panel bubble plot: K locus (left, orange) and O locus (right,
    blue) composition per CLONAL GROUP, restricted to clonal groups with
    >= min_n genomes. Same layout/logic as plot_k_o_locus_by_st_bubble,
    just grouped by the "clonal_group" column (see assign_clonal_group())
    instead of ST_group. The "Unassigned" bucket is excluded, mirroring
    how the ST version excludes "Other".

    Only genomes with a confident ("Typeable") K_locus_confidence AND
    O_locus_confidence call are included -- see plot_k_o_locus_by_st_bubble
    for the rationale. Clonal-group rows are re-ordered by descending
    genome count WITHIN this typeable-only subset, and any CG left with
    zero typeable genomes after filtering is dropped from the plot.

    Requires assign_clonal_group(df) to have been run first so df has a
    "clonal_group" column.
    """
    cg_counts_all = df["clonal_group"].value_counts()
    cgs = [cg for cg in cg_counts_all.index
           if cg != "Unassigned" and cg_counts_all[cg] >= min_n]
    if not cgs:
        print(f"  [skip] {filename} -- no clonal group has >= {min_n} genomes")
        return
    sub_all = df[df["clonal_group"].isin(cgs)].copy()

    # Keep only genomes with a confident (Typeable) call for BOTH loci.
    k_conf = sub_all[COL_K_CONF].astype(str).str.strip() if COL_K_CONF in sub_all.columns else pd.Series("", index=sub_all.index)
    o_conf = sub_all[COL_O_CONF].astype(str).str.strip() if COL_O_CONF in sub_all.columns else pd.Series("", index=sub_all.index)
    sub = sub_all[(k_conf == "Typeable") & (o_conf == "Typeable")].copy()
    if sub.empty:
        print(f"  [skip] {filename} -- no genomes with Typeable K and O locus calls")
        return

    # Descending order by genome count WITHIN the typeable-only subset.
    y_order = list(sub["clonal_group"].value_counts().index)

    n_k = min(TOP_N_K_LOCUS_BUBBLE, sub[COL_K_LOCUS].nunique())
    n_o = min(TOP_N_O_LOCUS_BUBBLE, sub[COL_O_LOCUS].nunique())
    width_k = max(5.5, 0.5 * (n_k + 1))
    width_o = max(3.6, 0.5 * (n_o + 1))
    fig_h = max(5.5, 0.4 * len(y_order) + 2.4)

    fig, (ax_k, ax_o) = plt.subplots(
        1, 2, figsize=(width_k + width_o, fig_h), sharey=True,
        gridspec_kw={"width_ratios": [width_k, width_o], "wspace": 0.08},
    )

    _draw_locus_bubble_panel(ax_k, sub, COL_K_LOCUS, y_order, BUBBLE_K_COLOR,
                              TOP_N_K_LOCUS_BUBBLE, "", group_col="clonal_group")
    _draw_locus_bubble_panel(ax_o, sub, COL_O_LOCUS, y_order, BUBBLE_O_COLOR,
                              TOP_N_O_LOCUS_BUBBLE, "", group_col="clonal_group")

    # n= totals per clonal group (genomes shown in this plot), appended to
    # the y-axis clonal-group labels.
    y_counts = sub["clonal_group"].value_counts()
    y_labels = [f"{cg}  (n={int(y_counts.get(cg, 0))})" for cg in y_order]

    ax_k.set_yticks(range(len(y_order)))
    ax_k.set_yticklabels(y_labels, fontweight="bold", fontsize=13)
    ax_k.set_ylabel("Clonal group", fontsize=14, fontweight="bold")
    ax_k.set_xlabel("K locus", fontsize=14, fontweight="bold")
    ax_o.set_xlabel("O locus", fontsize=14, fontweight="bold")
    ax_o.tick_params(axis="y", left=False)

    # fig.suptitle(f"K and O locus composition by clonal group (CG\u2265{min_n} genomes, Typeable calls only)",
                 # x=0.01, ha="left", fontsize=16, fontweight="bold", y=0.96)
    fig.subplots_adjust(top=0.88, bottom=0.30, wspace=0.08)
    savefig(fig, filename)


# ============================================================================
# NEW FIGURE -- O/K serotype composition by isolation source
# Top TOP_N_O_SEROTYPE O types + top TOP_N_K_SEROTYPE K types (rest ->
# "other"), stacked bars (one O-type bar + one K-type bar per source
# category), source categories limited to isolation_source_clean values
# with >= MIN_SOURCE_N genomes (top TOP_N_SOURCES by size). Palette styled
# after the reference figure (light->warm->deep tones, grey "other").
# ============================================================================
def _top_serotype_groups(series, top_n, palette):
    s = series.astype(str).str.strip()
    typed = s[~s.str.startswith("unknown")]
    top = typed.value_counts().head(top_n).index.tolist()
    color_map = {lab: palette[i % len(palette)] for i, lab in enumerate(top)}
    color_map["other"] = OTHER_SEROTYPE_COLOR
    group = np.where(s.isin(top), s, "other")
    return top + ["other"], color_map, pd.Series(group, index=series.index)


def plot_serotype_by_source(df, source_col="isolation_source_clean",
                             top_n_o=TOP_N_O_SEROTYPE, top_n_k=TOP_N_K_SEROTYPE,
                             top_n_sources=TOP_N_SOURCES, min_n=MIN_SOURCE_N,
                             exclude_sources=("Unknown/Not Specified",),
                             filename="serotype_by_isolation_source.png"):
    """Stacked O-type / K-type composition bars per isolation source
    category, laid out like the reference figure: one O-type stack and
    one K-type stack side by side per category."""
    if source_col not in df.columns:
        print(f"  [skip] {filename} -- '{source_col}' column not found")
        return

    src_counts = df[source_col].value_counts()
    src_counts = src_counts[~src_counts.index.isin(exclude_sources)]
    src_counts = src_counts[src_counts >= min_n].head(top_n_sources)
    categories = src_counts.index.tolist()
    if not categories:
        print(f"  [skip] {filename} -- no '{source_col}' category has >= {min_n} genomes")
        return
    sub = df[df[source_col].isin(categories)].copy()

    o_order, o_colors, sub["_O_group"] = _top_serotype_groups(sub[COL_O_TYPE], top_n_o, O_SEROTYPE_PALETTE)
    k_order, k_colors, sub["_K_group"] = _top_serotype_groups(sub[COL_K_TYPE], top_n_k, K_SEROTYPE_PALETTE)

    fig, ax = plt.subplots(figsize=(max(9, 2.15 * len(categories) + 2), 7.5))
    bar_w = 0.36
    x = np.arange(len(categories)) * 1.15

    for i, cat in enumerate(categories):
        cat_sub = sub[sub[source_col] == cat]
        n = len(cat_sub)
        for x_off, group_col, order, color_map in (
            (-bar_w / 2 - 0.02, "_O_group", o_order, o_colors),
            (bar_w / 2 + 0.02, "_K_group", k_order, k_colors),
        ):
            bottom = 0.0
            counts = cat_sub[group_col].value_counts()
            for cat_lab in order:
                frac = counts.get(cat_lab, 0) / n if n else 0
                if frac > 0:
                    ax.bar(x[i] + x_off, frac, width=bar_w, bottom=bottom,
                           color=color_map[cat_lab], edgecolor="white", linewidth=0.4)
                    bottom += frac
        # category name + n= as two separate lines, well clear of the axis
        # so they never collide (this was overlapping when both were drawn
        # right at the axis edge).
        cat_label = cat.replace("/", "/\n") if len(cat) > 12 else cat
        ax.text(x[i], -0.05, cat_label, ha="center", va="top", fontsize=11.5,
                fontweight="bold", linespacing=1.3)
        ax.text(x[i], -0.16, f"n={n}", ha="center", va="top", fontsize=10.5, color="#555555")

    ax.set_xticks(x)
    ax.set_xticklabels([])
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=12)
    ax.set_ylabel("Proportion of isolates", fontsize=13, fontweight="bold")
    # ax.set_title("Distribution of O and K serotypes by isolation source", loc="left",
                 # fontsize=16, fontweight="bold", pad=14)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.set_xlim(-0.65, x[-1] + 0.65)

    o_handles = [mpatches.Patch(color=o_colors[c], label=c) for c in o_order]
    k_handles = [mpatches.Patch(color=k_colors[c], label=c) for c in k_order]
    leg1 = ax.legend(handles=o_handles, title="O serotype (left bar)", loc="upper left",
                      bbox_to_anchor=(1.02, 1.0), fontsize=10.5, title_fontsize=12, frameon=False)
    ax.add_artist(leg1)
    ax.legend(handles=k_handles, title="K serotype (right bar)", loc="upper left",
              bbox_to_anchor=(1.02, 0.52), fontsize=10.5, title_fontsize=12, frameon=False)

    fig.subplots_adjust(bottom=0.16)
    savefig(fig, filename)


# ============================================================================
# NEW FIGURE -- siderophore/mucosity virulence genes by top O and K serotype
# Top TOP_N_SEROTYPE_VIR typed O types and top TOP_N_SEROTYPE_VIR typed K
# types (untypeable "unknown (...)" calls excluded), % of isolates carrying
# each of the 6 acquired-siderophore/mucoidy loci (already computed in
# prepare() as the boolean vir__* columns). Colours deliberately differ
# from the reference figure (see SIDEROPHORE_COLORS).
# ============================================================================
def _top_typed_serotypes(series, top_n):
    s = series.astype(str).str.strip()
    typed = s[~s.str.startswith("unknown")]
    return typed.value_counts().head(top_n)


def plot_siderophore_mucosity_by_serotype(df, top_n=TOP_N_SEROTYPE_VIR,
                                           filename="siderophore_mucosity_by_serotype.png"):
    """Grouped horizontal bar chart of siderophore/RmpADC/rmpA2 carriage
    (%) for the top N O types and top N K types. Styled after the
    'virulence gene cluster carriage' reference figure: real y-axis tick
    labels (one per O/K type, no floating text that can collide with the
    legend), bold-italic 'O type'/'K type' section headers, and a
    bordered legend box vertically centred alongside the plot."""
    genes = list(VIR_COLS.items())  # [("Ybt","Yersiniabactin"), ...]
    gene_labels = [label for _, label in genes]
    gene_cols = [f"vir__{short}" for short, _ in genes]

    o_top = _top_typed_serotypes(df[COL_O_TYPE], top_n)
    k_top = _top_typed_serotypes(df[COL_K_TYPE], top_n)
    if o_top.empty and k_top.empty:
        print(f"  [skip] {filename} -- no typed O/K serotypes found")
        return

    # Build an ordered list of rows: bold-italic section header, then one
    # row per serotype (bars + a real y-tick label), then the next section
    # header -- with a small (rather than full-row) gap between the O type
    # and K type blocks so they sit closer together.
    items = []  # (y, kind, label, pct_dict_or_None)
    y = 0
    first_block = True
    for block_label, top_series, col in ((f"O type", o_top, COL_O_TYPE),
                                          (f"K type", k_top, COL_K_TYPE)):
        if not first_block:
            y += 0.6  # reduced gap between O type and K type sections
        first_block = False
        items.append((y, "header", block_label, None)); y += 1
        for lab, n in top_series.items():
            sub = df[df[col] == lab]
            pct = {g: 100 * sub[c].mean() for g, c in zip(gene_labels, gene_cols)}
            items.append((y, "data", f"{lab}  (n={n})", pct))
            y += 1
    total_rows = y

    n_genes = len(gene_labels)
    bar_h = 1.0 / (n_genes + 2.3)  # narrower bars so more rows pack in tightly at top_n=15

    fig, ax = plt.subplots(figsize=(11, 0.48 * total_rows + 2.2))

    for yy, kind, label, pct in items:
        if kind != "data":
            continue
        for gi, g in enumerate(gene_labels):
            yb = yy + (gi - (n_genes - 1) / 2) * bar_h
            ax.barh(yb, pct[g], height=bar_h * 0.9, color=SIDEROPHORE_COLORS[g],
                    edgecolor="white", linewidth=0.3)

    ax.set_yticks([it[0] for it in items])
    ax.set_yticklabels([it[2] for it in items])
    for tick, (_, kind, _, _) in zip(ax.get_yticklabels(), items):
        if kind == "header":
            tick.set_fontweight("bold")
            tick.set_fontstyle("italic")
            tick.set_fontsize(16)
        else:
            tick.set_fontweight("bold")
            tick.set_fontsize(15)  # bumped up so the "(n=...)" counts read clearly
    ax.tick_params(axis="y", length=0)

    ax.invert_yaxis()
    ax.set_ylim(total_rows - 0.3, -0.7)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="x", labelsize=13)
    ax.set_xlabel("% of isolates", fontsize=14, fontweight="bold")
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)

    # ax.set_title(f"Siderophores and mucosity by top {top_n} O and K serotypes", loc="left",
                 # fontsize=18, fontweight="bold", pad=16)

    handles = [mpatches.Patch(color=SIDEROPHORE_COLORS[g], label=g) for g in gene_labels]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0),
              fontsize=15, frameon=True, edgecolor="#999999", framealpha=1,
              handlelength=2.2, handleheight=1.6, labelspacing=1.0, borderpad=1.0)
    fig.tight_layout(rect=[0, 0, 0.82, 1])
    savefig(fig, filename)

# ============================================================================
# ICEKp / YERSINIABACTIN
# ============================================================================
# Kleborate reports the yersiniabactin-encoding integrative conjugative
# element in the SAME column as the ybt lineage, semicolon-separated:
#
#     Yersiniabactin   ->  "ybt 9; ICEKp3"
#     Colibactin       ->  "clb 3; ICEKp10"
#
# The VIR_COLS loop in prepare() collapses these to booleans via detected(),
# which discards the ICEKp variant. annotate_icekp() (called from prepare(),
# just after that loop) recovers it and adds:
#
#     ybt_lineage      "ybt 9"        (or None)
#     icekp_variant    "ICEKp3"       (or "none" / "unknown structure")
#     clb_lineage      "clb 3"        (or None)
#     icekp_cargo      "ybt only" | "ybt + clb" | "ybt + iro + rmpA"
#     icekp_genes      semicolon-joined gene list carried by that element
#
# Every intact ICEKp carries the same core: the ybt locus, a P4-like
# integrase, a mobilisation/conjugation module and a metal-uptake module,
# integrated at one of four chromosomal tRNA-Asn sites. Only two structures
# carry additional known virulence determinants -- ICEKp1 (iro + rmpA) and
# ICEKp10 (the ~51 kbp clb locus). Everything else is ybt-only.
#
# Reference: Lam MMC et al. (2018) Microbial Genomics 4:e000196.

# ---- gene content ----------------------------------------------------------
YBT_LOCUS_GENES = [
    "ybtS", "ybtX", "ybtQ", "ybtP", "ybtA",
    "irp2", "irp1", "ybtU", "ybtT", "ybtE", "fyuA",
]
ICE_BACKBONE_GENES = [
    "int (P4-like integrase)",
    "mobilisation/conjugation module (virB-virD4 T4SS)",
    "metal (Zn/Mn) uptake module",
]
# NOTE: Kleborate reports 15 clb genes and does NOT include clbJ or clbK
# (a 5.6 kbp in-frame clbJ/clbK deletion is present in many ICEKp10 structures).
# This list matches the Kleborate output columns, not the full published locus.
CLB_LOCUS_GENES = [
    "clbA", "clbB", "clbC", "clbD", "clbE", "clbF", "clbG", "clbH",
    "clbI", "clbL", "clbM", "clbN", "clbO", "clbP", "clbQ",
]

# Per-gene allele columns emitted by the v3 virulence modules. Used by
# export_icekp_gene_table() to report OBSERVED gene content per genome rather
# than the reference list above. Missing columns are skipped silently.
YBT_GENE_COLS = list(YBT_LOCUS_GENES)
CLB_GENE_COLS = ["clbA", "clbB", "clbC", "clbD", "clbE", "clbF", "clbG",
                 "clbH", "clbI", "clbL", "clbM", "clbN", "clbO", "clbP", "clbQ"]
IRO_GENE_COLS = ["iroB", "iroC", "iroD", "iroN"]
RMP_GENE_COLS = ["rmpA", "rmpD", "rmpC"]
ICEKP1_EXTRA_GENES = ["iroBCDN (salmochelin)", "rmpA"]

# Cargo class per ICEKp variant. ICEKp10 is the one structure not tied to a
# single ybt lineage -- it is associated with ybt lineages 1, 12 and 17.
ICEKP_CARGO = {
    "ICEKp1":  "ybt + iro + rmpA",
    "ICEKp10": "ybt + clb",
}
DEFAULT_CARGO = "ybt only"

# Most-commonly-associated ybt lineage per structure, for sanity-checking your
# parsed calls against the literature. Not exhaustive -- variants absent from
# this dict are simply not checked.
ICEKP_EXPECTED_YBT = {
    "ICEKp1": "ybt 1",   "ICEKp2": "ybt 13",  "ICEKp3": "ybt 9",
    "ICEKp4": "ybt 10",  "ICEKp5": "ybt 14",  "ICEKp12": "ybt 16",
    "ICEKp22": "ybt 27",
}

# ybt lineages associated with ICEKp10 -- asterisked on the panel (b) x-axis
# of the Lam et al. Fig. 4 replication below.
ICEKP10_LINEAGES = {1, 12, 17}

CARGO_COLORS = {
    "ybt only":         "#c0c9e2",
    "ybt + clb":        "#017165",
    "ybt + iro + rmpA": "#8c2d04",
    "none":             "#e8e8e8",
}

# Qualitative palette for individual ICEKp variants in the by-ST bars.
ICEKP_PALETTE = [
    "#1f5fa0", "#3a8fd1", "#7fbde3", "#017165", "#4ba58c",
    "#bfa14a", "#f2a65a", "#ee2e3d", "#a50f15", "#8c2d04",
    "#6a1b8a", "#b07aa1", "#7a5a19", "#555555", "#999999",
]

# ICEKp variant palette.
#
# Colour encodes STRUCTURE IDENTITY ONLY. An earlier version tried to make
# colour carry cargo as well, by putting every ybt-only variant on one muted
# blue/slate ramp -- the result was four near-identical blues and three greys.
# Cargo is now stated in the legend text instead (see _icekp_legend_label),
# which is unambiguous and frees the palette to maximise hue separation.
#
# Hues are drawn from Paul Tol's colourblind-safe qualitative sets, assigned
# in NUMERIC order so a given variant keeps the same colour across datasets
# and across the two ICEKp figures. Adjacent numbers are deliberately far
# apart in hue, since neighbouring variants often co-occur in one cohort.
ICEKP_FIG_COLORS = {
    "ICEKp1":  "#a6320a",   # burnt red      (cargo: iro + rmpA)
    "ICEKp2":  "#332288",   # indigo
    "ICEKp3":  "#4477aa",   # medium blue
    "ICEKp4":  "#88ccee",   # pale cyan
    "ICEKp5":  "#44aa99",   # teal
    "ICEKp6":  "#999933",   # olive
    "ICEKp7":  "#ddcc77",   # sand
    "ICEKp8":  "#cc6677",   # rose
    "ICEKp9":  "#aa4499",   # orchid
    "ICEKp10": "#117733",   # green          (cargo: clb)
    "ICEKp11": "#ee7733",   # orange
    "ICEKp12": "#882255",   # wine
    "ICEKp13": "#6699cc",   # steel blue
    "ICEKp14": "#994455",   # brick
    "ICEKp15": "#ee99aa",   # pink
    "ICEKp16": "#ddaa33",   # gold
    "ICEKp17": "#225555",   # dark teal
    "ICEKp18": "#77aadd",   # light blue
    "ICEKp19": "#7e2f8e",   # violet
    "ICEKp20": "#000077",   # navy
    "ICEKp21": "#66bb55",   # light green
    "ICEKp22": "#aa7744",   # brown
    "unknown structure": "#000000",
}


def _icekp_legend_label(variant):
    """Legend text for one ICEKp variant, annotated with its cargo. Only
    ICEKp1 and ICEKp10 carry virulence genes beyond ybt, so only those two
    get a suffix -- this is what colour used to (badly) encode."""
    if variant == "unknown structure":
        return "unknown structure"
    base = variant.replace("ICEKp", "ICE$Kp$")
    if variant == "ICEKp1":
        return base + "  (+$iro$/$rmpA$)"
    if variant == "ICEKp10":
        return base + "  (+$clb$)"
    return base


ICEKP_FIG_FALLBACK = "#bbbbbb"

_ICEKP_NEGATIVE = {"", "-", "na", "nan", "none", "0", "negative"}
_ICEKP_RE = re.compile(r"(ICEKp\w+)", re.IGNORECASE)
# Lineage names may carry a letter suffix (e.g. 'clb 2A', 'rmp 2A').
_YBT_LIN_RE = re.compile(r"\b(ybt\s*\d+[A-Za-z]?)", re.IGNORECASE)
_CLB_LIN_RE = re.compile(r"\b(clb\s*\d+[A-Za-z]?)", re.IGNORECASE)
_INCOMPLETE_RE = re.compile(r"\(incomplete\)", re.IGNORECASE)


# ---- parsing ---------------------------------------------------------------
def _icekp_clean(val):
    """Normalise a Kleborate cell to a string, or '' if it is a negative call."""
    if pd.isna(val):
        return ""
    s = str(val).strip()
    return "" if s.lower() in _ICEKP_NEGATIVE else s


def _split_locus_field(val, lineage_re):
    """Shared parser for the Yersiniabactin / Colibactin columns.

    Returns (lineage, icekp_variant, incomplete). Kleborate appends
    "(incomplete)" when >50% but <100% of the locus genes were detected,
    which usually means the locus is split across contigs rather than
    genuinely partial -- see report_icekp_summary() for the QC readout.
    """
    s = _icekp_clean(val)
    if not s:
        return None, "none", False
    incomplete = bool(_INCOMPLETE_RE.search(s))
    lin_match = lineage_re.search(s)
    lineage = (re.sub(r"\s+", " ", lin_match.group(1)).lower()
               if lin_match else None)
    ice_match = _ICEKP_RE.search(s)
    if ice_match:
        # normalise capitalisation: ICEKp3, not icekp3 / ICEKP3
        variant = "ICEKp" + ice_match.group(1)[5:]
    else:
        variant = "unknown structure"
    return lineage, variant, incomplete


def parse_ybt_field(val):
    """
    Split a Kleborate Yersiniabactin cell into (ybt_lineage, icekp_variant).

    Returns (ybt_lineage, icekp_variant, incomplete).

    "ybt 9; ICEKp3"              -> ("ybt 9", "ICEKp3", False)
    "ybt 17; ICEKp10 (incomplete)" -> ("ybt 17", "ICEKp10", True)
    "ybt unknown; ICEKp3"        -> (None, "ICEKp3", False)
    "ybt 4"                      -> ("ybt 4", "unknown structure", False)
    "-" / NaN                    -> (None, "none", False)
    """
    return _split_locus_field(val, _YBT_LIN_RE)


def parse_clb_field(val):
    """Split a Kleborate Colibactin cell into (clb_lineage, icekp_variant)."""
    return _split_locus_field(val, _CLB_LIN_RE)


# Kleborate allele notation (see kpsc_modules docs):
#   "5"        perfect match to allele 5
#   "5*"       imperfect hit (<100% identity or <100% coverage); 5 is closest
#   "5*-42%"   as above, and the translated protein is only 42% of expected
#              length from the start codon -- i.e. TRUNCATED, so the gene is
#              probably non-functional even though the locus is "present"
#   "-"        not detected
_ALLELE_RE = re.compile(r"^\s*(\d+)\s*(\*?)\s*(?:-\s*([\d.]+)\s*%)?\s*$")


def parse_kleborate_allele(val):
    """
    Split a per-gene allele cell into (allele, exact, truncation_pct).

    "5"       -> ("5",  True,  nan)
    "5*"      -> ("5",  False, nan)
    "108*-42%"-> ("108", False, 42.0)
    "-"/NaN   -> (None, None,  nan)

    truncation_pct is the % of expected protein length; Kleborate only emits it
    below 90%, so a non-NaN value always means a truncated (likely
    loss-of-function) copy.
    """
    s = _icekp_clean(val)
    if not s:
        return None, None, np.nan
    m = _ALLELE_RE.match(s)
    if not m:
        # unrecognised format -- treat as detected but flag it as inexact
        return s, False, np.nan
    allele, star, trunc = m.group(1), m.group(2), m.group(3)
    return allele, (star != "*"), (float(trunc) if trunc else np.nan)


def icekp_cargo_genes(variant):
    """Full gene list carried by a given ICEKp structure."""
    if variant in ("none", None):
        return ""
    genes = list(ICE_BACKBONE_GENES) + list(YBT_LOCUS_GENES)
    if variant == "ICEKp10":
        genes += CLB_LOCUS_GENES
    elif variant == "ICEKp1":
        genes += ICEKP1_EXTRA_GENES
    return "; ".join(genes)


def annotate_icekp(df, ybt_col="Yersiniabactin", clb_col="Colibactin"):
    """Add ybt_lineage / icekp_variant / clb_lineage / icekp_cargo / icekp_genes.

    Called from prepare(). No-ops with a warning if the Yersiniabactin column
    is absent, so the rest of the script still runs on unusual column layouts.
    """
    df = df.copy()

    if ybt_col not in df.columns:
        print(f"  [ICEKp] WARNING: column {ybt_col!r} not found -- "
              f"ICEKp outputs will be skipped.")
        df["ybt_lineage"] = None
        df["icekp_variant"] = "none"
        df["icekp_incomplete"] = False
        df["clb_lineage"] = None
        df["clb_incomplete"] = False
        df["icekp_cargo"] = "none"
        df["icekp_genes"] = ""
        return df

    parsed = df[ybt_col].apply(parse_ybt_field)
    df["ybt_lineage"] = [p[0] for p in parsed]
    df["icekp_variant"] = [p[1] for p in parsed]
    df["icekp_incomplete"] = [p[2] for p in parsed]

    if clb_col in df.columns:
        parsed_clb = df[clb_col].apply(parse_clb_field)
        df["clb_lineage"] = [p[0] for p in parsed_clb]
        df["clb_incomplete"] = [p[2] for p in parsed_clb]
    else:
        df["clb_lineage"] = None
        df["clb_incomplete"] = False

    df["icekp_cargo"] = df["icekp_variant"].map(
        lambda v: "none" if v == "none" else ICEKP_CARGO.get(v, DEFAULT_CARGO)
    )
    df["icekp_genes"] = df["icekp_variant"].apply(icekp_cargo_genes)
    return df


def _icekp_id_col(df):
    """Genome identifier column. Prefers a known name over positional guessing,
    since the metadata merge in load_data() can reorder columns."""
    for c in ("assembly", "strain", "Name", "name", "genome", "sample"):
        if c in df.columns:
            return c
    return df.columns[0]


def _ybt_lineage_number(lineage):
    """'ybt 9' -> 9 ; unparseable -> None"""
    if lineage is None or (isinstance(lineage, float) and np.isnan(lineage)):
        return None
    m = re.search(r"(\d+)", str(lineage))
    return int(m.group(1)) if m else None


def _icekp_fig_color(variant):
    return ICEKP_FIG_COLORS.get(variant, ICEKP_FIG_FALLBACK)


def count_ybt_acquisitions(sub, site_col=None):
    """
    Number of independent ybt acquisition events in a group of genomes.

    Lam et al. define an acquisition event as a unique combination of ICEKp
    structure AND chromosomal insertion site. Kleborate does not report the
    insertion site, so when `site_col` is absent this falls back to unique
    (ICEKp structure, ybt lineage) pairs -- a LOWER BOUND, since the same
    structure integrated at two different tRNA-Asn sites counts once here but
    twice in the paper. Pass site_col once you have integration sites from
    mapping assemblies against the published ICEKp reference sequences.
    """
    pos = sub[sub["icekp_variant"] != "none"]
    if pos.empty:
        return 0
    cols = (["icekp_variant", site_col]
            if site_col and site_col in pos.columns
            else ["icekp_variant", "ybt_lineage"])
    return int(pos[cols].astype(str).drop_duplicates().shape[0])


# ---- summary tables --------------------------------------------------------
def check_icekp_ybt_concordance(df):
    """
    Flag genomes where the ICEKp structure and ybt lineage disagree with the
    literature-expected pairing. Mismatches are not necessarily errors -- novel
    or recombinant structures do occur -- but they are worth eyeballing before
    they go into a figure.
    """
    sub = df[df["icekp_variant"].isin(ICEKP_EXPECTED_YBT)].copy()
    if sub.empty:
        print("\n[ICEKp] No genomes with a checkable ICEKp/ybt pairing.")
        return pd.DataFrame()

    sub["expected_ybt"] = sub["icekp_variant"].map(ICEKP_EXPECTED_YBT)
    mismatch = sub[sub["ybt_lineage"] != sub["expected_ybt"]]

    print(f"\n[ICEKp] Concordance check: {len(sub) - len(mismatch)}/{len(sub)} "
          f"genomes match the expected ICEKp/ybt pairing.")
    if not mismatch.empty:
        cols = [c for c in (_icekp_id_col(df), COL_ST, "icekp_variant",
                            "ybt_lineage", "expected_ybt") if c in mismatch.columns]
        # Collapse to unique pairings for the console -- the per-genome detail
        # goes to the TSV, which can run to thousands of rows on a full cohort.
        pairs = (mismatch.groupby(["icekp_variant", "ybt_lineage", "expected_ybt"])
                         .size().reset_index(name="n_genomes")
                         .sort_values("n_genomes", ascending=False))
        print(f"[ICEKp] {len(mismatch)} genomes with unexpected pairings "
              f"({len(pairs)} distinct; novel/recombinant structures?):")
        print(pairs.head(20).to_string(index=False))
        if len(pairs) > 20:
            print(f"  ... {len(pairs) - 20} further pairings -- see "
                  f"icekp_ybt_mismatches.tsv")
        mismatch[cols].to_csv(os.path.join(OUTPUT_DIR, "icekp_ybt_mismatches.tsv"),
                              sep="\t", index=False)
    return mismatch


def report_icekp_summary(df):
    """
    Console + TSV summary of ICEKp variant prevalence, ybt lineage prevalence,
    the variant x ybt-lineage cross-tab, and the cargo-class breakdown.
    """
    n = len(df)
    n_ybt_pos = int((df["icekp_variant"] != "none").sum())

    print("\n" + "=" * 68)
    print("ICEKp / yersiniabactin summary")
    print("=" * 68)
    print(f"Genomes with a yersiniabactin locus: {n_ybt_pos}/{n} "
          f"({100 * n_ybt_pos / n:.1f}%)")

    # QC: Kleborate flags a locus "(incomplete)" when >50% but <100% of its
    # genes were found. In draft assemblies this usually means ICEKp is split
    # across contigs rather than genuinely truncated, so a high rate here is an
    # assembly-quality signal, not a biological one. Cross-check against N50.
    n_incomplete = int(df["icekp_incomplete"].sum())
    n_unknown = int((df["icekp_variant"] == "unknown structure").sum())
    if n_ybt_pos:
        print(f"  incomplete ybt locus calls:  {n_incomplete}/{n_ybt_pos} "
              f"({100 * n_incomplete / n_ybt_pos:.1f}% of ybt-positive)")
        print(f"  ybt+ but no ICEKp structure: {n_unknown}/{n_ybt_pos} "
              f"({100 * n_unknown / n_ybt_pos:.1f}% of ybt-positive)")
        if "N50" in df.columns and n_incomplete:
            inc = df[df["icekp_incomplete"]]["N50"]
            rest = df[(~df["icekp_incomplete"]) & (df["icekp_variant"] != "none")]["N50"]
            with np.errstate(all="ignore"):
                print(f"  median N50 -- incomplete: {pd.to_numeric(inc, errors='coerce').median():,.0f}"
                      f" | complete: {pd.to_numeric(rest, errors='coerce').median():,.0f}")

    var_counts = df["icekp_variant"].value_counts()
    var_tbl = pd.DataFrame({
        "icekp_variant": var_counts.index,
        "n_genomes": var_counts.values,
        "pct_all_genomes": (100 * var_counts.values / n).round(2),
        "cargo_class": [
            "none" if v == "none" else ICEKP_CARGO.get(v, DEFAULT_CARGO)
            for v in var_counts.index
        ],
    })
    print("\nICEKp variant prevalence:")
    print(var_tbl.to_string(index=False))
    var_tbl.to_csv(os.path.join(OUTPUT_DIR, "icekp_variant_summary.tsv"),
                   sep="\t", index=False)

    lin_counts = df["ybt_lineage"].dropna().value_counts()
    if not lin_counts.empty:
        lin_tbl = pd.DataFrame({
            "ybt_lineage": lin_counts.index,
            "n_genomes": lin_counts.values,
            "pct_ybt_positive": (100 * lin_counts.values / max(n_ybt_pos, 1)).round(2),
        })
        print("\nybt lineage prevalence (of ybt-positive genomes):")
        print(lin_tbl.to_string(index=False))
        lin_tbl.to_csv(os.path.join(OUTPUT_DIR, "ybt_lineage_summary.tsv"),
                       sep="\t", index=False)

    pos = df[df["icekp_variant"] != "none"]
    if not pos.empty:
        xtab = pd.crosstab(pos["icekp_variant"],
                           pos["ybt_lineage"].fillna("unassigned"))
        print("\nICEKp variant x ybt lineage:")
        print(xtab.to_string())
        xtab.to_csv(os.path.join(OUTPUT_DIR, "icekp_by_ybt_lineage.tsv"), sep="\t")

    cargo_counts = df["icekp_cargo"].value_counts()
    print("\nCargo class (what the element actually carries):")
    for k, v in cargo_counts.items():
        print(f"  {k:<22} {v:>5}  ({100 * v / n:.1f}%)")

    st_col = "ST_group" if "ST_group" in df.columns else COL_ST
    if st_col in df.columns and not pos.empty:
        st_xtab = pd.crosstab(pos[st_col], pos["icekp_variant"])
        st_xtab.to_csv(os.path.join(OUTPUT_DIR, "icekp_by_ST.tsv"), sep="\t")
        print(f"\nWrote icekp_by_ST.tsv ({st_xtab.shape[0]} STs x "
              f"{st_xtab.shape[1]} variants)")

    cg_col = "clonal_group" if "clonal_group" in df.columns else None
    if cg_col and not pos.empty:
        cg_xtab = pd.crosstab(pos[cg_col], pos["icekp_variant"])
        cg_xtab.to_csv(os.path.join(OUTPUT_DIR, "icekp_by_CG.tsv"), sep="\t")
        print(f"\nWrote icekp_by_CG.tsv ({cg_xtab.shape[0]} clonal groups x "
              f"{cg_xtab.shape[1]} variants)")

    check_icekp_ybt_concordance(df)
    return var_tbl


def export_icekp_gene_table(df, id_col=None):
    """
    Long-format table: one row per (genome, gene) for every gene on the ICEKp.

    Where Kleborate emits per-gene allele columns (ybtS..fyuA, clbA..clbQ,
    iroB..iroN, rmpA/D/C) the allele call is carried through and `detected`
    reflects what is ACTUALLY in that genome. Genes with no such column (the
    ICE backbone modules) fall back to the reference gene content for the
    called structure, with allele left blank and detected set to NA.

    This is the table to join against Bakta/GFF coordinates -- filter to
    detected == True, then match on gene name.
    """
    id_col = id_col or _icekp_id_col(df)

    # Which per-gene columns are actually present in this Kleborate output?
    ybt_present = [g for g in YBT_GENE_COLS if g in df.columns]
    clb_present = [g for g in CLB_GENE_COLS if g in df.columns]
    iro_present = [g for g in IRO_GENE_COLS if g in df.columns]
    rmp_present = [g for g in RMP_GENE_COLS if g in df.columns]

    rows = []
    for _, r in df.iterrows():
        var = r["icekp_variant"]
        if var == "none":
            continue
        base = {
            id_col: r[id_col],
            COL_ST: r.get(COL_ST, None),
            "icekp_variant": var,
            "ybt_lineage": r["ybt_lineage"],
            "cargo_class": r["icekp_cargo"],
            "icekp_incomplete": r["icekp_incomplete"],
        }

        # ICE backbone: no per-gene columns exist, so this stays reference-based
        for g in ICE_BACKBONE_GENES:
            rows.append({**base, "locus": "ICE backbone", "gene": g,
                         "allele": None, "detected": None})

        # ybt locus: always relevant for a ybt+ genome
        for g in ybt_present:
            hit = detected(pd.Series([r[g]])).iloc[0]
            allele, exact, trunc = parse_kleborate_allele(r[g])
            rows.append({**base, "locus": "ybt", "gene": g,
                         "allele": r[g] if hit else None, "detected": bool(hit),
                         "allele_id": allele, "exact_match": exact,
                         "truncation_pct": trunc})

        # clb locus: only meaningful on ICEKp10
        if var == "ICEKp10":
            for g in clb_present:
                hit = detected(pd.Series([r[g]])).iloc[0]
                allele, exact, trunc = parse_kleborate_allele(r[g])
                rows.append({**base, "locus": "clb", "gene": g,
                             "allele": r[g] if hit else None, "detected": bool(hit),
                             "allele_id": allele, "exact_match": exact,
                             "truncation_pct": trunc})

        # iro + rmpADC: carried by ICEKp1 (note these columns cannot distinguish
        # an ICEKp1 copy from a virulence-plasmid copy on their own -- see
        # flag_icekp1_cargo() for the lineage-based check)
        if var == "ICEKp1":
            for g in iro_present:
                hit = detected(pd.Series([r[g]])).iloc[0]
                allele, exact, trunc = parse_kleborate_allele(r[g])
                rows.append({**base, "locus": "iro", "gene": g,
                             "allele": r[g] if hit else None, "detected": bool(hit),
                             "allele_id": allele, "exact_match": exact,
                             "truncation_pct": trunc})
            for g in rmp_present:
                hit = detected(pd.Series([r[g]])).iloc[0]
                allele, exact, trunc = parse_kleborate_allele(r[g])
                rows.append({**base, "locus": "rmpADC", "gene": g,
                             "allele": r[g] if hit else None, "detected": bool(hit),
                             "allele_id": allele, "exact_match": exact,
                             "truncation_pct": trunc})

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUTPUT_DIR, "icekp_gene_content_long.tsv"),
               sep="\t", index=False)
    n_obs = int(out["detected"].eq(True).sum()) if len(out) else 0
    msg = (f"\nWrote icekp_gene_content_long.tsv ({len(out)} genome-gene rows; "
           f"{n_obs} confirmed present from per-gene allele columns)")
    if len(out) and "exact_match" in out.columns:
        n_inexact = int(out["exact_match"].eq(False).sum())
        n_trunc = int(out["truncation_pct"].notna().sum())
        msg += (f"\n  {n_inexact} imperfect allele calls (*), "
                f"{n_trunc} truncated protein calls (-NN%)")
        if n_trunc:
            worst = (out[out["truncation_pct"].notna()]
                     .groupby("gene")["truncation_pct"].agg(["size", "min"])
                     .sort_values("size", ascending=False).head(5))
            print(msg)
            print("  genes most often truncated (n, shortest % of expected "
                  "protein length):")
            print(worst.to_string())
            return out
    print(msg)
    return out


def flag_icekp1_cargo(df):
    """
    Cross-check ICEKp1 calls against the salmochelin and rmpADC lineages.

    ICEKp1 is the only structure carrying a chromosomal iro + rmpA cargo, and
    those copies have their own lineages: iro 3 and rmp 3. So a genome called
    ICEKp1 should also show 'iro 3' in Salmochelin and 'rmp 3' in RmpADC. If it
    does not, either the ICEKp call or the cargo call is questionable.

    Also reports the converse: genomes with iro 3 / rmp 3 but no ICEKp1 call,
    which are candidates for a fragmented or diverged ICEKp1.
    """
    has_sm = "Salmochelin" in df.columns
    has_rm = "RmpADC" in df.columns
    if not (has_sm or has_rm):
        return

    def _lin3(col):
        return df[col].astype(str).str.contains(r"\b(?:iro|rmp)\s*3\b",
                                                case=False, regex=True, na=False)

    ice1 = df["icekp_variant"] == "ICEKp1"
    print("\n[ICEKp] ICEKp1 cargo cross-check (expects iro 3 / rmp 3):")
    if not ice1.any():
        print("  no ICEKp1 genomes in this dataset")
    else:
        for col, present in (("Salmochelin", has_sm), ("RmpADC", has_rm)):
            if not present:
                continue
            ok = int((ice1 & _lin3(col)).sum())
            print(f"  ICEKp1 genomes with lineage 3 in {col}: {ok}/{int(ice1.sum())}")

    orphans = pd.Series(False, index=df.index)
    for col, present in (("Salmochelin", has_sm), ("RmpADC", has_rm)):
        if present:
            orphans |= _lin3(col)
    orphans &= ~ice1
    if orphans.any():
        print(f"  {int(orphans.sum())} genomes carry lineage-3 iro/rmp without an "
              f"ICEKp1 call -- possible fragmented or diverged ICEKp1")
        cols = [c for c in (_icekp_id_col(df), COL_ST, "icekp_variant",
                            "Salmochelin", "RmpADC") if c in df.columns]
        df.loc[orphans, cols].to_csv(
            os.path.join(OUTPUT_DIR, "icekp1_cargo_orphans.tsv"),
            sep="\t", index=False)


# ---- plots -----------------------------------------------------------------
def plot_icekp_by_st(df, st_order, filename="icekp_variant_by_ST.png"):
    """
    Stacked horizontal bars: composition of ICEKp variants within each ST.
    ybt-negative genomes are shown as a grey segment so the denominator is the
    full ST, not just the ybt-positive subset.
    """
    st_col = "ST_group" if "ST_group" in df.columns else COL_ST
    sub = df[df[st_col].isin(st_order)]
    if sub.empty:
        print("  [ICEKp] no genomes in st_order; skipping by-ST plot")
        return

    xtab = pd.crosstab(sub[st_col], sub["icekp_variant"]).reindex(st_order).fillna(0)
    pct = 100 * xtab.div(xtab.sum(axis=1), axis=0)

    variants = sorted([c for c in pct.columns if c != "none"],
                      key=lambda v: -pct[v].sum())
    order = variants + (["none"] if "none" in pct.columns else [])
    colors = {v: ICEKP_PALETTE[i % len(ICEKP_PALETTE)]
              for i, v in enumerate(variants)}
    colors["none"] = "#e8e8e8"

    fig, ax = plt.subplots(figsize=(10, 0.42 * len(st_order) + 2.4))
    left = np.zeros(len(pct))
    for v in order:
        ax.barh(np.arange(len(pct)), pct[v].values, left=left, color=colors[v],
                edgecolor="white", linewidth=0.5,
                label=v if v != "none" else "ybt-negative")
        left += pct[v].values

    counts = xtab.sum(axis=1).astype(int)
    ax.set_yticks(np.arange(len(pct)))
    ax.set_yticklabels([f"{st}  (n={counts[st]})" for st in pct.index],
                       fontsize=11, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("% of genomes", fontsize=12, fontweight="bold")
    # ax.set_title("ICEKp structural variant by sequence type", loc="left",
                 # fontsize=15, fontweight="bold", pad=14)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=10,
              frameon=True, edgecolor="#999999", framealpha=1, title="ICEKp")
    fig.tight_layout()
    savefig(fig, filename)


def plot_icekp_cargo_bar(df, filename="icekp_cargo_class.png"):
    """
    Bar chart of what the ICEKp elements in the cohort actually carry.
    This is the figure that answers 'which genes are on these elements'.
    """
    counts = df["icekp_cargo"].value_counts()
    order = [c for c in ("ybt only", "ybt + clb", "ybt + iro + rmpA", "none")
             if c in counts.index]
    if not order:
        print("  [ICEKp] no cargo classes to plot; skipping")
        return
    vals = [counts[c] for c in order]
    labels = ["ybt-negative" if c == "none" else c for c in order]

    fig, ax = plt.subplots(figsize=(8, 0.7 * len(order) + 2.2))
    bars = ax.barh(np.arange(len(order)), vals,
                   color=[CARGO_COLORS[c] for c in order],
                   edgecolor="white", linewidth=0.6, height=0.7)
    n = len(df)
    for b, v in zip(bars, vals):
        ax.text(b.get_width() + max(vals) * 0.015, b.get_y() + b.get_height() / 2,
                f"{v}  ({100 * v / n:.1f}%)", va="center", fontsize=11,
                fontweight="bold")

    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels(labels, fontsize=12, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, max(vals) * 1.22)
    ax.set_xlabel("Number of genomes", fontsize=12, fontweight="bold")
    # ax.set_title("Virulence gene cargo carried on ICEKp", loc="left",
                 # fontsize=15, fontweight="bold", pad=12)
    ax.text(0, -0.9, "ICEKp1 additionally encodes iro + rmpA; ICEKp10 "
                     "additionally encodes the ~51 kbp clb locus. "
                     "All other structures are ybt-only.",
            fontsize=9, style="italic", color="#555555")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    savefig(fig, filename)


def plot_ybt_lineage_bar(df, top_n=15, filename="ybt_lineage_distribution.png"):
    """Bar chart of ybt lineage frequency, coloured by dominant associated ICEKp."""
    pos = df[df["icekp_variant"] != "none"].dropna(subset=["ybt_lineage"])
    if pos.empty:
        print("  [ICEKp] no ybt-positive genomes; skipping lineage plot")
        return

    counts = pos["ybt_lineage"].value_counts().head(top_n)
    dominant = (pos.groupby("ybt_lineage")["icekp_variant"]
                   .agg(lambda s: s.value_counts().idxmax()))
    variants = sorted(dominant.unique())
    cmap = {v: ICEKP_PALETTE[i % len(ICEKP_PALETTE)] for i, v in enumerate(variants)}

    fig, ax = plt.subplots(figsize=(9, 0.45 * len(counts) + 2.2))
    ax.barh(np.arange(len(counts)), counts.values,
            color=[cmap[dominant[l]] for l in counts.index],
            edgecolor="white", linewidth=0.5, height=0.75)
    ax.set_yticks(np.arange(len(counts)))
    ax.set_yticklabels(counts.index, fontsize=11, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Number of genomes", fontsize=12, fontweight="bold")
    # ax.set_title("Yersiniabactin lineage distribution", loc="left",
                 # fontsize=15, fontweight="bold", pad=12)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    handles = [mpatches.Patch(color=cmap[v], label=v) for v in variants]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0),
              fontsize=10, frameon=True, edgecolor="#999999",
              title="dominant ICEKp")
    fig.tight_layout()
    savefig(fig, filename)


def plot_cg_ybt_overview(df, cg_col=None, min_genomes=10, site_col=None,
                         max_lineage=28, drop_empty_lineages=True,
                         cg_fontsize=13, axis_label_fontsize=15,
                         tick_fontsize=12, legend_fontsize=12.5,
                         acq_linewidth=2.8,
                         filename="CG_ybt_ICEKp_overview.png"):
    """
    Replicate Lam et al. 2018 Fig. 4 -- three panels sharing a clonal-group
    y-axis:

      (a) stacked bars  -- ybt lineage frequencies within each CG, coloured by
                           the associated ICEKp structure; the unfilled
                           remainder is the proportion of genomes without ybt
      (b) bubble matrix -- CG x ybt lineage, dot area ~ n genomes, dot colour
                           = associated ICEKp structure
      (c) bars + line   -- n genomes per CG (black bars, log axis) with the
                           number of independent ybt acquisition events
                           overlaid as a red line on a second top axis

    Groups come from `cg_col` (defaults to 'clonal_group' if present, else
    'ST_group', else ST), keeping only groups with >= min_genomes genomes,
    ordered by group size descending.
    """
    if "icekp_variant" not in df.columns:
        print("  [ICEKp] annotate_icekp() has not run; skipping Fig. 4")
        return

    if cg_col is None:
        for c in ("clonal_group", "ST_group", COL_ST):
            if c in df.columns:
                cg_col = c
                break
    if cg_col is None:
        print("  [ICEKp] no clonal group / ST column found; skipping Fig. 4")
        return

    work = df[df[cg_col].notna()].copy()
    work = work[~work[cg_col].astype(str).isin(["Other", "Unassigned", "unknown"])]
    work["ybt_lin_num"] = work["ybt_lineage"].apply(_ybt_lineage_number)

    sizes = work[cg_col].value_counts()
    keep = sizes[sizes >= min_genomes].index.tolist()
    if not keep:
        print(f"  [ICEKp] no groups with >= {min_genomes} genomes; skipping Fig. 4")
        return
    order = sorted(keep, key=lambda g: -sizes[g])
    work = work[work[cg_col].isin(order)]
    n_cg = len(order)
    ypos = {g: i for i, g in enumerate(order)}

    # Panel (b) x-axis. The scheme now defines 28 ybt lineages, but any one
    # cohort carries a small subset -- plotting all 28 leaves most columns
    # empty and squeezes the occupied ones together. drop_empty_lineages
    # keeps only lineages actually observed here (numeric order preserved),
    # which is usually the single biggest readability win on this figure.
    observed = sorted({int(l) for l in work["ybt_lin_num"].dropna().unique()
                       if 1 <= int(l) <= max_lineage})
    if drop_empty_lineages and observed:
        lineages = observed
    else:
        lineages = list(range(1, max_lineage + 1))
    xpos = {l: i for i, l in enumerate(lineages)}

    fig = plt.figure(figsize=(13, max(0.30 * n_cg + 2.6, 5)))
    gs = fig.add_gridspec(1, 4, width_ratios=[3.1, 3.4, 1.05, 2.6], wspace=0.05,
                          left=0.05, right=0.97, top=0.88, bottom=0.14)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1], sharey=ax_a)
    ax_lab = fig.add_subplot(gs[0, 2], sharey=ax_a)
    ax_c = fig.add_subplot(gs[0, 3], sharey=ax_a)

    used_variants = set()

    # ---- panel (a): ybt lineage frequencies --------------------------------
    for g in order:
        sub = work[work[cg_col] == g]
        n = len(sub)
        pos = sub[sub["icekp_variant"] != "none"]
        if pos.empty:
            continue
        combos = (pos.groupby(["ybt_lin_num", "icekp_variant"], dropna=False)
                     .size().reset_index(name="n")
                     .sort_values(["ybt_lin_num", "n"], ascending=[True, False]))
        left = 0.0
        for _, row in combos.iterrows():
            frac = row["n"] / n
            used_variants.add(row["icekp_variant"])
            ax_a.barh(ypos[g], frac, left=left, height=0.72,
                      color=_icekp_fig_color(row["icekp_variant"]),
                      edgecolor="white", linewidth=0.4)
            left += frac

    ax_a.set_xlim(1.0, 0.0)          # inverted: 1.0 at left, 0 at right
    ax_a.set_ylim(n_cg - 0.5, -0.5)
    ax_a.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.tick_params(axis="x", labelsize=tick_fontsize)
    ax_a.set_xlabel("$ybt$ lineage frequencies", fontsize=axis_label_fontsize,
                    fontweight="bold")
    ax_a.tick_params(axis="y", length=0, labelleft=False)
    for s in ("top", "right", "left"):
        ax_a.spines[s].set_visible(False)
    # ax_a.set_title("A", loc="left", fontsize=19, fontweight="bold", pad=10)

    # ---- panel (b): CG x ybt lineage bubbles -------------------------------
    max_n, pts = 1, []
    for g in order:
        sub = work[(work[cg_col] == g) & (work["icekp_variant"] != "none")]
        for (lin, var), grp in sub.groupby(["ybt_lin_num", "icekp_variant"],
                                            dropna=False):
            if lin is None or lin not in xpos:
                continue
            pts.append((xpos[lin], ypos[g], len(grp), var))
            max_n = max(max_n, len(grp))

    for i in range(len(lineages) + 1):
        ax_b.axvline(i - 0.5, color="#d9d9d9", linewidth=0.6, zorder=0)
    for j in range(n_cg + 1):
        ax_b.axhline(j - 0.5, color="#d9d9d9", linewidth=0.6, zorder=0)

    for x, y, n, var in pts:
        # area-proportional: sqrt scaling, 20-420 pt^2
        used_variants.add(var)
        ax_b.scatter(x, y, s=20 + 400 * np.sqrt(n / max_n),
                     color=_icekp_fig_color(var), edgecolor="#666666",
                     linewidth=0.5, zorder=3)

    ax_b.set_xlim(-0.5, len(lineages) - 0.5)
    ax_b.set_xticks(range(len(lineages)))
    ax_b.set_xticklabels([f"*{l}" if l in ICEKP10_LINEAGES else str(l)
                          for l in lineages],
                         fontsize=tick_fontsize if len(lineages) <= 20
                         else tick_fontsize - 2)
    ax_b.set_xlabel("$ybt$ lineages", fontsize=axis_label_fontsize,
                    fontweight="bold")
    ax_b.tick_params(axis="y", length=0, labelleft=False)
    for s in ("top", "right", "left", "bottom"):
        ax_b.spines[s].set_visible(False)
    # ax_b.set_title("B", loc="left", fontsize=19, fontweight="bold", pad=10)
    ax_b.text(0.5, -0.085, "*associated with ICE$Kp$10", transform=ax_b.transAxes,
              ha="center", va="top", fontsize=tick_fontsize - 1, style="italic")

    # ---- central label strip ----------------------------------------------
    ax_lab.set_xlim(0, 1)
    ax_lab.axis("off")
    for g in order:
        ax_lab.text(0.5, ypos[g], str(g), ha="center", va="center",
                    fontsize=cg_fontsize, fontweight="bold")

    # ---- panel (c): genome counts + acquisition events ---------------------
    counts = [sizes[g] for g in order]
    acqs = [count_ybt_acquisitions(work[work[cg_col] == g], site_col)
            for g in order]

    ax_c.barh([ypos[g] for g in order], counts, height=0.72,
              color="#000000", zorder=2)
    ax_c.set_xscale("log")
    lo = 10 ** np.floor(np.log10(max(min(counts), 1)))
    ax_c.set_xlim(lo, max(counts) * 1.6)
    ticks = [t for t in (10, 20, 50, 100, 200, 500, 1000, 2000)
             if lo <= t <= max(counts) * 1.6]
    if ticks:
        ax_c.set_xticks(ticks)
        ax_c.set_xticklabels([str(t) for t in ticks], fontsize=tick_fontsize)
    ax_c.set_xlabel("# Genomes", fontsize=axis_label_fontsize, fontweight="bold")
    ax_c.tick_params(axis="y", length=0, labelleft=False)
    for s in ("top", "right", "left"):
        ax_c.spines[s].set_visible(False)

    ax_c2 = ax_c.twiny()
    ax_c2.plot(acqs, [ypos[g] for g in order], color="#e8112d",
               linewidth=acq_linewidth, solid_capstyle="round", zorder=4)
    ax_c2.set_xlim(0, max(max(acqs), 5) * 1.15)
    ax_c2.set_ylim(n_cg - 0.5, -0.5)   # twiny() does NOT inherit the y-limits
    ax_c2.tick_params(axis="x", colors="#e8112d", labelsize=tick_fontsize)
    ax_c2.set_xlabel("# $Ybt$ acquisitions", fontsize=axis_label_fontsize,
                     fontweight="bold", color="#e8112d")
    ax_c2.spines["top"].set_color("#e8112d")
    for s in ("right", "left", "bottom"):
        ax_c2.spines[s].set_visible(False)
    # ax_c.set_title("C", loc="left", fontsize=19, fontweight="bold", pad=28)

    # ---- shared ICEKp legend ----------------------------------------------
    def _sortkey(v):
        m = re.search(r"(\d+)", v)
        return (0, int(m.group(1))) if m else (1, 0)

    handles = [
        mpatches.Patch(facecolor=_icekp_fig_color(v), edgecolor="#666666",
                       linewidth=0.5, label=_icekp_legend_label(v))
        for v in sorted(used_variants, key=_sortkey)
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.42, 1.0),
               ncol=4, fontsize=legend_fontsize, frameon=False, title="ICE$Kp$:",
               title_fontsize=legend_fontsize + 2, columnspacing=1.4,
               handlelength=1.6)

    savefig(fig, filename)



def plot_icekp_cg_matrix(df, cg_col=None, min_genomes=10, site_col=None,
                         max_cells_label=2,
                         filename="icekp_CG_matrix.png"):
    """
    Compact alternative to the Lam et al. Fig. 4 layout (plot_cg_ybt_overview).

    Same underlying data, three differences that make it both easier to read
    and visually distinct from the published figure:

      1. The matrix axis is ICEKp STRUCTURE, not ybt lineage. A cohort
         typically carries ~10-14 structures but those spread across a
         28-lineage axis, so this is roughly half the columns and far less
         empty space.
      2. ybt lineage is printed as a NUMBER inside each bubble rather than
         encoded as a position on a wide sparse axis -- exact, and readable
         without counting gridlines.
      3. Bubble colour encodes CARGO CLASS (ybt only / ybt + clb /
         ybt + iro + rmpA), so the two structures that actually carry extra
         virulence genes stand out, instead of 22 arbitrary hues.

    Panels: (left) % of each group that is ybt-positive; (centre) the
    CG x ICEKp bubble matrix; (right) genome count on a log axis with the
    ybt acquisition-event count overlaid.

    max_cells_label : if a cell contains more than this many distinct ybt
        lineages, the label collapses to "<first>+<k>" rather than listing
        all of them.
    """
    if "icekp_variant" not in df.columns:
        print("  [ICEKp] annotate_icekp() has not run; skipping ICEKp matrix")
        return

    if cg_col is None:
        for c in ("clonal_group", "ST_group", COL_ST):
            if c in df.columns:
                cg_col = c
                break
    if cg_col is None:
        print("  [ICEKp] no clonal group / ST column found; skipping ICEKp matrix")
        return

    work = df[df[cg_col].notna()].copy()
    work = work[~work[cg_col].astype(str).isin(["Other", "Unassigned", "unknown"])]
    work["ybt_lin_num"] = work["ybt_lineage"].apply(_ybt_lineage_number)

    sizes = work[cg_col].value_counts()
    keep = sizes[sizes >= min_genomes].index.tolist()
    if not keep:
        print(f"  [ICEKp] no groups with >= {min_genomes} genomes; skipping matrix")
        return
    order = sorted(keep, key=lambda g: -sizes[g])
    work = work[work[cg_col].isin(order)]
    n_cg = len(order)
    ypos = {g: i for i, g in enumerate(order)}

    pos = work[work["icekp_variant"] != "none"]
    if pos.empty:
        print("  [ICEKp] no ybt-positive genomes; skipping matrix")
        return

    # Columns: only the structures actually observed, most prevalent first,
    # with "unknown structure" pinned last so it never sits mid-axis.
    var_counts = pos["icekp_variant"].value_counts()
    variants = [v for v in var_counts.index if v != "unknown structure"]
    if "unknown structure" in var_counts.index:
        variants = variants + ["unknown structure"]
    xpos = {v: i for i, v in enumerate(variants)}

    fig = plt.figure(figsize=(max(11, 0.62 * len(variants) + 9),
                              max(0.34 * n_cg + 3.0, 5.5)))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, max(3.2, 0.42 * len(variants)), 2.1],
                          wspace=0.06, left=0.11, right=0.965, top=0.86, bottom=0.16)
    ax_pct = fig.add_subplot(gs[0, 0])
    ax_mat = fig.add_subplot(gs[0, 1], sharey=ax_pct)
    ax_cnt = fig.add_subplot(gs[0, 2], sharey=ax_pct)

    # ---- left: % ybt-positive per group -----------------------------------
    pct_pos = [100 * (work[work[cg_col] == g]["icekp_variant"] != "none").mean()
               for g in order]
    ax_pct.barh([ypos[g] for g in order], pct_pos, height=0.68,
                color="#8fa5b8", edgecolor="white", linewidth=0.5)
    ax_pct.set_xlim(100, 0)                 # inverted so bars grow toward matrix
    ax_pct.set_ylim(n_cg - 0.5, -0.5)
    ax_pct.set_xticks([0, 50, 100])
    ax_pct.set_xlabel("% $ybt$+", fontsize=11, fontweight="bold")
    ax_pct.set_yticks(range(n_cg))
    ax_pct.set_yticklabels(order, fontsize=10, fontweight="bold")
    ax_pct.tick_params(axis="y", length=0)
    for s in ("top", "right", "left"):
        ax_pct.spines[s].set_visible(False)

    # ---- centre: CG x ICEKp bubble matrix ----------------------------------
    for i in range(len(variants) + 1):
        ax_mat.axvline(i - 0.5, color="#ececec", linewidth=0.6, zorder=0)
    for j in range(n_cg + 1):
        ax_mat.axhline(j - 0.5, color="#ececec", linewidth=0.6, zorder=0)

    cells = []
    for (g, v), grp in pos.groupby([cg_col, "icekp_variant"]):
        if g not in ypos or v not in xpos:
            continue
        lins = sorted({int(l) for l in grp["ybt_lin_num"].dropna().unique()})
        cells.append((xpos[v], ypos[g], len(grp), v, lins))
    max_n = max(c[2] for c in cells) if cells else 1

    for x, y, n, v, lins in cells:
        cargo = ICEKP_CARGO.get(v, DEFAULT_CARGO)
        col = CARGO_COLORS.get(cargo, "#bbbbbb")
        ax_mat.scatter(x, y, s=150 + 700 * np.sqrt(n / max_n), color=col,
                       edgecolor="#444444", linewidth=0.6, zorder=3)
        if lins:
            if len(lins) <= max_cells_label:
                txt = ",".join(str(l) for l in lins)
            else:
                txt = f"{lins[0]}+{len(lins) - 1}"
            r, gg, b = mcolors.to_rgb(col)
            lum = 0.299 * r + 0.587 * gg + 0.114 * b
            ax_mat.text(x, y, txt, ha="center", va="center",
                        fontsize=7 if len(txt) > 3 else 8, fontweight="bold",
                        color="white" if lum < 0.55 else "#1a1a1a", zorder=4)

    ax_mat.set_xlim(-0.5, len(variants) - 0.5)
    ax_mat.set_xticks(range(len(variants)))
    ax_mat.set_xticklabels([v.replace("ICEKp", "ICE$Kp$").replace("unknown structure", "unknown")
                            for v in variants], rotation=45, ha="right", fontsize=10,
                           fontweight="bold")
    ax_mat.tick_params(axis="y", length=0, labelleft=False)
    for s in ("top", "right", "left", "bottom"):
        ax_mat.spines[s].set_visible(False)
    ax_mat.set_xlabel("ICE$Kp$ structural variant   "
                      "(numbers in bubbles = $ybt$ lineage)",
                      fontsize=11.5, fontweight="bold")

    # ---- right: genome count + acquisition events --------------------------
    counts = [sizes[g] for g in order]
    acqs = [count_ybt_acquisitions(work[work[cg_col] == g], site_col) for g in order]

    ax_cnt.barh([ypos[g] for g in order], counts, height=0.68,
                color="#2b2b2b", zorder=2)
    ax_cnt.set_xscale("log")
    lo = 10 ** np.floor(np.log10(max(min(counts), 1)))
    ax_cnt.set_xlim(lo, max(counts) * 1.6)
    ticks = [t for t in (10, 20, 50, 100, 200, 500, 1000, 2000)
             if lo <= t <= max(counts) * 1.6]
    if ticks:
        ax_cnt.set_xticks(ticks)
        ax_cnt.set_xticklabels([str(t) for t in ticks], fontsize=10)
    ax_cnt.set_xlabel("# genomes", fontsize=11.5, fontweight="bold")
    ax_cnt.tick_params(axis="y", length=0, labelleft=False)
    for s in ("top", "right", "left"):
        ax_cnt.spines[s].set_visible(False)

    ax_cnt2 = ax_cnt.twiny()
    ax_cnt2.plot(acqs, [ypos[g] for g in order], color="#c1121f", linewidth=1.6,
                 marker="o", markersize=3, zorder=4)
    ax_cnt2.set_xlim(0, max(max(acqs), 5) * 1.15)
    ax_cnt2.set_ylim(n_cg - 0.5, -0.5)   # twiny() does NOT inherit the y-limits
    ax_cnt2.tick_params(axis="x", colors="#c1121f", labelsize=10)
    ax_cnt2.set_xlabel("# independent $ybt$ acquisitions (lower bound)",
                       fontsize=10.5, fontweight="bold", color="#c1121f")
    ax_cnt2.spines["top"].set_color("#c1121f")
    for s in ("right", "left", "bottom"):
        ax_cnt2.spines[s].set_visible(False)

    # ---- legends -----------------------------------------------------------
    cargo_present = [c for c in ("ybt only", "ybt + clb", "ybt + iro + rmpA")
                     if any(ICEKP_CARGO.get(v, DEFAULT_CARGO) == c for v in variants)]
    cargo_handles = [plt.Line2D([], [], marker="o", linestyle="",
                                markerfacecolor=CARGO_COLORS[c],
                                markeredgecolor="#444444", markersize=11, label=c)
                     for c in cargo_present]
    leg = fig.legend(handles=cargo_handles, loc="upper left",
                     bbox_to_anchor=(0.11, 0.995), ncol=len(cargo_handles),
                     fontsize=10.5, frameon=False, title="ICE$Kp$ cargo",
                     title_fontsize=11.5, columnspacing=1.6)
    fig.add_artist(leg)

    size_vals = sorted({1, max(2, int(max_n ** 0.5)), int(max_n)})
    size_handles = [plt.Line2D([], [], marker="o", linestyle="", color="#9a9a9a",
                               markersize=np.sqrt(150 + 700 * np.sqrt(v / max_n)) / 2.0,
                               label=str(v)) for v in size_vals]
    fig.legend(handles=size_handles, loc="upper right", bbox_to_anchor=(0.965, 0.995),
               ncol=len(size_handles), fontsize=10.5, frameon=False,
               title="genomes per cell", title_fontsize=11.5, columnspacing=1.8)

    savefig(fig, filename)


# ============================================================================
# CONVERGENCE (resistance score vs virulence score)
# ============================================================================
# Two complementary figures on the Wyres 2019 / Lam 2021 / Huang 2025
# convergence framework:
#
#   plot_convergence_lattice()  genome-level. Every genome sits at its EXACT
#                               (resistance, virulence) score -- no averaging,
#                               no jitter -- so the convergence quadrant count
#                               is exact. Read this one first.
#   plot_convergence_scatter()  ST-level. One point per ST at its MEAN scores,
#                               for seeing which lineages sit where.
#
# The convergence quadrant uses the same thresholds as classify_pathotype()
# above -- resistance_score >= 1 AND virulence_score >= 3 -- so the shaded
# region and the "Convergent" category can never disagree.
#
# IMPORTANT -- why the ST-level figure rings some points:
# An ST's MEAN score is not its genomes' scores. An ST that is mostly
# carbapenemase-only but contains a handful of aerobactin-positive genomes has
# a mean below the virulence threshold, so it plots OUTSIDE the quadrant while
# genuinely containing convergent isolates (ST11 and ST147 both behave this way
# in African collections). Averaging hides exactly the genomes this analysis
# exists to find. plot_convergence_scatter() therefore draws a purple ring
# around any ST with >= 1 convergent GENOME, whatever its mean, and always
# labels it -- so the figure and convergence_by_ST.tsv agree.

CONVERGENCE_RES_MIN = 1   # resistance_score >= this
CONVERGENCE_VIR_MIN = 3   # virulence_score >= this
CONVERGENCE_SHADE = "#7b2d8e"


def _convergence_offsets(k, radius=0.055):
    """
    Deterministic fan-out for points sharing identical coordinates.

    Score means collide constantly (many STs sit at exactly 0,0), and random
    jitter would move points between runs. This places k coincident points on a
    small circle instead, so the figure is reproducible and no ST is hidden.
    """
    if k == 1:
        return [(0.0, 0.0)]
    r = radius * (1 + 0.35 * (k > 6))
    return [(r * np.cos(2 * np.pi * i / k), r * np.sin(2 * np.pi * i / k))
            for i in range(k)]


def summarize_convergence(df, group_col=None):
    """
    Shared aggregation behind both convergence figures and the exported TSV.

    Returns (work, agg):
      work  per-genome frame with a boolean is_convergent column
      agg   per-ST frame: n_genomes, mean/max scores, n_convergent_genomes,
            has_convergent, and a pathotype derived from the MEAN scores
    """
    group_col = group_col or COL_ST
    if group_col not in df.columns:
        return None, None

    work = df[df[group_col].notna()].copy()
    work[COL_RES_SCORE] = pd.to_numeric(work[COL_RES_SCORE], errors="coerce")
    work[COL_VIR_SCORE] = pd.to_numeric(work[COL_VIR_SCORE], errors="coerce")
    work = work.dropna(subset=[COL_RES_SCORE, COL_VIR_SCORE])
    if work.empty:
        return None, None

    work["is_convergent"] = ((work[COL_RES_SCORE] >= CONVERGENCE_RES_MIN) &
                             (work[COL_VIR_SCORE] >= CONVERGENCE_VIR_MIN))

    agg = (work.groupby(group_col)
               .agg(n_genomes=(COL_RES_SCORE, "size"),
                    res_mean=(COL_RES_SCORE, "mean"),
                    vir_mean=(COL_VIR_SCORE, "mean"),
                    res_max=(COL_RES_SCORE, "max"),
                    vir_max=(COL_VIR_SCORE, "max"),
                    n_convergent_genomes=("is_convergent", "sum"))
               .reset_index())
    agg["has_convergent"] = agg["n_convergent_genomes"] > 0
    agg["pathotype"] = agg.apply(
        lambda r: classify_pathotype({COL_VIR_SCORE: r["vir_mean"],
                                      COL_RES_SCORE: r["res_mean"]}), axis=1)
    return work, agg.sort_values("n_genomes", ascending=False)


def _draw_convergence_panel_a(ax_a, work):
    """Draw the exact-score convergence lattice (panel A) onto the given
    Axes. Shared by plot_convergence_lattice() (combined figure) and
    plot_convergence_panel_a() (standalone figure)."""
    ax_a.add_patch(mpatches.Rectangle(
        (CONVERGENCE_RES_MIN - 0.5, CONVERGENCE_VIR_MIN - 0.5),
        4.0 - CONVERGENCE_RES_MIN, 6.0 - CONVERGENCE_VIR_MIN,
        facecolor=CONVERGENCE_SHADE, alpha=0.10, edgecolor=CONVERGENCE_SHADE,
        linewidth=1.2, linestyle="--", zorder=0))

    grid = (work.groupby([COL_RES_SCORE, COL_VIR_SCORE]).size()
                .reset_index(name="n"))
    max_n = grid["n"].max() if len(grid) else 1
    for _, row in grid.iterrows():
        r, v, n = row[COL_RES_SCORE], row[COL_VIR_SCORE], row["n"]
        cargo_path = classify_pathotype({COL_VIR_SCORE: v, COL_RES_SCORE: r})
        size = 260 + 2600 * np.sqrt(n / max_n)
        ax_a.scatter(r, v, s=size, color=PATHOTYPE_COLORS.get(cargo_path, "#bbbbbb"),
                     edgecolor="#333333", linewidth=0.8, alpha=0.9, zorder=3)
        rr, gg, bb = mcolors.to_rgb(PATHOTYPE_COLORS.get(cargo_path, "#bbbbbb"))
        lum = 0.299 * rr + 0.587 * gg + 0.114 * bb
        ax_a.text(r, v, f"{int(n)}", ha="center", va="center",
                  fontsize=9 if n < 1000 else 8, fontweight="bold",
                  color="white" if lum < 0.55 else "#1a1a1a", zorder=4)

    ax_a.set_xlim(-0.6, 3.6)
    ax_a.set_ylim(-0.6, 5.6)
    ax_a.set_xticks(range(4))
    ax_a.set_yticks(range(6))
    ax_a.tick_params(labelsize=11)
    ax_a.set_xlabel("Resistance score", fontsize=12, fontweight="bold")
    ax_a.set_ylabel("Virulence score", fontsize=12, fontweight="bold")
    ax_a.grid(True, linewidth=0.4, color="#eeeeee", zorder=0)
    ax_a.set_axisbelow(True)
    for s in ("top", "right"):
        ax_a.spines[s].set_visible(False)
    n_conv = int(work["is_convergent"].sum())
    # ax_a.set_title(f"A   Genomes by exact score  (n = {len(work)})",
                   # loc="left", fontsize=13.5, fontweight="bold", pad=12)
    ax_a.text(3.45, 5.42, f"Convergence\n{n_conv} genomes "
                          f"({100 * n_conv / len(work):.1f}%)",
              ha="right", va="top", fontsize=10.5, fontweight="bold",
              color=CONVERGENCE_SHADE, zorder=5)

    path_handles = [mpatches.Patch(color=PATHOTYPE_COLORS[p], label=p)
                    for p in ("Convergent", "hvKp", "MDR", "Unassigned")]
    ax_a.legend(handles=path_handles, loc="upper left", bbox_to_anchor=(0.0, -0.12),
                ncol=4, fontsize=10, frameon=False, title=None)


def _draw_convergence_panel_b(ax_b, conv_sts, group_col):
    """Draw the 'STs ranked by convergent-genome count' bar chart (panel B)
    onto the given Axes. Shared by plot_convergence_lattice() (combined
    figure) and plot_convergence_panel_b() (standalone figure)."""
    y = np.arange(len(conv_sts))
    ax_b.barh(y, conv_sts["n_genomes"], height=0.68, color="#e2e2e2",
              label="all genomes in ST", zorder=2)
    ax_b.barh(y, conv_sts["n_convergent_genomes"], height=0.68,
              color=CONVERGENCE_SHADE, label="convergent genomes", zorder=3)
    for i, (_, r) in enumerate(conv_sts.iterrows()):
        ax_b.text(r["n_genomes"] * 1.03, i,
                  f"{int(r['n_convergent_genomes'])}/{int(r['n_genomes'])}",
                  va="center", fontsize=9.5, fontweight="bold")
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(conv_sts[group_col], fontsize=10.5, fontweight="bold")
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, conv_sts["n_genomes"].max() * 1.25)
    ax_b.set_xlabel("# genomes", fontsize=12, fontweight="bold")
    ax_b.tick_params(axis="y", length=0)
    for s in ("top", "right", "left"):
        ax_b.spines[s].set_visible(False)
    # ax_b.set_title("B   Sequence types containing convergent genomes",
                   # loc="left", fontsize=13.5, fontweight="bold", pad=12)
    ax_b.legend(loc="lower right", fontsize=10, frameon=False)


def plot_convergence_panel_a(df, group_col=None,
                             filename="convergence_lattice_panel_a.png"):
    """Standalone version of panel (a) only -- the exact-score convergence
    lattice -- saved as its own PNG so it can be reused/recombined into a
    different multi-panel figure later."""
    group_col = group_col or COL_ST
    work, agg = summarize_convergence(df, group_col)
    if work is None:
        print("  [convergence] no genomes with both scores; skipping panel A")
        return

    fig, ax_a = plt.subplots(figsize=(7.5, 6.5))
    fig.subplots_adjust(left=0.12, right=0.96, top=0.90, bottom=0.13)
    _draw_convergence_panel_a(ax_a, work)
    savefig(fig, filename)


def plot_convergence_panel_b(df, group_col=None, top_n_st=15,
                             filename="convergence_lattice_panel_b.png"):
    """Standalone version of panel (b) only -- STs ranked by convergent-
    genome count -- saved as its own PNG so it can be reused/recombined
    into a different multi-panel figure later."""
    group_col = group_col or COL_ST
    work, agg = summarize_convergence(df, group_col)
    if work is None:
        print("  [convergence] no genomes with both scores; skipping panel B")
        return

    conv_sts = (agg[agg["has_convergent"]]
                .sort_values(["n_convergent_genomes", "n_genomes"],
                             ascending=[False, False])
                .head(top_n_st))
    if conv_sts.empty:
        print("  [convergence] no STs with convergent genomes; skipping panel B")
        return

    fig, ax_b = plt.subplots(
        figsize=(9, max(6.5, 0.34 * max(len(conv_sts), 8) + 3.2)))
    fig.subplots_adjust(left=0.20, right=0.96, top=0.90, bottom=0.13)
    _draw_convergence_panel_b(ax_b, conv_sts, group_col)
    savefig(fig, filename)


def plot_convergence_lattice(df, group_col=None, top_n_st=15,
                             filename="convergence_lattice.png"):
    """
    Genome-level convergence figure -- the one to trust for counts.

    (a) Every (resistance, virulence) score combination is a lattice cell;
        bubble area is the number of GENOMES with exactly those scores, and
        the printed number is that count. Nothing is averaged, so the genomes
        inside the shaded quadrant ARE the convergent genomes.
    (b) Sequence types ranked by convergent-genome count, drawn against their
        total size so you can see whether an ST is wholly convergent or has a
        convergent subpopulation. These are the same numbers as the
        n_convergent_genomes column of convergence_by_ST.tsv.

    This combined two-panel figure is built from the same drawing helpers
    (_draw_convergence_panel_a / _draw_convergence_panel_b) used by the
    standalone plot_convergence_panel_a() / plot_convergence_panel_b(),
    so all three stay visually consistent.
    """
    group_col = group_col or COL_ST
    work, agg = summarize_convergence(df, group_col)
    if work is None:
        print("  [convergence] no genomes with both scores; skipping lattice")
        return

    conv_sts = (agg[agg["has_convergent"]]
                .sort_values(["n_convergent_genomes", "n_genomes"],
                             ascending=[False, False])
                .head(top_n_st))

    has_panel_b = not conv_sts.empty
    fig = plt.figure(figsize=(15 if has_panel_b else 9,
                              max(6.5, 0.34 * max(len(conv_sts), 8) + 3.2)))
    gs = fig.add_gridspec(1, 2 if has_panel_b else 1,
                          width_ratios=[1.25, 1] if has_panel_b else [1],
                          wspace=0.30, left=0.07, right=0.97,
                          top=0.88, bottom=0.13)
    ax_a = fig.add_subplot(gs[0, 0])
    _draw_convergence_panel_a(ax_a, work)

    if has_panel_b:
        ax_b = fig.add_subplot(gs[0, 1])
        _draw_convergence_panel_b(ax_b, conv_sts, group_col)

    savefig(fig, filename)





def plot_convergence_scatter(df, group_col=None, min_genomes=10, label_top_n=10,
                             filename="convergence_scatter.png"):
    """
    ST-level convergence scatter: one point per ST at its MEAN scores.

    min_genomes declutters the bulk, but is NOT applied to STs that matter
    here: any ST containing >= 1 convergent genome, and any hvKp ST, is drawn
    and labelled however small it is. Convergent lineages are usually rare, so
    a naive size filter would empty the quadrant.

    Points are ringed in purple when the ST contains convergent genomes, which
    includes STs whose mean lands outside the quadrant -- see the section
    header for why those two things differ.
    """
    group_col = group_col or COL_ST
    work, agg = summarize_convergence(df, group_col)
    if work is None:
        print("  [convergence] no genomes with both scores; skipping scatter")
        return

    keep = ((agg["n_genomes"] >= min_genomes) | agg["has_convergent"]
            | (agg["pathotype"] == "hvKp"))
    n_hidden = int((~keep).sum())
    agg_plot = agg[keep].copy()
    if agg_plot.empty:
        print("  [convergence] nothing left to plot; skipping scatter")
        return

    fig, ax = plt.subplots(figsize=(11, 7.8))

    ax.add_patch(mpatches.Rectangle(
        (CONVERGENCE_RES_MIN - 0.5, CONVERGENCE_VIR_MIN - 0.5),
        3.5 - (CONVERGENCE_RES_MIN - 0.5), 5.5 - (CONVERGENCE_VIR_MIN - 0.5),
        facecolor=CONVERGENCE_SHADE, alpha=0.09, edgecolor=CONVERGENCE_SHADE,
        linewidth=1.1, linestyle="--", zorder=0))
    ax.text(3.42, 5.38, "Convergence\n(MDR + hypervirulent)", ha="right",
            va="top", fontsize=11, fontweight="bold", color=CONVERGENCE_SHADE,
            zorder=1)
    ax.axvline(CONVERGENCE_RES_MIN - 0.5, color="#cccccc", linewidth=0.9,
               linestyle=":", zorder=0)
    ax.axhline(CONVERGENCE_VIR_MIN - 0.5, color="#cccccc", linewidth=0.9,
               linestyle=":", zorder=0)

    max_n = agg_plot["n_genomes"].max()
    buckets = {}
    for idx, r in agg_plot.iterrows():
        buckets.setdefault((round(r["res_mean"], 3), round(r["vir_mean"], 3)),
                           []).append(idx)
    coords, offs = {}, {}
    for (x, y), idxs in buckets.items():
        for (dx, dy), idx in zip(_convergence_offsets(len(idxs)), idxs):
            coords[idx] = (x + dx, y + dy)
            offs[idx] = (dx, dy)

    for idx, r in agg_plot.iterrows():
        x, y = coords[idx]
        ringed = bool(r["has_convergent"])
        ax.scatter(x, y, s=45 + 300 * np.sqrt(r["n_genomes"] / max_n),
                   color=PATHOTYPE_COLORS.get(r["pathotype"], "#bbbbbb"),
                   edgecolor=CONVERGENCE_SHADE if ringed else "#333333",
                   linewidth=2.4 if ringed else 0.7,
                   alpha=0.9, zorder=5 if ringed else 3)

    # label every convergent-containing ST, every hvKp ST, plus the biggest
    to_label = agg_plot[agg_plot["has_convergent"]
                        | (agg_plot["pathotype"] == "hvKp")]
    to_label = pd.concat([to_label, agg_plot.head(label_top_n)]).drop_duplicates()

    for idx, r in to_label.iterrows():
        x, y = coords[idx]
        dx, dy = offs[idx]
        # push the label radially outward from the fan centre, so labels on a
        # shared coordinate splay apart instead of stacking on one another
        mag = (dx * dx + dy * dy) ** 0.5
        if mag == 0:
            xytext, ha, va = (0, 12), "center", "bottom"
        else:
            nx, ny = dx / mag, dy / mag
            xytext = (nx * 17, ny * 17)
            ha = "center" if abs(nx) < 0.45 else ("left" if nx > 0 else "right")
            va = "center" if abs(ny) < 0.45 else ("bottom" if ny > 0 else "top")
        ax.annotate(str(r[group_col]), (x, y), textcoords="offset points",
                    xytext=xytext, ha=ha, va=va, fontsize=8.5,
                    fontweight="bold", zorder=6)

    ax.set_xlim(-0.55, 3.55)
    ax.set_ylim(-0.55, 5.55)
    ax.set_xticks(range(4))
    ax.set_yticks(range(6))
    ax.tick_params(labelsize=11)
    # Short axis labels: the full score key used to run wider than the axes and
    # got clipped at the figure edge once the legends took the right-hand 20%.
    # The key now lives in the footnote below, which has the full figure width.
    ax.set_xlabel("Mean resistance score", fontsize=13, fontweight="bold")
    ax.set_ylabel("Mean virulence score", fontsize=13, fontweight="bold")
    # ax.set_title("Antimicrobial resistance vs virulence by sequence type",
                 # loc="left", fontsize=16, fontweight="bold", pad=14)
    ax.grid(True, linewidth=0.4, color="#eeeeee", zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    order = [p for p in ("Convergent", "hvKp", "MDR", "Unassigned")
             if p in set(agg_plot["pathotype"])]
    path_handles = [plt.Line2D([], [], marker="o", linestyle="",
                               markerfacecolor=PATHOTYPE_COLORS[p],
                               markeredgecolor="#333333", markersize=10, label=p)
                    for p in order]
    path_handles.append(plt.Line2D([], [], marker="o", linestyle="",
                                   markerfacecolor="white",
                                   markeredgecolor=CONVERGENCE_SHADE,
                                   markeredgewidth=2.4, markersize=10,
                                   label="contains convergent\ngenome(s)"))
    leg1 = ax.legend(handles=path_handles, loc="upper left",
                     bbox_to_anchor=(1.02, 1.0), fontsize=10, frameon=True,
                     edgecolor="#999999", title="Pathotype (by mean score)",
                     title_fontsize=10.5)
    ax.add_artist(leg1)

    size_vals = sorted({1, max(1, int(max_n ** 0.5)), int(max_n)})
    size_handles = [plt.Line2D([], [], marker="o", linestyle="", color="#888888",
                               markersize=np.sqrt(45 + 300 * np.sqrt(v / max_n)) / 1.6,
                               label=f"{v}") for v in size_vals]
    ax.legend(handles=size_handles, loc="upper left", bbox_to_anchor=(1.02, 0.52),
              fontsize=10, frameon=True, edgecolor="#999999", title="Genomes per ST",
              title_fontsize=10.5, labelspacing=1.4, borderpad=1.0)

    n_conv_gen = int(work["is_convergent"].sum())
    key = ("Resistance score: 0 = no ESBL/carbapenemase, 1 = ESBL, "
           "2 = carbapenemase, 3 = carbapenemase + colistin.   "
           "Virulence score: 0 = none \u2192 5 = ybt + clb + iuc.")
    note = (f"n = {len(work)} genomes across {len(agg)} STs; "
            f"{len(agg_plot)} STs drawn "
            f"(\u2265{min_genomes} genomes, plus all convergent/hvKp STs)")
    if n_hidden:
        note += f", {n_hidden} smaller STs omitted"
    note += (f".  {n_conv_gen} convergent genomes in "
             f"{int(agg['has_convergent'].sum())} STs.")
    ax.text(0, -0.115, key, transform=ax.transAxes, fontsize=9.5,
            color="#444444")
    ax.text(0, -0.165, note, transform=ax.transAxes, fontsize=9.5,
            style="italic", color="#555555")

    # subplots_adjust rather than tight_layout: the two right-hand legends sit
    # outside the axes, and tight_layout's bbox pass was shrinking the axes
    # until the (long) x label overflowed the canvas.
    fig.subplots_adjust(left=0.085, right=0.775, top=0.92, bottom=0.20)
    savefig(fig, filename)

    # ---- companion table (all STs, unfiltered) -----------------------------
    agg_out = agg[[group_col, "n_genomes", "res_mean", "vir_mean", "res_max",
                   "vir_max", "n_convergent_genomes", "has_convergent",
                   "pathotype"]].copy()
    agg_out[["res_mean", "vir_mean"]] = agg_out[["res_mean", "vir_mean"]].round(3)
    agg_out.to_csv(os.path.join(OUTPUT_DIR, "convergence_by_ST.tsv"),
                   sep="\t", index=False)

    print(f"\n[convergence] {n_conv_gen}/{len(work)} genomes convergent "
          f"(resistance_score >= {CONVERGENCE_RES_MIN} AND "
          f"virulence_score >= {CONVERGENCE_VIR_MIN})")
    conv_agg = agg[agg["has_convergent"]].sort_values("n_convergent_genomes",
                                                      ascending=False)
    if not conv_agg.empty:
        print("[convergence] STs containing convergent genomes "
              "(ringed in the figure):")
        print(conv_agg[[group_col, "n_convergent_genomes", "n_genomes",
                        "pathotype"]].head(25).to_string(index=False))
        outside = conv_agg[conv_agg["pathotype"] != "Convergent"]
        if not outside.empty:
            print(f"  note: {len(outside)} of these plot OUTSIDE the quadrant "
                  f"because their MEAN scores fall below threshold "
                  f"({', '.join(map(str, outside[group_col].head(8)))})")
    else:
        print("[convergence] no convergent genomes -- an empty quadrant is "
              "itself the result worth reporting")
    print("[convergence] wrote convergence_by_ST.tsv")
    return agg_out


# ============================================================================
# ICEKp TRANSMISSION / ACQUISITION STATISTICS
# ============================================================================
# The numbers behind the "Transmission of ICEKp in the K. pneumoniae host
# population" style of reporting (Lam et al. 2018, Microb Genom 4:e000196).
#
# An ACQUISITION EVENT is a unique combination of ICEKp structure + chromosomal
# ST + integration site. Kleborate does not report the integration site, so
# without a site column this collapses to unique (structure, ST) pairs -- which
# is the CONSERVATIVE estimate the paper also reports, and a genuine lower
# bound: one structure integrated at two sites in the same ST counts once here.
# Supply site_col once you have sites from mapping against ICEKp references and
# both estimates are reported.
#
# Statistics produced:
#   - acquisition-event counts (conservative, and site-aware if available)
#   - host breadth per ICEKp variant (how many distinct STs carry it)
#   - variants restricted to a single host ST
#   - STs carrying >1 structure/site, i.e. evidence of repeated integration
#   - proportion of acquisition events seen in only one genome
#   - clonal groups above a size threshold with >= 1 acquisition
#   - YbST diversity within multi-genome acquisition events (in situ
#     diversification vs recent acquisition)
#   - the sampling regression: acquisitions per ST vs genomes per ST

COL_YBST = "YbST"


def _icekp_event_frame(df, st_col=None, site_col=None):
    """ybt-positive genomes with an `acquisition_event` key attached."""
    st_col = st_col or COL_ST
    pos = df[(df["icekp_variant"] != "none") & df[st_col].notna()].copy()
    if pos.empty:
        return pos, st_col, False
    use_site = bool(site_col and site_col in pos.columns)
    if use_site:
        pos["acquisition_event"] = (pos["icekp_variant"].astype(str) + "|"
                                    + pos[st_col].astype(str) + "|"
                                    + pos[site_col].astype(str))
    else:
        pos["acquisition_event"] = (pos["icekp_variant"].astype(str) + "|"
                                    + pos[st_col].astype(str))
    return pos, st_col, use_site


def _loglinear_fit(x_counts, y_values):
    """
    Least-squares fit of y against log10(x), returning (slope, intercept, r2,
    p_value, n). p_value uses a two-sided t-test on the correlation; if SciPy
    is unavailable it comes back as NaN and only R^2 is reported.
    """
    x = np.log10(np.asarray(x_counts, dtype=float))
    y = np.asarray(y_values, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 3 or np.allclose(x, x[0]):
        return np.nan, np.nan, np.nan, np.nan, n
    slope, intercept = np.polyfit(x, y, 1)
    r = np.corrcoef(x, y)[0, 1]
    r2 = r ** 2
    try:
        from scipy import stats as _st
        t = r * np.sqrt((n - 2) / max(1 - r2, 1e-300))
        p = 2 * _st.t.sf(abs(t), n - 2)
    except Exception:
        p = np.nan
    return slope, intercept, r2, p, n


def report_icekp_transmission(df, st_col=None, cg_col=None, site_col=None,
                              min_genomes=None, top_n=25):
    """Console + TSV report of ICEKp acquisition and host distribution."""
    st_col = st_col or COL_ST
    min_genomes = MIN_GENOMES_PER_ST if min_genomes is None else min_genomes
    if cg_col is None:
        cg_col = "clonal_group" if "clonal_group" in df.columns else st_col

    if "icekp_variant" not in df.columns:
        print("  [ICEKp] annotate_icekp() has not run; skipping transmission report")
        return None

    pos, st_col, use_site = _icekp_event_frame(df, st_col, site_col)
    print("\n" + "=" * 72)
    print("ICEKp TRANSMISSION / ACQUISITION")
    print("=" * 72)
    if pos.empty:
        print("No ybt-positive genomes -- nothing to report.")
        return None

    # ---- acquisition-event counts -----------------------------------------
    n_cons = pos[["icekp_variant", st_col]].astype(str).drop_duplicates().shape[0]
    if use_site:
        n_full = pos[["icekp_variant", st_col, site_col]].astype(str) \
                    .drop_duplicates().shape[0]
        print(f"Unique (ICEKp structure, ST, integration site) combinations: {n_full}")
        print(f"  -- probable distinct ybt acquisition events")
        print(f"Unique (ICEKp structure, ST) combinations: {n_cons}")
        print(f"  -- conservative estimate (ICEKp may migrate between sites "
              f"after initial integration)")
    else:
        print(f"Unique (ICEKp structure, ST) combinations: {n_cons}")
        print("  -- conservative estimate. No integration-site column supplied, "
              "so the\n     site-aware (higher) estimate cannot be computed; "
              "pass site_col once\n     sites are available from mapping "
              "against the ICEKp references.")

    # ---- host breadth per variant -----------------------------------------
    breadth = (pos.groupby("icekp_variant")
                  .agg(n_host_STs=(st_col, "nunique"),
                       n_genomes=(st_col, "size"),
                       n_events=("acquisition_event", "nunique"))
                  .reset_index()
                  .sort_values(["n_host_STs", "n_genomes"], ascending=False))
    breadth["pct_of_ybt_positive"] = (100 * breadth["n_genomes"] / len(pos)).round(2)
    print(f"\nHost breadth per ICEKp variant (distinct chromosomal STs):")
    print(breadth.head(top_n).to_string(index=False))
    breadth.to_csv(os.path.join(OUTPUT_DIR, "icekp_host_breadth.tsv"),
                   sep="\t", index=False)

    widest = breadth.iloc[0]
    print(f"\n  most widely distributed: {widest['icekp_variant']} "
          f"({int(widest['n_host_STs'])} chromosomal STs)")
    single = breadth[breadth["n_host_STs"] == 1]
    if not single.empty:
        print(f"  restricted to a single host ST ({len(single)} variants):")
        for _, r in single.iterrows():
            hosts = pos.loc[pos["icekp_variant"] == r["icekp_variant"], st_col]
            print(f"    {r['icekp_variant']:<20} {hosts.iloc[0]}, "
                  f"n={int(r['n_genomes'])}")

    # ---- host breadth per variant, by clonal group -------------------------
    cg_breadth = None
    if cg_col in pos.columns:
        cg_breadth = (pos.groupby("icekp_variant")
                         .agg(n_host_CGs=(cg_col, "nunique"),
                              n_genomes=(cg_col, "size"),
                              n_events=("acquisition_event", "nunique"))
                         .reset_index()
                         .sort_values(["n_host_CGs", "n_genomes"], ascending=False))
        cg_breadth["pct_of_ybt_positive"] = (100 * cg_breadth["n_genomes"] / len(pos)).round(2)
        print(f"\nHost breadth per ICEKp variant (distinct clonal groups):")
        print(cg_breadth.head(top_n).to_string(index=False))
        cg_breadth.to_csv(os.path.join(OUTPUT_DIR, "icekp_host_breadth_by_CG.tsv"),
                          sep="\t", index=False)


    # ---- STs with evidence of repeated integration -------------------------
    per_st = (pos.groupby(st_col)
                 .agg(n_genomes=("icekp_variant", "size"),
                      n_structures=("icekp_variant", "nunique"),
                      n_events=("acquisition_event", "nunique"))
                 .reset_index())
    if use_site:
        per_st = per_st.merge(
            pos.groupby(st_col)[site_col].nunique().rename("n_sites").reset_index(),
            on=st_col, how="left")
        multi = per_st[(per_st["n_structures"] > 1) | (per_st["n_sites"] > 1)]
    else:
        multi = per_st[per_st["n_structures"] > 1]
    print(f"\nSTs with multiple ICEKp structures"
          f"{' and/or integration sites' if use_site else ''}: {len(multi)}"
          f"  -- indicative of repeated integration within the clone's history")
    per_st.sort_values("n_events", ascending=False).to_csv(
        os.path.join(OUTPUT_DIR, "icekp_events_by_ST.tsv"), sep="\t", index=False)

    # ---- singleton acquisition events --------------------------------------
    ev_sizes = pos["acquisition_event"].value_counts()
    n_singleton = int((ev_sizes == 1).sum())
    print(f"\nAcquisition events seen in only one genome: "
          f"{n_singleton}/{len(ev_sizes)} ({100 * n_singleton / len(ev_sizes):.0f}%)")

    # ---- clonal-group coverage ---------------------------------------------
    if cg_col in df.columns:
        cg_all = df[~df[cg_col].astype(str).isin(["Unassigned", "unknown", "Other"])]
        cg_sizes = cg_all[cg_col].value_counts()
        big = cg_sizes[cg_sizes >= min_genomes].index.tolist()
        with_acq = [g for g in big
                    if (cg_all.loc[cg_all[cg_col] == g, "icekp_variant"] != "none").any()]
        without = [g for g in big if g not in with_acq]
        if big:
            print(f"\nClonal groups with >= {min_genomes} genomes: {len(big)}; "
                  f"{len(with_acq)} ({100 * len(with_acq) / len(big):.0f}%) include "
                  f">= 1 ICEKp acquisition")
            if without:
                print(f"  no ICEKp detected in: {', '.join(map(str, without))}")
                print("  (check whether these are dominated by a single localised "
                      "cluster --\n   narrow sampling, not true absence, is the "
                      "usual explanation)")

    # ---- YbST diversity within acquisition events --------------------------
    if COL_YBST in pos.columns:
        yb = pos.copy()
        yb["_ybst"] = pd.to_numeric(yb[COL_YBST], errors="coerce")
        yb = yb[yb["_ybst"].notna() & (yb["_ybst"] > 0)]
        if not yb.empty:
            ev = (yb.groupby("acquisition_event")
                    .agg(n_genomes=("_ybst", "size"),
                         n_ybst=("_ybst", "nunique")).reset_index())
            multi_g = ev[ev["n_genomes"] > 1]
            if not multi_g.empty:
                n_div = int((multi_g["n_ybst"] > 1).sum())
                print(f"\nYbST diversity within acquisition events detected in "
                      f">1 genome:")
                print(f"  {n_div}/{len(multi_g)} "
                      f"({100 * n_div / len(multi_g):.0f}%) contain >1 YbST "
                      f"-- in situ diversification of the ybt locus, i.e. "
                      f"long-term\n  maintenance rather than recent acquisition")
                top_div = multi_g.sort_values("n_ybst", ascending=False).head(10)
                print("  most diverse events (event = ICEKp|ST"
                      f"{'|site' if use_site else ''}):")
                print(top_div.to_string(index=False))
                ev.sort_values("n_ybst", ascending=False).to_csv(
                    os.path.join(OUTPUT_DIR, "icekp_ybst_diversity_by_event.tsv"),
                    sep="\t", index=False)

    # ---- sampling regression ------------------------------------------------
    st_tot = df[df[st_col].notna()].groupby(st_col).size().rename("n_genomes")
    st_ev = pos.groupby(st_col)["acquisition_event"].nunique().rename("n_events")
    st_pos = (df[df[st_col].notna()].groupby(st_col)["icekp_variant"]
                .apply(lambda s: 100 * (s != "none").mean()).rename("pct_ybt"))
    reg = pd.concat([st_tot, st_ev, st_pos], axis=1).fillna({"n_events": 0})
    slope, intercept, r2, p, n = _loglinear_fit(reg["n_genomes"], reg["n_events"])
    if np.isfinite(r2):
        p_txt = "P < 1e-8" if (np.isfinite(p) and p < 1e-8) else (
            f"P = {p:.3g}" if np.isfinite(p) else "P not computed (SciPy absent)")
        print(f"\nSampling regression -- unique acquisitions per ST vs "
              f"genomes per ST (log-linear):")
        print(f"  R^2 = {r2:.2f}, {p_txt}, n = {n} STs")
        # Interpretation follows the result rather than asserting it: a strong
        # fit and a weak fit mean opposite things biologically.
        if r2 >= 0.4 and (not np.isfinite(p) or p < 0.05):
            print("  Strong fit: discovery of new integrations is largely a "
                  "function of\n  sampling depth, implying ICEKp is gained and "
                  "lost across all lineages\n  and that deeper sampling would "
                  "keep uncovering further events.")
        else:
            print("  Weak fit: acquisition counts are NOT explained by sampling "
                  "depth alone,\n  so differences between lineages may be real "
                  "rather than an artefact of\n  how many genomes each ST "
                  "contributed. Check for lineages dominated by a\n  single "
                  "localised cluster before interpreting.")
    reg.reset_index().to_csv(
        os.path.join(OUTPUT_DIR, "icekp_acquisitions_by_ST.tsv"),
        sep="\t", index=False)

    print("\nWrote icekp_host_breadth.tsv, icekp_events_by_ST.tsv, "
          "icekp_acquisitions_by_ST.tsv"
          + (", icekp_host_breadth_by_CG.tsv" if cg_breadth is not None else ""))
    return breadth


def plot_icekp_acquisition_regression(df, st_col=None, site_col=None,
                                      filename="icekp_acquisition_sampling.png"):
    """
    Sampling-effort figure (Lam et al. Fig. 5c equivalent).

    (a) % ybt-positive per ST against ST size.
    (b) unique acquisition events per ST against ST size, with a log-linear
        fit annotated with R^2 and P.

    A tight fit in (b) is the evidence for "discovery of novel integrations is
    largely a function of sampling" -- it argues that ICEKp turnover is general
    across lineages rather than a property of particular clones.
    """
    st_col = st_col or COL_ST
    if "icekp_variant" not in df.columns or st_col not in df.columns:
        print("  [ICEKp] cannot build sampling regression; skipping")
        return

    pos, st_col, _ = _icekp_event_frame(df, st_col, site_col)
    if pos.empty:
        print("  [ICEKp] no ybt-positive genomes; skipping sampling regression")
        return

    st_tot = df[df[st_col].notna()].groupby(st_col).size().rename("n_genomes")
    st_ev = pos.groupby(st_col)["acquisition_event"].nunique().rename("n_events")
    st_pct = (df[df[st_col].notna()].groupby(st_col)["icekp_variant"]
                .apply(lambda s: 100 * (s != "none").mean()).rename("pct_ybt"))
    reg = pd.concat([st_tot, st_ev, st_pct], axis=1).fillna({"n_events": 0})
    reg = reg[reg["n_genomes"] > 0]

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(14, 6))

    ax_a.scatter(reg["n_genomes"], reg["pct_ybt"], s=32, color="#4477aa",
                 edgecolor="#22405f", linewidth=0.5, alpha=0.75, zorder=3)
    ax_a.set_xscale("log")
    ax_a.set_ylim(-4, 104)
    ax_a.set_xlabel("Genomes per ST", fontsize=13, fontweight="bold")
    ax_a.set_ylabel("% of ST that is $ybt$-positive", fontsize=13, fontweight="bold")
    # ax_a.set_title("A   $ybt$ carriage vs sampling depth", loc="left",
                   # fontsize=14, fontweight="bold", pad=10)

    ax_b.scatter(reg["n_genomes"], reg["n_events"], s=32, color="#882255",
                 edgecolor="#4c1230", linewidth=0.5, alpha=0.75, zorder=3)
    slope, intercept, r2, p, n = _loglinear_fit(reg["n_genomes"], reg["n_events"])
    if np.isfinite(r2):
        xs = np.logspace(np.log10(max(reg["n_genomes"].min(), 1)),
                         np.log10(reg["n_genomes"].max()), 100)
        ax_b.plot(xs, slope * np.log10(xs) + intercept, color="#e8112d",
                  linewidth=2.6, zorder=4)
        p_txt = ("P < 1e-8" if (np.isfinite(p) and p < 1e-8)
                 else (f"P = {p:.2g}" if np.isfinite(p) else "P n/a"))
        ax_b.text(0.03, 0.95, f"$R^2$ = {r2:.2f}\n{p_txt}\nn = {n} STs",
                  transform=ax_b.transAxes, va="top", fontsize=12.5,
                  fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.4", fc="white",
                            ec="#999999", alpha=0.9))
    ax_b.set_xscale("log")
    ax_b.set_xlabel("Genomes per ST", fontsize=13, fontweight="bold")
    ax_b.set_ylabel("Unique $ybt$ acquisition events", fontsize=13,
                    fontweight="bold")
    # ax_b.set_title("B   Acquisition discovery vs sampling depth", loc="left",
                   # fontsize=14, fontweight="bold", pad=10)

    for ax in (ax_a, ax_b):
        ax.grid(True, linewidth=0.4, color="#eeeeee", zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=11.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    fig.tight_layout()
    savefig(fig, filename)


def plot_icekp_host_breadth(df, st_col=None, site_col=None, top_n=22,
                            filename="icekp_host_breadth.png"):
    """
    Horizontal bars: how many distinct chromosomal STs carry each ICEKp
    structure. This is the "ICEKp4 was the most widely distributed variant"
    statistic drawn out -- a generalist/specialist axis that the CG x lineage
    figures do not make explicit.
    """
    st_col = st_col or COL_ST
    pos, st_col, _ = _icekp_event_frame(df, st_col, site_col)
    if pos.empty:
        print("  [ICEKp] no ybt-positive genomes; skipping host breadth plot")
        return

    breadth = (pos.groupby("icekp_variant")
                  .agg(n_host_STs=(st_col, "nunique"), n_genomes=(st_col, "size"))
                  .reset_index()
                  .sort_values("n_host_STs", ascending=False).head(top_n))

    fig, ax = plt.subplots(figsize=(9.5, 0.45 * len(breadth) + 2.4))
    y = np.arange(len(breadth))
    ax.barh(y, breadth["n_host_STs"], height=0.72,
            color=[_icekp_fig_color(v) for v in breadth["icekp_variant"]],
            edgecolor="#333333", linewidth=0.6)
    for i, (_, r) in enumerate(breadth.iterrows()):
        ax.text(r["n_host_STs"] + breadth["n_host_STs"].max() * 0.015, i,
                f"{int(r['n_host_STs'])} STs  ({int(r['n_genomes'])} genomes)",
                va="center", fontsize=11)

    ax.set_yticks(y)
    ax.set_yticklabels([_icekp_legend_label(v) for v in breadth["icekp_variant"]],
                       fontsize=12, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, breadth["n_host_STs"].max() * 1.35)
    ax.set_xlabel("Number of distinct chromosomal STs", fontsize=13,
                  fontweight="bold")
    # ax.set_title("Host range of each ICE$Kp$ structural variant", loc="left",
                 # fontsize=15, fontweight="bold", pad=12)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=11.5)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)

    fig.tight_layout()
    savefig(fig, filename)


# ============================================================================
# ICEKp AS A VEHICLE -- element structure and ybt allele variation
# ============================================================================
# Two figures built from icekp_gene_content_long.tsv:
#
#   plot_icekp_structure_schematic()  the element itself -- a gene map of the
#       ICEKp backbone and its cargo, one track per cargo class, annotated
#       with how many genomes and which variants fall in each. This is the
#       "what is the vehicle carrying" figure.
#   plot_ybt_allele_variation()  where the cargo actually varies -- per ICEKp
#       variant and per ybt gene: how many distinct alleles, what fraction are
#       imperfect (*), and whether any are truncated. This is the evidence for
#       in situ diversification vs recent acquisition.
#
# ---------------------------------------------------------------------------
# Arrow widths in plot_icekp_structure_schematic().
#
# DEFAULT (scale_by="genes"): every gene gets equal width and multi-gene cargo
# blocks are widened by their GENE COUNT (clb = 15 genes, iro+rmpA = 5). Those
# counts come straight from the Kleborate output, so the figure asserts nothing
# that is not in your data, and it carries no kb scale bar.
#
# OPT-IN (scale_by="kb"): uses the approximate CDS lengths below. These are
# literature values, NOT measured from your assemblies -- they exist so the map
# is not misleadingly uniform (irp1 and irp2 really are most of the locus). If
# you use this mode, say so in the legend.
#
# BEST (scale_by=<dict>): pass real lengths measured from your own annotation,
# e.g. gene_lengths=load_gene_lengths_from_gff("bakta/GCA_xxx.gff3"). Then the
# scale bar is honest and the figure is genuinely yours.
# ---------------------------------------------------------------------------
YBT_GENE_KB_APPROX = {
    "ybtS": 1.7, "ybtX": 1.3, "ybtQ": 1.9, "ybtP": 1.9, "ybtA": 0.9,
    "irp2": 6.1, "irp1": 9.4, "ybtU": 1.1, "ybtT": 0.8, "ybtE": 1.6,
    "fyuA": 2.0,
}
MODULE_KB_APPROX = {
    "int": 1.3, "mobilisation": 12.0, "metal": 4.0,
    "clb cargo": 51.0, "iro + rmpA cargo": 18.0,
}
# Gene counts -- derivable from the Kleborate output, used by scale_by="genes".
MODULE_GENE_COUNTS = {
    "int": 1, "mobilisation": 3, "metal": 2,
    "clb cargo": len(CLB_LOCUS_GENES), "iro + rmpA cargo": 5,
}


def load_gene_lengths_from_gff(gff_path, genes=None):
    """
    Measure CDS lengths (in kb) for named genes from a Bakta/Prokka GFF3.

    Returns {gene_name: length_kb} for genes found, taking the median length
    where a name occurs more than once. Pass the result as
    plot_icekp_structure_schematic(..., scale_by=<dict>) to draw the element
    to lengths you actually measured rather than to literature approximations.
    """
    genes = set(genes) if genes else set(YBT_LOCUS_GENES) | set(CLB_LOCUS_GENES)
    found = {}
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"(?:^|;)gene=([^;]+)", f[8])
            if not m:
                continue
            name = m.group(1).strip()
            if name in genes:
                found.setdefault(name, []).append((int(f[4]) - int(f[3]) + 1) / 1000)
    out = {g: float(np.median(v)) for g, v in found.items()}
    missing = sorted(genes - set(out))
    print(f"[gff] measured {len(out)} gene lengths from {os.path.basename(gff_path)}"
          + (f"; not found: {', '.join(missing)}" if missing else ""))
    return out
ICEKP_MODULE_COLORS = {
    "integrase": "#5c677d",
    "ybt": "#4477aa",
    "mobilisation": "#999933",
    "metal": "#88ccee",
    "clb cargo": "#117733",
    "iro + rmpA cargo": "#a6320a",
}


def _gene_arrow(ax, x0, width, y, height, color, label=None, fontsize=8,
                label_rotation=90, edge="#333333"):
    """One right-pointing gene arrow spanning [x0, x0+width]."""
    head = min(width * 0.35, height * 0.55)
    body = max(width - head, width * 0.05)
    verts = [(x0, y - height / 2), (x0 + body, y - height / 2),
             (x0 + body, y - height * 0.72), (x0 + width, y),
             (x0 + body, y + height * 0.72), (x0 + body, y + height / 2),
             (x0, y + height / 2)]
    ax.add_patch(mpatches.Polygon(verts, closed=True, facecolor=color,
                                  edgecolor=edge, linewidth=0.6, zorder=3))
    if label:
        rr, gg, bb = mcolors.to_rgb(color)
        lum = 0.299 * rr + 0.587 * gg + 0.114 * bb
        ax.text(x0 + width / 2, y, label, ha="center", va="center",
                fontsize=fontsize, fontweight="bold", rotation=label_rotation,
                color="white" if lum < 0.55 else "#1a1a1a", zorder=4,
                fontstyle="italic")


def plot_icekp_structure_schematic(df, scale_by="genes", expand_cargo=True,
                                   gene_fontsize=12, module_fontsize=14,
                                   track_label_fontsize=16, annot_fontsize=14,
                                   title_fontsize=20, show_prevalence_bar=True,
                                   filename="icekp_structure_schematic.png"):
    """
    Gene map of the ICEKp element -- the vehicle, drawn per cargo class.

    Every intact ICEKp shares an integrase, the 11-gene ybt locus, a
    mobilisation/conjugation module and a metal-uptake module. Only ICEKp1 and
    ICEKp10 carry anything more, and their cargo inserts between the ybt locus
    and the mobilisation genes. Tracks are annotated with the variants and
    genome counts observed in THIS dataset, so the schematic doubles as a
    summary of what the cohort actually carries.

    scale_by controls arrow widths:
      "genes"  (default) equal-width genes, cargo blocks widened by gene count.
               Nothing is asserted beyond what Kleborate reports; no kb scale
               bar is drawn.
      "kb"     approximate literature CDS lengths (YBT_GENE_KB_APPROX). Draws a
               kb scale bar. Declare this in the legend -- the lengths are not
               measured from your assemblies.
      dict     your own measured lengths in kb, e.g. from
               load_gene_lengths_from_gff(). Draws a kb scale bar.
    """
    if isinstance(scale_by, dict):
        gene_kb, module_kb, unit_kb = dict(scale_by), MODULE_KB_APPROX, True
    elif scale_by == "kb":
        gene_kb, module_kb, unit_kb = YBT_GENE_KB_APPROX, MODULE_KB_APPROX, True
    elif scale_by == "genes":
        gene_kb = {g: 1.0 for g in YBT_LOCUS_GENES}
        module_kb = {k: float(v) for k, v in MODULE_GENE_COUNTS.items()}
        unit_kb = False
    else:
        raise ValueError("scale_by must be 'genes', 'kb', or a {gene: kb} dict")
    if "icekp_variant" not in df.columns:
        print("  [ICEKp] annotate_icekp() has not run; skipping schematic")
        return

    pos = df[df["icekp_variant"] != "none"]
    if pos.empty:
        print("  [ICEKp] no ybt-positive genomes; skipping schematic")
        return

    classes = []
    for cargo in ("ybt only", "ybt + clb", "ybt + iro + rmpA"):
        sub = pos[pos["icekp_cargo"] == cargo]
        if sub.empty:
            continue
        variants = sorted(sub["icekp_variant"].unique(),
                          key=lambda v: (0, int(re.search(r"(\d+)", v).group(1)))
                          if re.search(r"(\d+)", v) else (1, 0))
        classes.append((cargo, variants, len(sub)))
    if not classes:
        print("  [ICEKp] no cargo classes to draw; skipping schematic")
        return

    med = float(np.median(list(gene_kb.values()))) if gene_kb else 1.0
    clb_lbl = (f"clb locus ({len(CLB_LOCUS_GENES)} genes, ~51 kbp)" if unit_kb
               else f"clb locus ({len(CLB_LOCUS_GENES)} genes)")
    iro_lbl = "iro + rmpA (~18 kbp)" if unit_kb else "iroBCDN + rmpA (5 genes)"
    ICEKP1_CARGO_GENES = IRO_GENE_COLS + ["rmpA"]

    def build(cargo):
        # expand_cargo draws the cargo gene-by-gene like the ybt locus. Drawing
        # it as one block while ybt is 11 arrows implies clb is a single unit
        # when it is 15 genes, so expansion is the default.
        track = [("int", module_kb["int"], ICEKP_MODULE_COLORS["integrase"])]
        for g in YBT_LOCUS_GENES:
            track.append((g, gene_kb.get(g, med), ICEKP_MODULE_COLORS["ybt"]))
        if cargo == "ybt + clb":
            if expand_cargo:
                for g in CLB_LOCUS_GENES:
                    track.append((g, gene_kb.get(g, med),
                                  ICEKP_MODULE_COLORS["clb cargo"]))
            else:
                track.append((clb_lbl, module_kb["clb cargo"],
                              ICEKP_MODULE_COLORS["clb cargo"]))
        elif cargo == "ybt + iro + rmpA":
            if expand_cargo:
                for g in ICEKP1_CARGO_GENES:
                    track.append((g, gene_kb.get(g, med),
                                  ICEKP_MODULE_COLORS["iro + rmpA cargo"]))
            else:
                track.append((iro_lbl, module_kb["iro + rmpA cargo"],
                              ICEKP_MODULE_COLORS["iro + rmpA cargo"]))
        track.append(("mobilisation / T4SS", module_kb["mobilisation"],
                      ICEKP_MODULE_COLORS["mobilisation"]))
        track.append(("Zn/Mn uptake", module_kb["metal"],
                      ICEKP_MODULE_COLORS["metal"]))
        return track

    tracks = [(cargo, variants, n, build(cargo)) for cargo, variants, n in classes]
    max_kb = max(sum(t[1] for t in tr[3]) for tr in tracks)
    n_pos = len(pos)

    # ---- layout ------------------------------------------------------------
    import textwrap
    row_gap = 2.35          # vertical distance between tracks, in data units
    bar_h = 0.44
    header_lines = [textwrap.wrap(f"{c}  \u2014  {', '.join(v)}", 78)
                    for c, v, _, _ in tracks]
    fig_h = sum(1.85 + 0.34 * len(h) for h in header_lines) + 2.9
    fig, ax = plt.subplots(figsize=(19, fig_h))

    # Labels go INSIDE the arrow only when the text actually fits horizontally;
    # otherwise they sit above on a leader line. The previous rule rotated long
    # labels 90 degrees inside narrow arrows, which left "mobilisation / T4SS"
    # and "Zn/Mn uptake" dangling well outside their tracks.
    fig_w_in = 19.0
    x_span = 1.32                      # data units spanned by the x axis
    in_per_unit = fig_w_in * 0.80 / x_span

    def _fits_inside(label, wide, fontsize):
        text_in = len(label) * fontsize * 0.60 / 72.0
        return text_in <= wide * in_per_unit * 0.90

    y = 0.0
    track_ys = []
    for i, (cargo, variants, n, track) in enumerate(tracks):
        track_ys.append(y)
        x = 0.0
        stagger = 0
        for label, kb, color in track:
            wide = kb / max_kb
            big = kb >= 5 * (1.0 if unit_kb else med)
            fs = module_fontsize if big else gene_fontsize
            if _fits_inside(label, wide, fs):
                _gene_arrow(ax, x, wide, y, bar_h, color, label,
                            fontsize=fs, label_rotation=0)
            else:
                # Three stagger levels, not two: the ybt locus ends in four
                # consecutive narrow genes (ybtU, ybtT, ybtE, fyuA) whose
                # labels collide on a two-level alternation.
                _gene_arrow(ax, x, wide, y, bar_h, color, None)
                lift = bar_h * (0.85 + 0.60 * stagger)
                xm = x + wide / 2
                ax.plot([xm, xm], [y + bar_h * 0.5, y + lift], color="#777777",
                        linewidth=0.7, zorder=2)
                ax.text(xm, y + lift + 0.02, label, ha="center", va="bottom",
                        fontsize=gene_fontsize, fontweight="bold",
                        fontstyle="italic", color="#1a1a1a", zorder=6)
                stagger = (stagger + 1) % 3
            x += wide

        for xx in (0.0, x):
            ax.plot([xx, xx], [y - bar_h * 1.3, y + bar_h * 1.3],
                    color="#333333", linewidth=1.6, zorder=5)

        head = "\n".join(header_lines[i])
        ax.text(0.0, y + bar_h * 3.6, head, ha="left", va="bottom",
                fontsize=track_label_fontsize, fontweight="bold",
                linespacing=1.35)

        # counts: keep one significant figure for rare classes rather than
        # rounding a real observation down to "0%"
        pct = 100 * n / n_pos
        pct_txt = f"{pct:.1f}%" if pct >= 0.1 else "<0.1%"
        ax.text(x + 0.015, y + bar_h * 0.35, f"n = {n}",
                ha="left", va="center", fontsize=annot_fontsize,
                fontweight="bold")
        ax.text(x + 0.015, y - bar_h * 0.35, f"{pct_txt} of $ybt$+",
                ha="left", va="center", fontsize=annot_fontsize - 1,
                color="#555555")
        if show_prevalence_bar:
            # prevalence drawn to scale: three equal-looking tracks otherwise
            # imply three comparable classes, which is the opposite of the result
            ax.add_patch(mpatches.Rectangle((x + 0.015, y - bar_h * 1.15),
                                            0.16, bar_h * 0.36,
                                            facecolor="#e8e8e8",
                                            edgecolor="none", zorder=2))
            ax.add_patch(mpatches.Rectangle((x + 0.015, y - bar_h * 1.15),
                                            0.16 * n / n_pos, bar_h * 0.36,
                                            facecolor="#555555",
                                            edgecolor="none", zorder=3))
        y -= row_gap + 0.34 * len(header_lines[i])

    # ---- scale bar (only meaningful when widths are real lengths) ----------
    y_scale = y + row_gap * 0.55
    if unit_kb:
        scale_kb = 10.0
        scale_w = scale_kb / max_kb
        ax.plot([0.0, scale_w], [y_scale, y_scale], color="#333333", linewidth=2.2)
        for xx in (0.0, scale_w):
            ax.plot([xx, xx], [y_scale - 0.06, y_scale + 0.06], color="#333333",
                    linewidth=2.2)
        ax.text(scale_w / 2, y_scale + 0.10, f"{int(scale_kb)} kbp", ha="center",
                va="bottom", fontsize=annot_fontsize - 1, fontweight="bold")

    ax.text(0.0, track_ys[0] - bar_h * 1.55, "tRNA-Asn integration site",
            ha="left", va="bottom", fontsize=annot_fontsize - 2,
            style="italic", color="#555555")

    ax.set_xlim(-0.02, 1.34)
    ax.set_ylim(y_scale - 0.55, track_ys[0] + bar_h * 3.6
                + 0.34 * len(header_lines[0]) + 0.7)
    ax.axis("off")
    # ax.set_title("Structure of ICE$Kp$: a chromosomal vehicle for $ybt$ "
                 # "and its cargo", loc="left", fontsize=title_fontsize,
                 # fontweight="bold", pad=16)
    if unit_kb:
        foot = ("Arrow widths are CDS lengths and all tracks share one kb "
                "scale, so track lengths are comparable.")
    else:
        foot = ("Arrow widths are per gene (not to physical scale); cargo "
                "blocks are widened by gene count.")
    foot += ("\nCargo inserts between the $ybt$ locus and the mobilisation "
             "module. Grey bars at right show each class as a fraction of "
             "$ybt$-positive genomes.")
    ax.text(0.0, y_scale - 0.42, foot, fontsize=annot_fontsize - 2.5,
            style="italic", color="#555555", linespacing=1.4)

    fig.tight_layout()
    savefig(fig, filename)


def plot_ybt_allele_variation(df, filename="ybt_allele_variation.png"):
    """
    Where the ybt locus varies, per ICEKp structure.

    Rows are ICEKp variants, columns the 11 ybt genes. Cell fill is the
    percentage of genomes carrying an IMPERFECT allele call (Kleborate's "*",
    i.e. no exact database match), the printed number is how many distinct
    alleles were seen, and a red border flags any gene with a truncated
    protein call (Kleborate's "-NN%"), which usually means a present-but-
    broken copy rather than a functional one.

    High allele counts with mostly-exact calls indicate long-term maintenance
    and in situ diversification; a wall of imperfect calls in one gene more
    often indicates assembly fragmentation, so read this alongside the
    incomplete-locus QC in report_icekp_summary().
    """
    if "icekp_variant" not in df.columns:
        print("  [ICEKp] annotate_icekp() has not run; skipping allele variation")
        return
    genes = [g for g in YBT_LOCUS_GENES if g in df.columns]
    if not genes:
        print("  [ICEKp] no per-gene ybt columns in this file; "
              "skipping allele variation")
        return

    pos = df[df["icekp_variant"] != "none"]
    if pos.empty:
        print("  [ICEKp] no ybt-positive genomes; skipping allele variation")
        return

    variants = (pos["icekp_variant"].value_counts().index.tolist())
    variants = [v for v in variants if v != "unknown structure"] + \
               (["unknown structure"] if "unknown structure" in variants else [])

    n_alleles = np.full((len(variants), len(genes)), np.nan)
    pct_inexact = np.full((len(variants), len(genes)), np.nan)
    has_trunc = np.zeros((len(variants), len(genes)), dtype=bool)

    for i, v in enumerate(variants):
        sub = pos[pos["icekp_variant"] == v]
        for j, g in enumerate(genes):
            parsed = [parse_kleborate_allele(x) for x in sub[g]]
            called = [p for p in parsed if p[0] is not None]
            if not called:
                continue
            n_alleles[i, j] = len({p[0] for p in called})
            pct_inexact[i, j] = 100 * np.mean([not p[1] for p in called])
            has_trunc[i, j] = any(np.isfinite(p[2]) for p in called)

    fig, ax = plt.subplots(figsize=(1.05 * len(genes) + 4.5,
                                    0.55 * len(variants) + 3.4))
    cmap = LinearSegmentedColormap.from_list("inex", ["#ffffff", "#882255"])
    im = ax.imshow(pct_inexact, cmap=cmap, vmin=0, vmax=100, aspect="auto")

    for i in range(len(variants)):
        for j in range(len(genes)):
            if np.isnan(n_alleles[i, j]):
                continue
            shade = pct_inexact[i, j] / 100
            ax.text(j, i, f"{int(n_alleles[i, j])}", ha="center", va="center",
                    fontsize=10, fontweight="bold",
                    color="white" if shade > 0.55 else "#1a1a1a")
            if has_trunc[i, j]:
                ax.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                                fill=False, edgecolor="#e8112d",
                                                linewidth=2.4, zorder=5))

    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=45, ha="left", fontsize=12,
                       fontweight="bold", fontstyle="italic")
    ax.xaxis.set_ticks_position("top")
    ax.set_yticks(range(len(variants)))
    ax.set_yticklabels([_icekp_legend_label(v) for v in variants],
                       fontsize=12, fontweight="bold")
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(variants), 1), minor=True)
    ax.grid(which="minor", color="#cccccc", linewidth=0.6)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(False)

    cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("% of genomes with an imperfect allele call (*)",
                   fontsize=11, fontweight="bold")
    # ax.set_title("$ybt$ allele variation by ICE$Kp$ structure\n"
                 # "numbers = distinct alleles;  red border = truncated protein "
                 # "detected", loc="left", fontsize=14.5, fontweight="bold", pad=42)

    fig.tight_layout()
    savefig(fig, filename)


# ============================================================================
# ACQUISITION ROUTE -- chromosome (ICEKp) vs virulence plasmid
# ============================================================================
# Kleborate's virulence loci reach a genome by two different routes, and the
# distinction matters more than the gene inventory: an ICEKp is a chromosomal
# element moving within a lineage's evolutionary history, whereas KpVP-1/KpVP-2
# are conjugative virulence plasmids that can move between lineages quickly.
#
# Kleborate reports the associated MGE directly for two loci -- Yersiniabactin
# ("ybt 9; ICEKp3") and RmpADC ("rmp 1; KpVP-1" vs "rmp 3; ICEKp1") -- and
# annotates each rmpA copy with its source, e.g. "rmpA_2(KpVP-1)". Where the
# annotation is present we read it; otherwise we fall back on the documented
# lineage-to-vehicle assignments below, which are the one editable assumption
# in this section.
#
# The reason this is worth a main-text figure: the virulence SCORE conflates
# the routes. Scores 1-2 are reachable by ICEKp alone (ybt, ybt+clb), but
# scores 3-5 all require iuc, which is plasmid-borne. So every "convergent"
# genome in the Wyres/Lam framework is, by construction, a plasmid acquisition
# -- and that is a different containment problem from ICEKp spread.

ROUTE_ICE = "ICEKp (chromosomal)"
ROUTE_PLASMID = "Virulence plasmid"
ROUTE_UNCERTAIN = "Uncertain"

ROUTE_COLORS = {
    ROUTE_ICE: "#4477aa",
    ROUTE_PLASMID: "#cc6677",
    ROUTE_UNCERTAIN: "#bbbbbb",
}

# Fallback lineage -> vehicle, used only when the cell carries no explicit MGE
# annotation. Edit if your reading of the literature differs.
#   iro 3   chromosomal, carried on ICEKp1
#   iuc 4   chromosomally located in K. pneumoniae subsp. rhinoscleromatis;
#           flagged uncertain rather than assumed plasmid
LOCUS_LINEAGE_ROUTE = {
    "Salmochelin": {"iro 3": ROUTE_ICE},
    "Aerobactin": {"iuc 4": ROUTE_UNCERTAIN},
}
# Default route per locus when neither an MGE annotation nor a lineage rule fires
LOCUS_DEFAULT_ROUTE = {
    "Yersiniabactin": ROUTE_ICE,
    "Colibactin": ROUTE_ICE,
    "Salmochelin": ROUTE_PLASMID,
    "Aerobactin": ROUTE_PLASMID,
    "RmpADC": ROUTE_PLASMID,
    "rmpA2": ROUTE_PLASMID,
}
_KPVP_RE = re.compile(r"KpVP", re.IGNORECASE)
_LINEAGE_ANY_RE = re.compile(r"\b((?:ybt|clb|iro|iuc|rmp)\s*\d+[A-Za-z]?)",
                             re.IGNORECASE)


def infer_locus_route(cell, locus):
    """
    Vehicle for one locus in one genome: ICEKp / plasmid / uncertain / None.

    Reads Kleborate's own MGE annotation where present ("...; ICEKp1",
    "...; KpVP-1", "rmpA_2(KpVP-1)"), then falls back to LOCUS_LINEAGE_ROUTE
    and LOCUS_DEFAULT_ROUTE. Returns None when the locus is absent.
    """
    s = _icekp_clean(cell)
    if not s:
        return None
    if _ICEKP_RE.search(s):
        return ROUTE_ICE
    if _KPVP_RE.search(s):
        return ROUTE_PLASMID
    m = _LINEAGE_ANY_RE.search(s)
    if m:
        lin = re.sub(r"\s+", " ", m.group(1)).lower()
        hit = LOCUS_LINEAGE_ROUTE.get(locus, {}).get(lin)
        if hit:
            return hit
    return LOCUS_DEFAULT_ROUTE.get(locus, ROUTE_UNCERTAIN)


def annotate_virulence_routes(df):
    """Add route__<Label> columns (one per VIR_COLS entry) plus two summaries:
    has_ICEKp_virulence / has_plasmid_virulence."""
    df = df.copy()
    ice = pd.Series(False, index=df.index)
    pla = pd.Series(False, index=df.index)
    for label, col in VIR_COLS.items():
        if col not in df.columns:
            continue
        r = df[col].apply(lambda v, c=col: infer_locus_route(v, c))
        df[f"route__{label}"] = r
        ice |= r.eq(ROUTE_ICE)
        pla |= r.eq(ROUTE_PLASMID)
    df["has_ICEKp_virulence"] = ice
    df["has_plasmid_virulence"] = pla
    return df


def report_virulence_routes(df):
    """Console + TSV breakdown of which vehicle delivered each virulence locus."""
    if "route__Ybt" not in df.columns:
        df = annotate_virulence_routes(df)
    n = len(df)
    rows = []
    for label, col in VIR_COLS.items():
        rc = f"route__{label}"
        if rc not in df.columns:
            continue
        counts = df[rc].value_counts()
        rows.append({
            "locus": label, "column": col,
            "n_positive": int(df[rc].notna().sum()),
            ROUTE_ICE: int(counts.get(ROUTE_ICE, 0)),
            ROUTE_PLASMID: int(counts.get(ROUTE_PLASMID, 0)),
            ROUTE_UNCERTAIN: int(counts.get(ROUTE_UNCERTAIN, 0)),
        })
    tbl = pd.DataFrame(rows)

    print("\n" + "=" * 72)
    print("VIRULENCE ACQUISITION ROUTE -- chromosome (ICEKp) vs plasmid")
    print("=" * 72)
    print(tbl.to_string(index=False))
    tbl.to_csv(os.path.join(OUTPUT_DIR, "virulence_route_summary.tsv"),
               sep="\t", index=False)

    n_ice = int(df["has_ICEKp_virulence"].sum())
    n_pla = int(df["has_plasmid_virulence"].sum())
    n_both = int((df["has_ICEKp_virulence"] & df["has_plasmid_virulence"]).sum())
    print(f"\nGenomes with >=1 ICEKp-borne virulence locus:   {n_ice}/{n} "
          f"({100 * n_ice / n:.1f}%)")
    print(f"Genomes with >=1 plasmid-borne virulence locus: {n_pla}/{n} "
          f"({100 * n_pla / n:.1f}%)")
    print(f"Genomes with both routes:                      {n_both}/{n} "
          f"({100 * n_both / n:.1f}%)")

    if COL_VIR_SCORE in df.columns and COL_RES_SCORE in df.columns:
        v = pd.to_numeric(df[COL_VIR_SCORE], errors="coerce")
        r = pd.to_numeric(df[COL_RES_SCORE], errors="coerce")
        conv = (v >= CONVERGENCE_VIR_MIN) & (r >= CONVERGENCE_RES_MIN)
        if conv.any():
            cp = int((conv & df["has_plasmid_virulence"]).sum())
            print(f"\nOf {int(conv.sum())} convergent genomes, {cp} "
                  f"({100 * cp / conv.sum():.0f}%) carry plasmid-borne "
                  f"virulence loci.")
            print("  Virulence scores >=3 all require iuc, which is "
                  "plasmid-borne, so convergence\n  in this framework is a "
                  "plasmid phenomenon by construction. State it that way\n"
                  "  rather than describing convergent lineages as having "
                  "'acquired virulence'.")
    return tbl


def plot_kpvp_structure_schematic(df, expand_genes=True, gene_fontsize=11,
                                  locus_label_fontsize=13, track_label_fontsize=16,
                                  annot_fontsize=14, title_fontsize=20,
                                  filename="kpvp_structure_schematic.png"):
    """
    Companion to plot_icekp_structure_schematic() for the OTHER vehicle: the
    Klebsiella virulence plasmid (KpVP-1 / KpVP-2 and mosaic derivatives).

    Where ICEKp is a chromosomal element moving within a lineage, KpVP is a
    conjugative plasmid that moves the aerobactin (iuc), salmochelin (iro) and
    hypermucoidy (rmpADC, rmpA2) loci between lineages. Drawing the two side by
    side is the visual half of the "two routes to virulence" argument.

    expand_genes (default True) draws each locus as its individual genes, like
    the ICEKp schematic, with the locus name as a bracket label above the gene
    run. Set False to draw one arrow per locus instead.

    Per-genome data annotates how many genomes in THIS cohort carry each
    plasmid-borne locus, so the figure doubles as a carriage summary. Arrow
    widths are per gene, not to scale; the plasmid backbone (rep/tra/par) is
    not drawn.
    """
    # Individual genes per locus (names as Kleborate/literature report them),
    # plus the VIR_COLS key for carriage counts and a colour.
    IUC_GENES = ["iucA", "iucB", "iucC", "iucD", "iutA"]
    IRO_GENES = ["iroB", "iroC", "iroD", "iroN"]
    RMP_GENES = ["rmpA", "rmpD", "rmpC"]
    LOCI = {
        "iuc":   (IUC_GENES, "Iuc",   "#b5342c", "aerobactin"),
        "iro":   (IRO_GENES, "Iro",   "#4f9d69", "salmochelin"),
        "rmpADC":(RMP_GENES, "Rmp",   "#8e6bb0", "hypermucoidy"),
        "rmpA2": (["rmpA2"], "RmpA2", "#8c6350", "hypermucoidy"),
    }
    tracks_def = [
        ("KpVP-1  (pLVPK-like)",     ["iuc", "iro", "rmpADC", "rmpA2"]),
        ("KpVP-2  (Kp52.145-like)",  ["iuc", "iro", "rmpADC"]),
    ]

    n = len(df)
    have_routes = "route__Iuc" in df.columns

    def locus_n(key):
        col = VIR_COLS.get(key)
        if col is None or col not in df.columns:
            return None
        present = detected(df[col])
        if have_routes and f"route__{key}" in df.columns:
            present = present & (df[f"route__{key}"] == ROUTE_PLASMID)
        return int(present.sum())

    # total gene units per track (for the shared x scale)
    def track_units(loci):
        return sum(len(LOCI[l][0]) if expand_genes else 1 for l in loci)
    max_units = max(track_units(loci) for _, loci in tracks_def)

    fig_h = 2.8 * len(tracks_def) + 2.8
    fig, ax = plt.subplots(figsize=(16, fig_h))
    bar_h = 0.44
    row_gap = 2.75

    y = 0.0
    track_ys = []
    for title, loci in tracks_def:
        track_ys.append(y)
        x = 0.0
        for li, lname in enumerate(loci):
            genes, key, color, _ = LOCI[lname]
            span_start = x
            if expand_genes:
                for g in genes:
                    wide = 1.0 / max_units
                    _gene_arrow(ax, x, wide, y, bar_h, color, g,
                                fontsize=gene_fontsize, label_rotation=0)
                    x += wide
            else:
                wide = 1.0 / max_units
                _gene_arrow(ax, x, wide, y, bar_h, color, key,
                            fontsize=gene_fontsize, label_rotation=0)
                x += wide
            span_end = x

            # locus bracket + name above the gene run; alternate the label
            # height between adjacent loci so short neighbours (rmpADC/rmpA2)
            # do not collide
            xm = (span_start + span_end) / 2
            tier = li % 2
            bracket_y = y + bar_h * 1.15
            label_y = y + bar_h * (1.42 + 0.85 * tier)
            ax.plot([span_start + 0.004, span_end - 0.004],
                    [bracket_y, bracket_y], color="#555555", linewidth=1.1,
                    zorder=4)
            if tier:
                ax.plot([xm, xm], [bracket_y, label_y - bar_h * 0.12],
                        color="#999999", linewidth=0.7, zorder=3)
            ngene = len(genes)
            gene_word = "gene" if ngene == 1 else "genes"
            ax.text(xm, label_y, f"${lname}$ ({ngene} {gene_word})",
                    ha="center", va="bottom", fontsize=locus_label_fontsize,
                    fontweight="bold", zorder=5)

            # carriage count below the locus
            cnt = locus_n(key)
            if cnt is not None:
                ax.text(xm, y - bar_h * 1.05, f"n={cnt}\n{100 * cnt / n:.1f}%",
                        ha="center", va="top", fontsize=annot_fontsize - 4,
                        color="#555555")

        # dashed backbone stub (unlabelled -- the backbone is not drawn, so a
        # text label describing absent genes reads oddly)
        ax.plot([x, x + 0.07], [y, y], color="#999999", linewidth=1.4,
                linestyle=(0, (4, 3)), zorder=1)

        ax.text(0.0, y + bar_h * 3.35, title, ha="left", va="bottom",
                fontsize=track_label_fontsize, fontweight="bold")
        y -= row_gap

    ax.set_xlim(-0.02, 1.14)
    ax.set_ylim(y + row_gap * 0.30, track_ys[0] + bar_h * 2.55 + 1.5)
    ax.axis("off")
    # ax.set_title("Structure of the Klebsiella virulence plasmid (KpVP): the "
                 # "inter-lineage vehicle for $iuc$/$iro$/$rmp$",
                 # loc="left", fontsize=title_fontsize, fontweight="bold", pad=16)
    ax.text(0.0, y + row_gap * 0.48,
            "Canonical KpVP-1/KpVP-2 virulence regions (arrow widths per gene, "
            "not to scale; plasmid backbone not drawn).\n"
            "n / % below each locus = genomes in this cohort carrying it"
            + (" on a plasmid-assigned copy." if have_routes else "."),
            fontsize=annot_fontsize - 2.5, style="italic", color="#555555",
            linespacing=1.4)

    fig.tight_layout()
    savefig(fig, filename)


def _panel_route_by_locus(ax, df, tag="A", title_fontsize=14.5, tick_fontsize=12,
                          label_fontsize=12.5, count_fontsize=11, show_legend=True):
    """Standalone-or-panel: each virulence locus split by acquisition route."""
    labels = [l for l in VIR_COLS if f"route__{l}" in df.columns]
    y = np.arange(len(labels))
    left = np.zeros(len(labels))
    for route in (ROUTE_ICE, ROUTE_PLASMID, ROUTE_UNCERTAIN):
        vals = np.array([int((df[f"route__{l}"] == route).sum()) for l in labels],
                        dtype=float)
        if vals.sum() == 0:
            continue
        ax.barh(y, vals, left=left, height=0.68, color=ROUTE_COLORS[route],
                edgecolor="white", linewidth=0.6, label=route)
        left += vals
    for i, l in enumerate(labels):
        tot = int(df[f"route__{l}"].notna().sum())
        if tot:
            ax.text(tot * 1.02, i, f"{tot}", va="center", fontsize=count_fontsize,
                    fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([VIR_COLS[l] for l in labels], fontsize=tick_fontsize,
                       fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, max(left.max() * 1.16, 1))
    ax.set_xlabel("Genomes carrying the locus", fontsize=label_fontsize,
                  fontweight="bold")
    ttl = f"{tag}   " if tag else ""
    # ax.set_title(f"{ttl}Acquisition route by virulence locus", loc="left",
                 # fontsize=title_fontsize, fontweight="bold", pad=10)
    ax.tick_params(axis="y", length=0)
    if show_legend:
        ax.legend(fontsize=11, frameon=False, loc="lower right")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)


def _panel_score_composition(ax, df, tag="B", title_fontsize=14.5,
                             tick_fontsize=10.5, label_fontsize=12.5,
                             count_fontsize=10.5, show_legend=True):
    """Standalone-or-panel: virulence-score composition split by resistance,
    with the ICEKp-reachable band separated from the plasmid-requiring band."""
    v = pd.to_numeric(df[COL_VIR_SCORE], errors="coerce")
    r = pd.to_numeric(df[COL_RES_SCORE], errors="coerce")
    scores = sorted(s for s in VIR_LABELS if (v == s).any())
    x = np.arange(len(scores))
    bottom = np.zeros(len(scores))
    for res_val, res_lab in sorted(RES_LABELS.items()):
        vals = np.array([int(((v == s) & (r == res_val)).sum()) for s in scores],
                        dtype=float)
        if vals.sum() == 0:
            continue
        ax.bar(x, vals, bottom=bottom, width=0.7, color=RES_COLORS[res_lab],
               edgecolor="white", linewidth=0.6, label=res_lab)
        bottom += vals
    ymax = max(bottom.max(), 1)

    # headroom: legend sits top-left, band labels sit in a reserved strip ABOVE
    # the tallest bar, so neither overlaps the bars or each other
    ax.set_ylim(0, ymax * 1.34)
    for i, s in enumerate(scores):
        ax.text(i, bottom[i] + ymax * 0.015, f"{int(bottom[i])}", ha="center",
                va="bottom", fontsize=count_fontsize, fontweight="bold")

    split = next((i for i, s in enumerate(scores) if s >= CONVERGENCE_VIR_MIN), None)
    if split is not None:
        ax.axvline(split - 0.5, color="#7b2d8e", linestyle="--", linewidth=1.6,
                   zorder=1)
        y_band = ymax * 1.20
        ax.annotate("reachable by ICE$Kp$ alone",
                    xy=((split - 1) / 2, y_band), ha="center", va="center",
                    fontsize=10.5, fontweight="bold", color="#333333")
        ax.annotate("requires virulence plasmid ($iuc$)",
                    xy=((split + len(scores) - 1) / 2, y_band), ha="center",
                    va="center", fontsize=10.5, fontweight="bold", color="#7b2d8e")

    ax.set_xticks(x)
    ax.set_xticklabels([VIR_LABELS[s] for s in scores], rotation=25, ha="right",
                       fontsize=tick_fontsize)
    ax.set_ylabel("Genomes", fontsize=label_fontsize, fontweight="bold")
    ttl = f"{tag}   " if tag else ""
    # ax.set_title(f"{ttl}Virulence score composition, by resistance score",
                 # loc="left", fontsize=title_fontsize, fontweight="bold", pad=10)
    if show_legend:
        ax.legend(fontsize=9.5, frameon=False, ncol=2, loc="upper left",
                  bbox_to_anchor=(0.0, 0.88))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def _panel_route_by_st(ax, df, tag="C", top_n_st=14, title_fontsize=14.5,
                       tick_fontsize=11, label_fontsize=12.5, count_fontsize=9,
                       show_legend=True):
    """Standalone-or-panel: per-ST ICEKp-borne vs plasmid-borne virulence, with
    the count above each bar."""
    st_col = COL_ST if COL_ST in df.columns else None
    if not st_col:
        return
    sizes = df[st_col].value_counts().head(top_n_st)
    sts = sizes.index.tolist()
    xs = np.arange(len(sts))
    w = 0.38
    ice_n = [int(df.loc[df[st_col] == s, "has_ICEKp_virulence"].sum()) for s in sts]
    pla_n = [int(df.loc[df[st_col] == s, "has_plasmid_virulence"].sum()) for s in sts]
    ice_pct = [100 * n / int(sizes[s]) for n, s in zip(ice_n, sts)]
    pla_pct = [100 * n / int(sizes[s]) for n, s in zip(pla_n, sts)]

    b1 = ax.bar(xs - w / 2, ice_pct, width=w, color=ROUTE_COLORS[ROUTE_ICE],
                edgecolor="white", linewidth=0.6, label=ROUTE_ICE)
    b2 = ax.bar(xs + w / 2, pla_pct, width=w, color=ROUTE_COLORS[ROUTE_PLASMID],
                edgecolor="white", linewidth=0.6, label=ROUTE_PLASMID)
    for bars, ns in ((b1, ice_n), (b2, pla_n)):
        for bar, nv in zip(bars, ns):
            if bar.get_height() > 0:
                ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.4,
                        f"{nv}", ha="center", va="bottom", fontsize=count_fontsize,
                        fontweight="bold", color="#333333")

    ax.set_xticks(xs)
    ax.set_xticklabels([f"{s}\n(n={int(sizes[s])})" for s in sts],
                       fontsize=tick_fontsize, fontweight="bold")
    ax.set_ylim(0, 112)
    ax.set_ylabel("% of ST carrying \u22651 locus", fontsize=label_fontsize,
                  fontweight="bold")
    ttl = f"{tag}   " if tag else ""
    # ax.set_title(f"{ttl}Acquisition route by sequence type", loc="left",
                 # fontsize=title_fontsize, fontweight="bold", pad=10)
    if show_legend:
        ax.legend(fontsize=11.5, frameon=False, ncol=2, loc="upper right")
    ax.grid(axis="y", linewidth=0.4, color="#eeeeee")
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ---- individual figures (each writes its own file, uppercase tag) ----------
def plot_route_by_locus(df, filename="route_A_by_locus.png"):
    if "route__Ybt" not in df.columns:
        df = annotate_virulence_routes(df)
    fig, ax = plt.subplots(figsize=(8.5, 5))
    _panel_route_by_locus(ax, df, tag="")
    fig.tight_layout()
    savefig(fig, filename)


def plot_score_composition(df, filename="route_B_score_composition.png"):
    if "route__Ybt" not in df.columns:
        df = annotate_virulence_routes(df)
    if COL_VIR_SCORE not in df.columns:
        print("  [routes] no virulence_score column; skipping")
        return
    fig, ax = plt.subplots(figsize=(10, 6))
    _panel_score_composition(ax, df, tag="")
    fig.tight_layout()
    savefig(fig, filename)


def plot_route_by_st(df, top_n_st=14, filename="route_C_by_ST.png"):
    if "route__Ybt" not in df.columns:
        df = annotate_virulence_routes(df)
    fig, ax = plt.subplots(figsize=(14, 6))
    _panel_route_by_st(ax, df, tag="", top_n_st=top_n_st)
    fig.tight_layout()
    savefig(fig, filename)


def plot_virulence_acquisition_routes(df, top_n_st=14,
                                      filename="virulence_acquisition_routes.png"):
    """
    Composite mechanism figure assembled from the three standalone panels
    (plot_route_by_locus / plot_score_composition / plot_route_by_st), which
    can also each be produced on their own for a custom panel layout. Panel
    tags are uppercase A/B/C.
    """
    if "route__Ybt" not in df.columns:
        df = annotate_virulence_routes(df)
    if COL_VIR_SCORE not in df.columns:
        print("  [routes] no virulence_score column; skipping")
        return

    fig = plt.figure(figsize=(18, 11))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], width_ratios=[1, 1.25],
                          hspace=0.42, wspace=0.24,
                          left=0.07, right=0.975, top=0.90, bottom=0.09)
    _panel_route_by_locus(fig.add_subplot(gs[0, 0]), df, tag="A")
    _panel_score_composition(fig.add_subplot(gs[0, 1]), df, tag="B")
    _panel_route_by_st(fig.add_subplot(gs[1, :]), df, tag="C", top_n_st=top_n_st)

    # fig.suptitle("Chromosomal and plasmid routes to virulence gene carriage",
                 # x=0.07, ha="left", fontsize=19, fontweight="bold", y=0.965)
    savefig(fig, filename)


# ============================================================================
# MAIN
# ============================================================================
def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate Kleborate surveillance visualizations from a "
                     "Kleborate results table and matching metadata table."
    )
    parser.add_argument(
        "-k", "--kleborate", dest="kleborate_tsv", default=KLEBORATE_TSV,
        help=f"Path to the Kleborate results TSV (default: {KLEBORATE_TSV})",
    )
    parser.add_argument(
        "-m", "--metadata", dest="metadata_tsv", default=METADATA_TSV,
        help=f"Path to the metadata TSV, joined on the first column of each "
             f"file (default: {METADATA_TSV})",
    )
    parser.add_argument(
        "-o", "--output-dir", dest="output_dir", default=OUTPUT_DIR,
        help=f"Directory to write all output figures/tables to, created if "
             f"missing (default: {OUTPUT_DIR})",
    )
    parser.add_argument(
        "--min-genomes-per-st", dest="min_genomes_per_st", type=int,
        default=MIN_GENOMES_PER_ST,
        help=f"STs with fewer genomes than this are grouped into 'Other' "
             f"(default: {MIN_GENOMES_PER_ST})",
    )
    return parser.parse_args()


def main():
    global KLEBORATE_TSV, METADATA_TSV, OUTPUT_DIR, MIN_GENOMES_PER_ST

    args = parse_args()
    KLEBORATE_TSV = args.kleborate_tsv
    METADATA_TSV = args.metadata_tsv
    OUTPUT_DIR = args.output_dir
    MIN_GENOMES_PER_ST = args.min_genomes_per_st

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    df, st_order = prepare(load_data())
    df = assign_clonal_group(df)   # <- capture the return value
    print(f"Total genomes: {len(df)}")
    print(f"ST groups (incl. 'Other' for STs < {MIN_GENOMES_PER_ST} genomes): {len(st_order)}")
    print(df["pathotype"].value_counts())

    # Resistance/virulence-by-lineage plots should only show real lineages
    # with >= MIN_GENOMES_PER_ST genomes -- "Other" (the rare-ST catch-all)
    # is excluded here, same logic as the genotype heatmap.
    st_order_no_other = [st for st in st_order if st != "Other"]

    # Full, unfiltered clonal-group counts + MDR/HV prevalence -- read this
    # BEFORE looking at the heatmap, since the heatmap only shows clonal
    # groups/STs above MIN_GENOMES_PER_ST as their own row; this report
    # shows every literature-defined CG regardless of size.
    cg_summary = report_clonal_group_summary(df)

    # Manuscript summary stats: overall "any acquired AMR determinant"
    # prevalence + per-locus n (%) for every virulence gene cluster and
    # every acquired AMR determinant (prints to console + saves TSVs).
    report_amr_virulence_summary(df)

    # ICEKp variant/ybt lineage prevalence, cargo classes, and the long
    # genome-x-gene table used to join against Bakta/GFF coordinates.
    report_icekp_summary(df)
    flag_icekp1_cargo(df)
    export_icekp_gene_table(df)
    report_icekp_transmission(df)
    df = annotate_virulence_routes(df)
    report_virulence_routes(df)

    # K-locus / O-locus typing confidence: n (%) of genomes per confidence
    # call (Typeable/Untypeable etc.), plus "any confident call" headline
    # stats for each -- prints to console + saves 2 TSVs.
    report_locus_confidence_summary(df)

    plot_score_by_st(df, st_order_no_other, "res_label", RES_COLORS,
                      "Resistance Scores by ST", "Resistance", "resistance_score_by_ST.png")
    plot_score_by_st(df, st_order_no_other, "vir_label", VIR_SCORE_COLORS,
                      "Virulence Scores by ST", "Virulence", "virulence_score_by_ST.png")
    plot_resistance_virulence_scores(df, st_order_no_other)

    # Overall (whole-dataset) score distributions -- grey->red for AMR/
    # resistance score, grey->blue for virulence score -- and the overall
    # pathotype breakdown. None of these are split by ST/CG, so they're
    # unaffected by MIN_GENOMES_PER_ST/"Other" filtering.
    plot_score_distribution_bar(df, COL_RES_SCORE, RES_LABELS, "#a50f15",
                                 "Resistance score distribution", "Resistance score",
                                 "resistance_score_distribution.png")
    plot_score_distribution_bar(df, COL_VIR_SCORE, VIR_LABELS, "#08306b",
                                 "Virulence score distribution", "Virulence score",
                                 "virulence_score_distribution.png")
    plot_pathotype_distribution(df)

    # Resistance vs virulence per ST, with the convergence quadrant shaded.
    # Grouped by raw ST (not ST_group) so a rare convergent lineage keeps its
    # own identity instead of vanishing into "Other" -- see the section notes.
    plot_convergence_lattice(df)              # -> convergence_lattice.png
    plot_convergence_panel_a(df)              # -> convergence_lattice_panel_a.png
    plot_convergence_panel_b(df)              # -> convergence_lattice_panel_b.png
    plot_convergence_scatter(df)              # -> convergence_scatter.png
                                              #    + convergence_by_ST.tsv

    # v3.2.0+ only -- both functions no-op cleanly on v3.1.3 input
    plot_cipro_prediction_by_st(df, st_order_no_other)
    plot_cipro_mic_distribution(df)

    plot_genotype_heatmap(df, st_order)
    plot_carbapenemase_distribution(df, st_order)
    plot_esbl_distribution(df, st_order)
    plot_k_locus_diversity_stacked(df, st_order)
    plot_o_locus_diversity_stacked(df, st_order)
    plot_k_locus_top_bar(df)
    plot_o_locus_top_bar(df)
    plot_k_o_locus_by_st_bubble(df, st_order)              # -> k_o_locus_by_ST_bubble.png
    plot_k_o_locus_by_clonal_group_bubble(df)               # -> k_o_locus_by_clonal_group_bubble.png
    plot_serotype_by_source(df)                             # -> serotype_by_isolation_source.png
    plot_siderophore_mucosity_by_serotype(df)               # -> siderophore_mucosity_by_serotype.png
    plot_pathotype_by_clonal_group(df)
    plot_cg_genome_counts_bar(df, cg_summary)
    plot_st_distribution_waffle(df)
    plot_st_distribution_barchart(df)
    plot_st_locus_alluvial(df)     # -> ST_KO_type_alluvial.png
    plot_cg_locus_alluvial(df)     # -> CG_KO_type_alluvial.png
    plot_st_klocus_alluvial(df)    # -> ST_KO_locus_alluvial.png
    plot_cg_klocus_alluvial(df)    # -> CG_KO_locus_alluvial.png

    # ---- ICEKp figures ----------------------------------------------------
    plot_icekp_by_st(df, st_order_no_other)   # -> icekp_variant_by_ST.png
    plot_icekp_cargo_bar(df)                  # -> icekp_cargo_class.png
    plot_ybt_lineage_bar(df)                  # -> ybt_lineage_distribution.png
    plot_cg_ybt_overview(df)                  # -> CG_ybt_ICEKp_overview.png
                                              #    (Lam et al. 2018 Fig. 4)
    plot_icekp_cg_matrix(df)                  # -> icekp_CG_matrix.png
    plot_icekp_host_breadth(df)               # -> icekp_host_breadth.png
    plot_icekp_acquisition_regression(df)     # -> icekp_acquisition_sampling.png
    plot_icekp_structure_schematic(df)        # -> icekp_structure_schematic.png
    plot_ybt_allele_variation(df)             # -> ybt_allele_variation.png
    plot_virulence_acquisition_routes(df)     # -> virulence_acquisition_routes.png (composite)
    plot_route_by_locus(df)                   # -> route_A_by_locus.png
    plot_score_composition(df)                # -> route_B_score_composition.png
    plot_route_by_st(df)                      # -> route_C_by_ST.png
    plot_kpvp_structure_schematic(df)         # -> kpvp_structure_schematic.png

    save_updated_metadata(df)


    print("\nAll figures written to:", OUTPUT_DIR)


if __name__ == "__main__":
    main()
