# =============================================================================
# Plasmid replicon and priority-gene AMR analysis
#
# Inputs  : MOB-suite (mob_typer + contig report), AMRFinderPlus, Kleborate metadata
# Metadata: assembly, pathotype, ST, clonal_group (case-insensitive column names)
# Outputs : plasmid biology by pathotype, ST x replicon enrichment (Fisher's exact,
#           BH-FDR), replicon co-occurrence network, priority gene x replicon figures,
#           priority gene co-occurrence network, plasmid cargo heatmap, and the
#           manuscript Figures 5 and 6.
#
# Co-occurrence is evaluated at the level of the same assembled contig (directly
# observed linkage), not reconstructed MOB-suite cluster membership.
# =============================================================================

library(dplyr)
library(ggplot2)
library(purrr)
library(readr)
library(tidyr)
library(tibble)
library(stringr)
library(forcats)
library(ggprism)
library(ggpubr)
library(patchwork)
library(vegan)      # diversity()  -- NOTE: must be namespaced (igraph masks it)
library(scales)
library(ggforce)    # geom_sina — discrete-axis-safe point cloud
library(grid)       # unit() in plot_layout
library(ggnewscale) # per-panel fill scales (cargo heatmap)
library(writexl)    # multi-sheet descriptive-stats workbook

# Network analysis and plotting
library(igraph)     # bipartite_projection(); network building
library(ggraph)     # network plotting on ggplot2 grammar

# ── Paths — UPDATE THESE ──────────────────────────────────────────────────────
MOBTYPER_FILE      <- "all_mobtyper_results.txt"
METADATA_FILE      <- "Kleborate_analysis_results/Merged_kleborate_metadata.tsv"
CONTIG_REPORT_FILE <- "all_contig_report.txt"
AMRFINDER_FILE     <- "all_amrfinder_results.tsv"
OUT_DIR            <- "Nov_results/Plasmid_priority_outputs"

# ── Analysis parameters ───────────────────────────────────────────────────────
MIN_ST_N        <- 10      # min isolates per ST for enrichment / network
REPLICON_MIN_N  <- 5       # min total carriers for a replicon to be tested
OR_CAP          <- 250     # OR colour-scale cap (Inf kept in table, capped in plot)
NETWORK_ALL_STS <- FALSE   # FALSE = network of STs with >= MIN_ST_N isolates; TRUE = all STs
CARGO_SCOPE     <- "amr"   # "amr" = acquired AMR genes only for the primary cargo objects
BURDEN_INCLUDE_PLASMID_NEGATIVE <- FALSE  # FALSE = plasmid load over plasmid-positive isolates only; TRUE = include zeros

# ── QC constants ──────────────────────────────────────────────────────────────
# Expected iuc-positive genomes (hvKp + Convergent, from the Kleborate call), compared
# with the VFDB iuc count in hvKp + Convergent genomes. Dataset-specific: update before
# relying on QC_STOP_ON_IUC_MISMATCH.
EXPECTED_IUC_GENOMES      <- 92
IUC_MISMATCH_TOLERANCE    <- 0      # allowed |observed - expected| before flagging
QC_STOP_ON_IUC_MISMATCH   <- FALSE  # TRUE = hard stop on mismatch; FALSE = warn only
# Minimum abricate/VFDB identity & coverage for an accessory-virulence hit to count.
VFDB_MIN_PID              <- 90
VFDB_MIN_PCOV             <- 90

# ── Priority co-occurrence filtering (Figures A & B) ─────────────────────────
# Prune the priority-gene network to its strongest core; tune using the edge-weight
# distribution printed at run time.
PRIORITY_EDGE_MIN   <- 5   # Fig A: draw an edge only if two genes share >=this many plasmids
PARTNER_TOP_K       <- 4   # Fig A: keep at most this many strongest partners PER priority gene
MATRIX_TOP_PARTNERS <- 25  # Fig B: number of partner-gene columns to show (by total co-occurrence)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Shared style ──────────────────────────────────────────────────────────────
# Colourblind-safe palettes: Okabe-Ito (categorical) and Paul Tol (sequential).
OKABE_ITO <- c(black   = "#000000", orange = "#E69F00", skyblue = "#56B4E9",
               green   = "#009E73", yellow = "#F0E442", blue    = "#0072B2",
               vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999")
# Paul Tol sequential palette, used for all continuous scales.
TOL_SEQ <- c("#FFFFE5", "#FFF7BC", "#FEE391", "#FEC44F", "#FB9A29",
             "#EC7014", "#CC4C02", "#993404", "#662506")

# Pathotype palette, shared across figures.
PATHOTYPE_COLS  <- c(Convergent    = "#D55E00",   # Okabe-Ito vermilion -- Convergent (MDR + hypervirulent)
                     "MDR-cKp"     = "#969696",   # medium grey -- MDR-cKp (dominant)
                     hvKp          = "#0072B2",   # Okabe-Ito blue -- hvKp
                     "non-MDR cKp" = "#D9D9D9",   # light grey -- non-MDR cKp (classical, susceptible)
                     Unassigned    = "#F2F2F2")   # near-white -- Unassigned (none in this dataset)
PATHOTYPE_ORDER <- c("Convergent", "MDR-cKp", "hvKp", "non-MDR cKp")
P_ADJUST_METHOD <- "BH"

PWC_STYLE <- list(
  method = "wilcox.test", p.adjust.method = P_ADJUST_METHOD,
  label = "{p.adj.format}{p.adj.signif}", tip.length = 0.01,
  step.increase = 0.08, size = 0.5, label.size = 3.8,
  fontface = "bold", color = "black"
)
PWC_STYLE_SMALL <- modifyList(PWC_STYLE, list(size = 0.65, label.size = 3.6,
                                              fontface = "bold", color = "grey25"))

# Mobility colours (used across all AMR / stress cargo figures) — Okabe-Ito
MOB_LEVELS <- c("conjugative", "mobilizable", "non-mobilizable", "unknown")
MOB_COLS   <- c(conjugative       = OKABE_ITO[["vermillion"]],
                mobilizable       = OKABE_ITO[["orange"]],
                "non-mobilizable" = OKABE_ITO[["blue"]],
                unknown           = OKABE_ITO[["grey"]])

# Priority-class colours (for the co-occurrence network) — Okabe-Ito
PRIORITY_COLS <- c(Carbapenemase = OKABE_ITO[["vermillion"]],
                   ESBL          = OKABE_ITO[["orange"]],
                   Colistin      = OKABE_ITO[["purple"]],
                   Partner       = OKABE_ITO[["grey"]])

# Cargo-heatmap per-panel colour RAMPS (high end of each gradient) — Okabe-Ito.
# Each panel (AMR / Virulence / Stress) gets its own white->colour fill so the
# panels are distinguishable by hue WITHIN the heatmap itself. Named by the facet
# labels used in Section 13.3 so the order is unambiguous.
CARGO_PANEL_COLS <- c("A) AMR class"            = OKABE_ITO[["vermillion"]],
                      "B) Virulence"            = OKABE_ITO[["green"]],
                      "C) Heavy metal / stress" = OKABE_ITO[["blue"]])
# Strip labels shown on the heatmap panels (keys must match the group levels above).
# Strip labels shown on the cargo heatmap panels (keys must match the group levels).
CARGO_PANEL_LAB <- c("A) AMR class"            = "a) AMR class",
                     "B) Virulence"            = "b) Virulence",
                     "C) Heavy metal / stress" = "c) Heavy metal / stress")

theme_mge <- function(base_size = 16) {        # larger base; bold axis/legend text
  theme_prism(base_size = base_size, palette = "black_and_white") +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 4, hjust = 0),
      axis.title       = element_text(face = "bold", size = base_size + 2),
      axis.text        = element_text(face = "bold", size = base_size, colour = "black"),
      legend.title     = element_text(face = "bold", size = base_size + 1),
      legend.text      = element_text(face = "bold", size = base_size),
      strip.text       = element_text(face = "bold", size = base_size + 1),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank()
    )
}

save_fig <- function(plot, name, w = 6, h = 5) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot,
         width = w, height = h, dpi = 300, bg = "white")
  message("  Saved: ", name)
}

composite_annot <- function(title = NULL, caption = NULL) {
  plot_annotation(title = title, caption = caption,
                  tag_levels = "a", tag_suffix = ")")
}

# ── Input-matching audit ──────────────
# Every input is restricted to the metadata cohort with semi_join(meta), which drops
# non-matching assembly IDs silently. This helper reports the match rate per input and lists
# a few unmatched IDs, then returns the table unchanged. Call only after `meta` is built.
audit_match <- function(x, label, id_col = "assembly") {
  ids  <- unique(as.character(x[[id_col]]))
  keep <- ids %in% as.character(meta[[id_col]])
  message(sprintf("  [match] %-11s %d/%d %s IDs matched metadata (%d dropped)",
                  paste0(label, ":"), sum(keep), length(ids), id_col, sum(!keep)))
  if (any(!keep))
    message("          unmatched e.g.: ",
            paste(utils::head(ids[!keep], 5L), collapse = ", "))
  invisible(x)
}

# =============================================================================
# PRIORITY-GENE DEFINITION (single source of truth)
# TEM is excluded; SHV is restricted to known ESBL variants (never intrinsic chromosomal SHV);
# OXA is restricted to OXA-48-like carbapenemases. Extend the regexes for GES or other alleles.
# Input `x` is the bla-stripped gene label (e.g. "OXA-181", "CTX-M-15").
# =============================================================================
classify_priority <- function(x) {
  case_when(
    str_detect(x, "^(NDM|KPC|VIM|IMP)")                        ~ "Carbapenemase",
    str_detect(x, "^OXA-(48|181|232|204|162|58|23|24|40)")     ~ "Carbapenemase",
    str_detect(x, "^CTX-M")                                    ~ "ESBL",
    str_detect(x, "^SHV-(2|2A|5|12|30|31)($|[^0-9])")          ~ "ESBL",
    str_detect(x, "^(VEB|PER)-")                               ~ "ESBL",
    str_detect(x, "^mcr")                                      ~ "Colistin",
    TRUE                                                       ~ NA_character_
  )
}
PRIORITY_CLASS_ORDER <- c("Carbapenemase", "ESBL", "Colistin")

# =============================================================================
# REPLICON NOMENCLATURE STANDARDISATION
# MOB-suite reports opaque cluster names (e.g. rep_cluster_1195) for replicons it cannot
# map to a PlasmidFinder Inc/Col type. The translation to standard names cannot be derived
# from the MOB-suite result tables alone: use the MOB-suite reference clusters.txt or
# re-type the replicon contigs with PlasmidFinder.
#   1. A small built-in seed of well-established mappings is used by default.
#   2. Replicon_name_mapping_TEMPLATE.csv is written, listing every rep_type with its MOB
#      accession(s) and carrier count, to be completed manually.
#   3. If a completed Replicon_name_mapping.csv (REPLICON_MAP_FILE) exists, it overrides
#      and extends the seed.
# Figures and tables display "<internal> (<standard>)" so the opaque IDs stay traceable.
# =============================================================================
REPLICON_MAP_FILE <- "Replicon_name_mapping.csv"   # optional curated input (see above)

# Built-in seed: internal MOB name -> standard PlasmidFinder name.
# rep_cluster_1195 is a ColKP3-type backbone (CP010949), the typical blaOXA-181 / blaOXA-232
# vehicle in K. pneumoniae. ColRNAI_rep_cluster_* already carry a Col designation.
REPCLUSTER_STD <- c(
  "rep_cluster_1195"        = "ColKP3",
  "ColRNAI_rep_cluster_1987" = "ColRNAI",
  "ColRNAI_rep_cluster_1857" = "ColRNAI"
  # ADD completed entries here, or (preferred) via REPLICON_MAP_FILE, e.g.:
)

# Display relabeller: shows the standard PlasmidFinder name when known, otherwise the raw
# MOB-suite `rep_cluster_<n>` ID. Used for labels only, never as a join key.
std_lab <- function(v) {
  std <- unname(REPCLUSTER_STD[v])
  ifelse(!is.na(std) & std != "", std, v)
}

cargo_rep_lab <- function(v) {
  standard <- std_lab(v)
  cluster <- stringr::str_extract(v, "(?<=rep_cluster_)\\d+$")
  
  ifelse(
    is.na(cluster), standard,
    ifelse(standard == v,
           paste0("RC", cluster),
           paste0(standard, " (RC", cluster, ")"))
  )
}

# =============================================================================
# LOAD DATA
# =============================================================================
message("\n=== Loading data ===")

meta <- read_tsv(METADATA_FILE, show_col_types = FALSE) %>%
  rename_with(tolower) %>%
  mutate(pathotype = factor(pathotype, levels = PATHOTYPE_ORDER),
         assembly  = as.character(assembly)) %>%
  filter(!is.na(pathotype))


message("  Metadata: ", nrow(meta), " isolates | ",
        paste(names(table(meta$pathotype)), table(meta$pathotype),
              sep = "=", collapse = ", "))

mob_typer <- read_tsv(MOBTYPER_FILE, show_col_types = FALSE) %>%
  rename(assembly = sample) %>%
  filter(!is.na(predicted_mobility)) %>%
  audit_match("mob_typer") %>%            # report match rate BEFORE the silent drop
  semi_join(meta, by = "assembly")

message("  MOB-typer: ", nrow(mob_typer), " plasmid records across ",
        n_distinct(mob_typer$assembly), " isolates")

# ── Replicon-name mapping: evidence template + optional curated override ──────

# Pair rep_type(s) with their rep_type_accession(s) positionally (both are
# comma-separated in the same order) so each internal name carries its MOB accession.
if (all(c("rep_type(s)", "rep_type_accession(s)") %in% names(mob_typer))) {
  rep_acc_map <- mob_typer %>%
    select(rt = `rep_type(s)`, acc = `rep_type_accession(s)`) %>%
    filter(!is.na(rt), rt != "-") %>%
    mutate(rt  = str_split(rt, ","),
           acc = str_split(acc, ",")) %>%
    mutate(pair = map2(rt, acc, ~tibble(rep_type = str_trim(.x),
                                        accession = str_trim(.y[seq_along(.x)])))) %>%
    select(pair) %>% tidyr::unnest(pair) %>%
    filter(rep_type != "") %>%
    group_by(rep_type) %>%
    summarise(mob_accessions = paste(sort(unique(accession)), collapse = "; "),
              n_plasmid_records = n(), .groups = "drop") %>%
    arrange(desc(n_plasmid_records)) %>%
    mutate(standard_name = unname(REPCLUSTER_STD[rep_type]),
           standard_name = ifelse(is.na(standard_name), "", standard_name),
           needs_external_lookup = standard_name == "" &
             str_detect(rep_type, "rep_cluster"))
  write_csv(rep_acc_map, file.path(OUT_DIR, "Replicon_name_mapping_TEMPLATE.csv"))
  message("  Wrote Replicon_name_mapping_TEMPLATE.csv (",
          sum(rep_acc_map$needs_external_lookup),
          " rep_cluster_* names still need a PlasmidFinder/clusters.txt lookup)")
}

# If a completed mapping file exists, it overrides/extends the built-in seed.
if (file.exists(REPLICON_MAP_FILE)) {
  curated <- read_csv(REPLICON_MAP_FILE, show_col_types = FALSE)
  if (all(c("rep_type", "standard_name") %in% names(curated))) {
    curated <- curated %>% filter(!is.na(standard_name), standard_name != "")
    add <- setNames(curated$standard_name, curated$rep_type)
    REPCLUSTER_STD[names(add)] <- add          # curated wins over the seed
    message("  Loaded curated replicon map: ", length(add), " standardised names.")
  } else {
    message("  NOTE: ", REPLICON_MAP_FILE,
            " lacks rep_type/standard_name columns -- ignored.")
  }
}

# ── Shared ST-level objects ───────────────────────────────────────────────────
top_sts <- meta %>% filter(!is.na(st)) %>% count(st) %>%
  filter(n >= MIN_ST_N) %>% pull(st)

# Figure labels: BARE ST (no clonal group in brackets). CG kept for TABLES only.
st_cg_lookup <- meta %>% filter(!is.na(st)) %>% distinct(st) %>%
  transmute(st, cg_label = st)

st_cg_group <- meta %>% filter(!is.na(st)) %>%
  count(st, clonal_group) %>% group_by(st) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(st, clonal_group)

st_pathotype <- meta %>% filter(!is.na(st)) %>%
  mutate(pathotype = as.character(pathotype),
         pathotype = ifelse(is.na(pathotype) | pathotype == "", "Unassigned", pathotype)) %>%
  count(st, pathotype, name = "n_iso") %>%
  group_by(st) %>%
  mutate(pathotype_purity = n_iso / sum(n_iso)) %>%
  slice_max(n_iso, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(st, pathotype, pathotype_purity)

message("  STs with \u2265", MIN_ST_N, " isolates: ", length(top_sts))

# =============================================================================
#  DESCRIPTIVE STATISTICS
# -----------------------------------------------------------------------------
# =============================================================================
message("\n=== Manuscript descriptive statistics ===")

mt_has <- function(col) col %in% names(mob_typer)

stat_lines <- character(0)                 # collects paste-ready sentences
add_line <- function(...) {
  s <- paste0(...)
  message("  ", s)
  stat_lines <<- c(stat_lines, s)
}
# All descriptive tables are collected here and written ONCE as a single multi-sheet
# workbook (Manuscript_descriptive_statistics.xlsx) at the end of this section,
# instead of many separate CSVs.
desc_tables <- list()

n_isolates <- n_distinct(meta$assembly)
add_line("Isolates analysed: ", n_isolates)

# ── 1. PLASMIDS AND CHROMOSOMES ──────────────────────────────────────────────
n_plasmids       <- nrow(mob_typer)                       # one row = one reconstructed plasmid
plasmids_per_iso <- mob_typer %>% count(assembly, name = "n_plasmids")
n_iso_with_plas  <- nrow(plasmids_per_iso)

add_line("Reconstructed plasmids (MOB-suite): ", n_plasmids,
         " across ", n_iso_with_plas, " isolates (",
         round(100 * n_iso_with_plas / n_isolates, 1), "% plasmid-positive)")
add_line("Plasmids per isolate: median ", median(plasmids_per_iso$n_plasmids),
         " (range ", min(plasmids_per_iso$n_plasmids), "\u2013",
         max(plasmids_per_iso$n_plasmids), ", mean ",
         round(mean(plasmids_per_iso$n_plasmids), 2), ")")

# chromosomes / molecule-type breakdown from the contig report
if (file.exists(CONTIG_REPORT_FILE)) {
  cr <- read_tsv(CONTIG_REPORT_FILE, show_col_types = FALSE) %>%
    rename(assembly = sample) %>% semi_join(meta, by = "assembly")
  if ("molecule_type" %in% names(cr)) {
    chrom <- cr %>% filter(molecule_type == "chromosome")
    plas  <- cr %>% filter(molecule_type == "plasmid")
    add_line("Chromosomes reconstructed: ", n_distinct(chrom$assembly),
             " isolates (", nrow(chrom), " chromosome contigs)")
    add_line("Plasmid contigs: ", nrow(plas), " forming ",
             plas %>% distinct(assembly, primary_cluster_id) %>% nrow(),
             " distinct plasmid molecules (clusters)")
  }
}

# ── 2. REPLICON TYPES ────────────────────────────────────────────────────────
rep_long_ds <- mob_typer %>%
  select(assembly, rep = `rep_type(s)`) %>%
  filter(!is.na(rep), rep != "-") %>%
  separate_rows(rep, sep = ",") %>% mutate(rep = str_trim(rep)) %>%
  filter(rep != "")

n_rep_types      <- n_distinct(rep_long_ds$rep)
n_plasmids_typed <- mob_typer %>%
  filter(!is.na(`rep_type(s)`), `rep_type(s)` != "-") %>% nrow()

add_line("Distinct replicon (rep) types: ", n_rep_types)
add_line("Plasmids with an assigned replicon: ", n_plasmids_typed, "/", n_plasmids,
         " (", round(100 * n_plasmids_typed / n_plasmids, 1),
         "%); untyped: ", n_plasmids - n_plasmids_typed)

rep_per_iso <- rep_long_ds %>% distinct(assembly, rep) %>%
  count(assembly, name = "n_rep_types")
add_line("Replicon types per isolate: median ", median(rep_per_iso$n_rep_types),
         " (range ", min(rep_per_iso$n_rep_types), "\u2013",
         max(rep_per_iso$n_rep_types), ")")

rep_type_freq <- rep_long_ds %>% distinct(assembly, rep) %>%
  count(rep, name = "n_isolates", sort = TRUE) %>%
  mutate(pct_isolates = round(100 * n_isolates / n_isolates, 1))
desc_tables[["replicon_type_freq"]] <- rep_type_freq

# ── 3. MOB RELAXASES ─────────────────────────────────────────────────────────
if (mt_has("relaxase_type(s)")) {
  relax_long <- mob_typer %>%
    select(assembly, relax = `relaxase_type(s)`) %>%
    filter(!is.na(relax), relax != "-") %>%
    separate_rows(relax, sep = ",") %>% mutate(relax = str_trim(relax)) %>%
    filter(relax != "")
  
  n_relax_types    <- n_distinct(relax_long$relax)
  n_plasmids_relax <- mob_typer %>%
    filter(!is.na(`relaxase_type(s)`), `relaxase_type(s)` != "-") %>% nrow()
  
  add_line("Distinct MOB relaxase types: ", n_relax_types,
           " (", paste(sort(unique(relax_long$relax)), collapse = ", "), ")")
  add_line("Plasmids carrying a relaxase (mobilisation machinery): ",
           n_plasmids_relax, "/", n_plasmids, " (",
           round(100 * n_plasmids_relax / n_plasmids, 1), "%)")
  
  relax_breakdown <- relax_long %>% count(relax, name = "n_plasmid_hits") %>%
    arrange(desc(n_plasmid_hits))
  desc_tables[["relaxase_breakdown"]] <- relax_breakdown
} else {
  message("  NOTE: no `relaxase_type(s)` column in mob_typer -- relaxase stats skipped.")
}

# ── 4. PLASMID SIZE ("Plasmids ranged in size from ...") ─────────────────────
if (mt_has("size")) {
  sz <- suppressWarnings(as.numeric(mob_typer$size)); sz <- sz[!is.na(sz)]
  add_line("Plasmids ranged in size from ", format(min(sz), big.mark = ","),
           " to ", format(max(sz), big.mark = ","), " bp (median ",
           format(round(median(sz)), big.mark = ","), " bp; IQR ",
           format(round(quantile(sz, .25)), big.mark = ","), "\u2013",
           format(round(quantile(sz, .75)), big.mark = ","), " bp)")
  add_line("  ...equivalently ", round(min(sz) / 1000, 1), "\u2013",
           round(max(sz) / 1000, 1), " kb (median ",
           round(median(sz) / 1000, 1), " kb)")
  
  size_by_mob <- mob_typer %>%
    transmute(size = suppressWarnings(as.numeric(size)), predicted_mobility) %>%
    filter(!is.na(size)) %>%
    group_by(predicted_mobility) %>%
    summarise(n = n(), median_bp = round(median(size)),
              min_bp = min(size), max_bp = max(size), .groups = "drop") %>%
    arrange(desc(median_bp))
  desc_tables[["plasmid_size_by_mobility"]] <- size_by_mob
} else {
  message("  NOTE: no `size` column in mob_typer -- size range skipped.")
}

# ── 5. PREDICTED MOBILITY (overall) ──────────────────────────────────────────
mob_overall <- mob_typer %>%
  mutate(predicted_mobility = ifelse(is.na(predicted_mobility) | predicted_mobility == "",
                                     "unknown", predicted_mobility)) %>%
  count(predicted_mobility, name = "n_plasmids") %>%
  mutate(pct = round(100 * n_plasmids / sum(n_plasmids), 1)) %>%
  arrange(desc(n_plasmids))
desc_tables[["mobility_overall"]] <- mob_overall
for (i in seq_len(nrow(mob_overall)))
  add_line("Mobility \u2014 ", mob_overall$predicted_mobility[i], ": ",
           mob_overall$n_plasmids[i], " (", mob_overall$pct[i], "%)")

# ── 6. CONJUGATION MACHINERY: MPF (T4SS) and oriT ────────────────────────────
if (mt_has("mpf_type")) {
  n_mpf <- mob_typer %>% filter(!is.na(mpf_type), mpf_type != "-") %>% nrow()
  add_line("Plasmids with a mating-pair-formation (MPF/T4SS) system: ",
           n_mpf, "/", n_plasmids, " (", round(100 * n_mpf / n_plasmids, 1), "%)")
  desc_tables[["mpf_breakdown"]] <- mob_typer %>%
    filter(!is.na(mpf_type), mpf_type != "-") %>%
    count(mpf_type, name = "n_plasmids") %>% arrange(desc(n_plasmids))
}
if (mt_has("orit_type(s)")) {
  n_orit <- mob_typer %>% filter(!is.na(`orit_type(s)`), `orit_type(s)` != "-") %>% nrow()
  add_line("Plasmids with a predicted oriT: ", n_orit, "/", n_plasmids,
           " (", round(100 * n_orit / n_plasmids, 1), "%)")
}

# ── 7. PER-PATHOTYPE PANEL MEDIANS (Fig 4a / 4b / 4c) ────────────────────────
# 7a load per isolate (0 for plasmid-negative isolates)
load_ds <- plasmids_per_iso %>%
  right_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  mutate(n_plasmids = replace_na(n_plasmids, 0))

# 7c effective Shannon replicon diversity (recomputed here; self-contained)
inc_pa_ds <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  select(assembly, rep = `rep_type(s)`) %>%
  filter(!is.na(rep), rep != "-") %>%
  separate_rows(rep, sep = ",") %>%
  mutate(rep = str_trim(rep), present = 1L) %>%
  distinct(assembly, rep, .keep_all = TRUE) %>%
  pivot_wider(names_from = rep, values_from = present, values_fill = 0L) %>%
  column_to_rownames("assembly")
eff_div_ds <- vegan::diversity(inc_pa_ds, index = "shannon") %>% exp() %>%
  enframe(name = "assembly", value = "eff_shannon")

panel_medians <- meta %>% select(assembly, pathotype) %>%
  left_join(load_ds %>% select(assembly, n_plasmids), by = "assembly") %>%
  left_join(rep_per_iso, by = "assembly") %>%
  left_join(eff_div_ds, by = "assembly") %>%
  mutate(n_plasmids  = replace_na(n_plasmids, 0),
         n_rep_types = replace_na(n_rep_types, 0)) %>%
  group_by(pathotype) %>%
  summarise(
    n_isolates         = n(),
    plasmids_median    = median(n_plasmids, na.rm = TRUE),
    plasmids_q1        = quantile(n_plasmids, .25, na.rm = TRUE),
    plasmids_q3        = quantile(n_plasmids, .75, na.rm = TRUE),
    rep_types_median   = median(n_rep_types, na.rm = TRUE),
    rep_types_q1       = quantile(n_rep_types, .25, na.rm = TRUE),
    rep_types_q3       = quantile(n_rep_types, .75, na.rm = TRUE),
    eff_shannon_median = round(median(eff_shannon, na.rm = TRUE), 2),
    eff_shannon_q1     = round(quantile(eff_shannon, .25, na.rm = TRUE), 2),
    eff_shannon_q3     = round(quantile(eff_shannon, .75, na.rm = TRUE), 2),
    .groups = "drop") %>%
  arrange(factor(pathotype, levels = PATHOTYPE_ORDER))
desc_tables[["pathotype_panel_medians"]] <- panel_medians

for (i in seq_len(nrow(panel_medians))) {
  r <- panel_medians[i, ]
  add_line(as.character(r$pathotype), " (n=", r$n_isolates,
           "): plasmid load median ", r$plasmids_median,
           " [IQR ", r$plasmids_q1, "\u2013", r$plasmids_q3, "]; ",
           "replicon types median ", r$rep_types_median,
           " [", r$rep_types_q1, "\u2013", r$rep_types_q3, "]; ",
           "eff. Shannon median ", r$eff_shannon_median,
           " [", r$eff_shannon_q1, "\u2013", r$eff_shannon_q3, "]")
}

# 7b mobility class proportions per pathotype (backing table for Fig 4b)
desc_tables[["mobility_by_pathotype"]] <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  mutate(predicted_mobility = ifelse(is.na(predicted_mobility) | predicted_mobility == "",
                                     "unknown", predicted_mobility)) %>%
  count(pathotype, predicted_mobility, name = "n") %>%
  group_by(pathotype) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()

# ── 8. PRIORITY RESISTANCE GENE CARRIAGE (if AMRFinder present) ──────────────
if (file.exists(AMRFINDER_FILE)) {
  amr_ds <- read_tsv(AMRFINDER_FILE, show_col_types = FALSE) %>%
    rename(assembly = Name, gene = `Element symbol`) %>%
    semi_join(meta, by = "assembly") %>%
    mutate(gene_lab = str_remove(gene, "^bla"),
           priority_class = classify_priority(gene_lab))
  
  prio_counts <- amr_ds %>% filter(!is.na(priority_class)) %>%
    distinct(assembly, priority_class) %>%
    count(priority_class, name = "n_iso_pos") %>%
    mutate(pct = round(100 * n_iso_pos / n_isolates, 1)) %>%
    arrange(match(priority_class, PRIORITY_CLASS_ORDER))
  desc_tables[["priority_gene_carriage"]] <- prio_counts
  for (i in seq_len(nrow(prio_counts)))
    add_line(prio_counts$priority_class[i], "-positive isolates: ",
             prio_counts$n_iso_pos[i], " (", prio_counts$pct[i], "%)")
}

# ── WRITE ONE MULTI-SHEET DESCRIPTIVE-STATS WORKBOOK ─────────────────────────
# Single file: paste-ready sentences on the first sheet, each descriptive table
# on its own sheet.
desc_sheets <- c(list(summary_sentences = tibble(statement = stat_lines)), desc_tables)
writexl::write_xlsx(desc_sheets,
                    file.path(OUT_DIR, "Manuscript_descriptive_statistics.xlsx"))
message("  Saved: Manuscript_descriptive_statistics.xlsx (", length(desc_sheets), " sheets)")

# =============================================================================
# FIGURE PLASMID BIOLOGY BY PATHOTYPE
# =============================================================================
message("\n=== Figure : Plasmid biology by pathotype ===")

# ── 4a: Plasmid load per isolate ──────────────────────────────────────────────
plasmid_load <- mob_typer %>%
  count(assembly, name = "n_plasmids") %>%
  right_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  mutate(n_plasmids = replace_na(n_plasmids, 0))

# Scope for the burden figure (see BURDEN_INCLUDE_PLASMID_NEGATIVE). Default drops
# plasmid-negative isolates so the violin reflects plasmids per plasmid-carrying isolate.
plasmid_load_fig <- if (BURDEN_INCLUDE_PLASMID_NEGATIVE) plasmid_load else
  dplyr::filter(plasmid_load, n_plasmids > 0)
burden_y_lab <- if (BURDEN_INCLUDE_PLASMID_NEGATIVE) "Plasmids per isolate (n)" else
  "Plasmids per plasmid-positive isolate (n)"
message("  Fig 5a burden scope: ",
        if (BURDEN_INCLUDE_PLASMID_NEGATIVE) "ALL isolates (zeros included)"
        else paste0("plasmid-positive only (", sum(plasmid_load$n_plasmids > 0),
                    "/", nrow(plasmid_load), " isolates)"))

# plasmid-positive isolate count per pathotype -> appended to x-axis labels (Fig 5a/b)
burden_n   <- plasmid_load_fig %>% count(pathotype, name = "n")
.bn        <- burden_n$n[match(PATHOTYPE_ORDER, as.character(burden_n$pathotype))]
.bn[is.na(.bn)] <- 0
burden_xlab <- setNames(paste0(PATHOTYPE_ORDER, "\n(n=", .bn, ")"), PATHOTYPE_ORDER)

# Pairwise Wilcoxon brackets are not meaningful for very small groups (e.g. hvKp); flag
# small groups so the figure legend can state that comparisons involving them are indicative.
.small_grp <- PATHOTYPE_ORDER[.bn > 0 & .bn < 5]
if (length(.small_grp))
  message("  NOTE (Fig 4a/5a): small pathotype group(s) n<5 — ",
          paste0(.small_grp, " (n=", .bn[.bn > 0 & .bn < 5], ")", collapse = ", "),
          ". Wilcoxon comparisons involving these are indicative only; state this in the legend.")

# Plasmid load = number of reconstructed plasmids per isolate (one mob_typer row = one
# MOB-suite primary cluster), not replicon-marker counts. Both are tabulated in Section 13.4.
message("  Fig 4a plasmid load uses RECONSTRUCTED-PLASMID counts (mob_typer rows per isolate)")

p_load <- ggplot(plasmid_load_fig, aes(pathotype, n_plasmids, fill = pathotype)) +
  geom_violin(alpha = 0.7, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  geom_sina(aes(colour = pathotype), size = 0.4, alpha = 0.3, maxwidth = 0.6) +
  do.call(geom_pwc, PWC_STYLE) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_colour_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER, labels = burden_xlab) +
  labs(
    #title = "Plasmid replicon load by pathotype",
    x = NULL,
    y = burden_y_lab) +
  theme_mge() +
  theme(axis.text.x = element_text(size = 12.5))   # x categories: small enough to avoid crowding
save_fig(p_load, "Fig4a_plasmid_load")

# ── 4b: Plasmid mobility class ────────────────────────────────────────────────
MOB_COLS_CLASS <- c(Conjugative = "#C0392B", Mobilizable = "#E67E22",
                    "Non-mobilizable" = "#7F8C8D", Unknown = "#BDC3C7")
mob_class <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype), !is.na(predicted_mobility)) %>%
  mutate(mobility = case_when(
    predicted_mobility == "conjugative"     ~ "Conjugative",
    predicted_mobility == "mobilizable"     ~ "Mobilizable",
    predicted_mobility == "non-mobilizable" ~ "Non-mobilizable",
    TRUE                                    ~ "Unknown"),
    mobility = factor(mobility, levels = names(MOB_COLS_CLASS))) %>%
  count(pathotype, mobility) %>%
  group_by(pathotype) %>% mutate(pct = n / sum(n) * 100) %>% ungroup()

# Fig 5b denominator = number of PLASMIDS per pathotype (not isolates). Append to x labels.
mob_n   <- mob_class %>% group_by(pathotype) %>% summarise(n = sum(n), .groups = "drop")
.mn     <- mob_n$n[match(PATHOTYPE_ORDER, as.character(mob_n$pathotype))]
.mn[is.na(.mn)] <- 0
mob_xlab <- setNames(paste0(PATHOTYPE_ORDER, "\n(n=", .mn, ")"), PATHOTYPE_ORDER)

p_mobclass <- ggplot(mob_class, aes(pathotype, pct, fill = mobility)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7,
           colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct > 5, paste0(round(pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 5,
            colour = "black", fontface = "bold") +
  scale_fill_manual(values = MOB_COLS_CLASS, name = "Mobility class") +
  scale_x_discrete(limits = PATHOTYPE_ORDER, labels = mob_xlab) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(
    #title = "Plasmid mobility class by pathotype", 
    x = NULL,
    y = "Percentage of plasmids (%)") +
  theme_mge() +
  theme(legend.position = "right", legend.justification = "top",
        legend.text = element_text(face = "bold", size = 14),
        legend.title = element_text(face = "bold", size = 15),
        axis.text = element_text(face = "bold", size = 14, color = "black"),
        axis.text.x = element_text(face = "bold", size = 12.5, color = "black"))  # x categories
save_fig(p_mobclass, "Fig4b_mobility_class", w = 7)

# ── 4c: Replicon diversity per isolate (effective Shannon) ────────────────────
inc_long <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype, st), by = "assembly") %>%
  filter(!is.na(st)) %>%
  select(assembly, st, rep_type = `rep_type(s)`) %>%
  filter(!is.na(rep_type), rep_type != "-") %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type)) %>%
  filter(str_starts(rep_type, "Inc"))          # network / diversity: Inc-typed only

inc_pa <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  select(assembly, rep_type = `rep_type(s)`) %>%
  filter(!is.na(rep_type), rep_type != "-") %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type), present = 1L) %>%
  distinct(assembly, rep_type, .keep_all = TRUE) %>%
  pivot_wider(names_from = rep_type, values_from = present, values_fill = 0L) %>%
  column_to_rownames("assembly")

eff_div <- vegan::diversity(inc_pa, index = "shannon") %>% exp() %>%
  enframe(name = "assembly", value = "eff_shannon") %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly")

p_div <- ggplot(eff_div, aes(pathotype, eff_shannon, fill = pathotype)) +
  geom_violin(alpha = 0.8, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  geom_sina(colour = "black", size = 0.4, alpha = 0.3, maxwidth = 0.6) +
  do.call(geom_pwc, PWC_STYLE_SMALL) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  labs(
    x = NULL,
    y = "Effective Shannon diversity") +
  theme_mge()
save_fig(p_div, "Fig4c_replicon_diversity")

# ── 4: composite ──────────────────────────────────────────────────────────────
fig4_composite <- ((p_load | p_mobclass | p_div) + composite_annot()) &
  theme(plot.tag = element_text(face = "bold", size = 14))
save_fig(fig4_composite, "Fig4_composite", w = 20, h = 7)

# ── Replicon prevalence table (all replicons, isolate-level) ──────────────────
rep_type_all <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  select(assembly, pathotype, rep_type = `rep_type(s)`) %>%
  filter(!is.na(rep_type), rep_type != "-") %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type))

total_isolates    <- n_distinct(mob_typer$assembly)
n_rep_types_total <- n_distinct(rep_type_all$rep_type)

rep_type_table <- rep_type_all %>%
  distinct(assembly, rep_type) %>%
  count(rep_type, name = "n_isolates") %>%
  mutate(pct_isolates = round(100 * n_isolates / total_isolates, 2)) %>%
  arrange(desc(n_isolates))
write_csv(rep_type_table, file.path(OUT_DIR, "RepType_full_table.csv"))
message("  Saved: RepType_full_table.csv (", n_rep_types_total, " distinct replicon types)")

# =============================================================================
# FIGURE 9 — ST x REPLICON ENRICHMENT (Fisher's exact, BH-FDR)
#   + full table AND formatted significant-hits table
# =============================================================================
message("\n=== Figure 9: ST x replicon enrichment ===")

BRACKET_IN       <- 0.28
#   matched the actual label "MDR-cKp", so those STs fell through to the NA bucket and
#   sorted to the bottom of Fig 9. Aligned to the canonical pathotype labels below.
PATHOTYPE_LEVELS <- c(PATHOTYPE_ORDER, "Unassigned")   # Convergent, MDR-cKp, hvKp, non-MDR cKp, Unassigned

enrich_replicons <- rep_type_all %>% distinct(assembly, rep_type) %>%
  count(rep_type, name = "n_total_carriers") %>%
  filter(n_total_carriers >= REPLICON_MIN_N) %>% pull(rep_type)

carrier_set <- rep_type_all %>% filter(rep_type %in% enrich_replicons) %>%
  distinct(assembly, rep_type)

meta_st_all <- meta %>% select(assembly, st) %>% filter(!is.na(st))
total_n_all <- n_distinct(meta_st_all$assembly)

message("  Testing ", length(top_sts), " STs x ", length(enrich_replicons),
        " replicons = ", length(top_sts) * length(enrich_replicons), " tests")

enrich_results <- tidyr::crossing(st = top_sts, rep_type = enrich_replicons) %>%
  rowwise() %>%
  mutate(
    st_members   = list(meta_st_all$assembly[meta_st_all$st == st]),
    n_st         = length(st_members),
    carriers_all = list(carrier_set$assembly[carrier_set$rep_type == rep_type]),
    a            = length(intersect(carriers_all, st_members)),
    b            = n_st - a,
    c            = length(carriers_all) - a,
    d            = (total_n_all - n_st) - c,
    prevalence_pct = 100 * a / n_st
  ) %>%
  ungroup() %>% select(-st_members, -carriers_all) %>%
  rowwise() %>%
  mutate(
    fisher  = list(fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")),
    p_value = fisher$p.value,
    OR      = unname(fisher$estimate)
  ) %>% ungroup() %>% select(-fisher) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

write_csv(enrich_results, file.path(OUT_DIR, "ST_replicon_enrichment_full_table.csv"))

# ── Formatted SIGNIFICANT-hits table (Inf preserved; CG + pathotype joined) ───
sig_table <- enrich_results %>%
  filter(p_adj < 0.05) %>%
  left_join(st_cg_group, by = "st") %>%
  left_join(st_pathotype %>% select(st, pathotype), by = "st") %>%
  mutate(pathotype = ifelse(is.na(pathotype), "Unassigned", pathotype),
         odds_ratio = OR,                                   # Inf kept as-is
         odds_ratio_display = ifelse(is.infinite(OR), "Inf", sprintf("%.1f", OR))) %>%
  mutate(replicon_standard = unname(REPCLUSTER_STD[rep_type]),
         replicon_standard = ifelse(is.na(replicon_standard), "", replicon_standard)) %>%
  transmute(ST = st, clonal_group, pathotype,
            replicon = rep_type, replicon_standard,
            prevalence_pct = round(prevalence_pct, 1),
            n_carriers = a, n_ST_isolates = n_st,
            odds_ratio, odds_ratio_display,
            p_value = signif(p_value, 3), p_adj = signif(p_adj, 3)) %>%
  arrange(factor(pathotype, levels = PATHOTYPE_LEVELS), desc(prevalence_pct))

write_csv(sig_table, file.path(OUT_DIR, "ST_replicon_enrichment_SIGNIFICANT_table.csv"))
message("  Saved: enrichment tables (", nrow(enrich_results), " tests; ",
        nrow(sig_table), " significant at FDR<0.05)")

# ── Plot ──────────────────────────────────────────────────────────────────────
sig_enrich <- enrich_results %>%
  filter(p_adj < 0.05) %>%
  left_join(st_cg_lookup, by = "st") %>%
  left_join(st_pathotype %>% select(st, pathotype), by = "st") %>%
  mutate(pathotype = ifelse(is.na(pathotype), "Unassigned", pathotype))

square_bracket <- function(ymin, ymax, x_tip = 0, x_arm = 1) {
  x_spine <- x_tip + 0.45 * (x_arm - x_tip)
  list(
    spine = data.frame(x = c(x_arm, x_spine, x_spine, x_arm),
                       y = c(ymin,  ymin,    ymax,    ymax)),
    tick  = data.frame(x = c(x_spine, x_tip),
                       y = c((ymin + ymax) / 2, (ymin + ymax) / 2))
  )
}

if (nrow(sig_enrich) == 0) {
  message("  No significant associations at FDR<0.05 -- skipping Fig 9 plot.")
} else {
  observed_patho <- sort(unique(sig_enrich$pathotype))
  ord <- match(tolower(observed_patho), tolower(PATHOTYPE_LEVELS))
  patho_rank <- tibble(pathotype = observed_patho, .ord = ord) %>%
    arrange(is.na(.ord), .ord, pathotype) %>% pull(pathotype)
  
  st_order_df <- sig_enrich %>%
    count(cg_label, pathotype, name = "n_sig") %>%
    mutate(cg_label = as.character(cg_label),
           patho_ord = match(pathotype, patho_rank)) %>%
    arrange(patho_ord, desc(n_sig), cg_label)
  
  st_levels <- rev(st_order_df$cg_label)
  n_rows    <- length(st_levels)
  rep_order_enrich <- sig_enrich %>% count(rep_type, sort = TRUE) %>% pull(rep_type)
  
  plot_df <- sig_enrich %>%
    mutate(OR_capped = pmin(OR, OR_CAP),
           rep_type  = factor(rep_type, levels = rep_order_enrich),
           cg_label  = factor(as.character(cg_label), levels = st_levels))
  
  lab_in       <- 0.14 * max(nchar(patho_rank)) + 0.25
  panel_in     <- BRACKET_IN + lab_in
  frac_bracket <- BRACKET_IN / panel_in
  x_arm <- 1; x_tip <- 1 - frac_bracket; x_lab <- x_tip - 0.04
  
  brace_pos <- st_order_df %>%
    mutate(ypos = match(cg_label, st_levels)) %>%
    group_by(pathotype) %>%
    summarise(ymin = min(ypos) - 0.42, ymax = max(ypos) + 0.42,
              ymid = (min(ypos) + max(ypos)) / 2, .groups = "drop")
  
  bracket_parts <- lapply(seq_len(nrow(brace_pos)), function(i) {
    b <- square_bracket(brace_pos$ymin[i], brace_pos$ymax[i], x_tip = x_tip, x_arm = x_arm)
    list(spine = transform(b$spine, pathotype = brace_pos$pathotype[i]),
         tick  = transform(b$tick,  pathotype = brace_pos$pathotype[i]))
  })
  bracket_spine <- bind_rows(lapply(bracket_parts, `[[`, "spine"))
  bracket_tick  <- bind_rows(lapply(bracket_parts, `[[`, "tick"))
  
  p_brace <- ggplot() +
    geom_path(data = bracket_spine, aes(x, y, group = pathotype),
              linewidth = 0.5, colour = "grey25", lineend = "butt", linejoin = "mitre") +
    geom_path(data = bracket_tick, aes(x, y, group = pathotype),
              linewidth = 1.2, colour = "grey25", lineend = "butt") +
    geom_text(data = brace_pos, aes(x = x_lab, y = ymid, label = pathotype),
              hjust = 1, vjust = 0.5, size = 5.6, fontface = "bold", colour = "grey15") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0.4, n_rows + 0.6),
                    expand = FALSE, clip = "off") +
    theme_void() + theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 18))
  
  p_enrichment <- ggplot(plot_df, aes(rep_type, cg_label,
                                      size = prevalence_pct, colour = OR_capped)) +
    geom_point(alpha = 0.85) +
    scale_size_continuous(name = "Prevalence (%)\nwithin ST", range = c(1, 12),
                          breaks = c(10, 25, 50, 75, 100), limits = c(0, 100)) +
    scale_colour_gradientn(colours = TOL_SEQ,
                           name = paste0("Odds Ratio\n(capped at ", OR_CAP, ")"),
                           limits = c(0, OR_CAP)) +
    scale_x_discrete(position = "top", labels = std_lab) +
    scale_y_discrete(expand = expansion(add = 0.6)) +
    labs(x = "Inc / replicon type", y = NULL) +
    theme_mge() +
    theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 13),
          axis.text.y = element_text(size = 12), legend.position = "right",
          plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 0))
  
  p_fig9 <- (p_brace | p_enrichment) +
    plot_layout(widths = unit(c(panel_in, 1), c("in", "null"))) +
    plot_annotation(
    )
  
  save_fig(p_fig9, "Fig9_ST_replicon_enrichment",
           w = max(12, length(rep_order_enrich) * 0.5) + panel_in,
           h = max(6, n_rows * 0.35 + 2.5))
}

# =============================================================================
# FIGURE 10 — PLASMID REPLICON CO-OCCURRENCE NETWORK
#   Inc-typed replicons only. ST scope controlled by NETWORK_ALL_STS.
# =============================================================================
message("\n=== Figure 10: Replicon co-occurrence network ===")

LABEL_TOP_N <- 20
network_sts <- if (NETWORK_ALL_STS) unique(meta$st[!is.na(meta$st)]) else top_sts

st_replicon_presence <- inc_long %>%
  filter(st %in% network_sts) %>% distinct(st, rep_type)

bipartite_mat <- st_replicon_presence %>%
  mutate(present = 1L) %>%
  pivot_wider(names_from = rep_type, values_from = present, values_fill = 0L) %>%
  column_to_rownames("st") %>% as.matrix()

bg   <- graph_from_incidence_matrix(bipartite_mat, weighted = NULL)
proj <- bipartite_projection(bg)
replicon_net <- proj$proj2

V(replicon_net)$degree <- igraph::degree(replicon_net)
hub_table <- tibble(replicon = V(replicon_net)$name,
                    degree = V(replicon_net)$degree) %>% arrange(desc(degree))
write_csv(hub_table, file.path(OUT_DIR, "Replicon_network_degree_table.csv"))
message("  Network: ", vcount(replicon_net), " nodes, ", ecount(replicon_net),
        " edges | degree range ", min(hub_table$degree), "\u2013", max(hub_table$degree),
        if (NETWORK_ALL_STS) " (ALL STs)" else paste0(" (ST\u2265", MIN_ST_N, ")"))

top_degree_cutoff <- hub_table %>% slice_head(n = LABEL_TOP_N) %>% pull(degree) %>% min()
V(replicon_net)$show_label <- V(replicon_net)$degree >= top_degree_cutoff

set.seed(42)
p_network <- ggraph(replicon_net, layout = "fr") +
  geom_edge_link(aes(width = weight, colour = weight), alpha = 0.6) +
  scale_edge_width(range = c(0.2, 2.5), name = "Shared STs") +
  scale_edge_colour_gradient(low = "grey80", high = "grey10", guide = "none") +
  geom_node_point(aes(size = degree, colour = degree)) +
  scale_size_continuous(range = c(2, 12), name = "Degree", guide = "none") +
  scale_colour_gradientn(colours = TOL_SEQ, name = "Degree\n(connections)") +
  geom_node_text(aes(label = ifelse(show_label, name, "")), repel = TRUE,
                 size = 3.2, fontface = "bold", max.overlaps = 20) +
  labs(
  ) +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, colour = "grey30"),
        legend.position = "right")
save_fig(p_network, "Fig10_replicon_network", w = 8, h = 7)

# =============================================================================
# FIGURE C — REPLICON NETWORK, RESTYLED
#   Same co-occurrence graph as Fig 10. Node colour = replicon family, shape = dominant
#   predicted mobility, size = degree. Edges are shared-ST weights (no sign analysis).
# =============================================================================
message("\n=== Figure C: restyled replicon network (family + mobility) ===")

# ── replicon -> family mapper ────────────────────────────────────────────────
replicon_family <- function(x) {
  case_when(
    str_detect(x, "^IncF")                         ~ "F-like",
    str_detect(x, "^(Col|p0111|rep_cluster)")      ~ "Col-like",
    str_detect(x, "^IncX")                         ~ "X-like",
    str_detect(x, "^Inc(HI|A/C|C|C2)")             ~ "HI/A-C-like",
    str_detect(x, "^Inc(I|I1|I2|I-gamma|B/O|K|Z|N|L|M|L/M|Q|R|U|Y|P|T|W)") ~ "B/O/K/Z & Inc-other",
    TRUE                                           ~ "Untyped/other"
  )
}
FAMILY_COLS <- c("F-like"              = OKABE_ITO[["purple"]],
                 "Col-like"            = OKABE_ITO[["blue"]],
                 "X-like"              = OKABE_ITO[["orange"]],
                 "HI/A-C-like"         = OKABE_ITO[["vermillion"]],
                 "B/O/K/Z & Inc-other" = OKABE_ITO[["skyblue"]],
                 "Untyped/other"       = OKABE_ITO[["grey"]])

# ── per-replicon dominant predicted mobility (from mob_typer) ─────────────────
replicon_mobility <- mob_typer %>%
  select(rep_type = `rep_type(s)`, predicted_mobility) %>%
  filter(!is.na(rep_type), rep_type != "-") %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type),
         predicted_mobility = ifelse(is.na(predicted_mobility) | predicted_mobility == "",
                                     "unknown", predicted_mobility)) %>%
  count(rep_type, predicted_mobility) %>%
  group_by(rep_type) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(rep_type, dom_mobility = predicted_mobility)

MOBILITY_SHAPES <- c(conjugative = 21, mobilizable = 22,
                     "non-mobilizable" = 23, unknown = 24)  # circle / square / diamond / triangle

V(replicon_net)$family <- replicon_family(V(replicon_net)$name)
V(replicon_net)$dom_mobility <- replicon_mobility$dom_mobility[
  match(V(replicon_net)$name, replicon_mobility$rep_type)]
V(replicon_net)$dom_mobility[is.na(V(replicon_net)$dom_mobility)] <- "unknown"

set.seed(42)
p_figC <- ggraph(replicon_net, layout = "fr") +
  geom_edge_link(aes(width = weight), colour = "grey15", alpha = 0.7) +
  scale_edge_width(range = c(0.2, 2.6), name = "Shared STs") +
  geom_node_point(aes(size = degree, fill = family, shape = dom_mobility),
                  colour = "grey20", stroke = 0.5) +
  scale_shape_manual(values = MOBILITY_SHAPES, name = "Predicted mobility",
                     drop = FALSE) +
  scale_fill_manual(values = FAMILY_COLS, name = "Replicon family", drop = FALSE) +
  scale_size_continuous(range = c(3, 14), name = "Degree", guide = "none") +
  geom_node_text(aes(label = ifelse(show_label, name, "")), repel = TRUE,
                 size = 6, fontface = "bold", max.overlaps = 20, seed = 42) +
  guides(fill  = guide_legend(override.aes = list(shape = 21, size = 6)),
         shape = guide_legend(override.aes = list(size = 6, fill = "black"))) +
  labs(
  ) +
  theme_void(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18),
        plot.subtitle = element_text(size = 13, colour = "grey30"),
        legend.position = "right",
        legend.title = element_text(face = "bold", size = 17),
        legend.text  = element_text(face = "bold", size = 16),
        legend.box.margin = margin(l = 6),
        plot.margin = margin(t = 6, r = 14, b = 6, l = 6))
save_fig(p_figC, "FigC_replicon_network_family_mobility", w = 11.5, h = 7.5)
message("  Saved Figure C (family + mobility restyle)")

# =============================================================================
# LOAD AMRFinder + build the located / plasmid AMR objects
# =============================================================================
message("\n=== Loading AMRFinder ===")

amr <- read_tsv(AMRFINDER_FILE, show_col_types = FALSE) %>%
  rename(assembly = Name, contig_full = `Contig id`, gene = `Element symbol`,
         gene_name = `Element name`, elem_type = Type, elem_subtype = Subtype,
         drug_class = Class, subclass = Subclass) %>%
  mutate(contig = str_extract(contig_full, "^\\S+")) %>%
  audit_match("AMRFinder") %>%            # report match rate BEFORE the silent drop
  semi_join(meta, by = "assembly") %>%
  mutate(gene_lab = str_remove(gene, "^bla"),
         priority_class = classify_priority(gene_lab))

message("  AMRFinder: ", nrow(amr), " rows across ", n_distinct(amr$assembly), " assemblies")


# ── Cargo scope filter (POINT always dropped) ─────────────────────────────────
amr_cargo <- amr %>% filter(elem_subtype != "POINT") %>%
  { if (CARGO_SCOPE == "amr") filter(., elem_type == "AMR")
    else filter(., elem_type %in% c("AMR", "STRESS")) }

# ── contig map -> molecule / cluster / replicon ───────────────────────────────
contig_map <- read_tsv(CONTIG_REPORT_FILE, show_col_types = FALSE) %>%
  rename(assembly = sample) %>%
  audit_match("contig_map") %>%           # report match rate BEFORE the silent drop
  semi_join(meta, by = "assembly") %>%
  mutate(contig = str_extract(contig_id, "^\\S+"), rep_type = `rep_type(s)`) %>%
  select(assembly, contig, molecule_type, primary_cluster_id, rep_type)

# ── gene -> contig -> location (chromosome / plasmid / unmapped) ──────────────
amr_located <- amr_cargo %>%
  left_join(contig_map, by = c("assembly", "contig")) %>%
  mutate(location = case_when(
    is.na(molecule_type)          ~ "unmapped",
    molecule_type == "chromosome" ~ "chromosome",
    TRUE                          ~ "plasmid"))

# ── plasmid genes -> mobility (via cluster) + explode replicon ────────────────
cluster_mobility <- mob_typer %>%
  transmute(assembly, primary_cluster_id = as.character(primary_cluster_id),
            mobility = predicted_mobility) %>% distinct()

# BASE: plasmid-localised AMR genes with carrying-cluster mobility, before the replicon
# explosion / typed-replicon filter. Contig-level co-occurrence, hybrid detection and
# per-gene plasmid counts use this so genes on plasmid contigs without a typed replicon
# are retained (~27% of reconstructed plasmids have no typed replicon).
amr_plasmid_base <- amr_located %>%
  filter(location == "plasmid") %>%
  mutate(primary_cluster_id = as.character(primary_cluster_id)) %>%
  left_join(cluster_mobility, by = c("assembly", "primary_cluster_id")) %>%
  mutate(mobility = ifelse(is.na(mobility) | mobility == "", "unknown", mobility),
         mobility = factor(mobility, levels = MOB_LEVELS))

# Replicon-resolved view (typed replicons only) — feeds the per-replicon CSV, Fig 11
# and the Section 13 cargo heatmap, which are indexed BY replicon and so require one.
amr_plasmid <- amr_plasmid_base %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type)) %>%
  filter(!is.na(rep_type), rep_type != "-")

write_csv(amr_plasmid %>%
            select(assembly, gene, gene_lab, priority_class, gene_name,
                   drug_class, subclass, contig, primary_cluster_id, rep_type, mobility),
          file.path(OUT_DIR, "AMR_gene_by_replicon.csv"))
message("  Saved: AMR_gene_by_replicon.csv")

replicon_carriers <- rep_type_all %>% distinct(assembly, rep_type) %>%
  count(rep_type, name = "n_isolates_with_replicon")

# =============================================================================
# FIGURE 11 — PRIORITY GENE x REPLICON  (size = prevalence, colour = mobility)
#   Priority genes only, rows grouped by priority class.
# =============================================================================
message("\n=== Figure 11: priority gene x replicon (prevalence x mobility) ===")

priority_cargo <- amr_plasmid %>% filter(!is.na(priority_class))

if (nrow(priority_cargo) == 0) {
  message("  No priority genes mapped to plasmids -- skipping Fig 11.")
} else {
  top_reps_priority <- priority_cargo %>% distinct(assembly, rep_type) %>%
    count(rep_type, sort = TRUE) %>% slice_head(n = 15) %>% pull(rep_type)
  
  priority_bubble <- priority_cargo %>%
    filter(rep_type %in% top_reps_priority) %>%
    group_by(priority_class, gene_lab, rep_type) %>%
    summarise(n_iso = n_distinct(assembly),
              mobility = names(sort(table(mobility), decreasing = TRUE))[1],
              .groups = "drop") %>%
    left_join(replicon_carriers, by = "rep_type") %>%
    mutate(pct = 100 * n_iso / n_isolates_with_replicon,
           mobility = factor(mobility, levels = MOB_LEVELS),
           priority_class = factor(priority_class, levels = PRIORITY_CLASS_ORDER),
           rep_type = factor(rep_type, levels = top_reps_priority))
  
  # gene order: within class, by total isolates
  gene_ord <- priority_cargo %>% distinct(assembly, priority_class, gene_lab) %>%
    count(priority_class, gene_lab, sort = TRUE) %>%
    mutate(priority_class = factor(priority_class, levels = PRIORITY_CLASS_ORDER)) %>%
    arrange(priority_class, n) %>% pull(gene_lab)
  priority_bubble <- priority_bubble %>%
    mutate(gene_lab = factor(gene_lab, levels = unique(gene_ord)))
  
  # backing table
  write_csv(priority_bubble %>%
              transmute(priority_class, gene = gene_lab, replicon = rep_type,
                        n_isolates = n_iso, n_replicon_carriers = n_isolates_with_replicon,
                        pct_of_replicon_carriers = round(pct, 1), dominant_mobility = mobility),
            file.path(OUT_DIR, "Fig11_priority_gene_by_replicon_table.csv"))
  
  p_priority <- ggplot(priority_bubble,
                       aes(rep_type, gene_lab, size = pct, colour = mobility)) +
    geom_point(alpha = 0.9) +
    facet_grid(priority_class ~ ., scales = "free_y", space = "free_y") +
    scale_size_continuous(name = "Prevalence (%)\nof replicon carriers", range = c(2, 12),
                          breaks = c(10, 25, 50, 75, 100), limits = c(0, 100)) +
    scale_colour_manual(values = MOB_COLS, name = "Dominant\nmobility", drop = FALSE) +
    scale_x_discrete(position = "top", labels = std_lab) +
    labs(
      # title = "Priority resistance gene cargo by plasmid replicon",
      x = "Inc / replicon type", y = "Resistance gene") +
    theme_mge() +
    theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 12),
          legend.position = "right",
          panel.spacing = unit(0.4, "lines"))
  
  save_fig(p_priority, "Fig11_priority_gene_by_replicon",
           w = max(10, length(top_reps_priority) * 0.7 + 4),
           h = max(6, n_distinct(priority_bubble$gene_lab) * 0.4 + 3))
}

# ── Headline: carbapenemase / ESBL / colistin carriage by replicon (table) ────
flagged <- priority_cargo %>%
  group_by(rep_type, priority_class) %>%
  summarise(n_isolates = n_distinct(assembly), .groups = "drop") %>%
  pivot_wider(names_from = priority_class, values_from = n_isolates, values_fill = 0) %>%
  left_join(replicon_carriers, by = "rep_type") %>%
  arrange(desc(n_isolates_with_replicon))
write_csv(flagged, file.path(OUT_DIR, "Replicon_priority_class_summary.csv"))
message("  Saved: Replicon_priority_class_summary.csv")

# =============================================================================
# PRIORITY GENE CO-OCCURRENCE (gene pairs on shared contigs)
#   Linkage level = same assembled contig (directly observed), not reconstructed cluster
#   membership. Edge weight = number of distinct plasmid contigs on which two genes are
#   co-annotated; conservative because short-read MDR regions fragment onto short
#   IS-flanked contigs. The shared edge object feeds:
#     Figure A — filtered priority-only network (strong companions)
#     Figure B — priority x partner-gene co-occurrence matrix (bubble)
# =============================================================================
message("\n=== Priority gene co-occurrence (Figures A & B) ===")

# Contig-level gene set for co-occurrence (Figs A/B/6b), taken from amr_plasmid_base so
# genes on untyped plasmid contigs are included.
mol_genes <- amr_plasmid_base %>% distinct(assembly, contig, gene_lab)

pair_counts <- mol_genes %>%
  group_by(assembly, contig) %>% filter(n() >= 2) %>%
  summarise(pairs = list(as.data.frame(t(combn(sort(unique(gene_lab)), 2)),
                                       stringsAsFactors = FALSE)), .groups = "drop") %>%
  pull(pairs) %>% bind_rows()

if (nrow(pair_counts) == 0) {
  message("  No gene pairs co-occur -- skipping Figures A & B.")
} else {
  # symmetric edge table (weight = # plasmids two genes share a contig on)
  edges_sym <- bind_rows(
    pair_counts %>% rename(g1 = V1, g2 = V2),
    pair_counts %>% rename(g2 = V1, g1 = V2)
  ) %>% count(g1, g2, name = "weight")
  
  node_freq <- mol_genes %>% count(gene_lab, name = "n_plasmids")
  
  # print the edge-weight distribution so thresholds are picked from data
  wq <- pair_counts %>% rename(from = V1, to = V2) %>% count(from, to, name = "w")
  message("  Edge-weight (plasmids shared) distribution across ", nrow(wq), " gene pairs:")
  print(summary(wq$w))
  message("    pairs with weight >= ", PRIORITY_EDGE_MIN, ": ", sum(wq$w >= PRIORITY_EDGE_MIN),
          "  | weight >= 2: ", sum(wq$w >= 2), "  | weight >= 10: ", sum(wq$w >= 10))
  
  priority_genes <- node_freq$gene_lab[!is.na(classify_priority(node_freq$gene_lab))]
  
  # Report which priority classes reached plasmids and co-occurrences, so a missing class
  # (e.g. Colistin/mcr) in Figures A & B is explained rather than a silent gap.
  prio_class_present <- tibble(gene_lab = priority_genes,
                               cls = classify_priority(priority_genes)) %>%
    count(cls, name = "n_genes")
  message("  Priority classes present in co-occurrence data: ",
          if (nrow(prio_class_present))
            paste(prio_class_present$cls, prio_class_present$n_genes, sep = "=", collapse = ", ")
          else "NONE")
  for (cl in PRIORITY_CLASS_ORDER) {
    if (!cl %in% prio_class_present$cls)
      message("    NOTE: no ", cl, " gene co-occurs with a partner on plasmids ",
              "(absent from Figures A/B -- check Fig11 table for whether it exists at all).")
  }
  
  # ---------------------------------------------------------------------------
  # FIGURE A — filtered priority network
  #   Keep priority genes; for each, keep only its TOP-K strongest partners at
  #   edge weight >= PRIORITY_EDGE_MIN. Priority-priority edges always kept.
  # ---------------------------------------------------------------------------
  if (length(priority_genes) == 0) {
    message("  No priority genes co-occur on plasmids -- skipping Figure A.")
  } else {
    strong <- edges_sym %>% filter(weight >= PRIORITY_EDGE_MIN)
    
    # partners of each priority gene, ranked, top-K
    prio_partner_edges <- strong %>%
      filter(g1 %in% priority_genes) %>%
      group_by(g1) %>% slice_max(weight, n = PARTNER_TOP_K, with_ties = FALSE) %>%
      ungroup()
    
    # priority-priority edges (kept regardless of top-K)
    prio_prio_edges <- strong %>%
      filter(g1 %in% priority_genes, g2 %in% priority_genes)
    
    keep_edges <- bind_rows(prio_partner_edges, prio_prio_edges) %>%
      # collapse back to undirected unique pairs
      mutate(a = pmin(g1, g2), b = pmax(g1, g2)) %>%
      distinct(a, b, weight) %>% rename(from = a, to = b)
    
    if (nrow(keep_edges) == 0) {
      message("  No priority edges survive weight>=", PRIORITY_EDGE_MIN,
              " -- lower PRIORITY_EDGE_MIN. Skipping Figure A.")
    } else {
      keep_nodes <- union(keep_edges$from, keep_edges$to)
      gA <- graph_from_data_frame(
        keep_edges, directed = FALSE,
        vertices = node_freq %>% filter(gene_lab %in% keep_nodes))
      
      V(gA)$priority_class <- classify_priority(V(gA)$name)
      V(gA)$node_class <- ifelse(is.na(V(gA)$priority_class), "Partner", V(gA)$priority_class)
      V(gA)$node_class <- factor(V(gA)$node_class, levels = c(PRIORITY_CLASS_ORDER, "Partner"))
      V(gA)$is_priority <- !is.na(V(gA)$priority_class)
      
      igraph::as_data_frame(gA, what = "edges") %>%
        rename(gene_A = from, gene_B = to, n_contigs_shared = weight) %>%
        mutate(linkage_level = "same_contig_observed") %>%
        arrange(desc(n_contigs_shared)) %>%
        write_csv(file.path(OUT_DIR, "FigA_priority_network_edges.csv"))
      
      # Component-packed layout (as in Fig 6b) so the isolated OXA-181-qnrS1 dyad sits
      # next to the main graph rather than off in a corner.
      set.seed(42)
      layA <- igraph::layout_components(gA, layout = igraph::layout_with_fr)
      p_figA <- ggraph(gA, layout = "manual", x = layA[, 1], y = layA[, 2]) +
        geom_edge_link(aes(width = weight), colour = "grey10", alpha = 0.85) +
        scale_edge_width(range = c(0.6, 4),
                         name = "Shared plasmid contigs\n(gene pair co-resident on)") +
        geom_node_point(aes(size = n_plasmids, colour = node_class), alpha = 0.95) +
        scale_size_continuous(range = c(5, 20), name = "Plasmids carrying gene") +
        scale_colour_manual(values = PRIORITY_COLS, name = "Gene class", drop = TRUE) +
        geom_node_text(aes(label = name), repel = TRUE, size = 6.5,
                       fontface = "bold", max.overlaps = 40, seed = 42) +
        labs(
          # title = "Priority resistance genes and their strongest plasmid co-residents",
        ) +
        theme_void(base_size = 18) +   # larger base -> bigger legend
        theme(plot.title    = element_text(face = "bold", size = 18),
              plot.subtitle = element_text(size = 13, colour = "grey30"),
              legend.position = "right",
              legend.title  = element_text(face = "bold", size = 18),
              legend.text   = element_text(face = "bold", size = 16),
              legend.key.size = unit(1.1, "lines"))
      
      save_fig(p_figA, "FigA_priority_cooccurrence_network",
               w = 11, h = 9)
      message("  Saved Figure A: ", vcount(gA), " nodes (",
              sum(V(gA)$is_priority), " priority + ",
              sum(!V(gA)$is_priority), " partners), ", ecount(gA), " edges")
    }
    # -------------------------------------------------------------------------
    # FIGURE B — priority x partner-gene MATRIX (bubble)
    #   Rows = priority genes; Columns = their top co-occurring partners.
    #   Cell size/colour = # plasmids the pair shares. Handles the dense
    #   co-occurrence the network can't. Priority-priority pairs shown too.
    # -------------------------------------------------------------------------
    prio_long <- edges_sym %>%
      filter(g1 %in% priority_genes) %>%          # rows are priority genes
      rename(priority_gene = g1, partner = g2)
    
    # rank partner columns by total co-occurrence with any priority gene
    partner_rank <- prio_long %>%
      group_by(partner) %>% summarise(tot = sum(weight), .groups = "drop") %>%
      arrange(desc(tot))
    top_partners <- partner_rank %>% slice_head(n = MATRIX_TOP_PARTNERS) %>% pull(partner)
    
    matrix_df <- prio_long %>%
      filter(partner %in% top_partners) %>%
      left_join(node_freq %>% rename(priority_gene = gene_lab, prio_n = n_plasmids),
                by = "priority_gene") %>%
      mutate(priority_class = factor(classify_priority(priority_gene),
                                     levels = PRIORITY_CLASS_ORDER),
             partner = factor(partner, levels = rev(top_partners)))
    
    # order priority rows within class by total co-occurrence
    prio_row_order <- matrix_df %>%
      group_by(priority_class, priority_gene) %>%
      summarise(tot = sum(weight), .groups = "drop") %>%
      arrange(priority_class, tot) %>% pull(priority_gene)
    matrix_df <- matrix_df %>%
      mutate(priority_gene = factor(priority_gene, levels = unique(prio_row_order)))
    
    write_csv(matrix_df %>%
                transmute(priority_class, priority_gene, partner,
                          n_contigs_shared = weight,
                          linkage_level = "same_contig_observed"),
              file.path(OUT_DIR, "FigB_priority_partner_matrix.csv"))
    
    p_figB <- ggplot(matrix_df,
                     aes(priority_gene, partner, size = weight, colour = weight)) +
      geom_point(alpha = 0.9) +
      facet_grid(. ~ priority_class, scales = "free_x", space = "free_x") +
      scale_size_continuous(name = "Plasmids\nshared", range = c(1.5, 11)) +
      scale_colour_gradientn(colours = TOL_SEQ, name = "Plasmids\nshared") +
      labs(
        x = "Priority gene", y = "Co-resident partner gene") +
      theme_mge() +
      theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 11),
            axis.text.y = element_text(size = 10),
            panel.spacing = unit(0.4, "lines"),
            legend.position = "right")
    
    save_fig(p_figB, "FigB_priority_partner_matrix",
             w = max(11, n_distinct(matrix_df$priority_gene) * 0.55 + 4),
             h = max(7, length(top_partners) * 0.35 + 3))
    message("  Saved Figure B: ", n_distinct(matrix_df$priority_gene),
            " priority rows x ", length(top_partners), " partner columns")
  }
}


## Saving multipanel images

# ── Guard: ensure every panel referenced in the composites exists ──────────────────
# If an upstream block was skipped (e.g. no significant ST x replicon hits, no plasmid-borne
# priority genes, no surviving co-occurrence edges), the missing panel becomes a labelled
# placeholder so the composite still assembles. Check the console for the matching
# "skipped" message.
.placeholder <- function(msg)
  patchwork::wrap_elements(grid::textGrob(
    msg, gp = grid::gpar(fontface = "italic", col = "grey40", fontsize = 14)))
if (!exists("p_fig9"))
  p_fig9     <- .placeholder("Fig 9 skipped: no ST x replicon enrichment at BH-FDR < 0.05")
if (!exists("p_figC"))
  p_figC     <- .placeholder("Fig C skipped: replicon network unavailable")
if (!exists("p_priority"))
  p_priority <- .placeholder("Fig 11 skipped: no priority genes localised to plasmids")
if (!exists("p_figA"))
  p_figA     <- .placeholder("Fig A skipped: no priority-gene co-occurrence edges")

# ---- FIGURE 1: replicon structure (A-E) ----
row1_f1 <- (p_load | p_mobclass | p_div)

fig1 <- (row1_f1 /
           wrap_elements(full = p_fig9) /
           wrap_elements(full = p_figC)) +
  plot_layout(heights = c(1, 2.4, 1.6)) +
  plot_annotation(tag_levels = "A", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 20),
        plot.tag.position = c(0.01, 0.99),          # inset from top-left corner
        plot.margin = margin(t = 10, r = 10, b = 10, l = 14))  # room for the tag

ggsave(file.path(OUT_DIR, "Figure1_replicon_structure.png"), fig1,
       width = 16, height = 22, dpi = 300, bg = "white", limitsize = FALSE)
ggsave(file.path(OUT_DIR, "Figure1_replicon_structure.tiff"), fig1,
       width = 16, height = 22, dpi = 300, bg = "white", limitsize = FALSE,
       compression = "lzw", type = "cairo")

# ---- FIGURE 2: priority genes (A-B) ----
fig2 <- (wrap_elements(full = p_priority) /
           wrap_elements(full = p_figA)) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 20),
        plot.tag.position = c(0.01, 0.99),
        plot.margin = margin(t = 10, r = 10, b = 10, l = 14))

ggsave(file.path(OUT_DIR, "Figure2_priority_genes.png"), fig2,
       width = 13, height = 15, dpi = 300, bg = "white", limitsize = FALSE)
ggsave(file.path(OUT_DIR, "Figure2_priority_genes.tiff"), fig2,
       width = 13, height = 15, dpi = 300, bg = "white", limitsize = FALSE,
       compression = "lzw", type = "cairo")

# =============================================================================
# SUMMARY STATISTICS (plasmid + priority-gene, per pathotype)
# =============================================================================
message("\n=== Writing summary statistics ===")

n_replicon_types <- rep_type_all %>% distinct(assembly, rep_type) %>%
  count(assembly, name = "n_replicon_types")
n_priority <- amr %>% filter(!is.na(priority_class)) %>%
  distinct(assembly, gene_lab) %>% count(assembly, name = "n_priority_genes")

summary_stats <- meta %>% select(assembly, pathotype) %>%
  left_join(plasmid_load %>% select(assembly, n_plasmids), by = "assembly") %>%
  left_join(n_replicon_types, by = "assembly") %>%
  left_join(n_priority, by = "assembly") %>%
  mutate(across(c(n_plasmids, n_replicon_types, n_priority_genes), ~replace_na(., 0))) %>%
  group_by(pathotype) %>%
  summarise(n_isolates = n(),
            median_plasmids = median(n_plasmids, na.rm = TRUE),
            median_replicon_types = median(n_replicon_types, na.rm = TRUE),
            median_priority_genes = median(n_priority_genes, na.rm = TRUE),
            .groups = "drop")
write_csv(summary_stats, file.path(OUT_DIR, "Plasmid_priority_summary_statistics.csv"))
message("  Saved: Plasmid_priority_summary_statistics.csv")


# =============================================================================
# SECTION 13 — PLASMID-LOCALISED CARGO (AMR + VIRULENCE + HEAVY METAL) x REPLICON HEATMAP,
# with marginal genome-count bars.
#
# Reuses objects built upstream: meta, amr, contig_map, cluster_mobility, amr_plasmid,
# rep_type_all, replicon_carriers, n_isolates, classify_priority(), theme_mge(), save_fig(),
# MOB_LEVELS, MOB_COLS, PATHOTYPE_COLS, PATHOTYPE_ORDER, OUT_DIR.
#
# Virulence loci (iuc/iro/rmp/ybt/clb) are localised onto the same MOB-recon contigs and
# clusters as replicons, as for AMR. Every proportion is directly observed same-contig
# linkage, not reconstructed multi-contig plasmid membership. Unit of analysis: genomes in
# which gene-class X is annotated on a contig carrying replicon R, as a proportion of
# genomes carrying replicon R.
# =============================================================================
message("\n=== Section 13: plasmid-localised cargo x replicon heatmap ===")

# ── Config / column-name constants (UPDATE PATH) ─────────────────────────────
VFDB_FILE            <- "Nov_Results/abricate_vfdb_combined/vfdb_hits.tsv"  # abricate VFDB, combined
VFDB_FILE_COL        <- "#FILE"        # abricate: input assembly file
VFDB_SEQ_COL         <- "SEQUENCE"     # abricate: contig / sequence id
VFDB_GENE_COL        <- "GENE"         # abricate: virulence gene

HEATMAP_TOP_REPLICONS <- 41      # number of replicon columns to show (by carriers)
DROP_UNTYPED_REPLICONS <- FALSE   # TRUE = hide MOB-suite rep_cluster_* novel clusters
# Restrict the virulence panel of the cargo heatmap to hvKp + Convergent genomes (numerator
# and denominator). Single-gene VFDB detection flags iuc/iro in almost every genome, so over
# all pathotypes the virulence cells would read as near-universal. AMR and stress panels use
# all genomes. State the restricted scope in the figure legend; set FALSE to compute
# virulence over all genomes.
VIRULENCE_PANEL_HVKP_CONVERGENT_ONLY <- TRUE
CARGO_MARGIN_FILL     <- "pathotype"  # stack marginal bars by this meta column
# (human-only cohort -> pathotype is the
#  informative split; swap for an
#  isolation-source column if you add one)

# ── Virulence LOCUS mapper (VFDB gene -> canonical K. pneumoniae locus) ───────
# Restricted to acquired/accessory loci. Core chromosomal VFDB genes (fim, mrk, ent, acr,
# type VI secretion, etc.) are excluded: they are not plasmid cargo and would swamp the figure.
vir_locus <- function(g) {
  dplyr::case_when(
    # Aerobactin siderophore operon: iucABCD biosynthesis + iutA receptor. Patterns are
    # anchored to the known gene letters and case-insensitive so allele-suffixed names
    # (e.g. iucA_1) still match; confirm with the diagnostic printed in Section 13.1.
    str_detect(g, regex("^(iucA|iucB|iucC|iucD|iutA)", ignore_case = TRUE)) ~ "Aerobactin (iuc)",
    str_detect(g, regex("^iro[BCDEN]",                 ignore_case = TRUE)) ~ "Salmochelin (iro)",
    str_detect(g, regex("^rmp(A2?|C|D)",               ignore_case = TRUE)) ~ "RmpADC (rmp)",  # rmpA, rmpA2, rmpC, rmpD
    str_detect(g, regex("^(ybt|irp[12]?|fyuA)",        ignore_case = TRUE)) ~ "Yersiniabactin (ybt)",
    str_detect(g, regex("^clb",                        ignore_case = TRUE)) ~ "Colibactin (clb)",
    TRUE                                                                     ~ NA_character_
  )
}
VIR_ORDER <- c("Aerobactin (iuc)", "Salmochelin (iro)", "RmpADC (rmp)",
               "Yersiniabactin (ybt)", "Colibactin (clb)")

# ── AMR drug-class mapper (refined; priority classes split out of beta-lactam) ─
amr_class_label <- function(drug_class, priority_class) {
  dc <- toupper(drug_class)
  dplyr::case_when(
    priority_class == "Colistin"       ~ "Colistin",
    priority_class == "Carbapenemase"  ~ "Carbapenemases",
    priority_class == "ESBL"           ~ "ESBLs",
    str_detect(dc, "AMINOGLYCOSIDE")   ~ "Aminoglycosides",
    str_detect(dc, "QUINOLONE")        ~ "Fluoroquinolones",
    str_detect(dc, "SULFONAMIDE")      ~ "Sulfonamides",
    str_detect(dc, "TRIMETHOPRIM")     ~ "Trimethoprim",
    str_detect(dc, "TETRACYCLINE")     ~ "Tetracyclines",
    str_detect(dc, "PHENICOL")         ~ "Phenicols",
    str_detect(dc, "MACROLIDE|LINCOSAMIDE|STREPTOGRAMIN") ~ "Macrolides",
    str_detect(dc, "FOSFOMYCIN")       ~ "Fosfomycin",
    str_detect(dc, "RIFAMYCIN|RIFAMPIN") ~ "Rifampin",
    str_detect(dc, "BETA-LACTAM")      ~ "Beta-lactamases",
    TRUE                               ~ NA_character_
  )
}
AMR_ORDER <- c("Carbapenemases", "ESBLs", "Beta-lactamases", "Colistin",
               "Fluoroquinolones", "Aminoglycosides", "Phenicols", "Macrolides",
               "Tetracyclines", "Sulfonamides", "Trimethoprim", "Fosfomycin",
               "Rifampin")

# ── Heavy-metal / stress operon mapper (AMRFinder STRESS gene -> operon) ──────
stress_operon <- function(g) {
  dplyr::case_when(
    str_detect(g, "^ars")        ~ "Arsenic (ars)",
    str_detect(g, "^pco")        ~ "Copper (pco)",
    str_detect(g, "^cop")        ~ "Copper (cop)",
    str_detect(g, "^sil")        ~ "Silver (sil)",
    str_detect(g, "^mer")        ~ "Mercury (mer)",
    str_detect(g, "^ter")        ~ "Tellurite (ter)",
    str_detect(g, "^chr")        ~ "Chromium (chr)",
    str_detect(g, "^ncr")        ~ "Nickel (ncr)",
    str_detect(g, "^rcn")        ~ "Cobalt/Nickel (rcn)",
    str_detect(g, "^cad")        ~ "Cadmium (cad)",
    str_detect(g, "^(clpK|clpL)")~ "Thermoresistance (clpK)",
    str_detect(g, "^hsp")        ~ "Thermoresistance (hsp20)",
    str_detect(g, "^qac")        ~ "Biocide (qac)",
    str_detect(g, "^(gol|ges)")  ~ "Gold (gol)",
    TRUE                         ~ "Other stress"
  )
}

# =============================================================================
# 13.1  LOAD VFDB + LOCALISE VIRULENCE LOCI TO PLASMIDS  (mirrors amr_plasmid)
# =============================================================================
if (!file.exists(VFDB_FILE)) {
  message("  VFDB_FILE not found (", VFDB_FILE,
          ") -- skipping virulence localisation and integrated heatmap.")
} else {
  vfdb_raw <- read_tsv(VFDB_FILE, show_col_types = FALSE)
  
  
  vfdb <- vfdb_raw %>%
    transmute(
      assembly  = str_remove(basename(.data[[VFDB_FILE_COL]]), "\\.(fna|fasta|fa)$"),
      contig    = str_extract(.data[[VFDB_SEQ_COL]], "^\\S+"),
      gene      = .data[[VFDB_GENE_COL]],
      vir_locus = vir_locus(.data[[VFDB_GENE_COL]]),
      pid       = suppressWarnings(as.numeric(`%IDENTITY`)),
      pcov      = suppressWarnings(as.numeric(`%COVERAGE`))
    ) %>%
    filter(!is.na(vir_locus), pid >= VFDB_MIN_PID, pcov >= VFDB_MIN_PCOV) %>%
    audit_match("VFDB") %>%               # report match rate BEFORE the silent drop
    semi_join(meta, by = "assembly")
  
  message("  VFDB: ", nrow(vfdb), " accessory-virulence gene hits across ",
          n_distinct(vfdb$assembly), " isolates")
  
  # Diagnostic: raw VFDB gene symbols mapped to each accessory locus and the number of
  # distinct genomes carrying it. Check that the vir_locus() regex captures only the
  # intended genes.
  vir_locus_diag <- vfdb %>%
    group_by(vir_locus) %>%
    summarise(genes    = paste(sort(unique(gene)), collapse = ", "),
              n_genomes = n_distinct(assembly), .groups = "drop") %>%
    arrange(desc(n_genomes))
  message("  VFDB locus breakdown (symbol set | distinct genomes):")
  for (i in seq_len(nrow(vir_locus_diag)))
    message("    ", vir_locus_diag$vir_locus[i], " (n=", vir_locus_diag$n_genomes[i],
            "): ", vir_locus_diag$genes[i])
  write_csv(vir_locus_diag, file.path(OUT_DIR, "VFDB_locus_gene_diagnostic.csv"))
  
  # QC: EXPECTED_IUC_GENOMES is Kleborate's operon-level iuc call (hvKp + Convergent genomes).
  # VFDB single-gene detection at 90/90 is more permissive, so the total iuc count is expected
  # to be higher; compare against the hvKp + Convergent subset (the set Figure 6a uses).
  n_iuc_total <- vfdb %>% filter(vir_locus == "Aerobactin (iuc)") %>%
    distinct(assembly) %>% nrow()
  n_iuc_hv_conv <- vfdb %>% filter(vir_locus == "Aerobactin (iuc)") %>%
    distinct(assembly) %>%
    inner_join(meta %>% filter(as.character(pathotype) %in% c("Convergent", "hvKp")),
               by = "assembly") %>% nrow()
  message("  iuc-positive genomes: ", n_iuc_total,
          " total (all pathotypes, permissive VFDB); ",
          n_iuc_hv_conv, " in hvKp+Convergent (compare to Kleborate)")
  if (abs(n_iuc_hv_conv - EXPECTED_IUC_GENOMES) > IUC_MISMATCH_TOLERANCE) {
    msg <- paste0("hvKp+Convergent iuc genomes = ", n_iuc_hv_conv,
                  " but EXPECTED_IUC_GENOMES = ", EXPECTED_IUC_GENOMES,
                  ". Update EXPECTED_IUC_GENOMES for the current dataset, or check the ",
                  "vir_locus() aerobactin regex / VFDB symbols above.")
    if (QC_STOP_ON_IUC_MISMATCH) stop(msg) else warning(msg, call. = FALSE)
  } else {
    message("  QC OK: hvKp+Convergent iuc genomes = ", n_iuc_hv_conv,
            " (matches EXPECTED_IUC_GENOMES = ", EXPECTED_IUC_GENOMES, ")")
  }
  
  # gene -> contig -> location (chromosome / plasmid / unmapped), same logic as AMR
  vir_located <- vfdb %>%
    left_join(contig_map, by = c("assembly", "contig")) %>%
    mutate(location = case_when(
      is.na(molecule_type)          ~ "unmapped",
      molecule_type == "chromosome" ~ "chromosome",
      TRUE                          ~ "plasmid"))
  
  # Plasmid-localised virulence.
  # BASE: one row per (assembly, contig) virulence hit on a plasmid, with the carrying
  # cluster's predicted mobility. The replicon explosion + typed-replicon filter is applied
  # only in vir_plasmid below, so mobility and hybrid-linkage counts keep plasmids with no
  # typed replicon.
  vir_plasmid_base <- vir_located %>%
    filter(location == "plasmid") %>%
    mutate(primary_cluster_id = as.character(primary_cluster_id)) %>%
    left_join(cluster_mobility, by = c("assembly", "primary_cluster_id")) %>%
    mutate(mobility = ifelse(is.na(mobility) | mobility == "", "unknown", mobility),
           mobility = factor(mobility, levels = MOB_LEVELS))
  
  # Replicon-resolved view: explode comma-separated rep_type, keep typed replicons
  # only. Feeds the per-replicon CSV and the Section 13 cargo heatmap.
  vir_plasmid <- vir_plasmid_base %>%
    separate_rows(rep_type, sep = ",") %>%
    mutate(rep_type = str_trim(rep_type)) %>%
    filter(!is.na(rep_type), rep_type != "-")
  
  write_csv(vir_plasmid %>%
              select(assembly, gene, vir_locus, contig, primary_cluster_id,
                     rep_type, mobility),
            file.path(OUT_DIR, "Virulence_gene_by_replicon.csv"))
  
  # Where does each virulence locus sit: chromosome vs plasmid?
  vir_loc_summary <- vir_located %>%
    distinct(assembly, vir_locus, location) %>%
    count(vir_locus, location, name = "n_isolates") %>%
    pivot_wider(names_from = location, values_from = n_isolates, values_fill = 0) %>%
    mutate(vir_locus = factor(vir_locus, levels = VIR_ORDER)) %>% arrange(vir_locus)
  write_csv(vir_loc_summary, file.path(OUT_DIR, "Virulence_locus_localisation_summary.csv"))
  
  # Of genomes carrying each locus on a plasmid, what is the mobility of the carrying
  # plasmid (conjugative hybrid vs non-mobilisable)?
  vir_mobility <- vir_plasmid_base %>%     # base: include untyped-replicon plasmids
    distinct(assembly, vir_locus, primary_cluster_id, mobility) %>%
    count(vir_locus, mobility, name = "n_plasmids") %>%
    group_by(vir_locus) %>% mutate(pct = round(100 * n_plasmids / sum(n_plasmids), 1)) %>%
    ungroup()
  write_csv(vir_mobility, file.path(OUT_DIR, "Virulence_plasmid_mobility.csv"))
  
  # Hybrid plasmids, reported at two linkage levels that must not be conflated:
  #   (A) cluster-level: locus and priority AMR gene in the same MOB-suite primary_cluster_id.
  #       A short-read reconstruction that can merge co-resident plasmids: suggestive only.
  #   (B) contig-level: both on the same assembled contig. Directly observed, strong
  #       evidence of a genuine hybrid molecule.
  #
  # (A) cluster-level (reconstructed) — flagged as such in the output
  vir_amr_hybrid_cluster <- inner_join(
    vir_plasmid_base %>% distinct(assembly, primary_cluster_id, vir_locus, mobility),
    amr_plasmid_base %>% filter(!is.na(priority_class)) %>%
      distinct(assembly, primary_cluster_id, priority_gene = gene_lab, priority_class),
    by = c("assembly", "primary_cluster_id"),
    relationship = "many-to-many") %>%   # intended: all vir-locus x AMR-gene pairs per cluster
    mutate(linkage_level = "cluster_reconstructed")
  write_csv(vir_amr_hybrid_cluster,
            file.path(OUT_DIR, "Hybrid_virulence_AMR_plasmids_CLUSTER_reconstructed.csv"))
  
  # (B) contig-level (directly observed) — same assembled contig
  vir_amr_hybrid_contig <- inner_join(
    vir_plasmid_base %>% distinct(assembly, contig, vir_locus, mobility),
    amr_plasmid_base %>% filter(!is.na(priority_class)) %>%
      distinct(assembly, contig, priority_gene = gene_lab, priority_class),
    by = c("assembly", "contig"),
    relationship = "many-to-many") %>%   # intended: all vir-locus x AMR-gene pairs per contig
    mutate(linkage_level = "contig_observed")
  write_csv(vir_amr_hybrid_contig,
            file.path(OUT_DIR, "Hybrid_virulence_AMR_plasmids_CONTIG_observed.csv"))
  
  message("  Virulence localisation: ",
          n_distinct(vir_plasmid_base$assembly), " isolates with >=1 accessory ",
          "virulence locus on a plasmid (typed or untyped replicon)")
  message("  Hybrid virulence+priority-AMR: ",
          n_distinct(vir_amr_hybrid_contig$assembly),
          " isolates DIRECTLY OBSERVED (same contig); ",
          n_distinct(vir_amr_hybrid_cluster$assembly),
          " isolates in the same reconstructed cluster (suggestive only)")
  
  # =============================================================================
  # 13.2  INTEGRATED CONTIG-LEVEL CARGO TABLE (AMR + VIR + METAL) × REPLICON
  # =============================================================================
  # STRESS rebuilt contig-level from raw `amr` (CARGO_SCOPE may have dropped it)
  stress_cargo <- amr %>%
    filter(elem_type == "STRESS", elem_subtype != "POINT") %>%
    left_join(contig_map, by = c("assembly", "contig")) %>%
    filter(!is.na(molecule_type), molecule_type != "chromosome") %>%
    separate_rows(rep_type, sep = ",") %>% mutate(rep_type = str_trim(rep_type)) %>%
    filter(!is.na(rep_type), rep_type != "-")
  
  # scope for the virulence panel — hvKp+Convergent genomes, or all
  hv_conv_assemblies <- meta %>%
    filter(as.character(pathotype) %in% c("Convergent", "hvKp")) %>% pull(assembly)
  vir_plasmid_panel <- if (VIRULENCE_PANEL_HVKP_CONVERGENT_ONLY)
    dplyr::filter(vir_plasmid, assembly %in% hv_conv_assemblies) else vir_plasmid
  message("  Cargo heatmap virulence panel scope: ",
          if (VIRULENCE_PANEL_HVKP_CONVERGENT_ONLY)
            paste0("hvKp+Convergent only (", n_distinct(vir_plasmid_panel$assembly),
                   " of ", n_distinct(vir_plasmid$assembly), " vir-plasmid genomes)")
          else "all pathotypes")
  
  cargo_contig <- bind_rows(
    amr_plasmid %>% transmute(assembly, rep_type, group = "A) AMR class",
                              class_label = amr_class_label(drug_class, priority_class)),
    vir_plasmid_panel %>% transmute(assembly, rep_type, group = "B) Virulence",
                                    class_label = vir_locus),
    stress_cargo %>% transmute(assembly, rep_type, group = "C) Heavy metal / stress",
                               class_label = stress_operon(gene_lab))
  ) %>% filter(!is.na(class_label))
  
  # replicon columns to display
  top_reps <- replicon_carriers %>%
    { if (DROP_UNTYPED_REPLICONS) filter(., !str_detect(rep_type, "^rep_cluster")) else . } %>%
    arrange(desc(n_isolates_with_replicon)) %>%
    slice_head(n = HEATMAP_TOP_REPLICONS) %>% pull(rep_type)
  
  # CELL = genomes with class X on a contig carrying replicon R / genomes carrying R.
  # The virulence panel uses an hvKp+Convergent-restricted denominator to match its
  # restricted numerator; AMR and stress use the all-genome denominator.
  replicon_carriers_hvconv <- rep_type_all %>%
    filter(assembly %in% hv_conv_assemblies) %>%
    distinct(assembly, rep_type) %>% count(rep_type, name = "n_hvconv_carriers")
  cell <- cargo_contig %>%
    filter(rep_type %in% top_reps) %>%
    distinct(assembly, group, class_label, rep_type) %>%
    count(group, class_label, rep_type, name = "n_iso") %>%
    left_join(replicon_carriers, by = "rep_type") %>%
    left_join(replicon_carriers_hvconv, by = "rep_type") %>%
    mutate(denom = if (VIRULENCE_PANEL_HVKP_CONVERGENT_ONLY)
      ifelse(group == "B) Virulence", n_hvconv_carriers, n_isolates_with_replicon)
      else n_isolates_with_replicon,
      prop = ifelse(is.na(denom) | denom == 0, NA_real_, n_iso / denom))
  write_csv(cell, file.path(OUT_DIR, "Replicon_cargo_heatmap_values.csv"))
  
  # factor orders
  rep_order   <- replicon_carriers %>% filter(rep_type %in% top_reps) %>%
    arrange(desc(n_isolates_with_replicon)) %>% pull(rep_type)
  class_order <- c(AMR_ORDER, VIR_ORDER,
                   cell %>% filter(group == "C) Heavy metal / stress") %>%
                     distinct(class_label) %>% pull(class_label) %>% sort())
  cell <- cell %>%
    mutate(rep_type    = factor(rep_type, levels = rep_order),
           class_label = factor(class_label, levels = rev(class_order)),
           group       = factor(group, levels = c("A) AMR class", "B) Virulence",
                                                  "C) Heavy metal / stress")))
  
  # marginal: genomes per replicon (top bar) and per class (right bar), by pathotype
  col_tot <- rep_type_all %>% filter(rep_type %in% top_reps) %>%
    distinct(assembly, rep_type, !!sym(CARGO_MARGIN_FILL)) %>%
    count(rep_type, !!sym(CARGO_MARGIN_FILL), name = "n_iso") %>%
    mutate(rep_type = factor(rep_type, levels = rep_order))
  
  row_tot <- cargo_contig %>% distinct(assembly, group, class_label) %>%
    left_join(meta %>% select(assembly, !!sym(CARGO_MARGIN_FILL)), by = "assembly") %>%
    count(group, class_label, !!sym(CARGO_MARGIN_FILL), name = "n_iso") %>%
    filter(class_label %in% class_order) %>%
    mutate(class_label = factor(class_label, levels = rev(class_order)),
           group       = factor(group, levels = levels(cell$group)))
  
  # =============================================================================
  # 13.3  BUILD THE FIGURE (heatmap + aligned marginal bars via patchwork)
  # =============================================================================
  # heat_fill: superseded by the per-panel ggnewscale ramps in p_heat below.
  
  # Distinct colour RAMP per panel, applied INSIDE the heatmap (not on the strips)
  # via ggnewscale: each cargo class gets its own white->colour gradient so the three
  # panels are separable by hue. Strip labels stay plain black + bold.
  p_heat <- ggplot(mapping = aes(rep_type, class_label)) +
    # Panel A — AMR (white -> vermillion)
    geom_tile(data = dplyr::filter(cell, group == "A) AMR class"),
              aes(fill = prop), colour = "grey92", linewidth = 0.3) +
    scale_fill_gradient(low = "#FFFFFF", high = CARGO_PANEL_COLS[["A) AMR class"]],
                        limits = c(0, 1), name = "AMR\nprop.", guide = guide_colorbar(order = 1)) +
    ggnewscale::new_scale_fill() +
    # Panel B — Virulence (white -> green)
    geom_tile(data = dplyr::filter(cell, group == "B) Virulence"),
              aes(fill = prop), colour = "grey92", linewidth = 0.3) +
    scale_fill_gradient(low = "#FFFFFF", high = CARGO_PANEL_COLS[["B) Virulence"]],
                        limits = c(0, 1), name = "Virulence\nprop.", guide = guide_colorbar(order = 2)) +
    ggnewscale::new_scale_fill() +
    # Panel C — Heavy metal / stress (white -> blue)
    geom_tile(data = dplyr::filter(cell, group == "C) Heavy metal / stress"),
              aes(fill = prop), colour = "grey92", linewidth = 0.3) +
    scale_fill_gradient(low = "#FFFFFF", high = CARGO_PANEL_COLS[["C) Heavy metal / stress"]],
                        limits = c(0, 1), name = "Stress\nprop.", guide = guide_colorbar(order = 3)) +
    geom_text(data = cell,
              aes(label = ifelse(prop >= 0.005, sub("^0", "", sprintf("%.2f", prop)), "")),
              size = 3.2, colour = "grey10", fontface = "bold") +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y",
               labeller = as_labeller(CARGO_PANEL_LAB)) +
    scale_x_discrete(position = "bottom", labels = cargo_rep_lab, drop = TRUE) +
    labs(x = "Plasmid replicon", y = NULL)  +
    theme_mge(base_size = 11) +
    theme(axis.text.y = element_text(size = 9, face = "bold", colour = "black"),
          axis.ticks.y = element_blank(),
          axis.text.x = element_text(angle = 90, margin = margin(t = 0)),
          axis.title.x = element_text(margin = margin(t = -0.8)),
          plot.margin = margin(t = 0, r = 0, b = 0, l = 0),
          strip.text = element_blank(),
          strip.text.y.left = element_text(
            angle = 90, face = "bold", size = 14, colour = "black"
          ),
          strip.placement = "outside",
          panel.grid = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 1),
          panel.spacing = unit(0.3, "lines"),
          legend.position = "left")
  
  p_top <- ggplot(col_tot, aes(rep_type, n_iso, fill = !!sym(CARGO_MARGIN_FILL))) +
    geom_col(width = 0.8, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = PATHOTYPE_COLS, name = NULL, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "No.\ngenomes") +
    theme_mge(base_size = 11) +
    theme(axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(),
          axis.title.y = element_text(margin = margin(r = -0.5)),
          panel.grid = element_blank(), legend.position = "top")
  
  p_right <- ggplot(row_tot, aes(n_iso, class_label, fill = !!sym(CARGO_MARGIN_FILL))) +
    geom_col(width = 0.8, colour = "white", linewidth = 0.2) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "No. genomes", y = NULL) +
    theme_mge(base_size = 11) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          strip.text = element_blank(), panel.grid = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 1),
          panel.spacing = unit(0.3, "lines"))
  
  fig_cargo <- (p_top + plot_spacer() + p_heat + p_right) +
    plot_layout(ncol = 2, widths = c(5, 1), heights = c(1, 7))
  
  ggsave(file.path(OUT_DIR, "Fig_replicon_cargo_heatmap.png"), fig_cargo,
         width = 15, height = 11, dpi = 600, bg = "white", limitsize = FALSE)
  ggsave(file.path(OUT_DIR, "Fig_replicon_cargo_heatmap.pdf"), fig_cargo,
         width = 15, height = 11, bg = "white", limitsize = FALSE)
  message("  Saved: Fig_replicon_cargo_heatmap.(png|pdf) + backing CSVs")
}

# =============================================================================
# 13.4  PLASMID-BURDEN DEFINITION TABLE
#   Per-isolate tabulation of two metrics that must not be conflated:
#     n_reconstructed_plasmids = number of MOB-recon primary clusters
#                                (one mobtyper_results.txt row = one cluster)
#     n_replicon_markers       = number of distinct rep_type(s) detected
#   Figures 4a/5a (plasmid load) use n_reconstructed_plasmids.
# =============================================================================
burden_table <- meta %>% select(assembly, pathotype) %>%
  left_join(mob_typer %>% count(assembly, name = "n_reconstructed_plasmids"),
            by = "assembly") %>%
  left_join(rep_type_all %>% distinct(assembly, rep_type) %>%
              count(assembly, name = "n_replicon_markers"), by = "assembly") %>%
  mutate(across(c(n_reconstructed_plasmids, n_replicon_markers), ~replace_na(., 0L)))
write_csv(burden_table, file.path(OUT_DIR, "Plasmid_burden_two_definitions.csv"))

burden_by_pathotype <- burden_table %>% group_by(pathotype) %>%
  summarise(n_isolates = n(),
            plasmids_median  = median(n_reconstructed_plasmids),
            plasmids_IQR     = paste0(quantile(n_reconstructed_plasmids,.25), "-",
                                      quantile(n_reconstructed_plasmids,.75)),
            replicons_median = median(n_replicon_markers),
            replicons_IQR    = paste0(quantile(n_replicon_markers,.25), "-",
                                      quantile(n_replicon_markers,.75)),
            .groups = "drop") %>%
  arrange(factor(pathotype, levels = PATHOTYPE_ORDER))
write_csv(burden_by_pathotype, file.path(OUT_DIR, "Plasmid_burden_by_pathotype_two_definitions.csv"))
message("  Saved: Plasmid_burden_two_definitions.csv (+ by pathotype)")

message("=== Section 13 complete ===")

# =============================================================================
# SECTION 14 — MANUSCRIPT FIGURES 5 & 6
#   Fig 5 : (a) plasmid load  (b) mobility class  (c) replicon-family network
#   Fig 6 : (a) priority gene x clonal-group/ST bubble (dominant replicon)
#           (b) priority gene co-occurrence network with replicon-coloured edges
#
#   Network node positions come from a force-directed layout; a fixed seed makes them
#   reproducible run-to-run.
# =============================================================================
message("\n=== Section 14: Manuscript Figures 5 & 6 ===")

FIG6_USE_STANDARD_NAMES <- TRUE   # TRUE = show standardised replicon names (ColKP3 ...)

# display helpers: standard name when toggled on + known, else raw
std_disp      <- function(v) if (FIG6_USE_STANDARD_NAMES) std_lab(v) else v
std_disp_combo <- function(v) {                       # relabel each token of an "A + B" combo
  if (!FIG6_USE_STANDARD_NAMES) return(v)
  vapply(strsplit(v, " \\+ "), function(parts) paste(std_lab(str_trim(parts)), collapse = " + "),
         character(1))
}

# Extended qualitative palette for replicon identity (Okabe-Ito + Paul Tol muted).
QUAL_PAL <- c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7",
              "#332288","#117733","#882255","#44AA99","#999933","#AA4499","#661100",
              "#6699CC","#888888")

# ── FIGURE 6a — priority gene x clonal-group/ST, dominant carrying replicon ───
FIG6A_TOP_CG <- 20   # number of clonal-group / ST columns to show (by genome count)

# Use sequence type consistently on all figures. The column is kept as `cg_st` for
# downstream compatibility but holds the bare ST. Multi-ST clonal groups (e.g. CG258 =
# ST11/258/340) are described in the manuscript text.
cg_lookup <- meta %>%
  transmute(assembly, cg_st = as.character(st)) %>%
  filter(!is.na(cg_st), cg_st != "")

fig6a_df <- amr_plasmid %>% filter(!is.na(priority_class)) %>%
  left_join(cg_lookup, by = "assembly") %>% filter(!is.na(cg_st)) %>%
  mutate(mobility = as.character(mobility)) %>%
  group_by(priority_class, gene_lab, cg_st) %>%
  summarise(n_genomes = n_distinct(assembly),
            dom_rep = names(sort(table(rep_type), decreasing = TRUE))[1],
            dom_mob = names(sort(table(mobility), decreasing = TRUE))[1],
            .groups = "drop")

if (nrow(fig6a_df) == 0) {
  message("  No priority genes with CG/ST + replicon info -- skipping Fig 6a.")
  p_fig6a <- .placeholder("Fig 6a skipped: no priority gene / CG-ST data")
} else {
  top_cg   <- fig6a_df %>% count(cg_st, wt = n_genomes, sort = TRUE) %>%
    slice_head(n = FIG6A_TOP_CG) %>% pull(cg_st)
  fig6a_df <- fig6a_df %>% filter(cg_st %in% top_cg)
  cg_order <- fig6a_df %>% count(cg_st, wt = n_genomes, sort = TRUE) %>% pull(cg_st)
  
  gene_ord6 <- fig6a_df %>% count(priority_class, gene_lab, wt = n_genomes) %>%
    mutate(priority_class = factor(priority_class, levels = PRIORITY_CLASS_ORDER)) %>%
    arrange(priority_class, n) %>% pull(gene_lab)
  
  rep_levels6 <- fig6a_df %>% count(dom_rep, wt = n_genomes, sort = TRUE) %>% pull(dom_rep)
  FIG_REP_PAL <- setNames(QUAL_PAL[(seq_along(rep_levels6) - 1) %% length(QUAL_PAL) + 1],
                          rep_levels6)
  
  fig6a_df <- fig6a_df %>%
    mutate(cg_st       = factor(cg_st, levels = cg_order),
           gene_lab    = factor(gene_lab, levels = unique(gene_ord6)),
           dom_rep     = factor(dom_rep, levels = rep_levels6),
           dom_mob     = factor(dom_mob, levels = MOB_LEVELS),
           priority_class = factor(priority_class, levels = PRIORITY_CLASS_ORDER))
  
  write_csv(fig6a_df, file.path(OUT_DIR, "Fig6a_gene_by_CG_table.csv"))
  
  MOB_SHAPES6 <- c(conjugative = 21, mobilizable = 24,
                   "non-mobilizable" = 22, unknown = 23)
  
  p_fig6a <- ggplot(fig6a_df, aes(cg_st, gene_lab)) +
    geom_point(aes(size = n_genomes, fill = dom_rep, shape = dom_mob),
               colour = "grey25", stroke = 0.4) +
    facet_grid(priority_class ~ ., scales = "free_y", space = "free_y") +
    scale_shape_manual(values = MOB_SHAPES6, name = "Dominant Mobility Class",
                       drop = FALSE) +
    scale_fill_manual(values = FIG_REP_PAL, name = "Dominant Carrying Replicon",
                      labels = std_disp) +
    scale_size_continuous(range = c(2, 11), name = "No. of Genomes",
                          breaks = c(5, 20, 50, 100)) +
    labs(x = "Sequence type", y = "Resistance Genes") +   # ST, not CG
    guides(fill  = guide_legend(override.aes = list(shape = 21, size = 4), order = 3),
           shape = guide_legend(override.aes = list(fill = "grey60", size = 4), order = 1),
           size  = guide_legend(order = 2)) +
    theme_mge(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1,vjust = 1, face = "bold", size = 12),
          axis.title.x = element_text(margin = margin(t = 16)),   # increase to push lower
          panel.border = element_rect(fill = NA, colour = "grey20", linewidth = 1),
          panel.spacing = unit(0.3, "lines"),
          legend.position = "right")
  save_fig(p_fig6a, "Fig6a_gene_by_CG_replicon",
           w = max(11, length(cg_order) * 0.5 + 4),
           h = max(7, n_distinct(fig6a_df$gene_lab) * 0.4 + 3))
}


# ── FIGURE 6b — priority network, edges coloured by dominant carrying replicon ─
FIG6B_TOP_EDGE_COMBOS <- 8   # number of replicon combinations to colour (rest = "Other")
# "untyped" = a plasmid contig to which MOB-suite/PlasmidFinder could not assign a replicon
# (~27% of reconstructed plasmids). A gene pair on such a contig is still directly observed,
# so by default the edge is kept and labelled "untyped". Set TRUE to drop untyped-contig
# co-occurrences from Fig 6b only (cosmetic; discards real observed links).
FIG6B_DROP_UNTYPED <- FALSE
# Edge linetype encodes whether a gene pair is confined to one replicon (>=70% of shared
# plasmids carry one dominant replicon: solid) or spread across >=2 replicons (dashed). Almost
# every pair is spread, so FALSE draws all edges solid and drops the legend; the
# confined/spread call is still written to Fig6b_network_edges.csv and the split is printed.
FIG6B_SHOW_CONFINEMENT <- FALSE   # all edges solid; drop the confined/spread (dashed) encoding

# contig -> FULL replicon string (combos kept, e.g. "IncFIB + IncFII + rep_cluster_2183")
contig_rep_full <- contig_map %>%
  distinct(assembly, contig, rep_type) %>%
  mutate(rep_full = ifelse(is.na(rep_type) | rep_type == "-", "untyped",
                           gsub(",", " + ", str_trim(rep_type)))) %>%
  select(assembly, contig, rep_full)

# gene pairs per contig, carrying that contig's replicon string
pair_rep <- mol_genes %>%
  inner_join(contig_rep_full, by = c("assembly", "contig")) %>%
  { if (FIG6B_DROP_UNTYPED) dplyr::filter(., rep_full != "untyped") else . } %>%
  group_by(assembly, contig, rep_full) %>% filter(n() >= 2) %>%
  summarise(pr = list(as.data.frame(t(combn(sort(unique(gene_lab)), 2)),
                                    stringsAsFactors = FALSE)), .groups = "drop") %>%
  mutate(pr = map2(pr, rep_full, ~mutate(.x, rep_full = .y))) %>%
  pull(pr) %>% bind_rows()

if (is.null(pair_rep) || nrow(pair_rep) == 0) {
  message("  No contig-level gene pairs -- skipping Fig 6b.")
  p_fig6b <- .placeholder("Fig 6b skipped: no gene co-occurrence")
} else {
  edge_rep <- pair_rep %>%
    mutate(a = pmin(V1, V2), b = pmax(V1, V2)) %>%
    count(a, b, rep_full, name = "n")
  
  edge_sum <- edge_rep %>% group_by(a, b) %>%
    summarise(weight   = sum(n),
              dom_rep  = rep_full[which.max(n)],
              dom_frac = max(n) / sum(n), .groups = "drop") %>%
    mutate(confined = dom_frac >= 0.70)
  
  all_genes6 <- unique(c(edge_sum$a, edge_sum$b))
  prio6      <- all_genes6[!is.na(classify_priority(all_genes6))]
  
  if (length(prio6) == 0) {
    message("  No priority genes in co-occurrence -- skipping Fig 6b.")
    p_fig6b <- .placeholder("Fig 6b skipped: no priority genes co-occur")
  } else {
    strong6 <- edge_sum %>% filter(weight >= PRIORITY_EDGE_MIN)
    # make an undirected->directed helper so top-K partners can be picked per priority gene
    dir6 <- bind_rows(strong6,
                      strong6 %>% rename(a = b, b = a)) %>%
      filter(a %in% prio6) %>%
      group_by(a) %>% slice_max(weight, n = PARTNER_TOP_K, with_ties = FALSE) %>% ungroup()
    pp6 <- strong6 %>% filter(a %in% prio6, b %in% prio6)
    
    keep6 <- bind_rows(dir6, pp6) %>%
      mutate(x = pmin(a, b), y = pmax(a, b)) %>%
      distinct(x, y) %>% rename(a = x, b = y) %>%
      left_join(edge_sum, by = c("a", "b"))
    
    if (nrow(keep6) == 0) {
      message("  No Fig 6b edges survive weight >= ", PRIORITY_EDGE_MIN, " -- skipping.")
      p_fig6b <- .placeholder("Fig 6b skipped: no edges above threshold")
    } else {
      top_combos <- keep6 %>% count(dom_rep, sort = TRUE) %>%
        slice_head(n = FIG6B_TOP_EDGE_COMBOS) %>% pull(dom_rep)
      keep6 <- keep6 %>%
        mutate(dom_rep_grp = ifelse(dom_rep %in% top_combos, dom_rep, "Other"),
               confined_lab = ifelse(confined, "Yes", "Spread across >=2"),
               # when confinement display is off, force all edges solid ("Yes")
               edge_lty = if (FIG6B_SHOW_CONFINEMENT) confined_lab else "Yes")
      message("  Fig 6b edges: ", sum(keep6$confined), " confined to one replicon (>=70%), ",
              sum(!keep6$confined), " spread across >=2",
              if (!FIG6B_SHOW_CONFINEMENT) " (linetype hidden: FIG6B_SHOW_CONFINEMENT=FALSE)" else "")
      
      node_plasmids6 <- amr_plasmid_base %>%   # base: include untyped-replicon plasmids
        distinct(assembly, primary_cluster_id, gene_lab) %>%
        count(gene_lab, name = "n_plasmids")
      
      keep_nodes6 <- union(keep6$a, keep6$b)
      nodes6 <- tibble(gene_lab = keep_nodes6) %>%
        left_join(node_plasmids6, by = "gene_lab") %>%
        mutate(n_plasmids   = replace_na(n_plasmids, 1L),
               priority_class = classify_priority(gene_lab),
               node_class   = ifelse(is.na(priority_class), "Partner", priority_class),
               node_class   = factor(node_class, levels = c(PRIORITY_CLASS_ORDER, "Partner")))
      
      # edge colour palette: combos (std-relabelled) + grey "Other"
      combo_levels <- c(top_combos, "Other")
      EDGE_PAL <- setNames(c(QUAL_PAL[seq_along(top_combos)], "#BBBBBB"), combo_levels)
      edge_labels <- setNames(c(std_disp_combo(top_combos), "Other"), combo_levels)
      
      g6 <- igraph::graph_from_data_frame(
        keep6 %>% transmute(from = a, to = b, weight, dom_rep_grp, confined_lab, edge_lty),
        directed = FALSE,
        vertices = nodes6 %>% select(gene_lab, node_class, n_plasmids))
      
      keep6 %>%
        transmute(gene_A = a, gene_B = b, n_contigs_shared = weight,
                  dominant_replicon = dom_rep, dominant_fraction = round(dom_frac, 2),
                  confined_to_one_replicon = confined) %>%
        arrange(desc(n_contigs_shared)) %>%
        write_csv(file.path(OUT_DIR, "Fig6b_network_edges.csv"))
      
      # Component-packed layout: run Fruchterman-Reingold within each connected component,
      # then tile the components, so disconnected pairs (e.g. the OXA-181–qnrS1 dyad) sit
      # next to the main graph instead of far away.
      # Data-driven width breaks so the legend spans the actual edge weights.
      w_brk6 <- unique(round(pretty(range(keep6$weight), n = 4)))
      w_brk6 <- w_brk6[w_brk6 >= min(keep6$weight) & w_brk6 <= max(keep6$weight)]
      if (length(w_brk6) < 2) w_brk6 <- sort(unique(round(range(keep6$weight))))
      set.seed(42)
      lay6 <- igraph::layout_components(g6, layout = igraph::layout_with_fr)
      p_fig6b <- ggraph(g6, layout = "manual", x = lay6[, 1], y = lay6[, 2]) +
        geom_edge_link(aes(width = weight, colour = dom_rep_grp, linetype = edge_lty),
                       alpha = 0.9) +
        scale_edge_width(range = c(0.4, 3),
                         name = "Shared plasmid contigs\n(gene pair co-resident on)",
                         breaks = w_brk6) +
        scale_edge_colour_manual(values = EDGE_PAL, labels = edge_labels,
                                 name = "Dominant carrying replicon (edge)") +
        scale_edge_linetype_manual(values = c("Yes" = "solid",
                                              "Spread across >=2" = "dashed"),
                                   name = "Confined to one replicon (>=70%)",
                                   guide = if (FIG6B_SHOW_CONFINEMENT) "legend" else "none") +
        geom_node_point(aes(size = n_plasmids, colour = node_class), alpha = 0.95) +
        scale_size_continuous(range = c(5, 20), name = "Plasmids carrying gene",
                              breaks = c(10, 20, 50, 100)) +
        scale_colour_manual(values = PRIORITY_COLS, name = "Gene class", drop = TRUE) +
        guides(edge_width  = guide_legend(order = 1),
               edge_colour = guide_legend(order = 2,
                                          override.aes = list(edge_width = 2.5, edge_alpha = 1))) +
        geom_node_text(aes(label = name), repel = TRUE, size = 7,
                       fontface = "bold", max.overlaps = 40, seed = 42) +
        theme_void(base_size = 19) +   # larger base -> bigger legend text/keys
        theme(legend.position  = "right",
              legend.title     = element_text(face = "bold", size = 19),
              legend.text      = element_text(face = "bold", size = 16),
              legend.key.size  = unit(1.2, "lines"),
              legend.key.width = unit(2.5, "lines"))
      save_fig(p_fig6b, "Fig6b_priority_network_replicon_edges", w = 13, h = 11)
    }
  }
}

# ── Fig 5 composite: (a) load | (b) mobility  over  (c) family network ────────
fig5 <- ((p_load | p_mobclass) / wrap_elements(full = p_figC)) +
  plot_layout(heights = c(1, 1.4)) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 20))
ggsave(file.path(OUT_DIR, "Figure5_plasmid_burden_network.png"), fig5,
       width = 13, height = 15, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(OUT_DIR, "Figure5_plasmid_burden_network.pdf"), fig5,
       width = 13, height = 15, bg = "white", limitsize = FALSE)

# ── Fig 6 composite: (a) gene x ST bubble  over  (b) replicon-coloured co-occurrence ──
# Panel b is the contig-level priority co-occurrence network, with edges coloured by the
# dominant carrying replicon. The grey-edge version (Fig A) is saved separately as
# FigA_priority_cooccurrence_network.*; swap p_fig6b for p_figA to use it here.
fig6 <- (wrap_elements(full = p_fig6a) / wrap_elements(full = p_fig6b)) +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 20))
ggsave(file.path(OUT_DIR, "Figure6_priority_gene_landscape.png"), fig6,
       width = 13, height = 17, dpi = 600, bg = "white", limitsize = FALSE)
ggsave(file.path(OUT_DIR, "Figure6_priority_gene_landscape.pdf"), fig6,
       width = 13, height = 17, bg = "white", limitsize = FALSE)

message("  Saved: Figure5_* and Figure6_* (+ backing CSVs)")
message("=== Section 14 complete ===")

# =============================================================================
# SECTION 14b — Reconstruct the iuc/AMR linkage objects (genome_all, plasmid_all,
#   amr_pl, CLASS_LEVELS) needed by the iuc Figure 6.
# -----------------------------------------------------------------------------
# Built from objects computed in Section 13 (vir_located, vir_plasmid_base) and above
# (amr_plasmid_base, amr, mob_typer, meta). Sanity-check the printed counts (~92 iuc genomes
# and ~11 convergent iuc plasmids expected) before using the figure; both depend on the VFDB
# iuc count being correct first (see the EXPECTED_IUC_GENOMES warning).
#
# Linkage precedence per iuc-carrying plasmid (strongest first):
#   Same contig (observed) > Same cluster (reconstructed) > Different plasmid
#   (co-resident) > AMR not on plasmid > No ESBL/carbapenemase.
# Only ESBL + carbapenemase (priority_class) count as "AMR" here, matching Fig 6.
# =============================================================================
if (exists("vir_located") && exists("vir_plasmid_base")) {
  message("\n=== Section 14b: reconstructing virulence/AMR linkage objects ===")
  
  # Accessory virulence loci. iuc drives the Fig 6f genome panel; iro + rmp (rmpADC/rmpA2)
  # are included so the localisation figure (Fig 6a) covers every locus, not iuc alone.
  VIR_LOCI_FOCUS <- c("Aerobactin (iuc)", "Salmochelin (iro)", "RmpADC (rmp)")
  
  CLASS_LEVELS <- c("Same contig (observed)",
                    "Same cluster (reconstructed)",
                    "Different plasmid (co-resident)",
                    "AMR not on plasmid",
                    "No ESBL/carbapenemase")
  
  # priority AMR (ESBL + carbapenemase) ON plasmids, with contig + carrying cluster
  prio_amr_pl <- amr_plasmid_base %>% filter(!is.na(priority_class)) %>%
    distinct(assembly, contig,
             amr_cluster = as.character(primary_cluster_id), amr_gene = gene_lab)
  amr_pl              <- prio_amr_pl %>% distinct(assembly, amr_cluster, amr_gene)
  prio_amr_genome     <- amr %>% filter(!is.na(priority_class)) %>% distinct(assembly)
  prio_amr_on_plasmid <- prio_amr_pl %>% distinct(assembly)
  
  # virulence-locus placements on plasmids (contig + cluster), PER LOCUS
  vir_contigs  <- vir_plasmid_base %>% filter(vir_locus %in% VIR_LOCI_FOCUS) %>%
    mutate(primary_cluster_id = as.character(primary_cluster_id)) %>%
    distinct(assembly, vir_locus, contig, primary_cluster_id)
  vir_clusters <- vir_contigs %>% distinct(assembly, vir_locus, primary_cluster_id)
  
  # (1) locus contig also carries a priority AMR gene  -> observed hybrid
  link_same_contig <- vir_contigs %>%
    inner_join(prio_amr_pl %>% distinct(assembly, contig), by = c("assembly", "contig")) %>%
    distinct(assembly, vir_locus, primary_cluster_id) %>% mutate(same_contig = TRUE)
  # (2) locus cluster also carries a priority AMR gene  -> reconstructed hybrid
  link_same_cluster <- vir_clusters %>%
    inner_join(prio_amr_pl %>% distinct(assembly, amr_cluster),
               by = c("assembly", "primary_cluster_id" = "amr_cluster")) %>%
    distinct(assembly, vir_locus, primary_cluster_id) %>% mutate(same_cluster = TRUE)
  # (3) priority AMR on a DIFFERENT plasmid cluster in the same genome
  link_diff_plasmid <- vir_clusters %>%
    left_join(prio_amr_pl %>% distinct(assembly, amr_cluster), by = "assembly",
              relationship = "many-to-many") %>%
    filter(!is.na(amr_cluster), amr_cluster != primary_cluster_id) %>%
    distinct(assembly, vir_locus, primary_cluster_id) %>% mutate(diff_plasmid = TRUE)
  
  plasmid_cls <- vir_clusters %>%
    left_join(link_same_contig,  by = c("assembly", "vir_locus", "primary_cluster_id")) %>%
    left_join(link_same_cluster, by = c("assembly", "vir_locus", "primary_cluster_id")) %>%
    left_join(link_diff_plasmid, by = c("assembly", "vir_locus", "primary_cluster_id")) %>%
    mutate(has_amr_genome  = assembly %in% prio_amr_genome$assembly,
           has_amr_plasmid = assembly %in% prio_amr_on_plasmid$assembly,
           class = dplyr::case_when(
             !is.na(same_contig)               ~ "Same contig (observed)",
             !is.na(same_cluster)              ~ "Same cluster (reconstructed)",
             !is.na(diff_plasmid)              ~ "Different plasmid (co-resident)",
             has_amr_genome & !has_amr_plasmid ~ "AMR not on plasmid",
             !has_amr_genome                   ~ "No ESBL/carbapenemase",
             TRUE                              ~ "Different plasmid (co-resident)"))
  
  # per-plasmid metadata (size / mobility / replicon string) from mob_typer
  plasmid_meta <- mob_typer %>%
    transmute(assembly, primary_cluster_id = as.character(primary_cluster_id),
              size_bp   = suppressWarnings(as.numeric(size)),
              mobility  = predicted_mobility,
              replicons = `rep_type(s)`) %>% distinct()
  
  # plasmid_all: one row per virulence-carrying plasmid, per locus (Fig 6f uses iuc)
  plasmid_all <- plasmid_cls %>%
    left_join(plasmid_meta, by = c("assembly", "primary_cluster_id")) %>%
    left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
    mutate(locus = vir_locus,
           vir_cluster = primary_cluster_id,
           class = factor(class, levels = CLASS_LEVELS))
  
  # genome_all: one row per (genome, locus), strongest plasmid-linkage class. Genomes
  # whose locus is NOT on a reconstructed plasmid are split into chromosome vs unmapped.
  # NOTE: in K. pneumoniae iuc is classically plasmid-borne, so an "unmapped" call means the
  # locus contig was not binned to a plasmid by MOB-recon (a short-read reconstruction
  # limit), not that the locus is chromosomal.
  class_rank <- setNames(seq_along(CLASS_LEVELS), CLASS_LEVELS)
  genome_best <- plasmid_cls %>% mutate(rk_ = class_rank[class]) %>%
    group_by(assembly, vir_locus) %>% slice_min(rk_, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(assembly, locus = vir_locus, final = class)
  vir_nonplasmid_loc <- vir_located %>%
    filter(vir_locus %in% VIR_LOCI_FOCUS, location != "plasmid") %>%
    group_by(assembly, vir_locus) %>%
    summarise(nploc = ifelse(any(location == "chromosome"),
                             "Chromosome (not plasmid)",
                             "Unmapped contig (not binned)"), .groups = "drop") %>%
    transmute(assembly, locus = vir_locus, nploc)
  genome_all <- vir_located %>% filter(vir_locus %in% VIR_LOCI_FOCUS) %>%
    distinct(assembly, vir_locus) %>% transmute(assembly, locus = vir_locus) %>%
    left_join(genome_best, by = c("assembly", "locus")) %>%
    left_join(vir_nonplasmid_loc, by = c("assembly", "locus")) %>%
    left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
    mutate(final = dplyr::coalesce(final, nploc, "Not plasmid-assigned")) %>%
    select(-nploc)
  
  message("  Reconstructed linkage for ", paste(VIR_LOCI_FOCUS, collapse = ", "), ": ",
          "genome_all (", n_distinct(genome_all$assembly), " genomes x ",
          n_distinct(genome_all$locus), " loci), plasmid_all (", nrow(plasmid_all),
          " virulence plasmids), amr_pl (", nrow(amr_pl), " priority-AMR-on-plasmid rows)")
} else {
  message("\n=== Section 14b SKIPPED: no virulence localisation (VFDB_FILE absent) ",
          "-- iuc/iro/rmp Figure 6 cannot be built. ===")
}


# =============================================================================
# FIG 6 (combined): a) iuc location / AMR linkage, all iuc-positive genomes
#                   b) genome-level panel for the convergent genomes with plasmid-assigned iuc
# -----------------------------------------------------------------------------
# DEPENDENCY: consumes `genome_all`, `plasmid_all`, `amr_pl` and `CLASS_LEVELS`, rebuilt in
# Section 14b. The block is guarded, so a missing dependency (e.g. no VFDB input) prints a
# message instead of aborting. This is a second Figure 6; its object is named `fig6_iuc` to
# avoid clobbering the Section 14 `fig6`.
# =============================================================================
.fig6_iuc_deps <- c("genome_all", "plasmid_all", "amr_pl", "CLASS_LEVELS")
if (!all(vapply(.fig6_iuc_deps, exists, logical(1)))) {
  message("\n=== Fig 6 (iuc linkage) SKIPPED: missing upstream objects: ",
          paste(.fig6_iuc_deps[!vapply(.fig6_iuc_deps, exists, logical(1))], collapse = ", "),
          " — source the iuc/AMR linkage script first (see header). ===")
} else {
  message("\n=== Fig 6 (iuc linkage): a) location/AMR linkage  b) convergent genome panel ===")
  
  # ---- Fig 6a: locus location / AMR linkage, for each accessory locus --------
  # One facet per locus (iuc, iro, rmpADC/rmpA2), showing how the locus sits relative to a
  # priority AMR gene in hvKp + Convergent genomes. "Not plasmid-assigned" is split into
  # Chromosome vs Unmapped contig (see Section 14b).
  CLS6_LEVELS <- c("Plasmid: same contig as AMR (observed)",
                   "Plasmid: same cluster as AMR (reconstructed)",
                   "Plasmid: AMR on another plasmid or not on a plasmid",
                   "Plasmid: no ESBL/carbapenemase",
                   "Chromosome (not on a plasmid)",
                   "Unmapped contig (not plasmid-binned)",
                   "Not plasmid-assigned")
  
  d6a <- genome_all %>%
    mutate(pathotype = as.character(pathotype), final = as.character(final)) %>%
    filter(locus %in% VIR_LOCI_FOCUS, pathotype %in% c("Convergent", "hvKp")) %>%
    mutate(cls = case_when(
      final == "Same contig (observed)"       ~ "Plasmid: same contig as AMR (observed)",
      final == "Same cluster (reconstructed)" ~ "Plasmid: same cluster as AMR (reconstructed)",
      final %in% c("Different plasmid (co-resident)", "AMR not on plasmid")
      ~ "Plasmid: AMR on another plasmid or not on a plasmid",
      final == "No ESBL/carbapenemase"        ~ "Plasmid: no ESBL/carbapenemase",
      TRUE                                    ~ "Not plasmid-assigned"),
      cls       = factor(cls, levels = CLS6_LEVELS),
      locus     = factor(locus, levels = VIR_LOCI_FOCUS),
      pathotype = factor(pathotype, levels = c("Convergent", "hvKp")))
  
  d6a_n <- d6a %>%
    count(locus, pathotype, cls, name = "n", .drop = FALSE) %>%
    group_by(locus, pathotype) %>%
    mutate(tot = sum(n), pct = ifelse(tot > 0, 100 * n / tot, 0),
           plab = paste0(pathotype, " (n=", tot, ")")) %>%
    ungroup() %>% filter(tot > 0)
  for (lc in VIR_LOCI_FOCUS)
    message("  Fig 6a ", lc, ": ", sum(d6a_n$n[d6a_n$locus == lc]),
            " positive genomes (hvKp+Convergent)")
  print(d6a_n %>% select(locus, pathotype, cls, n, pct), n = 60)
  write_csv(d6a_n, file.path(OUT_DIR, "Fig6a_virulence_linkage_counts.csv"))
  if (sum(d6a_n$n) == 0) stop("d6a empty: check genome_all$locus and $pathotype")
  
  # iuc/iro/rmp linkage categories — all Okabe-Ito (colourblind-safe)

    # Pathotype palette: Convergent #D55E00 | hvKp #0072B2 | MDR-cKp #969696 | non-MDR cKp #D9D9D9 | Unassigned #F2F2F2
  COLS_6A <- c("Plasmid: same contig as AMR (observed)"              = "#D55E00",
               "Plasmid: same cluster as AMR (reconstructed)"        = "#EAAE80",
               "Plasmid: AMR on another plasmid or not on a plasmid" = "#CC79A7",  # purple
               "Plasmid: no ESBL/carbapenemase"                      = "#0072B2",
               "Not plasmid-assigned"                                = "#969696")
  
  p6a <- ggplot(d6a_n, aes(pct, plab, fill = cls)) +
    geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(n >= 2, n, "")),
              position = position_stack(vjust = 0.5), size = 5.2, fontface = "bold") +
    facet_grid(locus ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = COLS_6A, name = NULL, drop = TRUE,
                      labels = c("Plasmid: same contig as AMR (observed)"              = "Same contig as AMR (observed)",
                                 "Plasmid: same cluster as AMR (reconstructed)"        = "Same cluster as AMR (reconstructed)",
                                 "Plasmid: AMR on another plasmid or not on a plasmid" = "AMR on another plasmid / not on a plasmid",
                                 "Plasmid: no ESBL/carbapenemase"                      = "No ESBL/carbapenemase",
                                 "Not plasmid-assigned"                                = "Not plasmid-assigned")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Virulence-locus-positive genomes (%)", y = NULL) +
    guides(fill = guide_legend(ncol = 1)) +
    theme_mge(base_size = 16) +
    theme(text = element_text(colour = "black", face = "bold"),
          legend.position = "right",
          legend.text       = element_text(size = 15, face = "bold", colour = "black"),
          axis.text.y       = element_text(size = 18, face = "bold", colour = "black"),   # hvKp (n=35) ...
          axis.text.x       = element_text(size = 16, face = "bold", colour = "black"),   # 0 25 50 75 100
          axis.title.x      = element_text(size = 18, face = "bold", colour = "black"),   # Virulence-locus-positive genomes (%)
          strip.placement   = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold", size = 18, colour = "black"))  # Aerobactin (iuc) ...
  save_fig(p6a, "Fig6a_virulence_location_AMR_linkage", w = 12, h = 7)
  
  # ---- Fig 6f: genome-level panel ---------------------------------------------
  iuc_pl <- plasmid_all %>%
    filter(locus == "Aerobactin (iuc)", as.character(pathotype) == "Convergent") %>%
    left_join(meta %>% select(assembly, st), by = "assembly")
  
  amr_txt <- iuc_pl %>% select(assembly, vir_cluster) %>%
    inner_join(amr_pl, by = "assembly", relationship = "many-to-many") %>%
    mutate(g = ifelse(amr_cluster == vir_cluster, amr_gene, paste0(amr_gene, "*"))) %>%
    group_by(assembly) %>%
    summarise(amr = paste(unique(g), collapse = ", "), .groups = "drop")
  
  gdat <- iuc_pl %>%
    left_join(amr_txt, by = "assembly") %>%
    mutate(amr  = ifelse(is.na(amr), "none on plasmid", amr),
           reps = ifelse(is.na(replicons) | replicons == "-", "untyped",
                         sapply(strsplit(replicons, ","),
                                function(x) paste(cargo_rep_lab(str_trim(x)), collapse = ", "))),
           class = factor(class, levels = CLASS_LEVELS),
           mobility = factor(mobility, levels = c("conjugative", "mobilizable", "non-mobilizable"))) %>%
    arrange(class, st) %>%
    mutate(row = factor(seq_len(n()), levels = rev(seq_len(n()))),
           lab = paste0(st, "  (", assembly, ")"))
  
  co_loci <- plasmid_all %>%
    filter(locus %in% c("Salmochelin (iro)", "RmpADC (rmp)")) %>%
    mutate(short = ifelse(locus == "Salmochelin (iro)", "iro", "rmpADC")) %>%
    group_by(assembly, vir_cluster) %>%
    summarise(also = paste(sort(unique(short)), collapse = ", "), .groups = "drop")
  gdat <- gdat %>%
    left_join(co_loci, by = c("assembly", "vir_cluster")) %>%
    mutate(also = ifelse(is.na(also), "-", also))
  
  message("  Fig 6f rows: ", nrow(gdat), " (expect 11)")
  
  LINK_COLS <- setNames(c("#D55E00",   # Same contig (observed)
                          "#EAAE80",   # Same cluster (reconstructed)
                          "#CC79A7",   # Different plasmid (co-resident)
                          "#EBC4DA",   # AMR not on plasmid (light purple)
                          "#0072B2"),  # No ESBL/carbapenemase
                        CLASS_LEVELS)
  
  p_gen <- ggplot(gdat, aes(y = row)) +
    geom_tile(aes(x = 1, fill = class), width = 0.9, height = 0.85, colour = "grey60") +
    geom_point(aes(x = 2, shape = mobility), size = 6, fill = "grey30", colour = "black") +
    geom_text(aes(x = 2.5, label = paste0(round(size_bp / 1000), " kb")),
              hjust = 0, size = 4.2, fontface = "bold") +
    geom_text(aes(x = 9.2,  label = also), hjust = 0, size = 4, fontface = "bold") +
    geom_text(aes(x = 11.6, label = amr),  hjust = 0, size = 4, fontface = "bold") +
    scale_y_discrete(labels = setNames(gdat$lab, gdat$row)) +

    scale_x_continuous(limits = c(0.4, 17), breaks = c(1, 2, 3.6, 9.2, 11.6),
                       labels = c("Linkage", "Mobility /\nsize", "Replicons",
                                  "Also on\nsame plasmid",
                                  "ESBL / carbapenemase\n(* = other plasmid)"),
                       position = "top", expand = c(0, 0)) +
    scale_fill_manual(values = LINK_COLS, name = "Linkage to AMR", drop = TRUE) +
    scale_shape_manual(values = c(conjugative = 21, mobilizable = 24, "non-mobilizable" = 22),
                       name = "Predicted mobility", drop = FALSE) +
    labs(x = NULL, y = NULL) +
    guides(shape = guide_legend(override.aes = list(size = 5), nrow = 1, order = 1),
           fill  = guide_legend(nrow = 3, byrow = TRUE, order = 2)) +
    theme_mge(base_size = 13) +
    theme(panel.grid = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(),
          axis.text.x = element_text(face = "bold", size = 12),
          legend.position = "bottom", legend.box = "vertical",
          legend.box.just = "left", legend.justification = "left")
  save_fig(p_gen, "Fig6f_convergent_iuc_plasmids_genome_level", w = 17, h = 6)
  write_csv(gdat %>% select(assembly, st, class, mobility, size_bp, replicons = reps, also, amr),
            file.path(OUT_DIR, "Table_convergent_iuc_plasmids.csv"))
 
  
  # ---- Combined multi-panel figure --------------------------------------------
  fig6_iuc <- (p6a / p_gen) +
    plot_layout(heights = c(1.5, 2)) +   # panel a now has 3 locus facets -> more height
    plot_annotation(tag_levels = "a", tag_suffix = ")") &
    theme(plot.tag = element_text(face = "bold", size = 20),
          plot.margin = margin(5, 10, 5, 30))
  
  ggsave(file.path(OUT_DIR, "Figure6_iuc_plasmid_linkage.png"), fig6_iuc,
         width = 16, height = 14, dpi = 300, bg = "white")
  ggsave(file.path(OUT_DIR, "Figure6_iuc_plasmid_linkage.pdf"), fig6_iuc,
         width = 16, height = 14, bg = "white")
  message("  Saved: Figure6_iuc_plasmid_linkage.(png|pdf)")
  
}  # end guard: Fig 6 (iuc linkage) — requires genome_all / plasmid_all / amr_pl / CLASS_LEVELS

# ============================================================================
# ONCOPLOT version of panel b: genomes in gdat (iuc on a reconstructed plasmid)
# Left strip : linkage class (colour) | mobility | plasmid size
# Grid       : iuc | iro | rmpADC | priority resistance genes
#              dark = on the iuc plasmid, grey = on a different plasmid,
#              white = in the genome but not plasmid-assigned
# Right      : replicons of the iuc plasmid (text)
# Top        : bar plot, number of genomes per column
# ============================================================================
ST_LEVELS    <- c("Same plasmid as iuc", "Different plasmid", "Not plasmid-assigned")
ST_LABELS    <- c("Same plasmid as iuc"  = "On the iuc plasmid",
                  "Different plasmid"    = "On a different plasmid",
                  "Not plasmid-assigned" = "In genome, not plasmid-assigned")
STATE_COLS   <- c("Same plasmid as iuc"  = "#2B2B2B",
                  "Different plasmid"    = "#A6A6A6",
                  "Not plasmid-assigned" = "#FFFFFF")
STATE_BORDER <- c("Same plasmid as iuc"  = "white",
                  "Different plasmid"    = "white",
                  "Not plasmid-assigned" = "#2B2B2B")

gdat_o <- gdat %>% mutate(ypos = as.integer(row))
ymap   <- gdat_o %>% select(assembly, ypos, vir_cluster)
n_rows <- nrow(gdat_o)

# (1) iro and rmpADC relative to each genome's iuc plasmid
vir_state <- ymap %>%
  dplyr::cross_join(tibble(locus = c("Salmochelin (iro)", "RmpADC (rmp)"))) %>%
  left_join(plasmid_all %>%
              transmute(assembly, locus, locus_cluster = as.character(vir_cluster)),
            by = c("assembly", "locus"), relationship = "many-to-many") %>%
  group_by(assembly, ypos, vir_cluster, locus) %>%
  summarise(on_same  = any(locus_cluster == vir_cluster, na.rm = TRUE),
            on_other = any(!is.na(locus_cluster) & locus_cluster != vir_cluster),
            .groups = "drop") %>%
  left_join(genome_all %>% distinct(assembly, locus) %>% mutate(in_genome = TRUE),
            by = c("assembly", "locus")) %>%
  mutate(state = case_when(on_same            ~ "Same plasmid as iuc",
                           on_other           ~ "Different plasmid",
                           !is.na(in_genome)  ~ "Not plasmid-assigned",
                           TRUE               ~ NA_character_))
message("  Oncoplot: iro / rmpADC relative to the iuc plasmid, ", n_rows, " genomes:")
print(vir_state %>% count(locus, state))

# (2) ESBL / carbapenemase genes on plasmids: same vs different plasmid
amr_state <- ymap %>%
  inner_join(amr_pl %>% transmute(assembly, amr_gene, amr_cluster = as.character(amr_cluster)),
             by = "assembly", relationship = "many-to-many") %>%
  group_by(assembly, ypos, vir_cluster, amr_gene) %>%
  summarise(on_same = any(amr_cluster == vir_cluster, na.rm = TRUE), .groups = "drop") %>%
  mutate(state = ifelse(on_same, "Same plasmid as iuc", "Different plasmid"))

# (3) column positions: virulence block, gap, genes grouped by class, then replicons
vir_cols  <- tibble(locus = c("Aerobactin (iuc)", "Salmochelin (iro)", "RmpADC (rmp)"),
                    lab = c("iuc", "iro", "rmpADC"), x = 1:3)
gene_cols <- amr_state %>% count(amr_gene, name = "n_g") %>%
  mutate(cls = factor(classify_priority(amr_gene), levels = PRIORITY_CLASS_ORDER)) %>%
  arrange(cls, desc(n_g), amr_gene) %>%
  mutate(x = 3.9 + row_number() + 0.5 * (as.integer(cls) - 1), lab = amr_gene)

tiles <- bind_rows(
  ymap %>% transmute(ypos, x = 1, state = "Same plasmid as iuc"),   # iuc = reference column
  vir_state %>% filter(!is.na(state)) %>% left_join(vir_cols, by = "locus") %>%
    transmute(ypos, x, state),
  amr_state %>% left_join(gene_cols %>% select(amr_gene, x), by = "amr_gene") %>%
    transmute(ypos, x, state)) %>%
  mutate(state = factor(state, levels = ST_LEVELS))

all_cols <- bind_rows(vir_cols %>% select(lab, x), gene_cols %>% select(lab, x))
bg       <- tidyr::expand_grid(ypos = gdat_o$ypos, x = all_cols$x)
cls_hdr  <- gene_cols %>% group_by(cls) %>% summarise(x = mean(x), .groups = "drop") %>%
  transmute(x, lab = as.character(cls))

strip_x <- c(link = -5.8, mob = -3.7, size = -2.9)
xlim_o  <- c(-7.2, x_rep + 9)
x_rep   <- max(all_cols$x) + 1.0                 # replicon text column
hdr_y   <- n_rows + 1
hdr     <- bind_rows(tibble(x = c(-5.8, -3.7, -2.1), lab = c("Linkage", "Mobility", "Size"), hj = 0.5),
                     tibble(x = 2, lab = "Virulence loci", hj = 0.5),
                     cls_hdr %>% mutate(hj = 0.5),
                     tibble(x = x_rep, lab = "Replicons of the iuc plasmid", hj = 0))

# ---- top bar plot: genomes per column, split by location ----
bar_df <- tiles %>% count(x, state)
tot_df <- tiles %>% count(x, name = "tot")
p_top <- ggplot() +
  geom_col(data = bar_df, aes(x = x, y = n, fill = state, colour = state),
           width = 0.7, linewidth = 0.5) +
  geom_text(data = tot_df, aes(x = x, y = tot, label = tot),
            vjust = -0.4, size = 5, fontface = "bold") +
  scale_fill_manual(values = STATE_COLS, limits = ST_LEVELS, drop = FALSE, guide = "none") +
  scale_colour_manual(values = STATE_BORDER, limits = ST_LEVELS, drop = FALSE, guide = "none") +
  scale_x_continuous(limits = xlim_o, expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3)), breaks = scales::breaks_pretty(3)) +
  labs(x = NULL, y = "No.\ngenomes") +
  theme_mge(base_size = 16) +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.line.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# ---- main grid ----
p_onco_main <- ggplot() +
  geom_tile(data = bg, aes(x = x, y = ypos), fill = "#EFEFEF", colour = "white",
            width = 0.92, height = 0.86) +
  geom_tile(data = tiles, aes(x = x, y = ypos, fill = state, colour = state),
            linewidth = 0.6, width = 0.92, height = 0.86) +
  scale_fill_manual(values = STATE_COLS, limits = ST_LEVELS, labels = ST_LABELS,
                    drop = FALSE, name = "Location",
                    guide = guide_legend(order = 1, ncol = 1)) +
  scale_colour_manual(values = STATE_BORDER, limits = ST_LEVELS, labels = ST_LABELS,
                      drop = FALSE, name = "Location",
                      guide = guide_legend(order = 1, ncol = 1)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = gdat_o, aes(x = strip_x[["link"]], y = ypos, fill = class),
            width = 0.9, height = 0.86, colour = "grey60") +
  scale_fill_manual(values = LINK_COLS, name = "Linkage to AMR", drop = TRUE,
                    labels = c("Same contig (observed)"          = "Same contig",
                               "Same cluster (reconstructed)"    = "Same cluster",
                               "Different plasmid (co-resident)" = "Different plasmid",
                               "AMR not on plasmid"              = "AMR not on plasmid"),
                    guide = guide_legend(order = 2, ncol = 1)) +
  geom_point(data = gdat_o, aes(x = strip_x[["mob"]], y = ypos, shape = mobility),
             size = 5, fill = "grey30", colour = "black") +
  scale_shape_manual(values = c(conjugative = 21, mobilizable = 24, "non-mobilizable" = 22),
                     name = "Mobility", drop = FALSE,
                     guide = guide_legend(order = 3, ncol = 1, override.aes = list(size = 4))) +
  geom_text(data = gdat_o, aes(x = strip_x[["size"]], y = ypos,
                               label = paste0(round(size_bp / 1000), " kb")),
            hjust = 0, size = 4.9, fontface = "bold", family = "sans", colour = "black") +
  geom_text(data = gdat_o, aes(x = x_rep, y = ypos, label = reps),
            hjust = 0, size = 4.7, fontface = "bold", family = "sans", colour = "black") +
  geom_text(data = hdr, aes(x = x, y = hdr_y, label = lab, hjust = hj),
            fontface = "bold", family = "sans", size = 4.6, colour = "black") +
  scale_x_continuous(breaks = all_cols$x, labels = all_cols$lab,
                     limits = xlim_o, expand = c(0, 0)) +
  scale_y_continuous(breaks = gdat_o$ypos, labels = gdat_o$lab,
                     limits = c(0.4, hdr_y + 0.6), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_mge(base_size = 13) +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                   size = 14, face = "bold"),
        legend.position = "bottom", legend.box = "horizontal",
        legend.box.just = "top", legend.justification = "left",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text  = element_text(size = 13, face = "bold"),
        legend.key.size = unit(1.1, "lines"),
        legend.spacing.x = unit(1.5, "lines"))

p_onco <- (p_top / p_onco_main) + plot_layout(heights = c(1, 6)) &
  theme(plot.margin = margin(5, 5, 5, 60))
save_fig(p_onco, "Fig6b_oncoplot_iuc_plasmid_genomes", w = 17, h = 7.5)

tiles %>%
  left_join(gdat_o %>% select(ypos, assembly, st, replicons = reps), by = "ypos") %>%
  left_join(all_cols %>% select(x, column = lab), by = "x") %>%
  arrange(ypos, x) %>% transmute(assembly, st, replicons, column, location = state) %>%
  write_csv(file.path(OUT_DIR, "Table_oncoplot_iuc_plasmid_genomes.csv"))

# ---- Combined multi-panel figure: a) all genomes, b) oncoplot of the 11 plasmid-assigned ----
fig6_iuc <- (p6a / wrap_elements(full = p_onco)) +
  plot_layout(heights = c(1.2, 3)) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 20),
        plot.margin = margin(5, 10, 5, 30))

ggsave(file.path(OUT_DIR, "Figure6_iuc_plasmid_linkage.png"), fig6_iuc,
       width = 17, height = 17, dpi = 300, bg = "white")
ggsave(file.path(OUT_DIR, "Figure6_iuc_plasmid_linkage.pdf"), fig6_iuc,
       width = 17, height = 17, bg = "white")
