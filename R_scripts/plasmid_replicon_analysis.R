# =============================================================================
# PLASMID + PRIORITY-GENE AMR ANALYSIS  (clean, plasmid-only build)
# Tools: MOB-suite (mob_typer + contig report), AMRFinderPlus, Kleborate meta
# Style: ggprism (GraphPad Prism look)
#
#   PRIORITY resistance genes (carbapenemases, ESBLs, colistin/mcr).
#
# Requires a metadata TSV with columns (case-insensitive):
#   assembly     — matches sample IDs across MOB-suite / AMRFinder inputs
#   pathotype    — Convergent / MDR / hvKp / Unassigned
#   ST           — sequence type, e.g. ST11, ST147
#   clonal_group — clonal group label, e.g. CG258 ("Other" if none)
#   ..._acquired — Kleborate acquired-AMR columns (for the reconciliation fig)
#
# FIGURES / OUTPUTS PRODUCED
#   Fig 4  — Plasmid biology by pathotype (load / mobility / diversity) + tables
#   Fig 9  — ST x replicon enrichment (Fisher's exact, BH-FDR)
#            + full table AND a formatted SIGNIFICANT-hits table
#              (prevalence %, OR [Inf preserved], P, P_adj, pathotype, CG)
#   Fig 10 — Plasmid replicon co-occurrence network (ST>=MIN_ST_N; toggle below)
#   Sec 11 — Replicon structural validation (same-contig fusion vs co-residence)
#   AMR element composition — how many hits/genes are AMR / POINT / STRESS / VIR
#   Fig 11 — PRIORITY gene x replicon  (size = prevalence, colour = mobility)
#   Priority co-occurrence network — priority genes + their first-degree
#            plasmid-mates (replaces the old faceted-bar "spotlight" figure)
#   Fig 12 — AMRFinder vs Kleborate genome-level reconciliation (QC)
#   STRESS section — metal/biocide cargo by replicon + AMR+metal co-residence
#            (co-selection evidence; parallel to the AMR cargo section)
#
# Pairwise significance brackets use geom_pwc() with BH-FDR correction across
# the pairwise comparisons WITHIN each panel.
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

# igraph/ggraph — if missing: install.packages(c("igraph","ggraph","ggrepel"))
library(igraph)     # bipartite_projection(); network building
library(ggraph)     # network plotting on ggplot2 grammar

# ── Paths — UPDATE THESE ──────────────────────────────────────────────────────
MOBTYPER_FILE      <- "all_mobtyper_results.txt"
METADATA_FILE      <- "Results/Kleborate_analysis/Merged_kleborate_metadata.tsv"
CONTIG_REPORT_FILE <- "all_contig_report.txt"
AMRFINDER_FILE     <- "all_amrfinder_results.tsv"
OUT_DIR            <- "Results/Plasmid_priority_outputs"

# ── Analysis parameters ───────────────────────────────────────────────────────
MIN_ST_N        <- 10      # min isolates per ST for enrichment / network
REPLICON_MIN_N  <- 5       # min total carriers for a replicon to be tested
OR_CAP          <- 250     # OR colour-scale cap (Inf kept in table, capped in plot)
NETWORK_ALL_STS <- FALSE   # FALSE = ST>=MIN_ST_N network (clean, matches Fig 9)
# TRUE  = full-population network (denser; less comparable)
COOCC_EDGE_MIN  <- 2       # min plasmids on which two genes must co-ride to draw an edge (matrix / diagnostic)
CARGO_SCOPE     <- "amr"   # "amr" = acquired AMR only (primary). STRESS handled separately below.

# ── Priority co-occurrence FILTERING (Figures A & B) ─────────────────────────
# The raw priority+neighbour graph is a hairball (every gene co-occurs with
# every promiscuous backbone gene). These two knobs prune it to the strong,
# interpretable core. Tune from the edge-weight distribution printed at run time.
PRIORITY_EDGE_MIN   <- 5   # Fig A: draw an edge only if two genes share >=this many plasmids
PARTNER_TOP_K       <- 4   # Fig A: keep at most this many strongest partners PER priority gene
MATRIX_TOP_PARTNERS <- 25  # Fig B: number of partner-gene columns to show (by total co-occurrence)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Shared style ──────────────────────────────────────────────────────────────
PATHOTYPE_COLS  <- c(Convergent = "#7B2D8B", MDR = "#C0392B",
                     hvKp = "#2471A3", Unassigned = "#7F8C8D")
PATHOTYPE_ORDER <- c("Convergent", "MDR", "hvKp", "Unassigned")
P_ADJUST_METHOD <- "BH"

PWC_STYLE <- list(
  method = "wilcox.test", p.adjust.method = P_ADJUST_METHOD,
  label = "{p.adj.format}{p.adj.signif}", tip.length = 0.01,
  step.increase = 0.08, size = 0.5, label.size = 3.8,
  fontface = "bold", color = "black"
)
PWC_STYLE_SMALL <- modifyList(PWC_STYLE, list(size = 0.65, label.size = 3.6,
                                              fontface = "bold", color = "grey25"))

# Mobility colours (used across all AMR / stress cargo figures)
MOB_LEVELS <- c("conjugative", "mobilizable", "non-mobilizable", "unknown")
MOB_COLS   <- c(conjugative = "#C0392B", mobilizable = "#E67E22",
                "non-mobilizable" = "#2471A3", unknown = "#95A5A6")

# Priority-class colours (for the co-occurrence network)
PRIORITY_COLS <- c(Carbapenemase = "#C0392B", ESBL = "#E67E22",
                   Colistin = "#8E44AD", Partner = "#B0B7BC")

theme_mge <- function(base_size = 12) {
  theme_prism(base_size = base_size, palette = "black_and_white") +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 2, hjust = 0),
      axis.title       = element_text(face = "bold", size = base_size),
      axis.text        = element_text(size = base_size - 1),
      legend.title     = element_text(face = "bold", size = base_size - 1),
      legend.text      = element_text(size = base_size - 2),
      strip.text       = element_text(face = "bold", size = base_size - 1),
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

# =============================================================================
# PRIORITY-GENE DEFINITION  (single source of truth used everywhere)
# TEM deliberately EXCLUDED. SHV restricted to known ESBL variants only, so
# intrinsic chromosomal SHV is never captured. OXA restricted to OXA-48-like
# carbapenemases (bare OXA-1/-9/-10 are narrow-spectrum and NOT included).
# Extend the regexes below if your collection carries GES / other alleles.
# Input `x` is the bla-STRIPPED gene label (e.g. "OXA-181", "CTX-M-15").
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
  semi_join(meta, by = "assembly")

message("  MOB-typer: ", nrow(mob_typer), " plasmid records")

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
write_csv(rep_type_freq, file.path(OUT_DIR, "Manuscript_replicon_type_freq.csv"))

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
  write_csv(relax_breakdown, file.path(OUT_DIR, "Manuscript_relaxase_breakdown.csv"))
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
  write_csv(size_by_mob, file.path(OUT_DIR, "Manuscript_plasmid_size_by_mobility.csv"))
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
write_csv(mob_overall, file.path(OUT_DIR, "Manuscript_mobility_overall.csv"))
for (i in seq_len(nrow(mob_overall)))
  add_line("Mobility \u2014 ", mob_overall$predicted_mobility[i], ": ",
           mob_overall$n_plasmids[i], " (", mob_overall$pct[i], "%)")

# ── 6. CONJUGATION MACHINERY: MPF (T4SS) and oriT ────────────────────────────
if (mt_has("mpf_type")) {
  n_mpf <- mob_typer %>% filter(!is.na(mpf_type), mpf_type != "-") %>% nrow()
  add_line("Plasmids with a mating-pair-formation (MPF/T4SS) system: ",
           n_mpf, "/", n_plasmids, " (", round(100 * n_mpf / n_plasmids, 1), "%)")
  mob_typer %>% filter(!is.na(mpf_type), mpf_type != "-") %>%
    count(mpf_type, name = "n_plasmids") %>% arrange(desc(n_plasmids)) %>%
    write_csv(file.path(OUT_DIR, "Manuscript_mpf_breakdown.csv"))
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
write_csv(panel_medians, file.path(OUT_DIR, "Manuscript_pathotype_panel_medians.csv"))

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
mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  mutate(predicted_mobility = ifelse(is.na(predicted_mobility) | predicted_mobility == "",
                                     "unknown", predicted_mobility)) %>%
  count(pathotype, predicted_mobility, name = "n") %>%
  group_by(pathotype) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup() %>%
  write_csv(file.path(OUT_DIR, "Manuscript_mobility_by_pathotype.csv"))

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
  write_csv(prio_counts, file.path(OUT_DIR, "Manuscript_priority_gene_carriage.csv"))
  for (i in seq_len(nrow(prio_counts)))
    add_line(prio_counts$priority_class[i], "-positive isolates: ",
             prio_counts$n_iso_pos[i], " (", prio_counts$pct[i], "%)")
}

# ── WRITE THE PASTE-READY TEXT FILE ──────────────────────────────────────────
writeLines(stat_lines, file.path(OUT_DIR, "Manuscript_descriptive_stats.txt"))
message("  Saved: Manuscript_descriptive_stats.txt + component CSVs")

# =============================================================================
# FIGURE PLASMID BIOLOGY BY PATHOTYPE
# =============================================================================
message("\n=== Figure : Plasmid biology by pathotype ===")

# ── 4a: Plasmid load per isolate ──────────────────────────────────────────────
plasmid_load <- mob_typer %>%
  count(assembly, name = "n_plasmids") %>%
  right_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  mutate(n_plasmids = replace_na(n_plasmids, 0))

p_load <- ggplot(plasmid_load, aes(pathotype, n_plasmids, fill = pathotype)) +
  geom_violin(alpha = 0.7, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  geom_sina(aes(colour = pathotype), size = 0.4, alpha = 0.3, maxwidth = 0.6) +
  do.call(geom_pwc, PWC_STYLE) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_colour_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  labs(
       #title = "Plasmid replicon load by pathotype", 
       x = NULL,
       y = "Plasmids per isolate (n)") +
  theme_mge()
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

p_mobclass <- ggplot(mob_class, aes(pathotype, pct, fill = mobility)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7,
           colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct > 5, paste0(round(pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 5,
            colour = "black", fontface = "bold") +
  scale_fill_manual(values = MOB_COLS_CLASS, name = "Mobility class") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(
       #title = "Plasmid mobility class by pathotype", 
       x = NULL,
       y = "Percentage of plasmids (%)") +
  theme_mge() +
  theme(legend.position = "right", legend.justification = "top",
        legend.text = element_text(size = 12), legend.title = element_text(size = 13),
        axis.text = element_text(size = 12, color = "black"))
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
       #title = "Replicon diversity by pathotype", 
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
PATHOTYPE_LEVELS <- c("Convergent", "MDR", "hvKp", "Unassigned")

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
  transmute(ST = st, clonal_group, pathotype, replicon = rep_type,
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
    scale_colour_gradientn(colours = c("#FDE725", "#5DC863", "#21908C", "#3B528B", "#440154"),
                           name = paste0("Odds Ratio\n(capped at ", OR_CAP, ")"),
                           limits = c(0, OR_CAP)) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(expand = expansion(add = 0.6)) +
    labs(x = "Inc / replicon type", y = NULL) +
    theme_mge() +
    theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 13),
          axis.text.y = element_text(size = 12), legend.position = "right",
          plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 0))
  
  p_fig9 <- (p_brace | p_enrichment) +
    plot_layout(widths = unit(c(panel_in, 1), c("in", "null"))) +
    plot_annotation(
      # title = "ST\u2013replicon enrichment",
      # subtitle = paste0("Fisher's exact (one-tailed), BH-FDR < 0.05 | STs \u2265",
      #                   MIN_ST_N, " isolates | replicons \u2265", REPLICON_MIN_N,
      #                   " carriers | grouped by pathotype"),
      # theme = theme(plot.title = element_text(face = "bold", size = 14),
      #               plot.subtitle = element_text(size = 12, colour = "grey30"))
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
  scale_colour_viridis_c(option = "plasma", name = "Degree\n(connections)") +
  geom_node_text(aes(label = ifelse(show_label, name, "")), repel = TRUE,
                 size = 3.2, fontface = "bold", max.overlaps = 20) +
  labs(
    # title = "Plasmid replicon co-occurrence network",
    #    subtitle = paste0("Edges = shared sequence types",
    #                      if (NETWORK_ALL_STS) " (all STs)" else paste0(" (ST \u2265", MIN_ST_N, " isolates)"),
    #                      " | Node size/colour = degree")
       ) +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, colour = "grey30"),
        legend.position = "right")
save_fig(p_network, "Fig10_replicon_network", w = 8, h = 7)

# =============================================================================
# FIGURE C — REPLICON NETWORK, RESTYLED (Image-2 aesthetic)
#   Same co-occurrence graph as Fig 10, but:
#     node COLOUR  = replicon family (F-like / Col-like / X-like / ...)
#     node SHAPE   = dominant predicted mobility (circle/square/diamond)
#     node SIZE    = degree
#   NOTE: the reference figure's +/-  phi / R edge classes are a co-occurrence
#   SIGN analysis (positive/negative, raw/phylogenetic) that this pipeline does
#   NOT compute; edges here remain simple shared-ST weights.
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
FAMILY_COLS <- c("F-like"              = "#C2185B",
                 "Col-like"            = "#6A4C93",
                 "X-like"              = "#F2A900",
                 "HI/A-C-like"         = "#E64A19",
                 "B/O/K/Z & Inc-other" = "#5B8DEF",
                 "Untyped/other"       = "#9E9E9E")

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
# p_figC <- ggraph(replicon_net, layout = "fr") +
#   geom_edge_link(aes(width = weight, colour = weight), alpha = 0.55) +
#   scale_edge_width(range = c(0.2, 2.4), name = "Shared STs") +
#   scale_edge_colour_viridis(option = "mako", direction = -1, name = "Shared STs",
#                             guide = "none") +   # colour reinforces width; one legend is enough
#   geom_node_point(aes(size = degree, fill = family, shape = dom_mobility),
#                   colour = "grey20", stroke = 0.5) +
#   scale_shape_manual(values = MOBILITY_SHAPES, name = "Predicted mobility",
#                      drop = FALSE) +
#   scale_fill_manual(values = FAMILY_COLS, name = "Replicon family", drop = FALSE) +
#   scale_size_continuous(range = c(3, 14), name = "Degree", guide = "none") +
#   geom_node_text(aes(label = ifelse(show_label, name, "")), repel = TRUE,
#                  size = 3.1, fontface = "bold", max.overlaps = 20, seed = 42) +
#   guides(fill  = guide_legend(override.aes = list(shape = 21, size = 5)),
#          shape = guide_legend(override.aes = list(size = 5, fill = "black"))) +
#   labs(title = "Plasmid replicon co-occurrence network",
#        subtitle = paste0("Node colour = replicon family | shape = dominant mobility | size = degree",
#                          if (NETWORK_ALL_STS) " | all STs" else paste0(" | ST \u2265", MIN_ST_N))) +
#   theme_void(base_size = 12) +
#   theme(plot.title = element_text(face = "bold", size = 12),
#         plot.subtitle = element_text(size = 10, colour = "grey30"),
#         legend.position = "right",
#         legend.box.margin = margin(l = 6),
#         plot.margin = margin(t = 6, r = 14, b = 6, l = 6))
# save_fig(p_figC, "FigC_replicon_network_family_mobility", w = 11.5, h = 7.5)
# message("  Saved Figure C (family + mobility restyle)")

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
                 size = 4.1, fontface = "bold", max.overlaps = 20, seed = 42) +
  guides(fill  = guide_legend(override.aes = list(shape = 21, size = 5)),
         shape = guide_legend(override.aes = list(size = 5, fill = "black"))) +
  labs(
    # title = "Plasmid replicon co-occurrence network",
    # subtitle = paste0("Node colour = replicon family | shape = dominant mobility | size = degree",
    #                      if (NETWORK_ALL_STS) " | all STs" else paste0(" | ST \u2265", MIN_ST_N))
    ) +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, colour = "grey30"),
        legend.position = "right",
        legend.box.margin = margin(l = 6),
        plot.margin = margin(t = 6, r = 14, b = 6, l = 6))
save_fig(p_figC, "FigC_replicon_network_family_mobility", w = 11.5, h = 7.5)
message("  Saved Figure C (family + mobility restyle)")

# =============================================================================
# SECTION 11 — STRUCTURAL VALIDATION OF HUB REPLICON CO-OCCURRENCE
#   (same-contig fusion vs. different-contig co-residence)
#   This is a REPLICON-pair colocalization analysis (plasmid-only).
# =============================================================================
message("\n=== Section 11: structural validation of replicon co-occurrence ===")
N_PAIRS_TO_VALIDATE <- 20

if (!file.exists(CONTIG_REPORT_FILE)) {
  message("  CONTIG_REPORT_FILE not found -- skipping structural validation.")
} else {
  contig_report <- read_tsv(CONTIG_REPORT_FILE, show_col_types = FALSE) %>%
    rename(assembly = sample) %>% semi_join(meta, by = "assembly")
  
  contig_rep_long <- contig_report %>%
    select(assembly, contig_id, rep_type = `rep_type(s)`) %>%
    filter(!is.na(rep_type), rep_type != "-") %>%
    separate_rows(rep_type, sep = ",") %>% mutate(rep_type = str_trim(rep_type))
  
  top_edge_pairs <- igraph::as_data_frame(replicon_net, what = "edges") %>%
    arrange(desc(weight)) %>% slice_head(n = N_PAIRS_TO_VALIDATE) %>%
    rename(replicon_A = from, replicon_B = to, shared_STs = weight)
  
  validate_pair <- function(replicon_A, replicon_B) {
    carriers_A <- rep_type_all %>% filter(rep_type == replicon_A) %>% pull(assembly) %>% unique()
    carriers_B <- rep_type_all %>% filter(rep_type == replicon_B) %>% pull(assembly) %>% unique()
    both_present <- intersect(carriers_A, carriers_B)
    if (length(both_present) == 0)
      return(tibble(n_isolates_both_present = 0L, n_fusion = 0L, n_coresident = 0L, pct_fusion = NA_real_))
    per_genome <- contig_rep_long %>%
      filter(assembly %in% both_present, rep_type %in% c(replicon_A, replicon_B)) %>%
      group_by(assembly, contig_id) %>%
      summarise(has_A = replicon_A %in% rep_type, has_B = replicon_B %in% rep_type, .groups = "drop") %>%
      group_by(assembly) %>% summarise(fused = any(has_A & has_B), .groups = "drop")
    tibble(n_isolates_both_present = length(both_present),
           n_fusion = sum(per_genome$fused, na.rm = TRUE),
           n_coresident = sum(!per_genome$fused, na.rm = TRUE),
           pct_fusion = round(100 * mean(per_genome$fused, na.rm = TRUE), 1))
  }
  
  structural_validation <- top_edge_pairs %>% rowwise() %>%
    mutate(validate_pair(replicon_A, replicon_B)) %>% ungroup()
  write_csv(structural_validation, file.path(OUT_DIR, "Hub_replicon_structural_validation.csv"))
  overall_pct_fusion <- round(100 * sum(structural_validation$n_fusion, na.rm = TRUE) /
                                sum(structural_validation$n_fusion + structural_validation$n_coresident, na.rm = TRUE), 1)
  message("  Overall: ", overall_pct_fusion, "% same-contig fusion; ",
          100 - overall_pct_fusion, "% independent co-residence")
}

# =============================================================================
# LOAD AMRFinder + build the located / plasmid AMR objects
# =============================================================================
message("\n=== Loading AMRFinder ===")

amr <- read_tsv(AMRFINDER_FILE, show_col_types = FALSE) %>%
  rename(assembly = Name, contig_full = `Contig id`, gene = `Element symbol`,
         gene_name = `Element name`, elem_type = Type, elem_subtype = Subtype,
         drug_class = Class, subclass = Subclass) %>%
  mutate(contig = str_extract(contig_full, "^\\S+")) %>%
  semi_join(meta, by = "assembly") %>%
  mutate(gene_lab = str_remove(gene, "^bla"),
         priority_class = classify_priority(gene_lab))

message("  AMRFinder: ", nrow(amr), " rows across ", n_distinct(amr$assembly), " assemblies")

# =============================================================================
# AMR ELEMENT COMPOSITION  — how many hits / distinct genes are AMR / STRESS / VIR
# (for the manuscript "of X determinants, Y were acquired AMR, Z metal/stress")
# =============================================================================
message("\n=== AMR element composition ===")

element_composition <- amr %>%
  mutate(category = case_when(
    elem_subtype == "POINT"      ~ "AMR (point mutation)",
    elem_type == "AMR"           ~ "AMR (acquired)",
    elem_type == "STRESS"        ~ "STRESS (metal/biocide)",
    elem_type == "VIRULENCE"     ~ "VIRULENCE",
    TRUE                         ~ as.character(elem_type))) %>%
  group_by(category) %>%
  summarise(n_hits = n(), n_distinct_genes = n_distinct(gene), .groups = "drop") %>%
  arrange(desc(n_hits))
write_csv(element_composition, file.path(OUT_DIR, "AMR_element_composition.csv"))

# STRESS detail by subclass (mercury / arsenic / quaternary-ammonium etc.)
stress_subclass <- amr %>% filter(elem_type == "STRESS") %>%
  group_by(subclass) %>%
  summarise(n_hits = n(), n_distinct_genes = n_distinct(gene),
            n_isolates = n_distinct(assembly), .groups = "drop") %>%
  arrange(desc(n_isolates))
write_csv(stress_subclass, file.path(OUT_DIR, "STRESS_subclass_breakdown.csv"))

p_composition <- element_composition %>%
  mutate(category = fct_reorder(category, n_hits)) %>%
  ggplot(aes(n_hits, category)) +
  geom_col(fill = "#2471A3", width = 0.7) +
  geom_text(aes(label = paste0(n_hits, " (", n_distinct_genes, " genes)")),
            hjust = -0.05, size = 3.4) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(
    # title = "AMRFinderPlus element composition",
    #    subtitle = "Point mutations are excluded from all plasmid-cargo analyses below",
       x = "Number of hits", y = NULL) +
  theme_mge()
save_fig(p_composition, "AMR_element_composition", w = 8, h = 4)
message("  Saved: element composition table + figure")

# ── Cargo scope filter (POINT always dropped) ─────────────────────────────────
amr_cargo <- amr %>% filter(elem_subtype != "POINT") %>%
  { if (CARGO_SCOPE == "amr") filter(., elem_type == "AMR")
    else filter(., elem_type %in% c("AMR", "STRESS")) }

# ── contig map -> molecule / cluster / replicon ───────────────────────────────
contig_map <- read_tsv(CONTIG_REPORT_FILE, show_col_types = FALSE) %>%
  rename(assembly = sample) %>% semi_join(meta, by = "assembly") %>%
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

amr_plasmid <- amr_located %>%
  filter(location == "plasmid") %>%
  mutate(primary_cluster_id = as.character(primary_cluster_id)) %>%
  left_join(cluster_mobility, by = c("assembly", "primary_cluster_id")) %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type),
         mobility = ifelse(is.na(mobility) | mobility == "", "unknown", mobility),
         mobility = factor(mobility, levels = MOB_LEVELS)) %>%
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
#   MERGED view (old V1 mobility + old Fig11 prevalence), priority genes only,
#   rows grouped by priority class.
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
    scale_x_discrete(position = "top") +
    labs(
      # title = "Priority resistance gene cargo by plasmid replicon",
      # subtitle = "Carbapenemases, ESBLs and colistin (mcr) | size = prevalence, colour = mobility",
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
# PRIORITY GENE CO-OCCURRENCE  (GENE-pair colocalization on shared contigs)
#   Shared edge object feeds BOTH:
#     Figure A — heavily filtered priority-only network (strong companions)
#     Figure B — priority x partner-gene co-occurrence MATRIX (bubble)
# =============================================================================
message("\n=== Priority gene co-occurrence (Figures A & B) ===")

mol_genes <- amr_plasmid %>% distinct(assembly, contig, gene_lab)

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
  
  # explicit report of which priority CLASSES actually made it onto plasmids +
  # into co-occurrences -- explains any missing class (e.g. Colistin/mcr) in
  # Figures A & B rather than leaving it a silent gap.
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
        rename(gene_A = from, gene_B = to, n_plasmids_shared = weight) %>%
        arrange(desc(n_plasmids_shared)) %>%
        write_csv(file.path(OUT_DIR, "FigA_priority_network_edges.csv"))
      
      set.seed(42)
      p_figA <- ggraph(gA, layout = "fr") +
        geom_edge_link(aes(width = weight), colour = "grey10", alpha = 0.85) +
        scale_edge_width(range = c(0.6, 4), name = "Plasmids\nshared") +
        geom_node_point(aes(size = n_plasmids, colour = node_class), alpha = 0.95) +
        scale_size_continuous(range = c(4, 16), name = "Plasmids\ncarrying gene") +
        scale_colour_manual(values = PRIORITY_COLS, name = "Gene class", drop = FALSE) +
        geom_node_text(aes(label = name), repel = TRUE, size = 4.2,
                       fontface = "bold", max.overlaps = 40, seed = 42) +
        labs(
          # title = "Priority resistance genes and their strongest plasmid co-residents",
          # subtitle = paste0("Edge \u2265 ", PRIORITY_EDGE_MIN,
          #                      " shared plasmids | top ", PARTNER_TOP_K,
          #                      " partners per priority gene")
          ) +
        theme_void(base_size = 12) +
        theme(plot.title = element_text(face = "bold", size = 13),
              plot.subtitle = element_text(size = 10, colour = "grey30"),
              legend.position = "right")
      
      save_fig(p_figA, "FigA_priority_cooccurrence_network",
               w = 11, h = 9)
      message("  Saved Figure A: ", vcount(gA), " nodes (",
              sum(V(gA)$is_priority), " priority + ",
              sum(!V(gA)$is_priority), " partners), ", ecount(gA), " edges")
    }
    #   p_figA <- ggraph(gA, layout = "fr") +
    #     geom_edge_link(aes(width = weight, colour = weight), alpha = 0.85) +
    #     scale_edge_width(range = c(0.6, 4), name = "Plasmids\nshared") +
    #     scale_edge_colour_viridis(option = "rocket", direction = -1, end = 0.85,
    #                               name = "Plasmids\nshared", guide = "none") +
    #     geom_node_point(aes(size = n_plasmids, colour = node_class), alpha = 0.95) +
    #     scale_size_continuous(range = c(4, 16), name = "Plasmids\ncarrying gene") +
    #     scale_colour_manual(values = PRIORITY_COLS, name = "Gene class", drop = FALSE) +
    #     geom_node_text(aes(label = name), repel = TRUE, size = 3.6,
    #                    fontface = "bold", max.overlaps = 40, seed = 42) +
    #     labs(title = "Priority resistance genes and their strongest plasmid co-residents",
    #          subtitle = paste0("Edge \u2265 ", PRIORITY_EDGE_MIN,
    #                            " shared plasmids | top ", PARTNER_TOP_K,
    #                            " partners per priority gene")) +
    #     theme_void(base_size = 12) +
    #     theme(plot.title = element_text(face = "bold", size = 13),
    #           plot.subtitle = element_text(size = 10, colour = "grey30"),
    #           legend.position = "right")
    #   
    #   save_fig(p_figA, "FigA_priority_cooccurrence_network",
    #            w = 11, h = 9)
    #   message("  Saved Figure A: ", vcount(gA), " nodes (",
    #           sum(V(gA)$is_priority), " priority + ",
    #           sum(!V(gA)$is_priority), " partners), ", ecount(gA), " edges")
    # }
    # 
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
                          n_plasmids_shared = weight),
              file.path(OUT_DIR, "FigB_priority_partner_matrix.csv"))
    
    p_figB <- ggplot(matrix_df,
                     aes(priority_gene, partner, size = weight, colour = weight)) +
      geom_point(alpha = 0.9) +
      facet_grid(. ~ priority_class, scales = "free_x", space = "free_x") +
      scale_size_continuous(name = "Plasmids\nshared", range = c(1.5, 11)) +
      scale_colour_viridis_c(option = "plasma", name = "Plasmids\nshared") +
      labs(
        # title = "Priority gene \u00d7 partner-gene co-occurrence on plasmids",
        #    subtitle = "Cell = # plasmids the pair shares a contig on | rows grouped by priority class",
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

# # -----------------------------------------------------------------------
# # Figure A audit: which priority genes made it INTO the network vs were
# # dropped, and WHY. Writes FigA_dropped_priority_genes.csv so the
# # "sparse carbapenemases are present but not strongly co-mobilised"
# # sentence can be written with exact numbers.
# # -----------------------------------------------------------------------
# genes_in_network <- V(gA)$name[V(gA)$name %in% priority_genes]
# 
# # strongest single co-occurrence each priority gene has with ANY partner
# max_cooccur <- edges_sym %>%
#   filter(g1 %in% priority_genes) %>%
#   group_by(g1) %>%
#   summarise(max_shared = max(weight),
#             n_partners_ge_thresh = sum(weight >= PRIORITY_EDGE_MIN),
#             .groups = "drop") %>%
#   rename(gene = g1)
# 
# priority_audit <- tibble(gene = priority_genes) %>%
#   mutate(priority_class = classify_priority(gene)) %>%
#   left_join(node_freq %>% rename(gene = gene_lab, n_plasmids), by = "gene") %>%
#   left_join(max_cooccur, by = "gene") %>%
#   mutate(
#     max_shared           = replace_na(max_shared, 0L),
#     n_partners_ge_thresh = replace_na(n_partners_ge_thresh, 0L),
#     in_network           = gene %in% genes_in_network,
#     drop_reason = case_when(
#       in_network                          ~ "kept",
#       max_shared == 0                     ~ "no plasmid co-occurrence with any partner",
#       n_partners_ge_thresh == 0           ~ paste0("strongest co-occurrence (", max_shared,
#                                                    ") below PRIORITY_EDGE_MIN=", PRIORITY_EDGE_MIN),
#       TRUE                                ~ "edge(s) exist but node not connected after top-K pruning"
#     )
#   ) %>%
#   arrange(priority_class, desc(in_network), desc(max_shared))
# 
# write_csv(priority_audit, file.path(OUT_DIR, "FigA_dropped_priority_genes.csv"))

# dropped <- priority_audit %>% filter(!in_network)
# message("  Figure A audit: ", sum(priority_audit$in_network), "/",
#         nrow(priority_audit), " priority genes shown; ",
#         nrow(dropped), " dropped.")
# if (nrow(dropped) > 0) {
#   message("    Dropped priority genes (present in data, absent from network):")
#   dropped %>% rowwise() %>%
#     mutate(.msg = paste0("      ", gene, " (", priority_class,
#                          ", on ", n_plasmids, " plasmids) -- ", drop_reason)) %>%
#     pull(.msg) %>% walk(message)
# }
# message("  Saved: FigA_dropped_priority_genes.csv")
# =============================================================================
# FIGURE 12 — AMRFinder vs Kleborate reconciliation (genome-level, QC)
# =============================================================================
message("\n=== Figure 12: AMRFinder vs Kleborate reconciliation ===")

amr_norm <- amr %>% distinct(assembly, gene_lab) %>% rename(gene_norm = gene_lab)

kleborate_amr_cols <- names(meta)[str_detect(names(meta), "_acquired$")]
message("  Kleborate acquired-AMR columns: ",
        if (length(kleborate_amr_cols)) paste(kleborate_amr_cols, collapse = ", ") else "NONE")

if (length(kleborate_amr_cols) > 0) {
  kleb_genome <- meta %>%
    select(assembly, all_of(kleborate_amr_cols)) %>%
    mutate(across(all_of(kleborate_amr_cols), as.character)) %>%
    pivot_longer(-assembly, values_to = "gene_raw", names_to = "kleb_col") %>%
    filter(!is.na(gene_raw), !gene_raw %in% c("-", "", "0")) %>%
    separate_rows(gene_raw, sep = ";|,") %>%
    mutate(gene_kleb = str_trim(gene_raw),
           gene_kleb = str_remove_all(gene_kleb, "[*^?]"),
           gene_norm = str_remove(gene_kleb, "^bla")) %>%
    filter(gene_kleb != "") %>% distinct(assembly, gene_norm)
  
  amr_prev  <- amr_norm  %>% count(gene_norm, name = "n_amrfinder")
  kleb_prev <- kleb_genome %>% count(gene_norm, name = "n_kleborate")
  
  prev_compare <- full_join(amr_prev, kleb_prev, by = "gene_norm") %>%
    mutate(across(c(n_amrfinder, n_kleborate), ~replace_na(., 0L)),
           diff = n_amrfinder - n_kleborate,
           priority_class = classify_priority(gene_norm)) %>%
    arrange(desc(pmax(n_amrfinder, n_kleborate)))
  write_csv(prev_compare, file.path(OUT_DIR, "AMRfinder_vs_Kleborate_prevalence.csv"))
  
  # gene prevalence vs plasmid/chromosome localisation
  loc_by_gene <- amr_located %>%
    count(gene_lab, location) %>%
    pivot_wider(names_from = location, values_from = n, values_fill = 0) %>%
    rename(gene_norm = gene_lab)
  gene_context <- kleb_prev %>% left_join(loc_by_gene, by = "gene_norm") %>%
    arrange(desc(n_kleborate))
  write_csv(gene_context, file.path(OUT_DIR, "Gene_prevalence_vs_location.csv"))
  
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p_reconcile <- prev_compare %>%
      filter(n_amrfinder > 0 | n_kleborate > 0) %>%
      ggplot(aes(n_kleborate, n_amrfinder)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
      geom_point(aes(colour = priority_class), alpha = 0.7, size = 2) +
      scale_colour_manual(values = PRIORITY_COLS, name = "Priority class",
                          na.value = "#4C72B0") +
      ggrepel::geom_text_repel(
        data = ~ dplyr::filter(.x, abs(diff) > 5 | !is.na(priority_class)),
        aes(label = gene_norm), size = 3, max.overlaps = 25) +
      labs(
           # title = "Genome-level AMR gene prevalence: AMRFinder vs Kleborate",
           # subtitle = "On the dashed line = agreement; off-line = tool/naming difference",
           x = "Kleborate (n isolates)", y = "AMRFinder (n isolates)") +
      theme_mge()
    save_fig(p_reconcile, "Fig12_AMRfinder_vs_Kleborate", w = 8, h = 7)
  } else {
    message("  ggrepel not installed -- skipping Fig 12 plot (table still written).")
  }
} else {
  message("  No Kleborate _acquired columns found -- skipping reconciliation.")
}

# =============================================================================
# STRESS SECTION — metal / biocide cargo by replicon + co-selection evidence
#   Parallel to the AMR cargo section. Frames STRESS genes as co-selection
#   drivers: which replicons carry metal/biocide resistance, with what
#   mobility, and how often a metal operon RIDES WITH a priority AMR gene.
# =============================================================================
message("\n=== STRESS section: metal/biocide cargo + co-selection ===")

stress_plasmid <- amr %>%
  filter(elem_type == "STRESS", elem_subtype != "POINT") %>%
  mutate(contig = str_extract(contig_full, "^\\S+")) %>%
  left_join(contig_map, by = c("assembly", "contig")) %>%
  filter(!is.na(molecule_type), molecule_type != "chromosome") %>%
  mutate(primary_cluster_id = as.character(primary_cluster_id)) %>%
  left_join(cluster_mobility, by = c("assembly", "primary_cluster_id")) %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type),
         mobility = ifelse(is.na(mobility) | mobility == "", "unknown", mobility),
         mobility = factor(mobility, levels = MOB_LEVELS)) %>%
  filter(!is.na(rep_type), rep_type != "-")

if (nrow(stress_plasmid) == 0) {
  message("  No plasmid-borne STRESS genes found -- skipping STRESS figures.")
} else {
  write_csv(stress_plasmid %>%
              select(assembly, gene, gene_name, subclass, contig,
                     primary_cluster_id, rep_type, mobility),
            file.path(OUT_DIR, "STRESS_gene_by_replicon.csv"))
  
  # ── Stress gene x replicon bubble (size = prevalence, colour = mobility) ────
  top_stress_genes <- stress_plasmid %>% distinct(assembly, gene) %>%
    count(gene, sort = TRUE) %>% slice_head(n = 20) %>% pull(gene)
  top_stress_reps  <- stress_plasmid %>% distinct(assembly, rep_type) %>%
    count(rep_type, sort = TRUE) %>% slice_head(n = 15) %>% pull(rep_type)
  
  stress_bubble <- stress_plasmid %>%
    filter(gene %in% top_stress_genes, rep_type %in% top_stress_reps) %>%
    group_by(gene, rep_type) %>%
    summarise(n_iso = n_distinct(assembly),
              mobility = names(sort(table(mobility), decreasing = TRUE))[1],
              .groups = "drop") %>%
    left_join(replicon_carriers, by = "rep_type") %>%
    mutate(pct = 100 * n_iso / n_isolates_with_replicon,
           mobility = factor(mobility, levels = MOB_LEVELS),
           gene = factor(gene, levels = rev(top_stress_genes)),
           rep_type = factor(rep_type, levels = top_stress_reps))
  
  p_stress <- ggplot(stress_bubble, aes(rep_type, gene, size = pct, colour = mobility)) +
    geom_point(alpha = 0.9) +
    scale_size_continuous(name = "Prevalence (%)\nof replicon carriers", range = c(2, 12),
                          breaks = c(10, 25, 50, 75, 100), limits = c(0, 100)) +
    scale_colour_manual(values = MOB_COLS, name = "Dominant\nmobility", drop = FALSE) +
    scale_x_discrete(position = "top") +
    labs(
         # title = "Metal / biocide (STRESS) gene cargo by plasmid replicon",
         # subtitle = "Co-selection reservoir | size = prevalence, colour = mobility",
         x = "Inc / replicon type", y = "Stress-resistance gene") +
    theme_mge() +
    theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 12),
          legend.position = "right")
  save_fig(p_stress, "FigS_stress_gene_by_replicon",
           w = max(10, length(top_stress_reps) * 0.7 + 4),
           h = max(6, length(top_stress_genes) * 0.35 + 2))
  
  # ── Co-selection: priority AMR gene + STRESS gene on the SAME contig ────────
  # (contig-level colocalization = strongest co-selection signal)
  priority_contigs <- amr_plasmid %>% filter(!is.na(priority_class)) %>%
    distinct(assembly, contig, priority_gene = gene_lab, priority_class)
  stress_contigs <- stress_plasmid %>%
    distinct(assembly, contig, stress_gene = gene, stress_subclass = subclass)
  
  coselection <- inner_join(priority_contigs, stress_contigs,
                            by = c("assembly", "contig"), relationship = "many-to-many")
  write_csv(coselection, file.path(OUT_DIR, "Priority_stress_coselection_contigs.csv"))
  
  coselection_summary <- coselection %>%
    group_by(priority_class, priority_gene, stress_subclass) %>%
    summarise(n_isolates = n_distinct(assembly), .groups = "drop") %>%
    arrange(desc(n_isolates))
  write_csv(coselection_summary, file.path(OUT_DIR, "Priority_stress_coselection_summary.csv"))
  
  message("  Saved: STRESS cargo + co-selection tables (",
          n_distinct(coselection$assembly), " isolates with a priority AMR gene ",
          "sharing a contig with a metal/biocide gene)")
}

## Saving multipanel images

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
# DONE
# =============================================================================
message("\n========================================")
message("  Analysis complete! Output: ", OUT_DIR)
list.files(OUT_DIR, pattern = "\\.(png|csv)$") %>% walk(~ message("    ", .x))
message("========================================\n")