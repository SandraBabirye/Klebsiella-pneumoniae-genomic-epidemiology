# =============================================================================
# PHYLOGENOMIC CONVERGENCE ANALYSIS (parallel edition)
#
# Part 1: Build a neighbour-joining tree from Mash distances
# Part 2: Ring-annotated circular tree
# Part 3: Ancestral-state reconstruction (phytools::make.simmap)
# Part 4: Fig. 7a-style geographic x lineage convergence bubble matrix
#           - two versions: lineage = ST, and lineage = clonal_group
# Part 5: Fig. 8a/8b — country-level breakdown of convergence events
#           - 8a: bar chart of countries nested within region
#           - 8b: world map, one bubble per country, coloured by region
#
# PARALLEL NOTES: see Part 1-3 comments (unchanged from previous edition).
#
# Inputs:
#   MASH_DIST_FILE — output of `mash dist all.msh all.msh > mash_distances.tsv`
#   METADATA_FILE  — Merged_kleborate_metadata.tsv (assembly, ST, clonal_groups,
#                    pathotype, country, Aerobactin, Bla_ESBL_acquired,
#                    Bla_Carb_acquired)
# =============================================================================

# ── 0. Packages ───────────────────────────────────────────────────────────────
library(tidyverse)
library(ape)
library(phytools)
library(ggtree)
library(treeio)
library(ggnewscale)
library(RColorBrewer)
library(viridis)
library(scales)
library(future)
library(furrr)
library(parallelly)
library(patchwork)
if (!requireNamespace("countrycode", quietly = TRUE))
  install.packages("countrycode", repos = "https://cloud.r-project.org")
# New for Part 5 (country map):
for (p in c("sf", "rnaturalearth", "rnaturalearthdata")) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, repos = "https://cloud.r-project.org")
}
library(sf)
library(rnaturalearth)

# ── 0b. Parallel backend ──────────────────────────────────────────────────────
MAX_WORKERS <- 80
N_WORKERS <- max(1, min(MAX_WORKERS, parallelly::availableCores() - 1))
message("Parallel backend: multisession with ", N_WORKERS, " workers")
plan(multisession, workers = N_WORKERS)

# ── 1. Paths — UPDATE THESE ───────────────────────────────────────────────────
MASH_DIST_FILE <- "mash_distances_clean.tsv"
METADATA_FILE  <- "Merged_kleborate_metadata.tsv"
OUT_DIR        <- "Phylogenomic_analysis"
ITOL_DIR       <- file.path(OUT_DIR, "iTOL_annotations")
dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(ITOL_DIR, showWarnings = FALSE, recursive = TRUE)

PATHOTYPE_COLS <- c(
  "Convergent" = "#7B2D8B", "MDR" = "#C0392B",
  "hvKp"       = "#2471A3", "Unassigned" = "#7F8C8D"
)
CONV_STATE_COLS <- c(
  "N" = "grey90", "V" = "#2471A3", "R" = "#C0392B", "VR" = "#7B2D8B"
)
CONV_STATE_LABELS <- c(
  N = "Neither", V = "Virulence (iuc) only",
  R = "AMR only", VR = "Convergent"
)

# =============================================================================
# PART 1 — Build NJ tree from Mash distances
# =============================================================================
message("\n=== Part 1: Building NJ tree from Mash distances ===")

clean_id <- function(x) {
  x %>%
    basename() %>%
    str_remove("\\.(fasta|fa|fna)(\\.gz)?$")
}

mash_raw <- read_tsv(MASH_DIST_FILE,
                     col_names = c("query", "ref", "dist", "pval", "shared"),
                     show_col_types = FALSE)

mash_long <- mash_raw %>%
  mutate(query = clean_id(query), ref = clean_id(ref))

ids <- sort(unique(c(mash_long$query, mash_long$ref)))

mash_mat <- matrix(0, nrow = length(ids), ncol = length(ids),
                   dimnames = list(ids, ids))
idx <- cbind(match(mash_long$query, ids), match(mash_long$ref, ids))
mash_mat[idx]                  <- mash_long$dist
mash_mat[idx[, c(2, 1)]]       <- mash_long$dist
diag(mash_mat) <- 0

nj_tree <- nj(as.dist(mash_mat))
nj_tree <- midpoint.root(nj_tree)

write.tree(nj_tree, file.path(OUT_DIR, "mash_nj_tree.nwk"))
message("  Tree built and rooted: ", length(nj_tree$tip.label), " tips")
message("  Saved: ", file.path(OUT_DIR, "mash_nj_tree.nwk"))

# =============================================================================
# PART 2 — Load metadata, define convergence states, match to tree tips
# =============================================================================
message("\n=== Part 2: Loading metadata and matching to tree tips ===")

meta <- read_tsv(METADATA_FILE, show_col_types = FALSE) %>%
  rename_with(tolower) %>%
  mutate(
    assembly  = as.character(assembly),
    pathotype = factor(pathotype, levels = names(PATHOTYPE_COLS))
  )

unmatched_tips <- setdiff(nj_tree$tip.label, meta$assembly)
unmatched_meta <- setdiff(meta$assembly, nj_tree$tip.label)

if (length(unmatched_tips) > 0) {
  warning(length(unmatched_tips), " tree tips have no metadata match. ",
          "First few: ", paste(head(unmatched_tips, 5), collapse = ", "),
          " — check clean_id() regex against your mash sketch naming.")
}
if (length(unmatched_meta) > 0) {
  message("  ", length(unmatched_meta),
          " metadata rows have no corresponding tree tip (likely QC-excluded — fine).")
}

meta <- meta %>%
  mutate(
    has_iuc = !is.na(aerobactin) & !aerobactin %in% c("-", "0", ""),
    has_amr = (!is.na(bla_esbl_acquired) & !bla_esbl_acquired %in% c("-", "")) |
      (!is.na(bla_carb_acquired) & !bla_carb_acquired %in% c("-", "")),
    conv_state = case_when(
      has_iuc  & has_amr  ~ "VR",
      has_iuc  & !has_amr ~ "V",
      !has_iuc & has_amr  ~ "R",
      TRUE                ~ "N"
    ),
    conv_state = factor(conv_state, levels = c("N", "V", "R", "VR"))
  )

meta_tree <- meta %>%
  filter(assembly %in% nj_tree$tip.label) %>%
  rename(label = assembly)

message("  Convergence state distribution (matched isolates):")
print(table(meta_tree$conv_state))

top_sts <- meta_tree %>% count(st, sort = TRUE) %>% filter(!is.na(st)) %>%
  slice_head(n = 15) %>% pull(st)
meta_tree <- meta_tree %>%
  mutate(st_binned = if_else(st %in% top_sts, st, "Other"))

# =============================================================================
# PART 2A — Ring-annotated circular (fan) tree using base `ape` graphics
# =============================================================================
message("\n=== Part 2A: ring-annotated fan tree (base ape graphics) ===")

country_levels <- sort(unique(na.omit(meta_tree$country)))
country_cols   <- setNames(viridis(length(country_levels), option = "mako"), country_levels)
st_levels      <- sort(unique(na.omit(meta_tree$st_binned)))
st_cols        <- setNames(viridis(length(st_levels), option = "turbo"), st_levels)

tip_order <- nj_tree$tip.label
meta_ordered <- meta_tree %>%
  right_join(tibble(label = tip_order), by = "label") %>%
  arrange(match(label, tip_order))
stopifnot(identical(meta_ordered$label, tip_order))

col_pathotype <- PATHOTYPE_COLS[as.character(meta_ordered$pathotype)]
col_conv      <- CONV_STATE_COLS[as.character(meta_ordered$conv_state)]
col_st        <- st_cols[as.character(meta_ordered$st_binned)]
col_country   <- country_cols[as.character(meta_ordered$country)]

col_pathotype[is.na(col_pathotype)] <- "white"
col_conv[is.na(col_conv)]           <- "white"
col_st[is.na(col_st)]               <- "white"
col_country[is.na(col_country)]     <- "white"

draw_ring_tree <- function() {
  par(mar = c(1, 1, 6, 16), xpd = TRUE)
  
  plot(nj_tree, type = "fan", show.tip.label = FALSE,
       no.margin = FALSE, edge.width = 0.6, cex = 0.3)
  
  lastPP <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  max_radius <- max(sqrt(lastPP$xx^2 + lastPP$yy^2))
  ring_offsets <- max_radius * c(0.06, 0.12, 0.18, 0.24)
  
  tiplabels(pch = 15, col = col_pathotype, cex = 1.1, offset = ring_offsets[1])
  tiplabels(pch = 15, col = col_conv,      cex = 1.1, offset = ring_offsets[2])
  tiplabels(pch = 15, col = col_st,        cex = 1.1, offset = ring_offsets[3])
  tiplabels(pch = 15, col = col_country,   cex = 1.1, offset = ring_offsets[4])
  
  title(main = "Phylogenomic structure of African K. pneumoniae\n(rings, inner -> outer: Pathotype | Convergence | ST | Country)",
        cex.main = 0.95, line = 3)
  
  legend(x = max_radius * 1.35, y = max_radius * 0.85,
         legend = names(PATHOTYPE_COLS), fill = PATHOTYPE_COLS,
         title = "Pathotype", bty = "n", cex = 0.75)
  legend(x = max_radius * 1.35, y = max_radius * 0.40,
         legend = names(CONV_STATE_COLS), fill = CONV_STATE_COLS,
         title = "Convergence", bty = "n", cex = 0.75)
  legend(x = max_radius * 1.35, y = max_radius * -0.10,
         legend = country_levels, fill = country_cols,
         title = "Country", bty = "n", cex = 0.75)
  legend(x = max_radius * 1.35, y = max_radius * -0.60,
         legend = st_levels, fill = st_cols,
         title = "ST (top 15)", bty = "n", cex = 0.75)
}

png(file.path(OUT_DIR, "Fig_phylo_rings.png"), width = 14, height = 11,
    units = "in", res = 600, bg = "white")
draw_ring_tree()
dev.off()

pdf(file.path(OUT_DIR, "Fig_phylo_rings.pdf"), width = 14, height = 11)
draw_ring_tree()
dev.off()

message("  Saved: Fig_phylo_rings.png / .pdf")

# =============================================================================
# PART 2B — iTOL + Microreact export
# =============================================================================
message("\n=== Part 2B: Writing iTOL and Microreact annotation files ===")

write_itol_colorstrip <- function(meta_df, value_col, colour_map, label_col = "label",
                                  out_file, dataset_label) {
  vals <- meta_df[[value_col]]
  cols <- unname(colour_map[as.character(vals)])
  cols[is.na(cols)] <- "#FFFFFF"
  
  header <- c(
    "DATASET_COLORSTRIP",
    "SEPARATOR TAB",
    paste0("DATASET_LABEL\t", dataset_label),
    "COLOR\t#000000",
    paste0("LEGEND_TITLE\t", dataset_label),
    paste0("LEGEND_SHAPES\t", paste(rep(1, length(colour_map)), collapse = "\t")),
    paste0("LEGEND_COLORS\t", paste(unname(colour_map), collapse = "\t")),
    paste0("LEGEND_LABELS\t", paste(names(colour_map), collapse = "\t")),
    "DATA"
  )
  data_lines <- paste(meta_df[[label_col]], cols, as.character(vals), sep = "\t")
  writeLines(c(header, data_lines), out_file)
}

itol_jobs <- list(
  list(value_col = "pathotype",   colour_map = PATHOTYPE_COLS,
       out_file = file.path(ITOL_DIR, "iTOL_pathotype.txt"),
       dataset_label = "Pathotype"),
  list(value_col = "conv_state",  colour_map = CONV_STATE_COLS,
       out_file = file.path(ITOL_DIR, "iTOL_convergence_state.txt"),
       dataset_label = "Convergence state"),
  list(value_col = "country",     colour_map = country_cols,
       out_file = file.path(ITOL_DIR, "iTOL_country.txt"),
       dataset_label = "Country"),
  list(value_col = "st_binned",   colour_map = st_cols,
       out_file = file.path(ITOL_DIR, "iTOL_ST.txt"),
       dataset_label = "ST (top 15)")
)

invisible(future_walk(itol_jobs, function(job) {
  write_itol_colorstrip(meta_tree, job$value_col, job$colour_map,
                        out_file = job$out_file,
                        dataset_label = job$dataset_label)
}))

message("  Saved 4 iTOL annotation files to: ", ITOL_DIR)

microreact_meta <- meta_tree %>%
  rename(id = label) %>%
  select(id, pathotype, conv_state, st_binned, country, collection_year) %>%
  rename(ST = st_binned)

write_csv(microreact_meta, file.path(OUT_DIR, "microreact_metadata.csv"))
message("  Saved: microreact_metadata.csv")

# =============================================================================
# PART 3 — Ancestral-state reconstruction: counting convergence events
# =============================================================================
message("\n=== Part 3: Ancestral-state reconstruction (parallelized) ===")
message("  Tip count: ", length(nj_tree$tip.label))

NSIM <- 100

conv_vec <- setNames(as.character(meta_tree$conv_state), meta_tree$label)
conv_vec <- conv_vec[nj_tree$tip.label]
conv_vec[is.na(conv_vec)] <- "N"

message("  Running ", NSIM, " simmap simulations across ", N_WORKERS, " workers...")

sim_chunks  <- split(seq_len(NSIM), cut(seq_len(NSIM), N_WORKERS, labels = FALSE))
chunk_sizes <- lengths(sim_chunks)

simmap_chunks <- future_map(
  chunk_sizes,
  function(n_this_chunk) {
    trees <- phytools::make.simmap(nj_tree, conv_vec, model = "ARD",
                                   nsim = n_this_chunk, pi = "estimated",
                                   message = FALSE)
    if (n_this_chunk == 1) trees <- list(trees)
    trees
  },
  .options = furrr_options(seed = 42)
)

simmap_trees <- unlist(simmap_chunks, recursive = FALSE)
message("  Completed ", length(simmap_trees), " simulations.")

extract_transitions <- function(simmap_obj, sim_id) {
  maps <- simmap_obj$maps
  out <- map_dfr(seq_along(maps), function(i) {
    states <- names(maps[[i]])
    if (length(states) < 2) return(NULL)
    pairs <- tibble(from = states[-length(states)], to = states[-1])
    pairs <- pairs %>% filter(from != to)
    if (nrow(pairs) == 0) return(NULL)
    pairs$edge_index <- i
    pairs
  })
  if (nrow(out) > 0) out$sim <- sim_id
  out
}

all_transitions <- future_map_dfr(
  seq_along(simmap_trees),
  function(i) extract_transitions(simmap_trees[[i]], i),
  .options = furrr_options(seed = TRUE)
)

conv_transitions <- all_transitions %>% filter(to == "VR")

event_calls <- conv_transitions %>%
  count(edge_index, from, to, name = "n_sims") %>%
  mutate(posterior_prob = n_sims / NSIM) %>%
  filter(posterior_prob >= 0.5) %>%
  arrange(desc(posterior_prob))

get_n_genomes <- function(tree, child_node) {
  n_tips <- length(tree$tip.label)
  if (child_node <= n_tips) return(1L)
  desc <- getDescendants(tree, child_node)
  length(desc[desc <= n_tips])
}

event_calls <- event_calls %>%
  rowwise() %>%
  mutate(
    child_node = nj_tree$edge[edge_index, 2],
    n_genomes  = get_n_genomes(nj_tree, child_node),
    event_type = case_when(
      from == "V" ~ "AMR acquired into hypervirulent (iuc+) background",
      from == "R" ~ "Virulence (iuc) acquired into MDR background",
      from == "N" ~ "Order could not be resolved (apparent simultaneous gain)",
      TRUE        ~ "Other"
    )
  ) %>%
  ungroup()

write_csv(event_calls, file.path(OUT_DIR, "convergence_events_detailed.csv"))

event_report <- event_calls %>%
  group_by(event_type) %>%
  summarise(
    n_events    = n(),
    pct_events  = round(n() / nrow(event_calls) * 100, 1),
    n_genomes   = sum(n_genomes),
    .groups     = "drop"
  ) %>%
  arrange(desc(n_events))

write_csv(event_report, file.path(OUT_DIR, "convergence_events_summary.csv"))

message("\n  === Convergence event summary ===")
print(event_report)
message("  Total independent convergence events called (posterior \u2265 0.5): ",
        nrow(event_calls))

EVENT_TYPE_COLS <- c(
  "AMR acquired into hypervirulent (iuc+) background"      = "#2471A3",
  "Virulence (iuc) acquired into MDR background"            = "#C0392B",
  "Order could not be resolved (apparent simultaneous gain)" = "#7F8C8D"
)

p_events <- ggplot(event_report,
                   aes(x = fct_reorder(event_type, n_events), y = n_events,
                       fill = event_type)) +
  geom_col(width = 0.6, colour = "white") +
  geom_text(aes(label = paste0(n_events, " (", pct_events, "%)\n",
                               n_genomes, " genomes")),
            hjust = -0.05, size = 3.2) +
  scale_fill_manual(values = EVENT_TYPE_COLS, guide = "none") +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(
    title = "Independent convergence acquisition events",
    subtitle = str_wrap(paste0(
      "Ancestral-state reconstruction (phytools::make.simmap, ARD, ",
      NSIM, " simulations, ", N_WORKERS, " parallel workers); posterior >= 0.5"),
      width = 80),
    x = NULL, y = "Number of independent events"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.margin = margin(10, 70, 10, 10))

ggsave(file.path(OUT_DIR, "Fig_convergence_events_summary.png"), p_events,
       width = 12, height = 5.5, dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "Fig_convergence_events_summary.pdf"), p_events,
       width = 12, height = 5.5)
message("  Saved: Fig_convergence_events_summary.png / .pdf")

# =============================================================================
# PART 4 — Fig. 7a-style geographic x lineage convergence bubble matrix
#           TWO VERSIONS: lineage = ST,  and lineage = clonal_group
# =============================================================================
message("\n=== Part 4: Geographic x lineage convergence matrix (Fig. 7a style) ===")

# ---- 4.0 ASSUMPTIONS — please check these against your real data -----------
# 1) REGION is derived automatically from `country` via countrycode's UN
#    sub-region classification, then relabelled to short names matching the
#    reference figure (East Asia, SE Asia, ... ). If your metadata already
#    has a curated region/geoscheme column, use that instead.
# 2) EVENT CATEGORY per convergent genome is inferred from Kleborate's
#    `aerobactin`, `bla_esbl_acquired`, `bla_carb_acquired` columns using
#    this priority: carbapenemase > ESBL > iuc subtype (1/3/5) > iuc unknown
#    lineage > unresolved. Adjust the case_when() below if you know the
#    paper's exact curation rule.
# 3) A genome counts as "convergent" (and is plotted at all) only if it has
#    BOTH an iuc virulence determinant AND an acquired ESBL/carbapenemase.
# 4) This plots at the GENOME level, not the CLADE/EVENT level — so there's
#    no "Multiple regions" row (that needs clade-calling, not done here).

REGION_RELABEL <- c(
  "Eastern Asia"                    = "East Asia",
  "South-Eastern Asia"              = "SE Asia",
  "Southern Asia"                   = "South Asia",
  "Western Asia"                    = "West Asia",
  "Eastern Europe"                  = "East Europe",
  "Northern Europe"                 = "North Europe",
  "Southern Europe"                 = "South Europe",
  "Western Europe"                  = "West Europe",
  "Northern America"                = "North America",
  "Latin America and the Caribbean" = "Latin American/\nCaribbean",
  "Northern Africa"                 = "North Africa",
  "Sub-Saharan Africa"              = "Sub-Saharan\nAfrica"
)
REGION_LEVELS <- c("North Africa", "Sub-Saharan\nAfrica", "Latin American/\nCaribbean",
                   "North America", "East Asia", "SE Asia", "South Asia", "West Asia",
                   "East Europe", "North Europe", "South Europe", "West Europe")

# Colours per region — used by both Part 4 (implicitly, via event colours) and
# Part 5's country map/bar chart (explicitly). Approximate qualitative
# palette; not colour-matched to the reference figure's exact hues.
REGION_COLS <- c(
  "North Africa"                = "#D62728",
  "Sub-Saharan\nAfrica"         = "#F4A6A6",
  "Latin American/\nCaribbean"  = "#8C6D31",
  "North America"               = "#BDB76B",
  "East Asia"                   = "#1F4E79",
  "SE Asia"                     = "#4A90D9",
  "South Asia"                  = "#A8D0E6",
  "West Asia"                   = "#B39DDB",
  "East Europe"                 = "#F8BBD0",
  "North Europe"                = "#E91E8C",
  "South Europe"                = "#F48FB1",
  "West Europe"                 = "#7B2D8B"
)

EVENT_COLS <- c(
  "+ iuc 1 (KpVP-1)"        = "#2E5C8A",
  "+ iuc 3"                 = "#7FA8D9",
  "+ iuc 5"                 = "#C9D9E8",
  "+ iuc (unknown lineage)" = "#BEBEBE",
  "+ carbapenemase"         = "#8B1A1A",
  "+ ESBL"                  = "#E74C3C",
  "unresolved"              = "#1A1A1A"
)

conv_meta <- meta %>%
  mutate(
    region_raw = countrycode::countrycode(country, origin = "country.name",
                                          destination = "un.regionsub.name"),
    region = recode(region_raw, !!!REGION_RELABEL, .default = NA_character_),
    region = factor(region, levels = REGION_LEVELS),
    
    has_carb    = !is.na(bla_carb_acquired) & !bla_carb_acquired %in% c("-", ""),
    has_esbl    = !is.na(bla_esbl_acquired) & !bla_esbl_acquired %in% c("-", ""),
    iuc_lineage = str_extract(aerobactin, "iuc\\s*([135])"),
    iuc_lineage = str_extract(iuc_lineage, "[135]"),
    has_iuc     = !is.na(aerobactin) & !aerobactin %in% c("-", "0", ""),
    is_convergent = has_iuc & (has_carb | has_esbl),
    
    event_category = case_when(
      !is_convergent      ~ NA_character_,
      has_carb            ~ "+ carbapenemase",
      has_esbl            ~ "+ ESBL",
      !is.na(iuc_lineage) ~ paste0("+ iuc ", iuc_lineage),
      has_iuc             ~ "+ iuc (unknown lineage)",
      TRUE                ~ "unresolved"
    ),
    event_category = factor(event_category, levels = names(EVENT_COLS))
  ) %>%
  filter(is_convergent, !is.na(region))

message("  Convergent genomes with resolvable region: ", nrow(conv_meta))
print(table(conv_meta$event_category))

# ---- 4.1 Builder function: one call per lineage type (ST or clonal_group) --
build_fig7a <- function(lineage_col, top_n = 15, out_name) {
  
  if (!lineage_col %in% names(conv_meta))
    stop("Column '", lineage_col, "' not found in metadata. Available: ",
         paste(names(conv_meta), collapse = ", "))
  
  df <- conv_meta %>% filter(!is.na(.data[[lineage_col]]))
  
  top_lineages <- df %>% count(.data[[lineage_col]], sort = TRUE) %>%
    slice_head(n = top_n) %>% pull(1)
  
  df <- df %>%
    mutate(lineage = if_else(.data[[lineage_col]] %in% top_lineages,
                             as.character(.data[[lineage_col]]), "other"))
  
  lineage_order <- c(as.character(sort(top_lineages)), "other")
  df$lineage <- factor(df$lineage, levels = lineage_order)
  
  cell_df <- df %>%
    count(region, lineage, event_category, name = "n_genomes") %>%
    group_by(region, lineage) %>%
    mutate(n_types = n(),
           x_offset = (row_number() - (n_types + 1) / 2) * 0.18) %>%
    ungroup() %>%
    mutate(x_num = as.numeric(lineage) + x_offset)
  
  p_main <- ggplot(cell_df, aes(x = x_num, y = region)) +
    geom_point(aes(size = n_genomes, colour = event_category), alpha = 0.9) +
    scale_size_area(max_size = 12, name = "# genomes",
                    breaks = c(5, 10, 50, 100, 150)) +
    scale_colour_manual(values = EVENT_COLS, name = "Convergence event", drop = FALSE) +
    scale_x_continuous(breaks = seq_along(lineage_order), labels = lineage_order,
                       expand = expansion(add = 0.6)) +
    scale_y_discrete(limits = rev(REGION_LEVELS)) +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  top_df <- df %>% count(lineage, event_category, name = "n")
  totals <- top_df %>% group_by(lineage) %>% summarise(total = sum(n), .groups = "drop")
  
  p_top <- ggplot(top_df, aes(x = lineage, y = n, fill = event_category)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.1) +
    geom_text(data = totals, aes(x = lineage, y = total, label = paste0("n=", total)),
              inherit.aes = FALSE, vjust = -0.4, size = 3) +
    scale_fill_manual(values = EVENT_COLS, guide = "none") +
    scale_x_discrete(limits = lineage_order) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Number of genomes") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid.minor = element_blank())
  
  right_df <- df %>% count(region, event_category, name = "n")
  
  p_right <- ggplot(right_df, aes(x = region, y = n, fill = event_category)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.1) +
    scale_fill_manual(values = EVENT_COLS, guide = "none") +
    scale_x_discrete(limits = rev(REGION_LEVELS)) +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Number of genomes") +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid.minor = element_blank())
  
  layout <- "
  AAAA#
  BBBBC
  BBBBC
  BBBBC
  "
  combined <- p_top + p_main + p_right +
    plot_layout(design = layout, guides = "collect") &
    theme(legend.position = "right")
  
  ggsave(file.path(OUT_DIR, paste0(out_name, ".png")), combined,
         width = 13, height = 8, dpi = 600, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(out_name, ".pdf")), combined,
         width = 13, height = 8)
  message("  Saved: ", out_name, ".png / .pdf")
  invisible(combined)
}

fig7a_by_ST <- build_fig7a(lineage_col = "st",             top_n = 15,
                           out_name = "Fig7a_by_ST")
fig7a_by_CG <- build_fig7a(lineage_col = "clonal_groups",  top_n = 15,
                           out_name = "Fig7a_by_clonal_group")

# =============================================================================
# PART 5 — Fig. 8a/8b: country-level breakdown of convergence events
# =============================================================================
message("\n=== Part 5: Country-level convergence breakdown (Fig. 8a/8b) ===")

# ---- 5.0 ASSUMPTIONS --------------------------------------------------------
# * Country centroids come from rnaturalearth::ne_countries() (medium scale),
#   matched to your metadata's `country` field via countrycode -> ISO3. Small
#   territories / disputed regions may fail to match — any that do are
#   reported below so you can check/fix them (e.g. rename in your metadata to
#   a name countrycode recognises, like "Ivory Coast" vs "Cote d'Ivoire").
# * Uses the same REGION_COLS palette defined in Part 4 for consistency
#   between Fig. 7a's region axis and Fig. 8's country-level breakdown.
# * This is genome-level (not clade/event-level), same caveat as Part 4.

country_totals <- conv_meta %>%
  mutate(iso3c = countrycode::countrycode(country, origin = "country.name",
                                          destination = "iso3c")) %>%
  count(country, region, iso3c, name = "n_genomes") %>%
  filter(!is.na(region))

unmatched_iso <- country_totals %>% filter(is.na(iso3c)) %>% pull(country)
if (length(unmatched_iso) > 0)
  message("  Countries that failed ISO3 lookup (won't appear on the map): ",
          paste(unmatched_iso, collapse = ", "))

# ---- 5.1 Fig 8a — bar chart, countries nested within region -----------------
p_8a <- country_totals %>%
  arrange(region, n_genomes) %>%
  mutate(country = factor(country, levels = unique(country))) %>%
  ggplot(aes(x = n_genomes, y = country, fill = region)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.1) +
  geom_text(aes(label = n_genomes), hjust = -0.2, size = 2.8) +
  facet_grid(region ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = REGION_COLS, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Country-level convergence events within region",
       x = "Number of convergent genomes", y = NULL) +
  theme_bw(base_size = 10) +
  theme(strip.text.y.left = element_text(angle = 0, face = "bold", size = 8),
        strip.background  = element_rect(fill = "grey95", colour = NA),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank())

ggsave(file.path(OUT_DIR, "Fig8a_country_by_region.png"), p_8a,
       width = 9, height = 14, dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "Fig8a_country_by_region.pdf"), p_8a,
       width = 9, height = 14)
message("  Saved: Fig8a_country_by_region.png / .pdf")

# ---- 5.2 Fig 8b — world map, one bubble per country, coloured by region ----
world <- ne_countries(scale = "medium", returnclass = "sf")

world_centroids <- world %>%
  mutate(
    iso3c = iso_a3,
    lon = st_coordinates(suppressWarnings(st_centroid(geometry)))[, 1],
    lat = st_coordinates(suppressWarnings(st_centroid(geometry)))[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(iso3c, lon, lat)

country_map_df <- country_totals %>%
  filter(!is.na(iso3c)) %>%
  left_join(world_centroids, by = "iso3c") %>%
  filter(!is.na(lon))

p_8b <- ggplot() +
  geom_sf(data = world, fill = "grey95", colour = "white", linewidth = 0.15) +
  geom_point(data = country_map_df,
             aes(x = lon, y = lat, size = n_genomes, colour = region),
             alpha = 0.85) +
  geom_text(data = country_map_df %>% filter(n_genomes >= 3),
            aes(x = lon, y = lat, label = n_genomes),
            size = 2.6, colour = "white", fontface = "bold") +
  scale_size_area(max_size = 20, name = "# convergent\ngenomes",
                  breaks = c(5, 10, 50, 100, 150)) +
  scale_colour_manual(values = REGION_COLS, name = "Region",
                      guide = guide_legend(override.aes = list(size = 4))) +
  coord_sf(datum = NA) +
  theme_void(base_size = 11) +
  theme(legend.position = "right",
        plot.title = element_text(face = "bold", hjust = 0.5)) +
  labs(title = "Geographic distribution of convergence events by country")

ggsave(file.path(OUT_DIR, "Fig8b_country_map.png"), p_8b,
       width = 13, height = 7, dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, "Fig8b_country_map.pdf"), p_8b,
       width = 13, height = 7)
message("  Saved: Fig8b_country_map.png / .pdf")

# ── Tear down parallel workers ────────────────────────────────────────────────
plan(sequential)

message("\n========================================")
message("  Phylogenomic convergence analysis complete!")
message("  Output folder: ", OUT_DIR)
message("========================================\n")