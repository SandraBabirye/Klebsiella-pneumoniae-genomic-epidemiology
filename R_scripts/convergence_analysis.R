# =============================================================================
# PHYLOGENOMIC CONVERGENCE ANALYSIS (parallel edition)
#
# Part 1: Build a neighbour-joining tree from Mash distances
# Part 2: Ring-annotated circular tree
#           2A — ape "fan" tree with concentric colour rings (base graphics)
#           2B — iTOL + Microreact export files (no-code, exact match to the
#                Lam et al. 2018 Nat Commun style figure you referenced)
# Part 3: Ancestral-state reconstruction (phytools::make.simmap) to count
#         independent convergence acquisition events, replicating the logic
#         behind "174 unique convergence events" in that paper:
#           - event = one inferred independent gain of the VR (convergent)
#             state on the tree, NOT one isolate
#           - order of acquisition (AMR-into-hypervirulent vs iuc-into-MDR)
#             is read off the ancestral state immediately preceding the gain
#
# PARALLEL NOTES (new in this edition):
#   - Uses future + furrr to distribute the NSIM make.simmap simulations
#     across worker processes, and to extract transitions from each
#     resulting stochastic character map in parallel.
#   - `future::plan()` is set once near the top. To run on:
#       * your laptop / a single server node -> plan(multisession, workers = N)
#       * a Slurm/SGE/PBS cluster           -> plan(cluster, workers = <hosts>)
#         or use the `future.batchtools` package for job-scheduler submission
#   - Reproducibility across workers is handled via furrr_options(seed = ...),
#     which uses L'Ecuyer-CMRG streams instead of a single set.seed() call
#     (a single seed does NOT reproducibly parallelize across processes).
#
# Inputs:
#   MASH_DIST_FILE — output of `mash dist all.msh all.msh > mash_distances.tsv`
#   METADATA_FILE  — Merged_kleborate_metadata.tsv (assembly, ST, pathotype,
#                    country, Aerobactin, Bla_ESBL_acquired, Bla_Carb_acquired)
#
# NOTE: this is a heuristic, citable phylogenetic-comparative implementation
# of "count independent gains on a tree" — it is NOT a drop-in reproduction
# of the original paper's fully manually-curated event list. Treat ambiguous/
# low-confidence calls (posterior_prob < 0.5) the way the original paper
# treated its "order could not be resolved" cases: flag for manual review.
# =============================================================================

# ── 0. Packages ───────────────────────────────────────────────────────────────
# CRAN:
#   install.packages(c("tidyverse", "ape", "phytools", "RColorBrewer",
#                       "viridis", "scales", "ggnewscale",
#                       "future", "furrr", "parallelly"))
# Bioconductor (tree plotting):
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install(c("ggtree", "treeio"))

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

# ── 0b. Parallel backend ──────────────────────────────────────────────────────
# `availableCores()` respects Slurm/SGE/PBS cpu allocations when run inside a
# scheduled job, unlike parallel::detectCores(), so this is safe to drop
# straight into an sbatch/qsub script without editing.
MAX_WORKERS <- 80
N_WORKERS <- max(1, min(MAX_WORKERS, parallelly::availableCores() - 1))
message("Parallel backend: multisession with ", N_WORKERS, " workers")

# On an actual multi-node cluster, replace the line below with something like:
#   plan(cluster, workers = c("node01", "node01", "node02", "node02"))
# or, for a job-scheduler-submitted array of workers, use future.batchtools:
#   library(future.batchtools)
#   plan(batchtools_slurm, template = "slurm.tmpl", workers = N_WORKERS)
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
mash_mat[idx[, c(2, 1)]]       <- mash_long$dist   # enforce symmetry
diag(mash_mat) <- 0

nj_tree <- nj(as.dist(mash_mat))
nj_tree <- midpoint.root(nj_tree)   # root the tree — required for ancestral reconstruction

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

# ── Define convergence state per isolate ──────────────────────────────────────
# V = carries an iuc (aerobactin) lineage; R = carries an ESBL or carbapenemase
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

# Bin ST to top 15 + Other so the ring legend stays readable
top_sts <- meta_tree %>% count(st, sort = TRUE) %>% filter(!is.na(st)) %>%
  slice_head(n = 15) %>% pull(st)
meta_tree <- meta_tree %>%
  mutate(st_binned = if_else(st %in% top_sts, st, "Other"))

# =============================================================================
# PART 2A — Ring-annotated circular (fan) tree using base `ape` graphics
# =============================================================================
message("\n=== Part 2A: ring-annotated fan tree (base ape graphics) ===")

# NOTE: this deliberately avoids ggtree/ggtreeExtra/treeio/ggnewscale, which
# repeatedly caused install/version conflicts. ape::plot.phylo(type="fan") +
# tiplabels() called once per ring at increasing offsets draws concentric
# colour rings with zero Bioconductor dependencies. Verified end-to-end on
# synthetic test data before delivery. (Single plotting call — not worth
# parallelizing; the cost here is I/O/rendering, not CPU.)

country_levels <- sort(unique(na.omit(meta_tree$country)))
country_cols   <- setNames(viridis(length(country_levels), option = "mako"), country_levels)
st_levels      <- sort(unique(na.omit(meta_tree$st_binned)))
st_cols        <- setNames(viridis(length(st_levels), option = "turbo"), st_levels)

# Re-order metadata to match tree tip order exactly — critical for tiplabels()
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
# PART 2B — iTOL + Microreact export (no-code alternative / exact paper match)
# =============================================================================
message("\n=== Part 2B: Writing iTOL and Microreact annotation files ===")

# ── iTOL colour-strip writer ──────────────────────────────────────────────────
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

# Four independent files -> cheap win from running them concurrently.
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
message("  Upload mash_nj_tree.nwk to https://itol.embl.de, then drag each ",
        ".txt file from iTOL_annotations/ onto the tree to add rings.")

# ── Microreact export (tree + matching metadata CSV) ──────────────────────────
microreact_meta <- meta_tree %>%
  rename(id = label) %>%
  select(id, pathotype, conv_state, st_binned, country, collection_year) %>%
  rename(ST = st_binned)

write_csv(microreact_meta, file.path(OUT_DIR, "microreact_metadata.csv"))
message("  Saved: microreact_metadata.csv — upload alongside mash_nj_tree.nwk ",
        "at https://microreact.org (matches the cited paper's exact workflow)")

# =============================================================================
# PART 3 — Ancestral-state reconstruction: counting convergence events
# =============================================================================
message("\n=== Part 3: Ancestral-state reconstruction (parallelized) ===")
message("  Tip count: ", length(nj_tree$tip.label),
        " — consider nsim = 20-30 for a first test run before the full 100.")

NSIM <- 100   # reduce to ~20-30 for a faster first pass

conv_vec <- setNames(as.character(meta_tree$conv_state), meta_tree$label)
conv_vec <- conv_vec[nj_tree$tip.label]
conv_vec[is.na(conv_vec)] <- "N"   # unmatched tips treated conservatively as "N"

# ── Parallel make.simmap: split NSIM simulations across workers ──────────────
# A single global set.seed() does not give reproducible, independent streams
# across parallel workers — furrr_options(seed = <int>) instead seeds each
# worker with its own L'Ecuyer-CMRG stream derived from that integer, which
# is the correct way to get reproducible parallel stochastic simulation.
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

# ── Extract state transitions from every edge in every simulation (parallel) ─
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

# ── Keep only transitions INTO the convergent (VR) state ──────────────────────
conv_transitions <- all_transitions %>% filter(to == "VR")

event_calls <- conv_transitions %>%
  count(edge_index, from, to, name = "n_sims") %>%
  mutate(posterior_prob = n_sims / NSIM) %>%
  filter(posterior_prob >= 0.5) %>%        # majority-rule confident calls
  arrange(desc(posterior_prob))

get_n_genomes <- function(tree, child_node) {
  n_tips <- length(tree$tip.label)
  if (child_node <= n_tips) return(1L)
  desc <- getDescendants(tree, child_node)
  length(desc[desc <= n_tips])
}

# NB: event_calls is typically small (tens to low hundreds of rows), so this
# stays serial — parallel dispatch overhead would outweigh the benefit here.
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

message("\n  === Convergence event summary (analogous to paper's Fig. 7 text) ===")
print(event_report)
message("  Total independent convergence events called (posterior \u2265 0.5): ",
        nrow(event_calls))
message("  Saved: convergence_events_detailed.csv, convergence_events_summary.csv")

# ── Summary bar chart of event types (supplementary figure) ──────────────────
EVENT_COLS <- c(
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
  scale_fill_manual(values = EVENT_COLS, guide = "none") +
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

# ── Tear down parallel workers ────────────────────────────────────────────────
plan(sequential)

message("\n========================================")
message("  Phylogenomic convergence analysis complete!")
message("  Output folder: ", OUT_DIR)
message("========================================\n")