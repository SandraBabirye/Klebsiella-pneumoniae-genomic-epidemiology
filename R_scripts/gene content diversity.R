# =============================================================================
# Gene Content Diversity — Pairwise Jaccard Distance, Accumulation Curves
#                          and Pan-genome Dispersion by Clone Group
#
# Author  : [Your Name]
# Date    : 2025
# Purpose : Characterise gene content diversity within and between Klebsiella
#           pneumoniae clonal groups using binary gene presence/absence data.
#
# Inputs
#   gene_presence_absence.Rtab  — Panaroo binary matrix (genes x genomes, 0/1)
#   metadata TSV                — sample metadata with cg_category AND
#                                  clonal_groups columns (see CLONE_ID_COL)
#
# Outputs
#   jaccard_matrix/            — four figures (PNG, 600 DPI): a, b, c, combined
#
# Notes
#   Panel B builds one accumulation curve per INDIVIDUAL clonal group (e.g.
#   CG258, CG23, ...), coloured by its parent cg_category. This is the
#   granularity implied by the figure legend ("generated independently for
#   each clone") and is why the published panel b shows many thin curves per
#   colour rather than one thick curve per category.
# =============================================================================


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 0  Packages
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(vegan);   library(dplyr);    library(tidyr);     library(readr)
  library(ggplot2); library(ggprism);  library(patchwork); library(scales)
  library(future);  library(furrr);    library(parallelly)
})

N_WORKERS <- min(80L, parallelly::availableCores() - 1L)
plan(multisession, workers = N_WORKERS)
message("Workers : ", N_WORKERS)


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1  Configuration
# ══════════════════════════════════════════════════════════════════════════════

RTAB_FILE <- "2208_Kp_round_two.gene_presence_absence.Rtab"
META_FILE <- "Results/Kleborate_analysis/Merged_kleborate_metadata.tsv"
OUT_DIR   <- "Results/jaccard_matrix"

# Column in metadata giving each genome's individual clonal group (e.g.
# "CG258", "CG23", ...). This is finer than cg_category (only 3 broad
# classes) and is what panel B's accumulation curves are computed per.
CLONE_ID_COL <- "clonal_group"

# Panel A/C: groups above this ceiling are subsampled; set high enough that
# none of your groups get capped if you want the full reported sample sizes.
SUBSAMPLE_CEILING <- 600
N_PERMS_ACC       <- 50
DPI               <- 600
W_SGL <- 6; H_SGL <- 6; W_CMB <- 18; H_CMB <- 6

# Panel C: number of dimensions to retain after decomposition (PCoA).
CENTROID_NDIM <- 463

# Map raw cg_category values to publication display labels
LABEL_MAP <- c(
  "Hypervirulent clonal groups" = "hvKp clones",
  "MDR clonal groups"           = "MDR clones",
  "Other"                       = "Unassigned"
)

# Nature Publishing Group (NPG) palette — colorblind-safe, print-faithful
CLONE_COLOURS <- c(
  "hvKp clones" = "#E64B35",   # NPG red
  "MDR clones"  = "#3C5488",   # NPG dark blue
  "Unassigned"  = "#00A087"    # NPG teal
)
CLONE_LEVELS <- names(CLONE_COLOURS)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
tic <- proc.time()
ts  <- function(msg)
  message("\n[+", round((proc.time() - tic)[["elapsed"]] / 60, 1), " min]  ", msg)


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 2  Shared theme and helpers
# ══════════════════════════════════════════════════════════════════════════════

prism_pub <- function(base_size = 13) {
  theme_prism(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1, hjust = 0.5),
      axis.title       = element_text(face = "bold", size = base_size),
      axis.text        = element_text(size = base_size - 1, colour = "black"),
      axis.text.x      = element_text(angle = 25, hjust = 1),
      legend.title     = element_text(face = "bold", size = base_size - 1),
      legend.text      = element_text(size = base_size - 2),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.8)
    )
}

save_panel <- function(p, name, w = W_SGL, h = H_SGL) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")),
         p, width = w, height = h, dpi = DPI, bg = "white")
  message("  saved  ", name, ".png")
}

read_rtab_matrix <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    df <- data.table::fread(path, sep = "\t", data.table = FALSE, check.names = FALSE)
  } else {
    df <- read.delim(path, check.names = FALSE, comment.char = "")
  }
  genes <- df[[1]]
  m <- as.matrix(df[, -1, drop = FALSE]); storage.mode(m) <- "integer"
  rownames(m) <- genes
  m
}

pairwise_brackets <- function(values, groups, y_data, method = "BH",
                              stars = TRUE, start = 0.05, gap = 0.09) {
  pw <- pairwise.wilcox.test(values, groups, p.adjust.method = method)
  d  <- as.data.frame(as.table(pw$p.value))
  d  <- d[!is.na(d$Freq), , drop = FALSE]
  names(d) <- c("group1", "group2", "p.adj")
  d$label <- if (stars)
    as.character(cut(d$p.adj, breaks = c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
                     labels = c("****", "***", "**", "*", "ns")))
  else paste0("p = ", signif(d$p.adj, 2))
  base <- max(y_data, na.rm = TRUE)
  d$y.position <- base * (1 + start + gap * (seq_len(nrow(d)) - 1))
  d
}

subsample <- function(mat, n, seed = 42) {
  if (nrow(mat) <= n) return(mat)
  set.seed(seed)
  mat[sample(nrow(mat), n), , drop = FALSE]
}


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3  Load and prepare data
# ══════════════════════════════════════════════════════════════════════════════
ts("Loading data")

pa_genes_x_genomes <- read_rtab_matrix(RTAB_FILE)
gene_pa <- t(pa_genes_x_genomes)
rm(pa_genes_x_genomes); gc()
message("  ", nrow(gene_pa), " genomes  x  ", ncol(gene_pa), " genes")

metadata <- read_tsv(META_FILE, show_col_types = FALSE)

if (!CLONE_ID_COL %in% names(metadata)) {
  stop("CLONE_ID_COL = '", CLONE_ID_COL, "' not found in metadata. Available columns: ",
       paste(names(metadata), collapse = ", "))
}

common_asm <- intersect(rownames(gene_pa), metadata$assembly)
gene_pa    <- gene_pa[common_asm, , drop = FALSE]
metadata   <- metadata %>% filter(assembly %in% common_asm)

metadata <- metadata %>%
  mutate(
    clone_type = recode(cg_category, !!!LABEL_MAP, .default = NA_character_),
    clone_type = factor(clone_type, levels = CLONE_LEVELS),
    clone_id   = .data[[CLONE_ID_COL]]
  )

clones <- levels(metadata$clone_type)
message("  ", nrow(gene_pa), " genomes retained")
message("  Clone groups : ", paste(clones, collapse = " | "))
message("  Group sizes  : ",
        paste(sapply(clones, function(cl) sum(metadata$clone_type == cl, na.rm = TRUE)),
              collapse = " | "))


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4  Panel A — Pairwise Jaccard distances (pooled per clone_type)
# ══════════════════════════════════════════════════════════════════════════════
ts("Panel A — pairwise Jaccard distances")

jaccard_df <- future_map(clones, function(cl) {
  idx <- which(metadata$clone_type == cl)
  if (length(idx) < 2) return(NULL)
  mat <- subsample(gene_pa[idx, , drop = FALSE], SUBSAMPLE_CEILING)
  d   <- vegdist(mat, method = "jaccard", binary = TRUE)
  data.frame(clone_type = cl, jaccard = as.vector(d), stringsAsFactors = FALSE)
}, .options = furrr_options(seed = TRUE)) %>%
  bind_rows() %>%
  filter(!is.na(clone_type)) %>%
  mutate(clone_type = factor(clone_type, levels = CLONE_LEVELS))

message("\nKruskal-Wallis test (Jaccard distances):")
print(kruskal.test(jaccard ~ clone_type, data = jaccard_df))
message("\nPairwise Wilcoxon test (BH correction):")
print(pairwise.wilcox.test(jaccard_df$jaccard, jaccard_df$clone_type, p.adjust.method = "BH"))

kw_a  <- kruskal.test(jaccard ~ clone_type, data = jaccard_df)
brk_a <- pairwise_brackets(jaccard_df$jaccard, jaccard_df$clone_type, jaccard_df$jaccard)

p_a <- ggplot(jaccard_df, aes(x = clone_type, y = jaccard)) +
  geom_violin(aes(fill = clone_type, colour = clone_type), trim = TRUE, alpha = 0.80, linewidth = 0.7) +
  stat_summary(fun = median, geom = "point", size = 2.5, colour = "black", shape = 16) +
  add_pvalue(brk_a, label = "label", xmin = "group1", xmax = "group2",
             y.position = "y.position", tip.length = 0.01,
             label.size = 4, bracket.size = 0.6, inherit.aes = FALSE) +
  scale_fill_manual(values   = CLONE_COLOURS, guide = "none") +
  scale_colour_manual(values = CLONE_COLOURS, guide = "none") +
  scale_y_continuous(labels = number_format(accuracy = 0.01),
                     expand = expansion(mult = c(0.02, 0.12))) +
  labs(title    = "Pairwise Jaccard Distance",
       subtitle = sprintf("Kruskal-Wallis  p = %.2g", kw_a$p.value),
       x = "Clone type", y = "Pairwise Jaccard distance") +
  prism_pub()

save_panel(p_a, "Fig_A_jaccard_violin")
ts("Panel A done")


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5  Panel B — Gene accumulation curves (per individual clonal group,
#            via vegan::rarefy), coloured by clone_type
# ══════════════════════════════════════════════════════════════════════════════
ts("Panel B — gene accumulation curves (rarefy, per clonal group)")

clone_ids <- metadata %>%
  filter(!is.na(clone_type)) %>%
  distinct(clone_id, clone_type) %>%
  filter(!is.na(clone_id))

accum_curves <- future_map_dfr(seq_len(nrow(clone_ids)), function(i) {
  this_id   <- clone_ids$clone_id[i]
  this_type <- clone_ids$clone_type[i]
  idx <- which(metadata$clone_id == this_id)
  if (length(idx) < 3) return(NULL)      # need a few genomes for a sensible curve
  mat <- gene_pa[idx, , drop = FALSE]
  gene_counts <- colSums(mat)            # how many genomes carry each gene
  n <- nrow(mat)
  sizes <- seq_len(n)
  rich  <- vegan::rarefy(gene_counts, sample = sizes)  # expected genes at each size
  data.frame(clone_id = this_id, clone_type = this_type,
             n_genomes = sizes, n_genes = as.numeric(rich))
}, .options = furrr_options(seed = TRUE))

p_b <- ggplot(accum_curves, aes(x = n_genomes, y = n_genes,
                                colour = clone_type, group = clone_id)) +
  geom_line(linewidth = 0.7, alpha = 0.85) +
  scale_colour_manual(values = CLONE_COLOURS, name = "Clone type") +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.05))) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "Gene Accumulation Curves", x = "Genomes sampled", y = "Non-redundant gene clusters") +
  prism_pub() +
  theme(legend.position = c(0.98, 0.05), legend.justification = c(1, 0),
        legend.background = element_rect(fill = "white", colour = "grey80", linewidth = 0.4),
        legend.key.size = unit(0.45, "cm"))

save_panel(p_b, "Fig_B_accumulation")
ts("Panel B done")


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6  Panel C — Pan-genome diversity: Euclidean distance from centroid
#            after decomposition of the gene-content matrix to CENTROID_NDIM
#            dimensions (PCoA on the full retained dataset).
# ══════════════════════════════════════════════════════════════════════════════
ts("Panel C — centroid distances (PCoA decomposition)")

idx_all <- which(!is.na(metadata$clone_type))
mat_all <- gene_pa[idx_all, , drop = FALSE]

d_all <- vegdist(mat_all, method = "jaccard", binary = TRUE)
k     <- min(CENTROID_NDIM, nrow(mat_all) - 1)
pcoa  <- cmdscale(d_all, k = k, eig = TRUE)
coords <- pcoa$points   # genomes x k

grp <- factor(metadata$clone_type[idx_all], levels = CLONE_LEVELS)

centroid_df <- lapply(clones, function(cl) {
  rows <- which(grp == cl)
  if (length(rows) < 2) return(NULL)
  centroid <- colMeans(coords[rows, , drop = FALSE])
  dists <- sqrt(rowSums(sweep(coords[rows, , drop = FALSE], 2, centroid)^2))
  data.frame(clone_type = cl,
             genome_id  = rownames(mat_all)[rows],
             distance   = dists, stringsAsFactors = FALSE)
}) %>% bind_rows() %>%
  mutate(clone_type = factor(clone_type, levels = CLONE_LEVELS))

message("\nKruskal-Wallis test (centroid distances):")
print(kruskal.test(distance ~ clone_type, data = centroid_df))
message("\nPairwise Wilcoxon test (BH correction):")
print(pairwise.wilcox.test(centroid_df$distance, centroid_df$clone_type, p.adjust.method = "BH"))

kw_c  <- kruskal.test(distance ~ clone_type, data = centroid_df)
brk_c <- pairwise_brackets(centroid_df$distance, centroid_df$clone_type, centroid_df$distance)

p_c <- ggplot(centroid_df, aes(x = clone_type, y = distance)) +
  geom_violin(aes(fill = clone_type, colour = clone_type), trim = TRUE, alpha = 0.80, linewidth = 0.7) +
  stat_summary(fun = median, geom = "point", size = 2.5, colour = "black", shape = 16) +
  add_pvalue(brk_c, label = "label", xmin = "group1", xmax = "group2",
             y.position = "y.position", tip.length = 0.01,
             label.size = 4, bracket.size = 0.6, inherit.aes = FALSE) +
  scale_fill_manual(values   = CLONE_COLOURS, guide = "none") +
  scale_colour_manual(values = CLONE_COLOURS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(title    = "Pan-genome Diversity",
       subtitle = sprintf("Kruskal-Wallis  p = %.2g", kw_c$p.value),
       x = "Clone type", y = "Distance from group centroid") +
  prism_pub()

save_panel(p_c, "Fig_C_centroid_diversity")
ts("Panel C done")


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 7  Combined panel (A | B | C)
# ══════════════════════════════════════════════════════════════════════════════
message("Combined panel")

save_panel(
  (p_a | p_b | p_c) +
    plot_layout(widths = c(1, 1, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 16, face = "bold")),
  "Fig_Combined_ABC",
  w = W_CMB, h = H_CMB
)

plan(sequential)

total_min <- round((proc.time() - tic)[["elapsed"]] / 60, 1)
message("\n", strrep("=", 55))
message("  Done  -  ", total_min, " minutes")
message("  Output : ", normalizePath(OUT_DIR))
list.files(OUT_DIR) %>% walk(~ message("    ", .x))
message(strrep("=", 55))