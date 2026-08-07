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
#   metadata TSV                — sample metadata with cg_category column
#
# Outputs
#   jaccard_matrix/            — four figures (PNG, 600 DPI)
#
# Notes
#   The .Rtab is already a 0/1 matrix, so it loads far faster than binarising
#   the .csv. Clone groups larger than SUBSAMPLE_CEILING are randomly
#   subsampled before distance computation; smaller groups use all genomes.
#   Violin panels (A, C) are annotated with Kruskal-Wallis (overall) and
#   pairwise Wilcoxon (BH-adjusted) significance brackets.
# =============================================================================


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 0  Packages
# ══════════════════════════════════════════════════════════════════════════════

# pkgs <- c("vegan","dplyr","tidyr","readr","ggplot2","ggprism","patchwork",
#           "scales","future","furrr","parallelly","data.table")
# for (p in pkgs)
#   if (!requireNamespace(p, quietly = TRUE))
#     install.packages(p, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(vegan);   library(dplyr);    library(tidyr);     library(readr)
  library(ggplot2); library(ggprism);  library(patchwork); library(scales)
  library(future);  library(furrr);    library(parallelly)
})
# data.table (optional) is used ONLY via data.table::fread (namespaced, not
# attached) to load the .Rtab fast; the loader falls back to base read.delim.

N_WORKERS <- min(80L, parallelly::availableCores() - 1L)
plan(multisession, workers = N_WORKERS)
message("Workers : ", N_WORKERS)


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 1  Configuration
# ══════════════════════════════════════════════════════════════════════════════

RTAB_FILE <- "2208_Kp_round_two.gene_presence_absence.Rtab"
META_FILE <- "Results/Kleborate_analysis/Merged_kleborate_metadata.tsv"
OUT_DIR   <- "Results/jaccard_matrix2"

# Groups with more genomes than this ceiling are subsampled.
# Groups with fewer genomes use all their genomes.
SUBSAMPLE_CEILING <- 300
N_PERMS_ACC       <- 50
DPI               <- 600
W_SGL <- 6; H_SGL <- 6; W_CMB <- 18; H_CMB <- 6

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
      plot.title       = element_text(face = "bold", size = base_size + 1,
                                      hjust = 0.5),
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

# ---------------------------------------------------------------------------
# Read a Panaroo .Rtab (genes x genomes, 0/1) into an integer matrix with genes
# as rownames. Prefers data.table::fread (fast); falls back to base read.delim.
# ---------------------------------------------------------------------------
read_rtab_matrix <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    df <- data.table::fread(path, sep = "\t", data.table = FALSE,
                            check.names = FALSE)
  } else {
    df <- read.delim(path, check.names = FALSE, comment.char = "")
  }
  genes <- df[[1]]
  m <- as.matrix(df[, -1, drop = FALSE]); storage.mode(m) <- "integer"
  rownames(m) <- genes
  m                                        # genes x genomes
}

# ---------------------------------------------------------------------------
# Turn a pairwise.wilcox.test result into an add_pvalue()-ready bracket table.
#   * runs the same pairwise Wilcoxon rank-sum test printed to the console
#     (Benjamini-Hochberg corrected),
#   * reshapes the p-value matrix into tidy (group1, group2, p.adj) form,
#   * converts each adjusted p to a star (ns / * / ** / *** / ****),
#   * stacks brackets at increasing heights so they never overlap.
# Arguments:
#   values  numeric vector compared (e.g. jaccard_df$jaccard)
#   groups  matching factor of group labels (e.g. jaccard_df$clone_type)
#   y_data  plotted values, used to place brackets above the tallest violin
#   stars   TRUE -> star labels; FALSE -> "p = 1.2e-05" style labels
#   start   height of the first bracket, as a fraction above the data maximum
#   gap     vertical spacing between successive brackets (same units)
# ---------------------------------------------------------------------------
pairwise_brackets <- function(values, groups, y_data, method = "BH",
                              stars = TRUE, start = 0.05, gap = 0.09) {
  pw <- pairwise.wilcox.test(values, groups, p.adjust.method = method)
  d  <- as.data.frame(as.table(pw$p.value))          # Var1, Var2, Freq (= p.adj)
  d  <- d[!is.na(d$Freq), , drop = FALSE]
  names(d) <- c("group1", "group2", "p.adj")
  d$label <- if (stars)
    as.character(cut(d$p.adj,
                     breaks = c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
                     labels = c("****", "***", "**", "*", "ns")))
  else paste0("p = ", signif(d$p.adj, 2))
  base <- max(y_data, na.rm = TRUE)
  d$y.position <- base * (1 + start + gap * (seq_len(nrow(d)) - 1))
  d
}


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 3  Load and prepare data
# ══════════════════════════════════════════════════════════════════════════════
ts("Loading data")

# --- presence/absence matrix, straight from the .Rtab -----------------------
pa_genes_x_genomes <- read_rtab_matrix(RTAB_FILE)   # genes x genomes (0/1)
gene_pa <- t(pa_genes_x_genomes)                    # -> genomes x genes
rm(pa_genes_x_genomes); gc()
message("  ", nrow(gene_pa), " genomes  x  ", ncol(gene_pa), " genes  (",
        round(object.size(gene_pa) / 1e9, 2), " GB)")

# --- metadata ---------------------------------------------------------------
metadata   <- read_tsv(META_FILE, show_col_types = FALSE)

# --- keep only genomes present in BOTH matrix and metadata ------------------
common_asm <- intersect(rownames(gene_pa), metadata$assembly)
gene_pa    <- gene_pa[common_asm, , drop = FALSE]
metadata   <- metadata %>% filter(assembly %in% common_asm)

metadata <- metadata %>%
  mutate(
    clone_type = recode(cg_category, !!!LABEL_MAP, .default = NA_character_),
    clone_type = factor(clone_type, levels = names(CLONE_COLOURS))
  )

clones <- levels(metadata$clone_type)
message("  ", nrow(gene_pa), " genomes retained")
message("  Clone groups : ", paste(clones, collapse = " | "))
message("  Group sizes  : ",
        paste(sapply(clones, function(cl) sum(metadata$clone_type == cl, na.rm = TRUE)),
              collapse = " | "))

# Subsample matrix rows to at most n genomes (no-op when nrow <= n)
subsample <- function(mat, n, seed = 42) {
  if (nrow(mat) <= n) return(mat)
  set.seed(seed)
  mat[sample(nrow(mat), n), , drop = FALSE]
}


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 4  Panel A — Pairwise Jaccard distances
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
  mutate(clone_type = factor(clone_type, levels = names(CLONE_COLOURS)))

message("\nKruskal-Wallis test (Jaccard distances):")
print(kruskal.test(jaccard ~ clone_type, data = jaccard_df))
message("\nPairwise Wilcoxon test (BH correction):")
print(pairwise.wilcox.test(jaccard_df$jaccard, jaccard_df$clone_type,
                           p.adjust.method = "BH"))

# --- statistics for the plot ---------------------------------------------
# Kruskal-Wallis (overall, subtitle) + pairwise Wilcoxon brackets (BH-adjusted).
# fill/colour live INSIDE geom_violin so the global aes carries only x/y; the
# add_pvalue() bracket layer then uses inherit.aes = FALSE and won't try to
# recolour the brackets by clone_type (which its table doesn't contain).
kw_a  <- kruskal.test(jaccard ~ clone_type, data = jaccard_df)
brk_a <- pairwise_brackets(jaccard_df$jaccard, jaccard_df$clone_type,
                           jaccard_df$jaccard)

p_a <- ggplot(jaccard_df, aes(x = clone_type, y = jaccard)) +
  geom_violin(aes(fill = clone_type, colour = clone_type),
              trim = TRUE, alpha = 0.80, linewidth = 0.7) +
  stat_summary(fun = median, geom = "point",
               size = 2.5, colour = "black", shape = 16) +
  add_pvalue(brk_a, label = "label", xmin = "group1", xmax = "group2",
             y.position = "y.position", tip.length = 0.01,
             label.size = 4, bracket.size = 0.6, inherit.aes = FALSE) +
  scale_fill_manual(values   = CLONE_COLOURS, guide = "none") +
  scale_colour_manual(values = CLONE_COLOURS, guide = "none") +
  scale_y_continuous(labels = number_format(accuracy = 0.01),
                     expand = expansion(mult = c(0.02, 0.12))) +  # headroom for brackets
  labs(title    = "Pairwise Jaccard Distance",
       subtitle = sprintf("Kruskal-Wallis  p = %.2g", kw_a$p.value),
       x        = "Clone type",
       y        = "Pairwise Jaccard distance") +
  prism_pub()

save_panel(p_a, "Fig_A_jaccard_violin")
ts("Panel A done")


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 5  Panel B — Gene accumulation curves
# ══════════════════════════════════════════════════════════════════════════════
ts("Panel B — gene accumulation curves")

accum_df <- future_map(clones, function(cl) {
  idx <- which(metadata$clone_type == cl)
  if (length(idx) < 2) return(NULL)
  mat <- subsample(gene_pa[idx, , drop = FALSE], SUBSAMPLE_CEILING)
  sp  <- vegan::specaccum(mat, method = "random", permutations = N_PERMS_ACC)
  data.frame(clone_type = cl, n_genomes = sp$sites,
             n_genes = sp$richness, sd = sp$sd,
             stringsAsFactors = FALSE)
}, .options = furrr_options(seed = TRUE)) %>%
  bind_rows() %>%
  filter(!is.na(clone_type)) %>%
  mutate(clone_type = factor(clone_type, levels = names(CLONE_COLOURS)))

p_b <- ggplot(accum_df,
              aes(x = n_genomes, y = n_genes,
                  colour = clone_type, fill = clone_type)) +
  geom_ribbon(aes(ymin = n_genes - sd, ymax = n_genes + sd),
              alpha = 0.20, colour = NA) +
  geom_line(linewidth = 1.2) +
  scale_colour_manual(values = CLONE_COLOURS, name = "Clone type") +
  scale_fill_manual(values   = CLONE_COLOURS, name = "Clone type") +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.05))) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "Gene Accumulation Curves",
       x     = "Genomes sampled",
       y     = "Non-redundant gene clusters") +
  prism_pub() +
  theme(legend.position     = c(0.98, 0.05),
        legend.justification = c(1, 0),
        legend.background   = element_rect(fill = "white", colour = "grey80",
                                           linewidth = 0.4),
        legend.key.size     = unit(0.45, "cm"))

save_panel(p_b, "Fig_B_accumulation")
ts("Panel B done")


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 6  Panel C — Pan-genome diversity (distance from centroid)
# ══════════════════════════════════════════════════════════════════════════════
ts("Panel C — centroid distances")

centroid_df <- future_map(clones, function(cl) {
  idx <- which(metadata$clone_type == cl)
  if (length(idx) < 2) return(NULL)
  mat <- subsample(gene_pa[idx, , drop = FALSE], SUBSAMPLE_CEILING)
  d   <- vegdist(mat, method = "jaccard", binary = TRUE)
  bd  <- betadisper(d, group = rep(cl, nrow(mat)))
  data.frame(clone_type = cl, genome_id = rownames(mat),
             distance = bd$distances, stringsAsFactors = FALSE)
}, .options = furrr_options(seed = TRUE)) %>%
  bind_rows() %>%
  filter(!is.na(clone_type)) %>%
  mutate(clone_type = factor(clone_type, levels = names(CLONE_COLOURS)))

message("\nKruskal-Wallis test (centroid distances):")
print(kruskal.test(distance ~ clone_type, data = centroid_df))
message("\nPairwise Wilcoxon test (BH correction):")
print(pairwise.wilcox.test(centroid_df$distance, centroid_df$clone_type,
                           p.adjust.method = "BH"))

# --- statistics for the plot ---------------------------------------------
kw_c  <- kruskal.test(distance ~ clone_type, data = centroid_df)
brk_c <- pairwise_brackets(centroid_df$distance, centroid_df$clone_type,
                           centroid_df$distance)

p_c <- ggplot(centroid_df, aes(x = clone_type, y = distance)) +
  geom_violin(aes(fill = clone_type, colour = clone_type),
              trim = TRUE, alpha = 0.80, linewidth = 0.7) +
  stat_summary(fun = median, geom = "point",
               size = 2.5, colour = "black", shape = 16) +
  add_pvalue(brk_c, label = "label", xmin = "group1", xmax = "group2",
             y.position = "y.position", tip.length = 0.01,
             label.size = 4, bracket.size = 0.6, inherit.aes = FALSE) +
  scale_fill_manual(values   = CLONE_COLOURS, guide = "none") +
  scale_colour_manual(values = CLONE_COLOURS, guide = "none") +
  scale_y_continuous(labels = number_format(accuracy = 0.01),
                     expand = expansion(mult = c(0.02, 0.12))) +
  labs(title    = "Pan-genome Diversity",
       subtitle = sprintf("Kruskal-Wallis  p = %.2g", kw_c$p.value),
       x        = "Clone type",
       y        = "Distance from group centroid") +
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


# ══════════════════════════════════════════════════════════════════════════════
# SECTION 8  OPTIONAL — statistically rigorous alternatives (recommended)
# ══════════════════════════════════════════════════════════════════════════════
# Pairwise Jaccard distances are NOT independent (each genome appears in many
# pairs), so Wilcoxon/Kruskal p-values on them are anti-conservative. The
# brackets above are fine as a visual guide, but for the paper's statistics
# consider these permutation tests, which respect the data structure:
#
#   ## Panel A: does gene-content composition differ between clone types?
#   idx <- !is.na(metadata$clone_type)
#   D   <- vegdist(gene_pa[idx, ], method = "jaccard", binary = TRUE)
#   adonis2(D ~ clone_type, data = metadata[idx, ])          # PERMANOVA
#
#   ## Panel C: does within-group dispersion differ (proper test)?
#   bd <- betadisper(D, metadata$clone_type[idx])
#   permutest(bd, pairwise = TRUE)                           # + TukeyHSD(bd)
#
# (These run on the full retained set, not the per-group subsample, so budget
#  memory/time accordingly — or subsample all clones to a common size first.)