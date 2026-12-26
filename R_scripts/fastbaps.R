# =============================================================================
# fastBAPS population structure for K. pneumoniae genomes
#
# Clades come from the fastBAPS multi-level partition (multi_res_baps): Level 1 =
# broad clades, Level 2 = sub-clusters. The N_MAJOR_CLADES largest Level-1 clusters
# are named C1..CN and all others are labelled "Other".
#
# Monophyly of each clade on the core-SNP tree is reported as a diagnostic, not a
# filter: zero-length branches (identical genomes in polytomies) can make strict
# monophyly fail for reasons that are not biologically meaningful.
#
# Output: FastBAPS_clusters_with_clades.csv
#   columns: assembly, FastBAPS_fine, BAPS_L1, BAPS_L2, Clade
# =============================================================================

library(fastbaps)
library(ape)
library(dplyr)
library(readr)
library(ggplot2)
library(ggprism)

# ── Paths / parameters — UPDATE THESE ────────────────────────────────────────
ALIGNMENT_FILE  <- "~/KP-Project/KP_Project/kp_fastbaps_inputs_1971_genomes/alignment/kpsc_core_snps_1971_genomes.fasta"
TREE_FILE       <- "~/KP-Project/KP_Project/kp_fastbaps_inputs_1971_genomes/tree/kpsc_core.treefile"
OUT_DIR         <- "Nov_Results/Population_structure"
N_MAJOR_CLADES  <- 6        # number of largest Level-1 clusters named as major clades; rest -> "Other"
RUN_BOOTSTRAP   <- FALSE    # TRUE = run boot_fast_baps (slow) for stability heatmap

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load alignment and run fastBAPS ───────────────────────────────────────
message("Importing alignment (this is the memory-heavy step)...")
sparse.data <- import_fasta_sparse_nt(ALIGNMENT_FILE)

message("Running fast_baps()...")
baps.hc <- fast_baps(sparse.data)

# Fine-grained "best" partition
best.partition <- best_baps_partition(sparse.data, baps.hc)

genome_names <- colnames(sparse.data$snp.matrix)

# ── 2. Multi-level partition: source of the clades ───────────────────────────
# Level 1 is the coarsest partition (broad clades); Level 2 is finer sub-structure.
message("Deriving multi-level (hierarchical) BAPS partition...")
multi <- multi_res_baps(sparse.data, levels = 2)
# Column names come back as "Level 1" / "Level 2"; normalise them
names(multi) <- make.names(names(multi))
L1 <- multi$Level.1
L2 <- multi$Level.2

# Number of clusters identified, before narrowing to major clades
message("\nfastBAPS identified ", length(unique(L1)), " Level-1 clusters and ",
        length(unique(L2)), " Level-2 sub-clusters in total",
        " (the ", N_MAJOR_CLADES, " largest Level-1 clusters are named as major clades for plotting).")

# ── 3. Define MAJOR CLADES = N largest Level-1 clusters, rest -> "Other" ──────
l1_sizes   <- sort(table(L1), decreasing = TRUE)
major_ids  <- names(l1_sizes)[seq_len(min(N_MAJOR_CLADES, length(l1_sizes)))]
# relabel: major clusters become C1..CN (ordered by size), rest "Other"
clade_map  <- setNames(paste0("C", seq_along(major_ids)), major_ids)
Clade      <- ifelse(as.character(L1) %in% major_ids,
                     clade_map[as.character(L1)], "Other")

cluster_df <- data.frame(
  assembly      = genome_names,
  FastBAPS_fine = best.partition,   # fine "best" partition
  BAPS_L1       = paste0("L1_", L1),
  BAPS_L2       = paste0("L2_", L2),
  Clade         = Clade,
  stringsAsFactors = FALSE
)

message("\nLevel-1 cluster sizes:")
print(l1_sizes)
message("\nMajor clade assignment (C1..C", length(major_ids), " + Other):")
print(table(cluster_df$Clade))

# ── 4. Monophyly DIAGNOSTIC (report, don't gate) ─────────────────────────────
# Read the tree just to test whether each major clade forms one contiguous
# group. Failures here are expected when identical genomes sit in polytomies.
tree <- read.tree(TREE_FILE)
# Keep only tips present in both the tree and the cluster table
common <- intersect(tree$tip.label, cluster_df$assembly)
message("\nTree tips: ", length(tree$tip.label),
        " | matched to clusters: ", length(common))
if (length(common) < length(tree$tip.label))
  warning(length(tree$tip.label) - length(common),
          " tree tips had no cluster assignment (check ID formatting).")

mono_report <- lapply(sort(unique(cluster_df$Clade)), function(cl) {
  tips <- cluster_df$assembly[cluster_df$Clade == cl]
  tips <- intersect(tips, tree$tip.label)
  mono <- if (length(tips) > 2) ape::is.monophyletic(tree, tips) else NA
  data.frame(Clade = cl, n_tips = length(tips), monophyletic = mono)
})
mono_report <- do.call(rbind, mono_report)
message("\nMonophyly diagnostic for the MAJOR clades (FALSE is often just polytomy noise here):")
print(mono_report)
write_csv(mono_report, file.path(OUT_DIR, "clade_monophyly_diagnostic.csv"))

# ── 4b. Inventory of every Level-1 cluster with a formal monophyly test ───────
# Size, percentage, major-clade mapping and ape::is.monophyletic() against the IQ-TREE tree.
# Clusters with <3 tips cannot be tested (NA).
# n_tree_blocks() counts the discrete positions (maximal monophyletic blocks) a set of tips
# occupies on the tree: 1 = monophyletic, >1 = split across that many places. One post-order
# pass, base ape only.
n_tree_blocks <- function(tree, S_tips) {
  S_tips <- intersect(S_tips, tree$tip.label)
  if (!length(S_tips)) return(0L)
  ntip <- length(tree$tip.label); tot <- ntip + tree$Nnode
  all_in <- logical(tot); any_in <- logical(tot)
  all_in[seq_len(ntip)] <- tree$tip.label %in% S_tips
  any_in[seq_len(ntip)] <- all_in[seq_len(ntip)]
  all_in[(ntip + 1):tot] <- TRUE                 # internal nodes start TRUE, AND children in
  te <- reorder(tree, "postorder")$edge          # children before parents
  for (i in seq_len(nrow(te))) {
    par <- te[i, 1]; chi <- te[i, 2]
    all_in[par] <- all_in[par] && all_in[chi]
    any_in[par] <- any_in[par] || any_in[chi]
  }
  parent <- integer(tot); parent[tree$edge[, 2]] <- tree$edge[, 1]
  # a block = a node whose entire clade is in S and whose parent's clade is not
  # (or the root); count the maximal such nodes.
  sum(all_in & any_in & (parent == 0 | !all_in[parent]))
}

l1_labels <- paste0("L1_", L1)                 # per-genome Level-1 label
l1_inventory <- lapply(sort(unique(l1_labels)), function(cl) {
  tips <- intersect(genome_names[l1_labels == cl], tree$tip.label)
  mono <- if (length(tips) > 2) ape::is.monophyletic(tree, tips) else NA
  npos <- if (length(tips) > 2) n_tree_blocks(tree, tips) else NA
  raw_id <- sub("^L1_", "", cl)
  data.frame(
    BAPS_L1      = cl,
    major_clade  = if (raw_id %in% major_ids) clade_map[[raw_id]] else "Other",
    n            = sum(l1_labels == cl),
    n_tips       = length(tips),
    monophyletic = mono,
    n_positions  = npos,          # 1 = one clade; >1 = split across this many blocks
    stringsAsFactors = FALSE
  )
})
l1_inventory <- do.call(rbind, l1_inventory)
l1_inventory$Percentage <- round(100 * l1_inventory$n / sum(l1_inventory$n), 2)
l1_inventory <- l1_inventory[order(-l1_inventory$n),
                             c("BAPS_L1", "major_clade", "n", "Percentage",
                               "n_tips", "monophyletic", "n_positions")]

message("\nAll ", nrow(l1_inventory), " Level-1 clusters (",
        sum(l1_inventory$monophyletic, na.rm = TRUE), " monophyletic, ",
        sum(!l1_inventory$monophyletic, na.rm = TRUE), " not, ",
        sum(is.na(l1_inventory$monophyletic)), " untestable); n_positions = ",
        "number of discrete places each cluster occupies on the tree:")
print(l1_inventory, row.names = FALSE)
write_csv(l1_inventory, file.path(OUT_DIR, "BAPS_L1_all_clusters_monophyly.csv"))

# ── 5. Save the cluster table (input to the ggtree visualisation script) ────────────────
write_csv(cluster_df, file.path(OUT_DIR, "FastBAPS_clusters_with_clades.csv"))
message("\nSaved: ", file.path(OUT_DIR, "FastBAPS_clusters_with_clades.csv"))

# ── 6. Clade + fine-cluster distribution bar plots ───────────────────────────
clade_bar <- cluster_df %>% count(Clade, name = "Count") %>%
  mutate(Percentage = 100 * Count / sum(Count),
         Clade = factor(Clade, levels = c(paste0("C", seq_along(major_ids)), "Other")),
         lab = paste0(Count, "\n(", round(Percentage, 1), "%)"))

p_clade <- ggplot(clade_bar, aes(Clade, Count)) +
  geom_col(fill = "#4A7BB0", colour = "#1A365D", width = 0.75) +
  geom_text(aes(label = lab), vjust = -0.2, lineheight = 0.8,
            size = 4, fontface = "bold") +
  theme_prism(base_size = 14) +
  scale_y_continuous(limits = c(0, max(clade_bar$Count) * 1.15), expand = c(0, 0)) +
  labs(x = "Major clade (BAPS Level 1)", y = "Number of genomes"
  )
ggsave(file.path(OUT_DIR, "clade_distribution_600dpi.png"), p_clade,
       width = 8, height = 6, dpi = 300)

# ── 7. OPTIONAL: bootstrap stability (slow) ──────────────────────────────────
if (RUN_BOOTSTRAP) {
  message("Running boot_fast_baps() — this can take a long time...")
  boot.result <- boot_fast_baps(sparse.data)
  dendro <- as.dendrogram(baps.hc)
  png(file.path(OUT_DIR, "fastbaps_bootstrap_heatmap_600dpi.png"),
      width = 10, height = 10, units = "in", res = 300)
  gplots::heatmap.2(boot.result, Rowv = dendro, Colv = dendro, tracecol = NA)
  dev.off()
}

message("\nDone. Next: run 2_ggtree_circular_publication.R")