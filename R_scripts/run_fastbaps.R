# install.packages("devtools")
# 
# devtools::install_github("gtonkinhill/fastbaps")

#setwd("/etc/ace-data/home/sbabirye/Functional annotation/fastbaps")
#install.packages(".", repos = NULL, type = "source")

## Updated the makevars file to use C+++14
library(fastbaps)
library(ggtree)
library(phytools)
library(ggplot2)

## Reading in the alignment file
fasta.file.name <- "2208_Kp.core_gene_alignment_filtered.aln"
sparse.data <- import_fasta_sparse_nt(fasta.file.name)


## Running Fast BAPs
baps.hc <- fast_baps(sparse.data)
#> [1] "Calculating initial clustering..."
#> [1] "Calculating initial dk values..."
#> [1] "Clustering using hierarchical Bayesian clustering..."
#> 

## Bayseian hierrachial clusterig of the data
best.partition <- best_baps_partition(sparse.data, baps.hc)
#> [1] "Calculating node marginal llks..."
#> [1] "Finding best partition..."
#> 

print(best.partition)

## Reading in the tree file

newick.file.name <- "kp_africa_fasttree.nwk"
#newick.file.name <- system.file("kp_africa_fasttree.nwk", package = "fastbaps")
iqtree <- phytools::read.newick(newick.file.name)
plot.df <- data.frame(id = colnames(sparse.data$snp.matrix), fastbaps = best.partition, 
                      stringsAsFactors = FALSE)

gg <- ggtree(iqtree)

f2 <- facet_plot(gg, panel = "fastbaps", data = plot.df, geom = geom_tile, aes(x = fastbaps), 
                 color = "blue")
f2

# 2. Save your f2 plot
ggsave(
  filename = "Results/Population_structure/fastbaps_facet_tree_600dpi.png",
  plot = f2,
  width = 12,       # Width in inches
  height = 14,      # Large height accommodates thousands of tree branches
  dpi = 600         # Publication-ready crispness
)


## Checking the stability of the inferred clusters using the Bootstrap
boot.result <- boot_fast_baps(sparse.data)
dendro <- as.dendrogram(fast_baps(sparse.data))
#> [1] "Calculating initial clustering..."
#> [1] "Calculating initial dk values..."
#> [1] "Clustering using hierarchical Bayesian clustering..."

# 2. Open a high-resolution PNG device
png(
  filename = "Results/Population_structure/fastbaps_bootstrap_heatmap_600dpi.png",
  width = 10,       # Width in inches
  height = 10,      # Height in inches (square layouts look best for symmetric matrices)
  units = "in",
  res = 600         # 600 DPI high resolution
)


# 3. Execute your heatmap command exactly as written
gplots::heatmap.2(boot.result, dendro, dendro, tracecol = NA)

# 4. CRITICAL: Close the device to finalize and write the file to your disk
dev.off()


## Retrieving the sequence names
genome_names <- colnames(sparse.data$snp.matrix)


## Creating a data frame with the clusters
cluster_df <- data.frame(
  assembly = genome_names,
  FastBAPS = best.partition,
  row.names = NULL
)


head(cluster_df)

# Get exact genome counts per cluster
cluster_counts <- table(cluster_df$FastBAPS)
print(cluster_counts)

# Get percentages per cluster (multiplied by 100)
cluster_percentages <- prop.table(table(cluster_df$FastBAPS)) * 100
print(cluster_percentages)

# A quick base R barplot
barplot(table(cluster_df$FastBAPS), 
        main = "FastBAPS Cluster Distribution",
        xlab = "Cluster ID", 
        ylab = "Number of Genomes",
        col = "steelblue")

library(ggplot2)
library(dplyr)
library(ggprism)


# ── FIX 1: Guarantee the output folders exist so ggsave() works ──────────────
dir.create("Results/Population_structure", recursive = TRUE, showWarnings = FALSE)

# 1. Summarize counts and percentages
plot_data <- cluster_df %>%
  count(FastBAPS, name = "Count") %>%
  mutate(
    Percentage = (Count / sum(Count)) * 100,
    FastBAPS = factor(FastBAPS),
    # Create a nice label format: "Count (Percentage%)"
    bar_label = paste0(Count, "\n(", round(Percentage, 1), "%)")
  )

# 2. Generate the plot
p1 <- ggplot(plot_data, aes(x = FastBAPS, y = Count)) +
  geom_col(fill = "#4682B4", color = "black", width = 0.75) +
  
  # Text labels showing Count and Percentage
  geom_text(
    aes(label = bar_label),
    vjust = -0.2,       # Position right above the bar
    lineheight = 0.8,   # Adjust spacing between lines of text
    size = 3.0,         # Text font size
    fontface = "bold"
  ) +
  
  theme_prism(base_size = 14) +
  
  # Expand limits to give room for the two-line text label at the top
  scale_y_continuous(
    limits = c(0, max(plot_data$Count) * 1.15),
    expand = c(0, 0)
  ) +
  
  labs(
    x = "FastBAPS Cluster ID",
    y = "Number of Genomes",
    title = "Population Structure Distribution"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1) # Tilt if text gets tight
  )

# 3. Save as a crisp 600 DPI image
ggsave(
  filename = "Results/Population_structure/population_distribution_600dpi.png",
  plot = p1,
  width = 10,       # Width in inches
  height = 6,        # Height in inches
  dpi = 600          # High resolution publication requirement
)



## Save the results
write.csv(
  cluster_df,
  "Results/Population_structure/FastBAPS_clusters.csv",
  row.names = FALSE
)


## Reading in the saved FastBAPs file
library(readr)
FastBAPS_clusters <- read_csv("Results/Population_structure/FastBAPS_clusters.csv")

#View(FastBAPS_clusters)

## Reading in the metadata
library(readr)
metadata <- read_delim("~/Functional annotation/Results/Kleborate_analysis/Merged_kleborate_metadata.tsv", 
                                           delim = "\t", escape_double = FALSE, 
                                          trim_ws = TRUE)


## Merge the metadata
merged_dataset <- merge(
  metadata,
  FastBAPS_clusters,
  #cluster_df,
  by = "assembly"
)

head(merged_dataset)

## Save the results
write.csv(
  merged_dataset,
  "Results/Population_structure/Merged_datasetFastBAPS_clusters.csv",
  row.names = FALSE
)

