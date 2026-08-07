## ==================================================================
## 02 · Cumulative coverage curves (K-locus / O-locus)
## ------------------------------------------------------------------
## Descriptive genomic-diversity view: as loci are added in rank order,
## how fast does cumulative coverage build, and does the shape differ
## by clinical/AMR subgroup? 95% Wilson-score CI ribbons per subgroup.
## (Vaccine SEROGROUP coverage is in script 03, using O_type_clean.)
##
## Output: K/O_locus_coverage_bootstrap.csv + two figures.
## ==================================================================
source("R_scripts/00_utils.R")
d <- readRDS("metadata_clean.rds")

subgroup_cols <- c("Sepsis_status", "NeoSepsis_status", "ESBL_status", "CP_status")
keep_groups   <- c("All", "Sepsis", "Neonatal sepsis", "ESBL", "CP")

## Whole collection + each clinical subgroup, on a common locus order.
curves_by_subgroup <- function(locus_col, type_order) {
  bind_rows(
    coverage_curve(d, locus_col, type_order, group_col = NULL),
    map_dfr(subgroup_cols, function(g) coverage_curve(d, locus_col, type_order, group_col = g))
  ) %>% filter(group %in% keep_groups)
}

k_top20 <- top_levels(d$K_locus_clean, 20)
o_all   <- top_levels(d$O_locus_clean, Inf)   # all 12 observed O-loci

k_curves <- curves_by_subgroup("K_locus_clean", k_top20)
o_curves <- curves_by_subgroup("O_locus_clean", o_all)
write_csv(k_curves, "K_locus_coverage_bootstrap.csv")
write_csv(o_curves, "O_locus_coverage_bootstrap.csv")

## ---- Plot --------------------------------------------------------
plot_coverage <- function(cov_df, title, threshold = 70) {
  cov_df$group <- factor(cov_df$group, levels = names(GROUP_COLOURS))
  ggplot(cov_df, aes(rank, cum_coverage, colour = group, fill = group)) +
    geom_hline(yintercept = threshold, linetype = "dashed", colour = "grey40") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_x_continuous(breaks = unique(cov_df$rank), labels = levels(cov_df$locus_type)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    scale_colour_manual(values = GROUP_COLOURS) +
    scale_fill_manual(values = GROUP_COLOURS) +
    labs(x = NULL, y = "Cumulative coverage (%)", colour = NULL, fill = NULL) +   # title = title  (removed for Frontiers; put in figure caption)
    # Add this code block to your ggplot pipeline
    # guides(
    #   color = guide_legend(nrow = 2, byrow = TRUE),
    #   fill = guide_legend(nrow = 2, byrow = TRUE)  # Use fill if your legend uses ribbon/area colors
    # ) +
    theme(
      #legend.box = "vertical",   
      legend.position = "right",        # Moves legend outside to the right side
      legend.justification = "top",     # Aligns the legend to the top edge
      legend.direction = "vertical",    # Arranges the 5 items cleanly in a single column
      legend.text = element_text(size = 9, face = "bold"),
      axis.text  = element_text(face = "bold", colour = "black"),
      axis.text.x = element_text(angle = 90, size = 9),
      axis.text.y = element_text(size = 9),
      axis.title = element_text(face = "bold", colour = "black", size = 9),
      plot.title  = element_text(face = "bold", size = 9)
    )
}

save_plot("Fig_K_locus_coverage.png",
          plot_coverage(k_curves, "K-locus cumulative coverage by case type"),
          width = 6, height = 3)
save_plot("Fig_O_locus_coverage.png",
          plot_coverage(o_curves, "O-locus cumulative coverage by case type"),
          width = 4, height = 3)
cat("Saved Fig_K_locus_coverage.png, Fig_O_locus_coverage.png\n")