library(png)
library(grid)
library(cowplot)
library(patchwork)
library(ggplot2)

# --- 1. Helper: read a PNG and wrap it as a ggplot object -------------------
read_panel <- function(path) {
  img  <- png::readPNG(path)
  grob <- grid::rasterGrob(img, interpolate = TRUE)
  ggplot() +
    annotation_custom(grob, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))
}

##----------------------------
## Temporal dynamics
##---------------------------

# --- 2. Read each panel image ------------------------------------------------
pA <- read_panel("Results/Temporal_dynamics/amr_a_args_raincloud.png")
pB <- read_panel("Results/Temporal_dynamics/amr_b_amr_score_boxplot.png")
pC <- read_panel("Results/Temporal_dynamics/amr_c_st_prevalence_streamgraph.png")
pD <- read_panel("Results/Temporal_dynamics/amr_d_class_resistance_lineplot.png")
pE <- read_panel("Results/Temporal_dynamics/vir_a_gene_cluster_carriage.png")
pF <- read_panel("Results/Temporal_dynamics/amr_e_arg_heatmap_dual.png")
pG <- read_panel("Results/Temporal_dynamics/vir_c_st_virulence_score_heatmap.png")

# --- 3. Define layout with an explicit text matrix ---------------------------
layout <- "
  AABBCC
  DDEEFF
  GGGGFF
"

# --- 4. Combine plots and add panel tags + Global Title ----------------------
final_plot <- pA + pB + pC + pD + pE + pF + pG +
  plot_layout(
    design  = layout,
    heights = c(1.1, 1.0, 0.9),        
    widths  = c(1, 1, 1, 1, 1.3, 1.3)  
  ) +
  plot_annotation(
    #title = "Temporal dynamics of antimicrobial resistance gene profiles and virulence determinants", # ADDED: Your global title text
    tag_levels = "A", 
    tag_suffix = ")"  
  ) & 
  theme(
    # Style for individual panel tags
    plot.tag = element_text(size = 16, face = "bold", hjust = 0, vjust = 1), 
    plot.tag.position = c(0.02, 0.98)
    
    # ADDED: Style for the global canvas title
    #plot.title = element_text(size = 24, face = "bold", hjust = 0.5, margin = margin(b = 15)) 
  )

# --- 5. Save the combined figure ---------------------------------------------
# Note: Increased height slightly from 11.5 to 12 to accommodate the new title space
ggsave("Results/Multipanel_Figures/combined_figure.png", final_plot,
       width = 20, height = 13, dpi = 300, bg = "white")


# --- 2. Read each panel image ------------------------------------------------
pA <- read_panel("Results/Temporal_dynamics/amr_effect_size_forest.png")
pB <- read_panel("Results/Temporal_dynamics/amr_c_st_prevalence_streamgraph.png")
#pC <- read_panel("Results/Temporal_dynamics/amr_d2_drugclass_dumbbell.png")
pC <- read_panel("Results/Temporal_dynamics/amr_d_class_resistance_lineplot.png")
pD <- read_panel("Results/Temporal_dynamics/vir_a_gene_cluster_carriage.png")
pE <- read_panel("Results/Temporal_dynamics/amr_e_arg_heatmap_dual.png")
pF <- read_panel("Results/Temporal_dynamics/vir_c_st_virulence_score_heatmap.png")

# --- 3. Define layout with a 2-row matrix ------------------------------------
# Heatmaps (E and G) are stacked on the right, giving them maximum vertical space.
# Left and center panels form a clean 2x2 grid.
layout <- "
  AABBEE
  CCDDEE
  FFFFFF
"

fig_w   <- 20      # inches
fig_h   <- 13.5    # inches
widths  <- c(1, 1, 1, 1, 1.15, 1.15)   # right column (E) ~15% wider per unit
heights <- c(1, 1, 0.62)               # bottom band (F) is short

# --- 4. Combine plots, tags, global title ------------------------------------
# NOTE: tag_levels = "A" assigns tags in the order plots are ADDED with `+`,
# not in the order of the letters in `layout`. pA..pF are added in sequence,
# so tags land correctly here - keep that order if you reshuffle the design.
final_plot <- pA + pB + pC + pD + pE + pF +
  plot_layout(
    design  = layout,
    widths  = widths,
    heights = heights
  ) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag          = element_text(size = 16, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(0.02, 0.98),
    plot.title        = element_text(size = 22, face = "bold", hjust = 0.5,
                                     margin = margin(b = 15)),
    plot.margin       = margin(2, 2, 2, 2)
  )

# --- 5. Save -----------------------------------------------------------------
ggsave("Results/Multipanel_Figures/combined_figure2.png", final_plot,
       width = fig_w, height = fig_h, dpi = 300, bg = "white", limitsize = FALSE)




## ---------------------------------------
## Vaccine Coverge
## ------------------------------------------
# --- 2. Read each panel image ------------------------------------------------
#pA <- read_panel("Results/Kleborate_analysis/Fig1_K_locus_pareto.png")
pA <- read_panel("Results/Vaccine_coverage/Fig1_K_locus_pareto.png")
pB <- read_panel("Results/Vaccine_coverage/Fig2_O_locus_pareto.png")
pC <- read_panel("Results/Vaccine_coverage/Fig3_O_valency_stepwise.png")
pD <- read_panel("Results/Kleborate_analysis/siderophore_mucosity_by_serotype.png")
pE <- read_panel("Results/Vaccine_coverage/Fig7_pathotype_panel.png")
pF <- read_panel("Results/Vaccine_coverage/FigB2c_coverage_by_region_combined.png")
#pG <- read_panel("Results/Vaccine_coverage/vir_c_st_virulence_score_heatmap.png")

# --- 3. Define layout with an explicit text matrix (Perfect 2x3 Grid) -------
# 3 Columns represented simply by 3 letters per row.
layout <- "
  ABC
  DEF
"

# --- 4. Combine plots and add panel tags + Global Title ----------------------
final_plot <- pA + pB + pC + pD + pE + pF +
  plot_layout(
    design  = layout,
    heights = c(1.0, 1.0),        # Equal row heights since there's no nested staking now
    widths  = c(1.0, 1.0, 1.2)    # FIX: 3 width values matching the 3 grid columns (giving column 3 extra width)
  ) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(size = 16, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(0.02, 0.98)
    #plot.title = element_text(size = 24, face = "bold", hjust = 0.5, margin = margin(b = 15))
  )

# --- 5. Save the combined figure ---------------------------------------------
# Adjusted height to 9 to match a traditional 2-row grid landscape aspect ratio
ggsave("Results/Multipanel_Figures/vaccine_coverage.png", final_plot,
       width = 12, height = 9.0, dpi = 300, bg = "white")



## ---------------------------------------
## Plasmid profiles
## ------------------------------------------
# --- 2. Read each panel image ------------------------------------------------
pA <- read_panel("Results/MGE_outputs/Fig4a_plasmid_load.png")
pB <- read_panel("Results/MGE_outputs/Fig4b_mobility_class.png")
pC <- read_panel("Results/MGE_outputs/Fig4c_replicon_diversity.png")
pD <- read_panel("Results/MGE_outputs/Fig9_ST_replicon_enrichment.png")
pE <- read_panel("Results/MGE_outputs/Fig10_replicon_network.png")

# --- 3. Define layout with an explicit text matrix (Perfect 2x3 Grid) -------
# 3 columns represented simply by 3 letters per row; D spans 2 cells in row 2.
layout <- "
  ABC
  DDE
"

# --- 4. Combine plots and add panel tags + Global Title ----------------------
final_plot <- (pA + pB + pC + pD + pE) +
  plot_layout(
    design  = layout,
    heights = c(0.8, 1.2),          # CHANGED: Gives row 2 (Panel D) more height relative to row 1
    widths  = c(1.0, 1.0, 1.3)      # 3 values -- one per column, col 3 gets extra width
  ) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(size = 18, face = "bold", hjust = 0, vjust = 1), # Increased tag size slightly
    plot.tag.position = c(0.02, 0.98)
  )

# --- 5. Save the combined figure ---------------------------------------------

ggsave("Results/Multipanel_Figures/mge_plasmids.png", final_plot,
       width = 16, height = 11.0, dpi = 300, bg = "white")



# =============================================================================
# MULTIPANEL FUNCTIONAL ANALYSIS PLOT ASSEMBLY
# =============================================================================

pA <- read_panel("Results/Functional_analysis_figures/panel_B_spectrum.png")
pB <- read_panel("Results/Functional_analysis_figures/panel_A_rarefaction.png")
pC <- read_panel("Results/Functional_analysis_figures/panel_E_annotation.png")
pD <- read_panel("Results/Functional_analysis_figures/functional_COG_enrichment.png")
pE <- read_panel("Results/Functional_analysis_figures/functional_CAZy_family_distribution.png")
pF <- read_panel("Results/Functional_analysis_figures/group_hv_vs_mdr_cg_accessory.png")

# --- 3. Build each row as its own composite ---------------------------------
# Row 1: Panels A, B, C
row1 <- (pA + pB + pC) +
  plot_layout(widths = c(1.0, 1.0, 1.15))

# Row 2: Panels D, E
row2 <- (pD + pE) +
  plot_layout(widths = c(1.4, 1.0))

# Row 3: Panel F (KEGG pathways) — Given full layout control to be wider
row3 <- (pF) +
  plot_layout(widths = c(1.6))

# --- 4. Stack rows and add continuous panel tags (A–F) -----------------------
final_plot <- (row1 / row2 / row3) +
  plot_layout(heights = c(1.0, 1.2, 1.2)) +
  plot_annotation(
    tag_levels = "A",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(size = 18, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(0.01, 0.99)
  )

# --- 5. Save the combined figure ---------------------------------------------
ggsave("Results/Multipanel_Figures/functional_analysis_summary.png", final_plot,
       width = 18, height = 15.0, dpi = 300, bg = "white")

