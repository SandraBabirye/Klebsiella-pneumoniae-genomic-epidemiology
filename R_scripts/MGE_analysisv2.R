# =============================================================================
# MGE ANALYSIS — Plasmids, Prophages, Insertion Sequences
# Tools: MOB-suite (mob_typer), PhiSpy, ISEScan
# Style: ggprism (GraphPad Prism look)
# Output: <OUT_DIR>/ folder, 600 DPI PNG
#
# Requires a metadata TSV with columns (case-insensitive):
#   assembly    — matches sample IDs in all three MGE input files
#   pathotype   — Convergent / MDR / hvKp / Unassigned
#   ST          — sequence type, e.g. ST11, ST147
#   clonal_group — clonal group label, e.g. CG258 ("Other" if none)
#
# FIGURES PRODUCED:
#   Fig 4 — Plasmid biology by pathotype      (MOB-suite)
#           (plasmid load, mobility class, replicon diversity,
#            total replicon-type count/table, relaxase distribution,
#            genome-level relaxase-set UpSet plot, relaxase/Inc richness
#            bubble plot, MOB/Inc typing-scheme bar chart)
#   Fig 5 — Prophage biology by pathotype     (PhiSpy)
#   Fig 8 — MGE profile by lineage + within-genome co-occurrence
#           (IS load by ST, Inc-type prevalence, IS-family composition,
#            plasmid-vs-IS correlation)
#   Fig 9 — ST-replicon statistical enrichment (Fisher's exact, BH-FDR)
#           Mirrors the ST-replicon enrichment analysis/figure in Sadek et
#           al. 2026 (Sci Rep, s41598-026-60651-2): for each ST with
#           >= MIN_ST_N isolates, a 2x2 contingency table (replicon present/
#           absent x this ST/rest of collection) is tested with a one-tailed
#           Fisher's exact test (alternative = "greater", i.e. testing for
#           enrichment, not just any association). P-values are BH-adjusted
#           across ALL ST x replicon tests performed (not per-ST or
#           per-replicon separately). Only associations at P_adj < 0.05 are
#           plotted; bubble size = prevalence (%) of the replicon within
#           that ST, colour = odds ratio (capped at OR_CAP for the colour
#           scale -- true fixation events give OR = Inf, same as the
#           reference paper's Col440I-in-ST517 case, and are kept as Inf in
#           the exported table even though capped in the plot).
#   Fig 10 — Plasmid replicon co-occurrence network (MOB-suite typing)
#           Mirrors Fig 6 of the reference paper: a bipartite ST<->replicon
#           graph is projected (via igraph::bipartite_projection()) onto a
#           replicon-replicon network, edge weight = number of shared STs.
#           Node degree identifies "hub" (broad-host-range) vs. peripheral
#           (lineage-restricted) replicons. Built entirely from MOB-suite
#           typing already loaded for Fig 4 -- no PlasmidFinder run needed.
#
# Pairwise significance brackets use geom_pwc() with Benjamini-Hochberg (BH)
# FDR correction across the pairwise comparisons WITHIN each panel
# (stat_compare_means(comparisons=...) never adjusts for multiple testing —
# geom_pwc() is the ggpubr-recommended drop-in replacement that does).
#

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
library(vegan)
library(scales)
library(ggforce)      # geom_sina — discrete-axis-safe point cloud
library(ggridges)     # geom_density_ridges — Fig 8a

# ComplexUpset is not on CRAN under that exact search path on all mirrors —
# if missing, install with:
#   install.packages("ComplexUpset")
# or, if that fails: remotes::install_github("krassowski/complex-upset")
library(ComplexUpset)  # upset() — Fig 4f relaxase-set intersections

# igraph/ggraph are not always installed by default -- if missing:
#   install.packages(c("igraph", "ggraph"))
# NOTE: igraph masks a few common function names (diversity(), among others)
# -- see the FIX note above. Loading it here (after vegan) is why any bare
# `diversity(...)` call below must be namespaced as vegan::diversity(...).
library(igraph)   # bipartite_projection() — Fig 10 replicon co-occurrence network
library(ggraph)   # network plotting on top of ggplot2 grammar

# ── Paths — UPDATE THESE ──────────────────────────────────────────────────────
MOBTYPER_FILE <- "all_mobtyper_results.txt"
PHISPY_FILE   <- "all_prophage_coordinates.tsv"
ISESCAN_FILE  <- "ise_summary_per_assembly.csv"
METADATA_FILE <- "Results/Kleborate_analysis/Merged_kleborate_metadata.tsv"
OUT_DIR       <- "Results/MGE_outputs"

MIN_ST_N <- 10   # minimum isolates per ST to be included in Fig 8 panels

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Shared style ───────────────────────────────────────────────────────────────
PATHOTYPE_COLS  <- c(Convergent = "#7B2D8B", MDR = "#C0392B",
                     hvKp = "#2471A3", Unassigned = "#7F8C8D")
PATHOTYPE_ORDER <- c("Convergent", "MDR", "hvKp", "Unassigned")

P_ADJUST_METHOD <- "BH"   # Benjamini-Hochberg FDR correction across pairwise comparisons

# NOTE: stat_comps is currently unused (see comment block above). Kept here
# for reference / in case you want to manually subset brackets later via
# stat_pvalue_manual().
stat_comps <- list(
  c("Convergent", "MDR"), c("Convergent", "hvKp"), c("MDR", "hvKp"),
  c("MDR", "Unassigned"),  c("hvKp", "Unassigned")
)

# ── Shared geom_pwc() styling ─────────────────────────────────────────────────
PWC_STYLE <- list(
  method          = "wilcox.test",
  p.adjust.method = P_ADJUST_METHOD,
  label           = "{p.adj.format}{p.adj.signif}",
  tip.length      = 0.01,
  step.increase   = 0.08,
  size            = 0.5,     # bracket LINE width (was mistakenly 3.8)
  label.size      = 3.8,     # p-value TEXT size (this is what "size" was meant to do)
  fontface        = "bold",
  color           = "black"
)

# Fig4c ("Panel B" in the composite -- replicon diversity) softened per
# request: thinner bracket lines, non-bold text, dark grey instead of pure
# black, so the brackets read as annotation rather than dominating the
# panel. Adjust `size`/`label.size`/`fontface`/`color` further to taste.
PWC_STYLE_SMALL <- modifyList(PWC_STYLE, list(
  size       = 0.65,
  label.size = 3.6,
  #fontface   = "plain",
  fontface   = "bold",
  color      = "grey25"
))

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

phage <- read_tsv(PHISPY_FILE, show_col_types = FALSE) %>%
  rename(assembly = sample) %>%
  mutate(prophage_size = end - start) %>%
  semi_join(meta, by = "assembly")

ise <- read_csv(ISESCAN_FILE, show_col_types = FALSE) %>%
  semi_join(meta, by = "assembly")

message("  MOB-typer: ", nrow(mob_typer), " plasmid records | ",
        "PhiSpy: ", nrow(phage), " prophage regions | ",
        "ISEScan: ", nrow(ise), " isolates")

# ── Shared ST-level objects (min ", MIN_ST_N, " isolates per ST) ─────────────
top_sts <- meta %>%
  filter(!is.na(st)) %>%
  count(st) %>%
  filter(n >= MIN_ST_N) %>%
  pull(st)

st_order <- meta %>%
  filter(st %in% top_sts) %>%
  count(st, sort = TRUE) %>%
  pull(st)

st_pathotype <- meta %>%
  filter(st %in% top_sts) %>%
  count(st, pathotype) %>%
  group_by(st) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(st, pathotype) %>%
  deframe()

st_cg_lookup <- meta %>%
  filter(!is.na(st)) %>%
  count(st, clonal_group) %>%
  group_by(st) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(st, cg_label = if_else(
    is.na(clonal_group) | clonal_group %in% c("Other", st),
    st, paste0(st, " (", clonal_group, ")")
  ))

message("  STs with \u2265", MIN_ST_N, " isolates: ", length(top_sts))

# =============================================================================
# FIGURE 4 — PLASMID BIOLOGY BY PATHOTYPE (MOB-suite)
# =============================================================================
message("\n=== Figure 4: Plasmid biology ===")

# ── 4a: Plasmid replicon load per isolate ─────────────────────────────────────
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
  labs(title = "Plasmid replicon load by pathotype", x = NULL,
       y = "Plasmids per isolate (n)") +
  theme_mge()

save_fig(p_load, "Fig4a_plasmid_load")

# ── 4b: Plasmid mobility class ────────────────────────────────────────────────
MOB_COLS <- c(Conjugative = "#C0392B", Mobilizable = "#E67E22",
              "Non-mobilizable" = "#7F8C8D", Unknown = "#BDC3C7")

mob_class <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype), !is.na(predicted_mobility)) %>%
  mutate(mobility = case_when(
    predicted_mobility == "conjugative"     ~ "Conjugative",
    predicted_mobility == "mobilizable"     ~ "Mobilizable",
    predicted_mobility == "non-mobilizable" ~ "Non-mobilizable",
    TRUE                                    ~ "Unknown"),
    mobility = factor(mobility, levels = names(MOB_COLS))) %>%
  count(pathotype, mobility) %>%
  group_by(pathotype) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

p_mobclass <- ggplot(mob_class, aes(pathotype, pct, fill = mobility)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7,
           colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct > 5, paste0(round(pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5),
            size = 5, colour = "black", fontface = "bold") +
  scale_fill_manual(values = MOB_COLS, name = "Mobility class") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Plasmid mobility class by pathotype", x = NULL,
       y = "Percentage of plasmids (%)") +
  theme_mge() + theme(legend.position = "right",
                      legend.justification = "top",
                      legend.text = element_text(size = 14),   # Changes item labels
                      legend.title = element_text(size = 16),   # Changes main legend title
                      axis.text = element_text(size = 14, color = "black"),       # Changes both X and Y tick labels
                      axis.title = element_text(size = 16, face = "bold")        # Changes Y axis title (X is NULL)
  )

save_fig(p_mobclass, "Fig4b_mobility_class", w = 7)

# ── 4c: Replicon (Inc/rep type) diversity per isolate ─────────────────────────
inc_long <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype, st), by = "assembly") %>%
  filter(!is.na(st)) %>%
  select(assembly, st, rep_type = `rep_type(s)`) %>%
  filter(!is.na(rep_type), rep_type != "-") %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type)) %>%
  filter(str_starts(rep_type, "Inc"))

top_inc <- inc_long %>% count(rep_type, sort = TRUE) %>% slice_head(n = 15) %>% pull(rep_type)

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

# FIX: explicitly namespaced -- igraph (loaded above for Fig 10) also
# defines a diversity() function with a different signature (no `index=`
# argument) and was shadowing vegan's version, causing
# "unused argument (index = "shannon")".
eff_div <- vegan::diversity(inc_pa, index = "shannon") %>%
  exp() %>%
  enframe(name = "assembly", value = "eff_shannon") %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly")

p_div <- ggplot(eff_div, aes(pathotype, eff_shannon, fill = pathotype)) +
  geom_violin(alpha = 0.8, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  # FIX: colour = "black" moved OUTSIDE aes() -- a string constant inside
  # aes() is treated as a mapped variable and produces a stray one-entry
  # legend rather than actually colouring the points black.
  geom_sina(colour = "black", size = 0.4, alpha = 0.3, maxwidth = 0.6) +
  do.call(geom_pwc, PWC_STYLE_SMALL) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  labs(title = "Replicon diversity by pathotype", x = NULL,
       y = "Effective Shannon diversity") +
  theme_mge() +
  theme(
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 12, face = "bold")
  )

save_fig(p_div, "Fig4c_replicon_diversity")

# ── 4: composite (one row, tagged a–c) ────────────────────────────────────────
fig4_composite <- ((p_load | p_mobclass | p_div) +
                     composite_annot()) &
  theme(plot.tag = element_text(face = "bold", size = 14))

save_fig(fig4_composite, "Fig4_composite", w = 20, h = 7)

# ── 4d: Total replicon type count + full prevalence/count table ──────────────
rep_type_all <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  select(assembly, pathotype, rep_type = `rep_type(s)`) %>%
  filter(!is.na(rep_type), rep_type != "-") %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type))

total_isolates    <- n_distinct(mob_typer$assembly)
n_rep_types_total <- n_distinct(rep_type_all$rep_type)
message("  Total distinct replicon (Inc/rep) types observed: ", n_rep_types_total)

rep_type_table <- rep_type_all %>%
  distinct(assembly, rep_type) %>%                          # isolate-level presence
  count(rep_type, name = "n_isolates") %>%
  left_join(count(rep_type_all, rep_type, name = "n_plasmid_records"),
            by = "rep_type") %>%                             # plasmid-level count (can exceed n_isolates if >1 plasmid/isolate carries it)
  mutate(pct_isolates = round(100 * n_isolates / total_isolates, 2)) %>%
  arrange(desc(n_isolates))

write_csv(rep_type_table, file.path(OUT_DIR, "RepType_full_table.csv"))
message("  Saved: RepType_full_table.csv (", n_rep_types_total, " distinct types)")

# ── 4e: Relaxase (MOB) type distribution ──────────────────────────────────────
relaxase_long <- mob_typer %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype)) %>%
  select(assembly, pathotype, relaxase = `relaxase_type(s)`) %>%
  mutate(relaxase = if_else(is.na(relaxase) | relaxase == "-", "None", relaxase)) %>%
  separate_rows(relaxase, sep = ",") %>%
  mutate(relaxase = str_trim(relaxase))

n_relaxase_types <- n_distinct(relaxase_long$relaxase[relaxase_long$relaxase != "None"])
message("  Distinct relaxase (MOB) types observed: ", n_relaxase_types)

relaxase_table <- relaxase_long %>%
  distinct(assembly, relaxase) %>%
  count(relaxase, name = "n_isolates") %>%
  mutate(pct_isolates = round(100 * n_isolates / total_isolates, 2)) %>%
  arrange(desc(n_isolates))

write_csv(relaxase_table, file.path(OUT_DIR, "Relaxase_type_table.csv"))
message("  Saved: Relaxase_type_table.csv")

# 4e-i: stacked bar by pathotype (mirrors Fig4b)
relaxase_by_pathotype <- relaxase_long %>%
  filter(relaxase != "None") %>%
  mutate(relaxase = fct_lump_n(relaxase, n = 8, other_level = "Other")) %>%
  count(pathotype, relaxase) %>%
  group_by(pathotype) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

p_relaxase <- ggplot(relaxase_by_pathotype,
                     aes(pathotype, pct,
                         fill = fct_reorder(relaxase, n, .fun = sum, .desc = TRUE))) +
  geom_bar(stat = "identity", position = "stack", width = 0.7,
           colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct > 5, paste0(round(pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 4, colour = "black") +
  scale_fill_brewer(palette = "Set3", name = "Relaxase (MOB) type") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  scale_y_continuous(labels = label_percent(scale = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Relaxase (MOB) type distribution by pathotype", x = NULL,
       y = "Percentage of plasmids (%)") +
  theme_mge()

save_fig(p_relaxase, "Fig4d_relaxase_by_pathotype", w = 8)

# 4e-ii: overall ranked distribution across the whole dataset
p_relaxase_overall <- relaxase_table %>%
  filter(relaxase != "None") %>%
  mutate(relaxase = fct_reorder(relaxase, n_isolates)) %>%
  ggplot(aes(relaxase, n_isolates)) +
  geom_col(fill = "#2471A3", width = 0.7) +
  geom_text(aes(label = n_isolates), hjust = -0.15, size = 3.5) +
  coord_flip(clip = "off") +
  labs(title = "Relaxase (MOB) type distribution \u2014 all isolates",
       x = NULL, y = "Number of isolates") +
  theme_mge()

save_fig(p_relaxase_overall, "Fig4e_relaxase_overall", w = 7, h = 5)



# =============================================================================
# FIGURE 5 — PROPHAGE BIOLOGY BY PATHOTYPE (PhiSpy)
# =============================================================================
message("\n=== Figure 5: Prophage biology ===")

phage_per_iso <- phage %>%
  group_by(assembly) %>%
  summarise(n_prophages = n(), total_phage_bp = sum(prophage_size, na.rm = TRUE),
            .groups = "drop") %>%
  right_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  mutate(n_prophages = replace_na(n_prophages, 0),
         total_phage_bp = replace_na(total_phage_bp, 0))

p_phage_count <- ggplot(phage_per_iso, aes(pathotype, n_prophages, fill = pathotype)) +
  geom_violin(alpha = 0.7, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  geom_sina(aes(colour = pathotype), size = 0.4, alpha = 0.3, maxwidth = 0.6) +
  do.call(geom_pwc, PWC_STYLE) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_colour_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  labs(title = "Prophage load by pathotype", x = NULL,
       y = "Prophage regions per isolate") +
  theme_mge()

save_fig(p_phage_count, "Fig5a_prophage_count")

p_phage_size <- ggplot(phage_per_iso, aes(pathotype, total_phage_bp / 1000, fill = pathotype)) +
  geom_violin(alpha = 0.7, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  do.call(geom_pwc, PWC_STYLE) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  labs(title = "Total prophage sequence length by pathotype", x = NULL,
       y = "Total prophage length (Kbp)") +
  theme_mge()

save_fig(p_phage_size, "Fig5b_prophage_length")

phage_with_meta <- phage %>%
  left_join(meta %>% select(assembly, pathotype), by = "assembly") %>%
  filter(!is.na(pathotype))

p_pp_size <- ggplot(phage_with_meta, aes(pathotype, prophage_size / 1000, fill = pathotype)) +
  geom_violin(alpha = 0.7, trim = TRUE, linewidth = 0.4) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  do.call(geom_pwc, PWC_STYLE) +
  scale_fill_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(limits = PATHOTYPE_ORDER) +
  scale_y_log10(labels = label_number(accuracy = 1)) +
  labs(title = "Individual prophage size by pathotype", x = NULL,
       y = "Prophage size (Kbp, log\u2081\u2080)") +
  theme_mge()

save_fig(p_pp_size, "Fig5c_prophage_size_dist")

fig5_composite <- ((p_phage_count | p_phage_size | p_pp_size) +
                     composite_annot()) &
  theme(plot.tag = element_text(face = "bold", size = 14))

save_fig(fig5_composite, "Fig5_composite", w = 20, h = 7)

# =============================================================================
# FIGURE 8 — MGE PROFILE BY LINEAGE & WITHIN-GENOME CO-OCCURRENCE
# =============================================================================
message("\n=== Figure 8: MGE profile by lineage ===")

# ── 8a: IS element load by ST, ridge plot ────────────────────────────────────
st_ridge_df <- ise %>%
  left_join(meta %>% select(assembly, pathotype, st), by = "assembly") %>%
  filter(st %in% top_sts, !is.na(IS_total), !is.na(pathotype)) %>%
  left_join(st_cg_lookup, by = "st") %>%
  group_by(st) %>%
  mutate(median_IS = median(IS_total, na.rm = TRUE)) %>%
  ungroup() %>%
  left_join(enframe(st_pathotype, name = "st", value = "pathotype2"), by = "st") %>%
  mutate(pathotype2 = factor(pathotype2, levels = PATHOTYPE_ORDER))

row_order <- st_ridge_df %>%
  distinct(st, cg_label, median_IS) %>%
  arrange(median_IS) %>%
  pull(cg_label)

st_ridge_df <- st_ridge_df %>% mutate(cg_label = factor(cg_label, levels = row_order))
st_medians  <- st_ridge_df %>% distinct(cg_label, median_IS, pathotype2)

p_ridge_st <- ggplot(st_ridge_df,
                     aes(IS_total, cg_label, fill = pathotype2, colour = pathotype2)) +
  geom_density_ridges(scale = 0.95, rel_min_height = 0.008, alpha = 0.70,
                      linewidth = 0.50, bandwidth = 2.5) +
  geom_point(data = st_medians, aes(median_IS, cg_label), shape = 25, size = 2.5,
             fill = "#E8A020", colour = "#B07010", stroke = 0.5,
             position = position_nudge(y = 0.05), inherit.aes = FALSE) +
  scale_fill_manual(values = PATHOTYPE_COLS, name = "Pathotype",
                    guide = guide_legend(override.aes = list(alpha = 0.85, colour = "grey30"))) +
  scale_colour_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
  scale_y_discrete(expand = expansion(add = c(0.5, 1.2))) +
  labs(title = "IS element load by ST", x = "IS elements per isolate", y = NULL) +
  theme_mge() +
  theme(axis.text.y = element_text(size = 14, hjust = 1),legend.text  = element_text(size = 12),
        legend.title = element_text(size = 13),
        legend.position = "right",
        panel.grid.major.y = element_blank())

save_fig(p_ridge_st, "Fig8a_IS_ridge_by_ST",
         w = 9, h = max(6, length(row_order) * 0.45 + 2.5))

# ── 8b: Inc/replicon type prevalence, bubble matrix ──────────────────────────
inc_bubble <- inc_long %>%
  filter(st %in% top_sts, rep_type %in% top_inc) %>%
  left_join(meta %>% count(st, name = "n_total"), by = "st") %>%
  group_by(st, rep_type) %>%
  summarise(n_with = n_distinct(assembly), n_total = first(n_total),
            pct = n_with / n_total * 100, .groups = "drop") %>%
  left_join(st_cg_lookup, by = "st") %>%
  left_join(enframe(st_pathotype, name = "st", value = "pathotype2"), by = "st") %>%
  mutate(cg_label = factor(cg_label, levels = row_order),
         rep_type = factor(rep_type, levels = top_inc),
         pathotype2 = factor(pathotype2, levels = PATHOTYPE_ORDER))

p_bubble_st <- ggplot(inc_bubble, aes(rep_type, cg_label, size = pct, colour = pathotype2)) +
  geom_point(alpha = 0.78) +
  scale_size_continuous(name = "Prevalence (%)", range = c(1, 12),
                        breaks = c(10, 25, 50, 75, 100), limits = c(0, 100)) +
  scale_colour_manual(values = PATHOTYPE_COLS, guide = "none") +
  scale_x_discrete(position = "top") +
  scale_y_discrete(drop = FALSE) +
  labs(title = "Inc/replicon type prevalence by ST",
       x = "Inc / replicon type", y = NULL) +
  theme_mge() +
  theme(axis.text.x  = element_text(angle = 40, hjust = 0, size = 14),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        legend.text  = element_text(size = 12),
        legend.title = element_text(size = 13),
        legend.position = "right")

save_fig(p_bubble_st, "Fig8b_Inc_bubble_matrix",
         w = 8, h = max(6, length(row_order) * 0.45 + 2.5))

# ── 8c: IS family mean copy number, tile matrix ──────────────────────────────
is_fam_cols <- names(ise)[str_ends(names(ise), "_count") &
                            !names(ise) %in% c("IS_total", "IS_complete", "IS_partial",
                                               "IS_family_count", "IS_clusters", "new_count")]

is_fam_long <- ise %>%
  left_join(meta %>% select(assembly, st), by = "assembly") %>%
  filter(st %in% top_sts) %>%
  select(st, all_of(is_fam_cols)) %>%
  pivot_longer(-st, names_to = "is_family", values_to = "count") %>%
  mutate(is_family = str_remove(is_family, "_count$")) %>%
  group_by(st, is_family) %>%
  summarise(mean_count = mean(count, na.rm = TRUE), .groups = "drop")

top_is_fams <- is_fam_long %>%
  group_by(is_family) %>%
  summarise(m = mean(mean_count), .groups = "drop") %>%
  arrange(desc(m)) %>%
  slice_head(n = 15) %>%
  pull(is_family)

is_fam_plot_df <- is_fam_long %>%
  filter(is_family %in% top_is_fams) %>%
  left_join(st_cg_lookup, by = "st") %>%
  mutate(cg_label = factor(cg_label, levels = row_order),
         is_family = factor(is_family, levels = top_is_fams))

p_isfam_tile <- ggplot(is_fam_plot_df, aes(is_family, cg_label, fill = mean_count)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  #geom_text(aes(label = round(mean_count, 1)), size = 2.6, colour = "black") +
  scale_fill_gradientn(colours = c("white", "#F39C12", "#922B21"), name = "Mean\ncopies") +
  scale_x_discrete(position = "top") +
  scale_y_discrete(drop = FALSE) +
  labs(title = "IS family mean copy number", x = "IS family", y = NULL) +
  theme_mge() +
  theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 14),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        legend.text  = element_text(size = 12),
        legend.title = element_text(size = 13),
        legend.position = "right")

save_fig(p_isfam_tile, "Fig8c_IS_family_heatmap",
         w = 8, h = max(6, length(row_order) * 0.45 + 2.5))

# ── 8d: Plasmid load vs IS element burden, faceted scatter + loess ───────────
scatter_df <- plasmid_load %>%
  select(assembly, pathotype, n_plasmids) %>%
  left_join(ise %>% select(assembly, IS_total), by = "assembly") %>%
  filter(!is.na(pathotype), !is.na(IS_total))

## method changed to spearman from pearson and method from lm to loess
p_plasmid_is_scatter <- ggplot(scatter_df, aes(n_plasmids, IS_total, colour = pathotype)) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.35, size = 1.4) +
  geom_smooth(method = "loess", se = TRUE, linewidth = 1.1,
              colour = "black", fill = "grey70", alpha = 0.35) +
  stat_cor(method = "spearman", colour = "black", size = 3.4,
           label.x.npc = 0.05, label.y.npc = 0.95) +
  scale_colour_manual(values = PATHOTYPE_COLS, guide = "none") +
  facet_wrap(~ pathotype, nrow = 1) +
  labs(title = "Plasmid load vs IS element burden by pathotype",
       x = "Plasmids per isolate (n)", y = "IS elements per isolate") +
  theme_mge() +
  theme(strip.text = element_text(face = "bold", size = 11))

save_fig(p_plasmid_is_scatter, "Fig8d_plasmid_vs_IS_scatter", w = 16, h = 6)

# ── Combine side by side ─────────────────────────────────────────────────────
# ── 8: composite (ridge | bubble | IS-family on row 1, scatter spans row 2) ──
row1 <- (p_ridge_st | p_bubble_st | p_isfam_tile) +
  plot_layout(widths = c(0.90, 0.85, 0.85), guides = "collect") +
  composite_annot() &
  theme(legend.position = "right", plot.tag = element_text(face = "bold", size = 14))

save_fig(row1, "Fig8AB_ST_ridge_bubble_combined",
         w = 20, h = max(6, length(row_order) * 0.45 + 2.5))

fig8_composite <- ((row1 / p_plasmid_is_scatter) +
                     plot_layout(heights = unit(c(1, 6), c("null", "in"))) +
                     composite_annot()) &
  theme(legend.position = "right", plot.tag = element_text(face = "bold", size = 14))

save_fig(fig8_composite, "Fig8_composite",
         w = 20, h = max(6, length(row_order) * 0.45 + 2.5) + 7)

# =============================================================================
# Figure 9: ST-replicon enrichment (Fisher's exact, BH-FDR)
#   + squared bracket annotation grouping STs by pathotype on the y-axis
# =============================================================================
# Changes vs the curly-brace version:
#   1. Pathotype order is now fixed: Convergent -> MDR -> Hypervirulent ->
#      Unassigned (top to bottom).
#   2. Brackets are squared (spine + arms + centre tick) rather than curly.
#   3. Group labels are HORIZONTAL, left of each bracket. This is the fix for
#      the crowding -- a rotated label on a 1-2 row group is taller than the
#      group, so the small groups collided. Horizontal labels can never
#      collide because groups are at least one row apart by construction.
#   4. The bracket panel is sized in INCHES, not as a fraction of the figure,
#      so label width is respected no matter how wide the main panel gets.
# Requires: patchwork
# =============================================================================

library(patchwork)
library(grid)   # for unit() in plot_layout

message("\n=== Figure 9: ST-replicon enrichment (Fisher's exact, BH-FDR) ===")

REPLICON_MIN_N <- 5
OR_CAP         <- 250

PATHOTYPE_COL  <- "pathotype"

# Top-to-bottom order. Matching against `meta` is case-insensitive; anything
# observed but not listed here is appended at the bottom (with a message, so
# you can see if a label spelling differs from what you expect -- e.g. if your
# data says "hvKp" rather than "Hypervirulent", add that spelling here).
PATHOTYPE_LEVELS <- c("Convergent", "MDR", "Hypervirulent", "Unassigned")

BRACKET_STYLE  <- "square"   # "square" or "curly"
BRACKET_IN     <- 0.28       # physical width of the bracket itself, inches

enrich_replicons <- rep_type_all %>%
  distinct(assembly, rep_type) %>%
  count(rep_type, name = "n_total_carriers") %>%
  filter(n_total_carriers >= REPLICON_MIN_N) %>%
  pull(rep_type)

carrier_set <- rep_type_all %>%
  filter(rep_type %in% enrich_replicons) %>%
  distinct(assembly, rep_type)

meta_st_all <- meta %>% select(assembly, st) %>% filter(!is.na(st))
total_n_all <- n_distinct(meta_st_all$assembly)

message("  Testing ", length(top_sts), " STs (\u2265", MIN_ST_N, " isolates) x ",
        length(enrich_replicons), " replicons (\u2265", REPLICON_MIN_N,
        " total carriers) = ", length(top_sts) * length(enrich_replicons), " tests")

enrich_grid <- tidyr::crossing(st = top_sts, rep_type = enrich_replicons)

enrich_results <- enrich_grid %>%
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
  ungroup() %>%
  select(-st_members, -carriers_all) %>%
  rowwise() %>%
  mutate(
    fisher  = list(fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")),
    p_value = fisher$p.value,
    OR      = unname(fisher$estimate)
  ) %>%
  ungroup() %>%
  select(-fisher) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

write_csv(enrich_results, file.path(OUT_DIR, "ST_replicon_enrichment_full_table.csv"))
message("  Saved: ST_replicon_enrichment_full_table.csv (", nrow(enrich_results),
        " tests; ", sum(enrich_results$p_adj < 0.05, na.rm = TRUE),
        " significant at FDR < 0.05)")

# =============================================================================
# PATHOTYPE ANNOTATION
# =============================================================================

# ---- 1. ST -> pathotype lookup (modal pathotype per ST) ---------------------
stopifnot(PATHOTYPE_COL %in% names(meta))

st_pathotype <- meta %>%
  filter(!is.na(st)) %>%
  mutate(pathotype = as.character(.data[[PATHOTYPE_COL]])) %>%
  mutate(pathotype = ifelse(is.na(pathotype) | pathotype == "", "Unassigned", pathotype)) %>%
  count(st, pathotype, name = "n_iso") %>%
  group_by(st) %>%
  mutate(pathotype_purity = n_iso / sum(n_iso)) %>%
  slice_max(n_iso, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(st, pathotype, n_pathotype_isolates = n_iso, pathotype_purity)

impure <- st_pathotype %>% filter(pathotype_purity < 0.9)
if (nrow(impure) > 0) {
  message("  NOTE: ", nrow(impure), " ST(s) are <90% one pathotype; assigned to ",
          "their modal pathotype: ", paste(impure$st, collapse = ", "))
}

sig_enrich <- enrich_results %>%
  filter(p_adj < 0.05) %>%
  left_join(st_cg_lookup, by = "st") %>%
  left_join(st_pathotype, by = "st") %>%
  mutate(pathotype = ifelse(is.na(pathotype), "Unassigned", pathotype))

# ---- 2. Bracket path generators ---------------------------------------------
# Both return data-space coordinates; x is on a 0-1 scale within the bracket
# panel, with the arms at x_arm (nearest the plot) and the tip at x_tip.

# Squared bracket:  arms + vertical spine + a centre tick pointing at the label
#   ---|
#      |
#    <-|
#      |
#   ---|
square_bracket <- function(ymin, ymax, x_tip = 0, x_arm = 1) {
  x_spine <- x_tip + 0.45 * (x_arm - x_tip)
  list(
    # arms + spine, drawn as one continuous path
    spine = data.frame(
      x = c(x_arm, x_spine, x_spine, x_arm),
      y = c(ymin,  ymin,    ymax,    ymax)
    ),
    # centre tick, drawn separately so the line isn't retraced
    tick = data.frame(
      x = c(x_spine, x_tip),
      y = c((ymin + ymax) / 2, (ymin + ymax) / 2)
    )
  )
}

# Curly brace, kept in case you want to switch back: four quarter-ellipse arcs.
curly_brace <- function(ymin, ymax, x_tip = 0, x_arm = 1, n = 60) {
  hh   <- (ymax - ymin) / 2
  ry   <- hh / 2
  rx   <- (x_arm - x_tip) / 2
  ymid <- (ymin + ymax) / 2
  t    <- seq(0, pi / 2, length.out = n)
  path <- rbind(
    data.frame(x = x_tip + rx + rx * cos(t),      y = ymin + ry * sin(t)),
    data.frame(x = x_tip + rx * cos(t),           y = ymid - ry + ry * sin(t)),
    data.frame(x = x_tip + rx * cos(rev(t)),      y = ymid + ry - ry * sin(rev(t))),
    data.frame(x = x_tip + rx + rx * cos(rev(t)), y = ymax - ry * sin(rev(t)))
  )
  list(spine = path, tick = NULL)
}

if (nrow(sig_enrich) == 0) {
  message("  No significant ST-replicon associations at FDR < 0.05 -- skipping Fig 9 plot.")
} else {
  
  # ---- 3. Row order: pathotype blocks must be CONTIGUOUS ---------------------
  observed_patho <- sort(unique(sig_enrich$pathotype))
  ord            <- match(tolower(observed_patho), tolower(PATHOTYPE_LEVELS))
  
  if (any(is.na(ord))) {
    message("  NOTE: pathotype(s) not in PATHOTYPE_LEVELS, placed at the bottom: ",
            paste(observed_patho[is.na(ord)], collapse = ", "))
  }
  if (any(!tolower(PATHOTYPE_LEVELS) %in% tolower(observed_patho))) {
    message("  NOTE: PATHOTYPE_LEVELS entries with no matching data: ",
            paste(PATHOTYPE_LEVELS[!tolower(PATHOTYPE_LEVELS) %in% tolower(observed_patho)],
                  collapse = ", "))
  }
  
  patho_rank <- tibble(pathotype = observed_patho, .ord = ord) %>%
    arrange(is.na(.ord), .ord, pathotype) %>%
    pull(pathotype)
  
  st_order_df <- sig_enrich %>%
    count(cg_label, pathotype, name = "n_sig") %>%
    mutate(cg_label  = as.character(cg_label),
           patho_ord = match(pathotype, patho_rank)) %>%
    arrange(patho_ord, desc(n_sig), cg_label)
  
  # ggplot puts the FIRST factor level at the bottom, so reverse for levels
  st_levels <- rev(st_order_df$cg_label)
  n_rows    <- length(st_levels)
  
  rep_order_enrich <- sig_enrich %>% count(rep_type, sort = TRUE) %>% pull(rep_type)
  
  plot_df <- sig_enrich %>%
    mutate(OR_capped = pmin(OR, OR_CAP),
           rep_type  = factor(rep_type, levels = rep_order_enrich),
           cg_label  = factor(as.character(cg_label), levels = st_levels))
  
  # ---- 4. Bracket geometry ---------------------------------------------------
  # Panel width is fixed in inches: bracket + label + padding. The bracket keeps
  # a constant physical size; only the label area grows with the longest name.
  #lab_in         <- 0.085 * max(nchar(patho_rank)) + 0.10
  lab_in         <- 0.18 * max(nchar(patho_rank)) + 0.25 
  panel_in       <- BRACKET_IN + lab_in
  frac_bracket   <- BRACKET_IN / panel_in
  x_arm          <- 1
  x_tip          <- 1 - frac_bracket
  x_lab          <- x_tip - 0.04
  
  brace_pos <- st_order_df %>%
    mutate(ypos = match(cg_label, st_levels)) %>%
    group_by(pathotype) %>%
    summarise(ymin = min(ypos) - 0.42,
              ymax = max(ypos) + 0.42,
              ymid = (min(ypos) + max(ypos)) / 2,
              .groups = "drop")
  
  make_bracket <- if (BRACKET_STYLE == "square") square_bracket else curly_brace
  
  bracket_parts <- lapply(seq_len(nrow(brace_pos)), function(i) {
    b <- make_bracket(brace_pos$ymin[i], brace_pos$ymax[i],
                      x_tip = x_tip, x_arm = x_arm)
    list(
      spine = transform(b$spine, pathotype = brace_pos$pathotype[i]),
      tick  = if (is.null(b$tick)) NULL else
        transform(b$tick, pathotype = brace_pos$pathotype[i])
    )
  })
  
  bracket_spine <- bind_rows(lapply(bracket_parts, `[[`, "spine"))
  bracket_tick  <- bind_rows(lapply(bracket_parts, `[[`, "tick"))
  
  # ---- 5. Bracket panel ------------------------------------------------------
  # y range is forced to match the main panel's discrete scale (positions 1..n
  # expanded by 0.6 either side) so the brackets line up with the rows.
  p_brace <- ggplot() +
    geom_path(data = bracket_spine,
              aes(x = x, y = y, group = pathotype),
              linewidth = 0.5, colour = "grey25", lineend = "butt",
              linejoin = "mitre")
  
  if (nrow(bracket_tick) > 0) {
    p_brace <- p_brace +
      geom_path(data = bracket_tick,
                aes(x = x, y = y, group = pathotype),
                linewidth = 1.2, colour = "grey25", lineend = "butt")
  }
  
  p_brace <- p_brace +
    geom_text(data = brace_pos,
              aes(x = x_lab, y = ymid, label = pathotype),
              angle = 0, hjust = 1, vjust = 0.5,
              size = 5.6, fontface = "bold", colour = "grey15") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0.4, n_rows + 0.6),
                    expand = FALSE, clip = "off") +
    theme_void() +
    theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 18))
  
  # ---- 6. Main bubble plot ---------------------------------------------------
  p_enrichment <- ggplot(plot_df,
                         aes(rep_type, cg_label,
                             size = prevalence_pct, colour = OR_capped)) +
    geom_point(alpha = 0.85) +
    scale_size_continuous(name = "Prevalence (%)\nwithin ST", range = c(1, 12),
                          breaks = c(10, 25, 50, 75, 100), limits = c(0, 100)) +
    scale_colour_gradientn(colours = c("#FDE725", "#5DC863", "#21908C", "#3B528B", "#440154"),
                           name = paste0("Odds Ratio\n(capped at ", OR_CAP, ")"),
                           limits = c(0, OR_CAP)) +
    scale_x_discrete(position = "top") +
    scale_y_discrete(expand = expansion(add = 0.6)) +   # must match coord above
    labs(x = "Inc / replicon type", y = NULL) +
    theme_mge() +
    theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 14),
          axis.text.y = element_text(size = 13),
          legend.position = "right",
          legend.title = element_text(size = 12),  # Set legend title size to 12
          legend.text = element_text(size = 12),   # Set legend item labels size to 12
          plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 0))
  
  # ---- 7. Stitch: brackets | ST labels + grid --------------------------------
  p_fig9 <- (p_brace | p_enrichment) +
    plot_layout(widths = unit(c(panel_in, 1), c("in", "null"))) +
    plot_annotation(
      title    = "ST\u2013replicon enrichment",
      subtitle = paste0("Fisher's exact (one-tailed), BH-FDR < 0.05 | STs \u2265", MIN_ST_N,
                        " isolates | replicons \u2265", REPLICON_MIN_N,
                        " carriers | STs grouped by pathotype"),
      theme = theme(plot.title    = element_text(face = "bold", size = 14),
                    plot.subtitle = element_text(size = 12, colour = "grey30"))
    )
  
  save_fig(p_fig9, "Fig9_ST_replicon_enrichment",
           w = max(12, length(rep_order_enrich) * 0.5) + panel_in,
           h = max(6, n_rows * 0.35 + 2.5))
  
  write_csv(st_order_df %>% select(cg_label, pathotype, n_sig),
            file.path(OUT_DIR, "Fig9_ST_pathotype_row_order.csv"))
}
# =============================================================================
# FIGURE 10 — PLASMID REPLICON CO-OCCURRENCE NETWORK
# =============================================================================
message("\n=== Figure 10: Replicon co-occurrence network ===")



HUB_MIN <- 20  # still computed for hub_table/CSV export and reference, but no
# longer drives node colour -- see continuous scale below
LABEL_TOP_N <- 20  # only label the N most-connected nodes, to avoid clutter

# ST x replicon presence: does this ST have >= 1 isolate carrying this replicon
st_replicon_presence <- inc_long %>%
  filter(st %in% top_sts) %>%
  distinct(st, rep_type)

bipartite_mat <- st_replicon_presence %>%
  mutate(present = 1L) %>%
  pivot_wider(names_from = rep_type, values_from = present, values_fill = 0L) %>%
  column_to_rownames("st") %>%
  as.matrix()

bg   <- graph_from_incidence_matrix(bipartite_mat, weighted = NULL)
proj <- bipartite_projection(bg)
replicon_net <- proj$proj2   # proj1 = ST-ST graph (unused here), proj2 = replicon-replicon graph

V(replicon_net)$degree <- igraph::degree(replicon_net)
V(replicon_net)$hub    <- V(replicon_net)$degree >= HUB_MIN  # kept for CSV export only

hub_table <- tibble(
  replicon = V(replicon_net)$name,
  degree   = V(replicon_net)$degree,
  is_hub   = V(replicon_net)$hub
) %>% arrange(desc(degree))

write_csv(hub_table, file.path(OUT_DIR, "Replicon_network_degree_table.csv"))
message("  Saved: Replicon_network_degree_table.csv (degree range: ",
        min(hub_table$degree), "\u2013", max(hub_table$degree), ")")

# Only label the top LABEL_TOP_N most-connected nodes -- matches the
# reference figure's style (major hubs labelled, peripheral nodes bare) and
# keeps a dense network readable regardless of how many total nodes exist.
top_degree_cutoff <- hub_table %>% slice_head(n = LABEL_TOP_N) %>% pull(degree) %>% min()
V(replicon_net)$show_label <- V(replicon_net)$degree >= top_degree_cutoff

set.seed(42)  # reproducible force-directed layout across re-runs
p_network <- ggraph(replicon_net, layout = "fr") +
  geom_edge_link(aes(width = weight), colour = "grey75", alpha = 0.35) +
  scale_edge_width(range = c(0.15, 1.8), name = "Shared STs") +
  geom_node_point(aes(size = degree, colour = degree)) +
  scale_size_continuous(range = c(2, 12), name = "Degree", guide = "none") +
  # continuous colour scale by raw degree -- no arbitrary hub/peripheral cutoff
  scale_colour_viridis_c(option = "plasma", name = "Degree\n(connections)") +
  geom_node_text(aes(label = ifelse(show_label, name, "")), repel = TRUE,
                 size = 3.2, fontface = "bold", max.overlaps = 20) +
  labs(title = "Plasmid replicon co-occurrence network",
       subtitle = paste0("Edges = shared sequence types (ST \u2265", MIN_ST_N,
                         " isolates) | Node size/colour = degree (connectivity)")) +
  theme_void(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, colour = "grey30"),
        legend.position = "right")

save_fig(p_network, "Fig10_replicon_network", w = 8, h = 7)

# =============================================================================
# FIGURE 4b/4c + 8a/8b COMBINED COMPOSITE
# Panel layout: a = 4b (mobility class), b = 4c (replicon diversity),
#   stacked in a thinner left column; c = 8a + 8b (IS ridge + Inc bubble,
#   sharing the cg_label ST axis) as one wide right-hand panel
# =============================================================================
message("\n=== Combined composite: 4b/4c + 8a/8b ===")

# ── Left column: 4b stacked on top of 4c ─────────────────────────────────────
left_col <- (p_mobclass / p_div) +
  plot_layout(heights = c(1, 1))

# ── Right panel: 8a + 8b side by side (already built above) ─────────────────
# cg_label factor levels already match (row_order), so the y-axis lines up
combo_8ab <- (p_ridge_st | p_bubble_st) +
  plot_layout(widths = c(1, 0.9), guides = "collect") &
  theme(legend.position = "right")

# wrap_elements() freezes combo_8ab into a single taggable unit, so the
# outer tag_levels sees THREE leaves (left_col's two + this one), not four
fig4b4c_8ab_composite <- (left_col | wrap_elements(full = combo_8ab)) +
  plot_layout(widths = c(0.9, 2)) +
  composite_annot() + 
  plot_annotation(
    tag_levels = "A", 
    tag_suffix = ")"
  ) &
  theme(plot.tag = element_text(face = "bold", size = 16))

save_fig(fig4b4c_8ab_composite, "Fig4b4c_8ab_composite",
         w = 22, h = max(8, length(row_order) * 0.45 + 3))

# =============================================================================
  # SECTION 11 — STRUCTURAL VALIDATION OF HUB REPLICON CO-OCCURRENCE
  # (same-contig fusion vs. different-contig co-residence)
  # =============================================================================
message("\n=== Section 11: structural validation of replicon co-occurrence ===")
# UPDATE THIS PATH:
CONTIG_REPORT_FILE <- "all_contig_report.txt"

# How many of the network's strongest edges (by shared-ST weight) to
# validate. Keep this small and interpretable -- the paper validated one
# representative hub pair in depth; this validates the top N automatically.
N_PAIRS_TO_VALIDATE <- 20

if (!file.exists(CONTIG_REPORT_FILE)) {
  message("  CONTIG_REPORT_FILE not found at '", CONTIG_REPORT_FILE,
          "' -- skipping structural validation. Update the path above and rerun this section.")
} else {
  contig_report <- read_tsv(CONTIG_REPORT_FILE, show_col_types = FALSE) %>%
    rename(assembly = sample) %>%
    semi_join(meta, by = "assembly")
  
  # Per-contig replicon calls, long format: one row per (assembly, contig_id,
  # replicon) -- a contig with two replicons listed produces two rows here,
  # which is exactly what flags physical fusion in the check below.
  contig_rep_long <- contig_report %>%
    select(assembly, contig_id, rep_type = `rep_type(s)`) %>%
    filter(!is.na(rep_type), rep_type != "-") %>%
    separate_rows(rep_type, sep = ",") %>%
    mutate(rep_type = str_trim(rep_type))
  
  # Top N edges from the replicon co-occurrence network (Fig 10), ranked by
  # weight (number of shared STs) -- these are the specific hub-hub
  # relationships driving the dense core of that network, and the ones worth
  # actually validating structurally.
  top_edge_pairs <- igraph::as_data_frame(replicon_net, what = "edges") %>%
    arrange(desc(weight)) %>%
    slice_head(n = N_PAIRS_TO_VALIDATE) %>%
    rename(replicon_A = from, replicon_B = to, shared_STs = weight)
  
  message("  Validating top ", nrow(top_edge_pairs), " replicon pairs by network edge weight...")
  
  validate_pair <- function(replicon_A, replicon_B) {
    # Genomes carrying BOTH replicons anywhere (isolate-level presence,
    # already computed in rep_type_all from the Fig 4 section)
    carriers_A <- rep_type_all %>% filter(rep_type == replicon_A) %>% pull(assembly) %>% unique()
    carriers_B <- rep_type_all %>% filter(rep_type == replicon_B) %>% pull(assembly) %>% unique()
    both_present <- intersect(carriers_A, carriers_B)
    
    if (length(both_present) == 0) {
      return(tibble(n_isolates_both_present = 0L, n_fusion = 0L, n_coresident = 0L, pct_fusion = NA_real_))
    }
    
    per_genome <- contig_rep_long %>%
      filter(assembly %in% both_present, rep_type %in% c(replicon_A, replicon_B)) %>%
      group_by(assembly, contig_id) %>%
      summarise(has_A = replicon_A %in% rep_type, has_B = replicon_B %in% rep_type, .groups = "drop") %>%
      group_by(assembly) %>%
      summarise(fused = any(has_A & has_B), .groups = "drop")  # TRUE if any single contig carries both
    
    tibble(
      n_isolates_both_present = length(both_present),
      n_fusion     = sum(per_genome$fused, na.rm = TRUE),
      n_coresident = sum(!per_genome$fused, na.rm = TRUE),
      pct_fusion   = round(100 * mean(per_genome$fused, na.rm = TRUE), 1)
    )
  }
  
  structural_validation <- top_edge_pairs %>%
    rowwise() %>%
    mutate(validate_pair(replicon_A, replicon_B)) %>%
    ungroup()
  
  write_csv(structural_validation, file.path(OUT_DIR, "Hub_replicon_structural_validation.csv"))
  
  overall_pct_fusion <- round(100 * sum(structural_validation$n_fusion, na.rm = TRUE) /
                                sum(structural_validation$n_fusion + structural_validation$n_coresident, na.rm = TRUE), 1)
  
  message("  Saved: Hub_replicon_structural_validation.csv (", nrow(structural_validation), " pairs validated)")
  message("  Overall: ", overall_pct_fusion, "% of co-occurring genome-pairs show same-contig fusion; ",
          100 - overall_pct_fusion, "% show independent, different-contig co-residence")
  
}


# =============================================================================
# SUMMARY STATISTICS (data export, not a figure)
# =============================================================================
message("\n=== Writing summary statistics ===")

summary_stats <- meta %>%
  select(assembly, pathotype) %>%
  left_join(plasmid_load %>% select(assembly, n_plasmids), by = "assembly") %>%
  left_join(phage_per_iso %>% select(assembly, n_prophages, total_phage_bp), by = "assembly") %>%
  left_join(ise %>% select(assembly, IS_total, IS_complete, IS26_count), by = "assembly") %>%
  group_by(pathotype) %>%
  summarise(
    n_isolates       = n(),
    median_plasmids  = median(n_plasmids, na.rm = TRUE),
    median_prophages = median(n_prophages, na.rm = TRUE),
    median_phage_kbp = median(total_phage_bp / 1000, na.rm = TRUE),
    median_IS_total  = median(IS_total, na.rm = TRUE),
    median_IS26      = median(IS26_count, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(summary_stats, file.path(OUT_DIR, "MGE_summary_statistics.csv"))
message("  Saved: MGE_summary_statistics.csv")

# =============================================================================
# FIGURE 11 — AMR CARGO BY REPLICON
# (AMRFinderPlus x MOB-suite contig report x mob_typer)
# Which resistance genes ride on which plasmid replicon, and with what mobility.
# Reuses meta / mob_typer / rep_type_all / theme_mge / save_fig / OUT_DIR
# already built above -- no re-loading.
# =============================================================================
message("\n=== Figure 11: AMR cargo by replicon ===")

# ── Paths / config — UPDATE THESE ─────────────────────────────────────────────
AMRFINDER_FILE <- "all_amrfinder_results.tsv"
# CONTIG_REPORT_FILE is already defined in Section 11 above; reused here.

# Cargo scope: "amr" = acquired AMR genes only (recommended for the plasmid
# question); "amr_metal" = also keep STRESS/METAL (mercury operon etc.).
CARGO_SCOPE <- "amr"      # "amr" or "amr_metal"

# Focus genes for the headline carbapenemase/ESBL-by-replicon summary.
CARBAPENEMASE_RE <- "blaNDM|blaKPC|blaOXA-48|blaOXA-181|blaOXA-232|blaVIM|blaIMP"
ESBL_RE          <- "blaCTX-M|blaSHV-(12|2A)|blaTEM-(?!1\\b)"  # review before trusting

# ── Load AMRFinder ────────────────────────────────────────────────────────────
amr <- read_tsv(AMRFINDER_FILE, show_col_types = FALSE) %>%
  rename(assembly     = Name,
         contig_full  = `Contig id`,
         gene         = `Element symbol`,
         gene_name    = `Element name`,
         elem_type    = Type,
         elem_subtype = Subtype,
         drug_class   = Class,
         subclass     = Subclass) %>%
  mutate(contig = str_extract(contig_full, "^\\S+")) %>%   # bare accession
  semi_join(meta, by = "assembly")

message("  AMRFinder: ", nrow(amr), " gene rows across ",
        n_distinct(amr$assembly), " assemblies")

# ── Filter to chosen cargo scope; ALWAYS drop chromosomal point mutations ─────
amr_cargo <- amr %>%
  filter(elem_subtype != "POINT") %>%
  { if (CARGO_SCOPE == "amr")
    filter(., elem_type == "AMR")
    else
      filter(., elem_type %in% c("AMR", "STRESS")) }

message("  After scope='", CARGO_SCOPE, "' filter: ", nrow(amr_cargo), " gene rows")

# ── contig report -> contig -> cluster/replicon/molecule ──────────────────────
contig_map <- read_tsv(CONTIG_REPORT_FILE, show_col_types = FALSE) %>%
  rename(assembly = sample) %>%
  semi_join(meta, by = "assembly") %>%
  mutate(contig   = str_extract(contig_id, "^\\S+"),
         rep_type = `rep_type(s)`) %>%
  select(assembly, contig, molecule_type, primary_cluster_id, rep_type)

# ── Join #1: gene -> contig -> molecule/replicon ──────────────────────────────
amr_located <- amr_cargo %>%
  left_join(contig_map, by = c("assembly", "contig")) %>%
  mutate(location = case_when(
    is.na(molecule_type)          ~ "unmapped",
    molecule_type == "chromosome" ~ "chromosome",
    TRUE                          ~ "plasmid"))

loc_tab <- amr_located %>% count(location)
message("  Gene location split: ",
        paste(loc_tab$location, loc_tab$n, sep = "=", collapse = ", "))
if (sum(amr_located$location == "plasmid") == 0)
  warning("No genes mapped to plasmids -- check contig IDs match between ",
          "AMRFinder and the mob_recon contig report.")

# ── Join #2: plasmid genes -> mobility (via cluster, from mob_typer) ───────────
cluster_mobility <- mob_typer %>%
  transmute(assembly,
            primary_cluster_id = as.character(primary_cluster_id),
            mobility = predicted_mobility) %>%
  distinct()

amr_plasmid <- amr_located %>%
  filter(location == "plasmid") %>%
  mutate(primary_cluster_id = as.character(primary_cluster_id)) %>%
  left_join(cluster_mobility, by = c("assembly", "primary_cluster_id")) %>%
  separate_rows(rep_type, sep = ",") %>%
  mutate(rep_type = str_trim(rep_type)) %>%
  filter(!is.na(rep_type), rep_type != "-")

n_na_mob <- sum(is.na(amr_plasmid$mobility))
if (n_na_mob > 0)
  message("  Note: ", n_na_mob, " plasmid-gene rows have NA mobility ",
          "(contig had primary_cluster_id = '-', i.e. unclustered fragment)")

# ── Master export: every plasmid-borne gene with replicon + mobility ──────────
write_csv(amr_plasmid %>%
            select(assembly, gene, gene_name, drug_class, subclass,
                   contig, primary_cluster_id, rep_type, mobility),
          file.path(OUT_DIR, "AMR_gene_by_replicon.csv"))
message("  Saved: AMR_gene_by_replicon.csv")

amr_located %>%
  count(gene, location) %>%
  pivot_wider(names_from = location, values_from = n, values_fill = 0) %>%
  write_csv(file.path(OUT_DIR, "AMR_gene_location_split.csv"))
message("  Saved: AMR_gene_location_split.csv")

# ── Headline summary: carbapenemase / ESBL carriage by replicon ───────────────
replicon_carriers <- rep_type_all %>% distinct(assembly, rep_type) %>%
  count(rep_type, name = "n_isolates_with_replicon")

flagged <- amr_plasmid %>%
  mutate(is_carbapenemase = str_detect(gene, CARBAPENEMASE_RE),
         is_esbl          = str_detect(gene, ESBL_RE)) %>%
  group_by(rep_type) %>%
  summarise(n_isolates_carb = n_distinct(assembly[is_carbapenemase]),
            n_isolates_esbl = n_distinct(assembly[is_esbl]),
            .groups = "drop") %>%
  left_join(replicon_carriers, by = "rep_type") %>%
  mutate(pct_carb = round(100 * n_isolates_carb / n_isolates_with_replicon, 1),
         pct_esbl = round(100 * n_isolates_esbl / n_isolates_with_replicon, 1)) %>%
  arrange(desc(n_isolates_carb))

write_csv(flagged, file.path(OUT_DIR, "Replicon_carbapenemase_ESBL_summary.csv"))
message("  Saved: Replicon_carbapenemase_ESBL_summary.csv")

# ── Figure: top resistance genes x replicon ───────────────────────────────────
top_genes <- amr_plasmid %>% count(gene, sort = TRUE) %>%
  slice_head(n = 20) %>% pull(gene)
top_reps  <- amr_plasmid %>% count(rep_type, sort = TRUE) %>%
  slice_head(n = 15) %>% pull(rep_type)

cargo_bubble <- amr_plasmid %>%
  filter(gene %in% top_genes, rep_type %in% top_reps) %>%
  distinct(assembly, gene, rep_type) %>%
  count(gene, rep_type, name = "n_iso") %>%
  left_join(replicon_carriers, by = "rep_type") %>%
  mutate(pct      = 100 * n_iso / n_isolates_with_replicon,
         gene     = factor(gene, levels = rev(top_genes)),
         rep_type = factor(rep_type, levels = top_reps))

p_cargo <- ggplot(cargo_bubble, aes(rep_type, gene, size = pct, colour = pct)) +
  geom_point(alpha = 0.85) +
  scale_size_continuous(name = "% of replicon\ncarriers", range = c(1, 11)) +
  scale_colour_viridis_c(option = "plasma", name = "% of replicon\ncarriers") +
  scale_x_discrete(position = "top") +
  labs(title = "Resistance gene cargo by plasmid replicon",
       x = "Inc / replicon type", y = "Resistance gene") +
  theme_mge() +
  theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 12),
        legend.position = "right")

save_fig(p_cargo, "Fig11_AMR_cargo_by_replicon",
         w = max(9, length(top_reps) * 0.6 + 3),
         h = max(6, length(top_genes) * 0.35 + 2))

message("=== Figure 11: AMR cargo by replicon done ===")


# =============================================================================
# FIGURE 12 — AMRFinder vs Kleborate reconciliation (genome-level) + location
# Continues directly after Figure 11. Reuses: amr, amr_located, meta, OUT_DIR.
#
# PURPOSE: Kleborate and AMRFinder both call AMR genes; this checks they agree
# at the GENOME level, and explains any "vanishing" of a gene in the plasmid
# figure (e.g. CTX-M-15) as a localisation effect (chromosome / unmapped)
# rather than a tool disagreement.
# =============================================================================
message("\n=== Figure 12: AMRFinder vs Kleborate reconciliation ===")

# ── 1. AMRFinder genome-level gene presence (ALL locations, pre-plasmid) ──────
amr_genome <- amr %>%
  distinct(assembly, gene) %>%
  mutate(present = 1L)

# ── 2. Kleborate genome-level gene presence ───────────────────────────────────
# Kleborate stores ACQUIRED AMR genes in columns suffixed "_acquired"
# (agly_acquired, bla_esbl_acquired, bla_carb_acquired, ...). We select ONLY
# those: this deliberately excludes num_resistance_genes (a numeric count that
# breaks pivot_longer) and bla_chr (intrinsic chromosomal SHV, not acquired).
# Each cell lists genes semicolon/comma-separated, sometimes with a trailing
# "*" (partial) or "^" (truncated).
kleborate_amr_cols <- names(meta)[str_detect(names(meta), "_acquired$")]

message("  Kleborate acquired-AMR columns used: ",
        if (length(kleborate_amr_cols)) paste(kleborate_amr_cols, collapse = ", ")
        else "NONE -- check your Kleborate column names with names(meta)")

kleb_genome <- meta %>%
  select(assembly, all_of(kleborate_amr_cols)) %>%
  mutate(across(all_of(kleborate_amr_cols), as.character)) %>%   # force char: avoids type-mix error
  pivot_longer(-assembly, values_to = "gene_raw", names_to = "kleb_col") %>%
  filter(!is.na(gene_raw), !gene_raw %in% c("-", "", "0")) %>%
  separate_rows(gene_raw, sep = ";|,") %>%
  mutate(gene_kleb = str_trim(gene_raw),
         gene_kleb = str_remove_all(gene_kleb, "[*^?]"),   # strip truncation/partial marks
         gene_norm = str_remove(gene_kleb, "^bla")) %>%     # drop bla prefix to match AMRFinder
  filter(gene_kleb != "") %>%
  distinct(assembly, gene_norm)

# normalise AMRFinder names the same way for matching
amr_norm <- amr_genome %>%
  mutate(gene_norm = str_remove(gene, "^bla")) %>%
  distinct(assembly, gene_norm)

# ── 3. Per-gene prevalence, both tools, side by side ──────────────────────────
amr_prev  <- amr_norm  %>% count(gene_norm, name = "n_amrfinder")
kleb_prev <- kleb_genome %>% count(gene_norm, name = "n_kleborate")

prev_compare <- full_join(amr_prev, kleb_prev, by = "gene_norm") %>%
  mutate(across(c(n_amrfinder, n_kleborate), ~replace_na(., 0L)),
         diff = n_amrfinder - n_kleborate) %>%
  arrange(desc(pmax(n_amrfinder, n_kleborate)))

write_csv(prev_compare, file.path(OUT_DIR, "AMRfinder_vs_Kleborate_prevalence.csv"))
message("  Saved: AMRfinder_vs_Kleborate_prevalence.csv")
message("  Genes where tools disagree by >5 isolates: ",
        sum(abs(prev_compare$diff) > 5, na.rm = TRUE))

# ── 4. Genome-level (Kleborate) prevalence vs plasmid localisation split ──────
# ties Kleborate prevalence to the chromosome/plasmid/unmapped split so the
# manuscript sentence writes itself: "prevalent overall, but mostly chromosomal"
loc_by_gene <- amr_located %>%
  mutate(gene_norm = str_remove(gene, "^bla")) %>%
  count(gene_norm, location) %>%
  pivot_wider(names_from = location, values_from = n, values_fill = 0)

gene_context <- kleb_prev %>%
  left_join(loc_by_gene, by = "gene_norm") %>%
  arrange(desc(n_kleborate))

write_csv(gene_context, file.path(OUT_DIR, "Gene_prevalence_vs_location.csv"))
message("  Saved: Gene_prevalence_vs_location.csv")

# console look at the key ESBL / carbapenemase genes
message("  --- CTX-M / NDM / KPC / OXA / SHV context (Kleborate n vs location) ---")
gene_context %>%
  filter(str_detect(gene_norm, "CTX-M|NDM|KPC|OXA|SHV")) %>%
  print(n = 50)

# ── 5. Scatter: Kleborate vs AMRFinder genome-level prevalence ────────────────
p_reconcile <- prev_compare %>%
  filter(n_amrfinder > 0 | n_kleborate > 0) %>%
  ggplot(aes(n_kleborate, n_amrfinder)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.6, size = 2, colour = "#2471A3") +
  ggrepel::geom_text_repel(
    data = ~ dplyr::filter(.x, abs(diff) > 5 |
                             stringr::str_detect(gene_norm, "CTX-M|NDM|KPC|OXA-48")),
    aes(label = gene_norm), size = 3, max.overlaps = 20) +
  labs(title = "Genome-level AMR gene prevalence: AMRFinder vs Kleborate",
       subtitle = "Points on the dashed line agree; off-line = tool/naming difference",
       x = "Kleborate (n isolates)", y = "AMRFinder (n isolates)") +
  theme_mge()

save_fig(p_reconcile, "Fig12_AMRfinder_vs_Kleborate", w = 8, h = 7)

message("=== Figure 12: reconciliation done ===")

# =============================================================================
# AMR_gene_by_replicon.csv  —  four complementary visualizations
#   V1  Gene x replicon, coloured by dominant mobility
#   V2  Co-occurrence: genes sharing a physical plasmid contig (network)
#   V3  Spotlight: key clinical genes (carbapenemase / colistin / ESBL)
#   V4  Sankey / alluvial: gene -> replicon -> mobility flow
# Continues the main script; reuses OUT_DIR, theme_mge, save_fig,
# PATHOTYPE_COLS. Standalone-safe: reads the CSV if amr_plasmid isn't around.
# =============================================================================
message("\n=== AMR cargo: four visualizations ===")

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(readr); library(tidyr)
  library(stringr); library(forcats); library(tibble)
})

AMR_BY_REP_CSV <- file.path(OUT_DIR, "AMR_gene_by_replicon.csv")

cargo <- if (exists("amr_plasmid")) {
  amr_plasmid %>% select(assembly, gene, drug_class, subclass,
                         contig, primary_cluster_id, rep_type, mobility)
} else {
  read_csv(AMR_BY_REP_CSV, show_col_types = FALSE)
}

# tidy mobility to a fixed order + colour
MOB_LEVELS <- c("conjugative", "mobilizable", "non-mobilizable", "unknown")
MOB_COLS2  <- c(conjugative = "#C0392B", mobilizable = "#E67E22",
                "non-mobilizable" = "#2471A3", unknown = "#95A5A6")
cargo <- cargo %>%
  mutate(mobility = ifelse(is.na(mobility) | mobility == "", "unknown", mobility),
         mobility = factor(mobility, levels = MOB_LEVELS))

# strip "bla" for tidier gene labels on plots
cargo <- cargo %>% mutate(gene_lab = str_remove(gene, "^bla"))

# =============================================================================
# V1 — Gene x replicon, coloured by DOMINANT mobility, sized by n isolates
# =============================================================================
message("  V1: gene x replicon x mobility")

top_genes_v1 <- cargo %>% distinct(assembly, gene_lab) %>%
  count(gene_lab, sort = TRUE) %>% slice_head(n = 25) %>% pull(gene_lab)
top_reps_v1  <- cargo %>% distinct(assembly, rep_type) %>%
  count(rep_type, sort = TRUE) %>% slice_head(n = 15) %>% pull(rep_type)

v1_df <- cargo %>%
  filter(gene_lab %in% top_genes_v1, rep_type %in% top_reps_v1) %>%
  group_by(gene_lab, rep_type) %>%
  summarise(n_iso = n_distinct(assembly),
            # dominant mobility = most common mobility for this gene-replicon cell
            mobility = names(sort(table(mobility), decreasing = TRUE))[1],
            .groups = "drop") %>%
  mutate(mobility = factor(mobility, levels = MOB_LEVELS),
         gene_lab = factor(gene_lab, levels = rev(top_genes_v1)),
         rep_type = factor(rep_type, levels = top_reps_v1))

p_v1 <- ggplot(v1_df, aes(rep_type, gene_lab, size = n_iso, colour = mobility)) +
  geom_point(alpha = 0.9) +
  scale_size_continuous(name = "Isolates (n)", range = c(2, 11)) +
  scale_colour_manual(values = MOB_COLS2, name = "Dominant\nmobility", drop = FALSE) +
  scale_x_discrete(position = "top") +
  labs(title = "AMR gene cargo by replicon, coloured by plasmid mobility",
       x = "Inc / replicon type", y = "Resistance gene") +
  theme_mge() +
  theme(axis.text.x = element_text(angle = 40, hjust = 0, size = 12),
        legend.position = "right")

save_fig(p_v1, "FigV1_gene_replicon_mobility",
         w = max(10, length(top_reps_v1) * 0.7 + 4),
         h = max(7, length(top_genes_v1) * 0.35 + 2))

# =============================================================================
# V2 — Co-occurrence network: genes sharing a physical plasmid CONTIG
#      (edge = number of plasmids on which the two genes co-occur)
# =============================================================================
message("  V2: gene-gene co-occurrence on shared plasmid contigs")

suppressPackageStartupMessages({ library(igraph); library(ggraph) })

# unique gene set per physical molecule (assembly + contig)
mol_genes <- cargo %>%
  distinct(assembly, contig, gene_lab)

# all within-molecule gene pairs
pair_counts <- mol_genes %>%
  group_by(assembly, contig) %>%
  filter(n() >= 2) %>%                      # need >=2 genes to form a pair
  summarise(pairs = list(as.data.frame(t(combn(sort(unique(gene_lab)), 2)),
                                       stringsAsFactors = FALSE)),
            .groups = "drop") %>%
  pull(pairs) %>% bind_rows()

if (nrow(pair_counts) > 0) {
  edges <- pair_counts %>%
    rename(from = V1, to = V2) %>%
    count(from, to, name = "weight") %>%
    filter(weight >= 2)                     # keep pairs seen on >=2 plasmids
  
  node_freq <- mol_genes %>% count(gene_lab, name = "n_plasmids")
  
  g <- graph_from_data_frame(edges, directed = FALSE,
                             vertices = node_freq %>% filter(gene_lab %in%
                                                               unique(c(edges$from, edges$to))))
  V(g)$deg <- igraph::degree(g)
  
  set.seed(42)
  p_v2 <- ggraph(g, layout = "fr") +
    geom_edge_link(aes(width = weight), colour = "grey70", alpha = 0.5) +
    scale_edge_width(range = c(0.3, 3), name = "Plasmids\nshared") +
    geom_node_point(aes(size = n_plasmids, colour = deg)) +
    scale_size_continuous(range = c(3, 12), name = "Plasmids\ncarrying gene") +
    scale_colour_viridis_c(option = "plasma", name = "Co-occurring\npartners") +
    geom_node_text(aes(label = name), repel = TRUE, size = 3.2, fontface = "bold",
                   max.overlaps = 30) +
    labs(title = "Resistance genes co-occurring on the same plasmid",
         subtitle = "Edge = # plasmids on which two genes ride the same contig (>=2)") +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 10, colour = "grey30"),
          legend.position = "right")
  
  save_fig(p_v2, "FigV2_gene_cooccurrence_network", w = 10, h = 8)
} else {
  message("    (no gene pairs co-occur on >=2 plasmids -- skipping V2)")
}

# =============================================================================
# V3 — Spotlight: key clinical genes only (carbapenemase / colistin / ESBL)
# =============================================================================
message("  V3: clinical spotlight genes")

SPOTLIGHT_RE <- "NDM|KPC|OXA-48|OXA-181|OXA-232|VIM|IMP|mcr|CTX-M"

v3_df <- cargo %>%
  filter(str_detect(gene_lab, regex(SPOTLIGHT_RE, ignore_case = TRUE))) %>%
  group_by(gene_lab, rep_type, mobility) %>%
  summarise(n_iso = n_distinct(assembly), .groups = "drop") %>%
  mutate(gene_lab = fct_reorder(gene_lab, n_iso, sum))

if (nrow(v3_df) > 0) {
  p_v3 <- ggplot(v3_df, aes(n_iso, gene_lab, fill = mobility)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    facet_wrap(~ rep_type, nrow = 1, scales = "free_x") +
    scale_fill_manual(values = MOB_COLS2, name = "Mobility", drop = FALSE) +
    labs(title = "Priority resistance genes: replicon and mobility",
         subtitle = "Carbapenemases, colistin (mcr) and CTX-M ESBLs by plasmid replicon",
         x = "Isolates (n)", y = NULL) +
    theme_mge() +
    theme(strip.text = element_text(face = "bold", size = 10),
          legend.position = "right",
          panel.spacing = unit(0.6, "lines"))
  
  save_fig(p_v3, "FigV3_spotlight_genes",
           w = max(12, n_distinct(v3_df$rep_type) * 2 + 2), h = 6)
} else {
  message("    (no spotlight genes present -- skipping V3)")
}

# =============================================================================
# V4 — Alluvial / Sankey: gene -> replicon -> mobility
#      (ggalluvial; falls back to a message if not installed)
# =============================================================================
message("  V4: gene -> replicon -> mobility alluvial")

have_alluvial <- requireNamespace("ggalluvial", quietly = TRUE)
if (!have_alluvial) {
  message("    ggalluvial not installed -- run install.packages('ggalluvial') for V4. Skipping.")
} else {
  library(ggalluvial)
  
  # keep it legible: top genes only, distinct isolate flows
  top_genes_v4 <- cargo %>% distinct(assembly, gene_lab) %>%
    count(gene_lab, sort = TRUE) %>% slice_head(n = 15) %>% pull(gene_lab)
  
  v4_df <- cargo %>%
    filter(gene_lab %in% top_genes_v4) %>%
    distinct(assembly, gene_lab, rep_type, mobility) %>%
    count(gene_lab, rep_type, mobility, name = "freq")
  
  p_v4 <- ggplot(v4_df,
                 aes(axis1 = gene_lab, axis2 = rep_type, axis3 = mobility, y = freq)) +
    geom_alluvium(aes(fill = mobility), alpha = 0.7, width = 1/3) +
    geom_stratum(width = 1/3, fill = "grey95", colour = "grey40") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    scale_x_discrete(limits = c("Gene", "Replicon", "Mobility"),
                     expand = c(0.10, 0.05)) +
    scale_fill_manual(values = MOB_COLS2, name = "Mobility", drop = FALSE) +
    labs(title = "Flow of resistance genes to replicon and mobility class",
         y = "Isolates (n)") +
    theme_mge() +
    theme(legend.position = "right",
          panel.grid.major.x = element_blank())
  
  save_fig(p_v4, "FigV4_gene_replicon_mobility_sankey",
           w = 12, h = max(8, length(top_genes_v4) * 0.5 + 2))
}

message("=== AMR cargo visualizations done ===")
# =============================================================================
# DONE
# =============================================================================
message("\n========================================")
message("  MGE analysis complete! Output: ", OUT_DIR)
list.files(OUT_DIR, pattern = "\\.png$") %>% walk(~ message("    ", .x))
message("========================================\n")