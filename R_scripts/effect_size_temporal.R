#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# R equivalent of the Python effect-size forest plot + drug-class dumbbell
# section. Reads the SAME two inputs as the Python script:
#   1) metadata_with_pathotype_cg.tsv  (Kleborate output + metadata)
#   2) the Kleborate hAMRonization AMR report (CARD hits)
#
# Packages used (install once):
#   install.packages(c("tidyverse", "effectsize", "ggprism", "ggalt", "scales"))
#

library(tidyverse)
library(effectsize)
library(ggprism)
library(scales)

# ------------------------------------------------------------------
# CONFIG -- mirrors the Python script's PERIOD_BINS / PERIOD_LABELS /
# PERIOD_COLORS / FIXED_CLASS_COLORS exactly, so results and colors
# line up across both pipelines.
# ------------------------------------------------------------------
INPUT_FILE          <- "Results/Kleborate_analysis/Merged_kleborate_metadata.tsv"
HAMRONIZATION_FILE   <- "klebsiella_pneumo_complex_hAMRonization_output.txt"   # set to your actual path
OUT_DIR              <- "Results/Temporal_dynamics"
dir.create(OUT_DIR, showWarnings = FALSE)

PERIOD_LABELS <- c("Before 2010", "2010-2019", "2020 onwards")

PERIOD_COLORS <- c(
  "Before 2010"   = "#4472A8",
  "2010-2019"     = "#F0C27B",
  "2020 onwards"  = "#B23A48"
)

FIXED_CLASS_COLORS <- c("Carbapenem" = "#E41A1C")

DB_COLUMN <- "Reference_database_name"
DB_VALUE  <- "card"

# ------------------------------------------------------------------
# LOAD + PREP -- same period binning as PERIOD_BINS = [-Inf, 2009, 2019, Inf]
# ------------------------------------------------------------------
df <- read_tsv(INPUT_FILE, show_col_types = FALSE) %>%
  mutate(
    period = case_when(
      collection_year <= 2009 ~ PERIOD_LABELS[1],
      collection_year <= 2019 ~ PERIOD_LABELS[2],
      TRUE                    ~ PERIOD_LABELS[3]
    ),
    period = factor(period, levels = PERIOD_LABELS)
  )

cat("Strains per period:\n")
print(table(df$period))

# num_resistance_genes / resistance_score are assumed already present in
# this TSV (as in the Python script's fallback logic) -- add equivalent
# derivation here if your export doesn't already have them.

# ------------------------------------------------------------------
# CARD drug-class attachment from the hAMRonization file -- same three
# filters as the Python _load_card_hits(): CARD database only, identity/
# coverage filter (0 = off, matches Python default), non-"-" Drug_class.
# ------------------------------------------------------------------
clean_drug_class_label <- function(raw) {
  s <- str_trim(raw)
  s <- str_remove(s, regex("\\s+antibiotic$", ignore_case = TRUE))
  str_to_sentence(s)
}

hamr <- read_tsv(HAMRONIZATION_FILE, show_col_types = FALSE)

card_hits <- hamr %>%
  filter(str_to_lower(str_trim(.data[[DB_COLUMN]])) == DB_VALUE) %>%
  mutate(
    drug_class_clean = clean_drug_class_label(Drug_class)
  ) %>%
  filter(!drug_class_clean %in% c("", "-"), !is.na(drug_class_clean)) %>%
  rename(assembly = Input_file_name)

cat(sprintf("hAMRonization: kept %d CARD hits with a real drug class\n", nrow(card_hits)))

class_wide <- card_hits %>%
  distinct(assembly, drug_class_clean) %>%
  mutate(present = TRUE) %>%
  pivot_wider(names_from = drug_class_clean, values_from = present, values_fill = FALSE)

df <- df %>%
  left_join(class_wide, by = "assembly") %>%
  mutate(across(any_of(unique(card_hits$drug_class_clean)), ~replace_na(., FALSE)))

class_cols <- unique(card_hits$drug_class_clean)

# ----------------------------------------------------------------------
# PART 1: Effect-size forest plot
#   effectsize::rank_biserial() computes r AND its CI in one call --
#   this replaces the entire hand-rolled bootstrap loop from the Python
#   version. p-value comes from a companion wilcox.test().
# ----------------------------------------------------------------------
compute_effect_size_table <- function(df, metrics = c("Number of ARGs" = "num_resistance_genes",
                                                      "AMR score" = "resistance_score")) {
  comparisons <- list(
    c(PERIOD_LABELS[1], PERIOD_LABELS[2]),
    c(PERIOD_LABELS[2], PERIOD_LABELS[3]),
    c(PERIOD_LABELS[1], PERIOD_LABELS[3])
  )
  comparison_labels <- c(
    paste(PERIOD_LABELS[1], "→", PERIOD_LABELS[2]),
    paste(PERIOD_LABELS[2], "→", PERIOD_LABELS[3]),
    paste(PERIOD_LABELS[1], "→", PERIOD_LABELS[3], "(net)")
  )
  
  results <- list()
  k <- 1
  for (metric_label in names(metrics)) {
    col <- metrics[[metric_label]]
    for (i in seq_along(comparisons)) {
      p1 <- comparisons[[i]][1]; p2 <- comparisons[[i]][2]
      v1 <- df %>% filter(period == p1) %>% pull(!!col) %>% na.omit()
      v2 <- df %>% filter(period == p2) %>% pull(!!col) %>% na.omit()
      if (length(v1) == 0 || length(v2) == 0) next
      
      # rank_biserial() with a formula interface; sign convention set so
      # r > 0 means the later period (v2) is higher -- matches the
      # Python script's flipped-sign convention for readability.
      rb <- rank_biserial(x = v2, y = v1, ci = 0.95)
      wt <- wilcox.test(v2, v1, exact = FALSE)
      
      results[[k]] <- tibble(
        metric = metric_label,
        comparison = comparison_labels[i],
        n1 = length(v1), n2 = length(v2),
        r = rb$r_rank_biserial,
        ci_lo = rb$CI_low,
        ci_hi = rb$CI_high,
        p = wt$p.value
      )
      k <- k + 1
    }
  }
  bind_rows(results) %>%
    mutate(
      stars = case_when(
        p < 0.0001 ~ "****",
        p < 0.001  ~ "***",
        p < 0.01   ~ "**",
        p < 0.05   ~ "*",
        TRUE       ~ "ns"
      ),
      p_exact = scales::scientific(p, digits = 2)
    )
}

es_table <- compute_effect_size_table(df)

write_csv(es_table, file.path(OUT_DIR, "amr_effect_size_table.csv"))
cat("\nEffect size table (exact statistics for supplementary):\n")
print(es_table %>% select(metric, comparison, n1, n2, r, ci_lo, ci_hi, p_exact))

metric_colors <- c("Number of ARGs" = "#2A78D6", "AMR score" = "#EB6834")

es_table <- es_table %>%
  mutate(
    comparison = factor(comparison, levels = rev(unique(comparison))),
    label = sprintf("%+.2f %s", r, stars),
    dodge = if_else(metric == names(metric_colors)[1], -0.15, 0.15)
  )

# Dynamic xlim: pad the ACTUAL CI range instead of a hardcoded window --
# a hardcoded window clips labels whenever the real data's CI extends
# past it (this was cutting off "+0.79 ****" at the top).
data_lo <- min(es_table$ci_lo)
data_hi <- max(es_table$ci_hi)
data_range <- data_hi - data_lo
xlim_lo <- data_lo - data_range * 0.08
xlim_hi <- data_hi + data_range * 0.30  # extra room for label text on the right

forest_plot <- ggplot(es_table, aes(x = r, y = as.numeric(comparison) + dodge, color = metric)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.12, linewidth = 0.9) +
  geom_point(size = 3.2, shape = 21, fill = "white", stroke = 1.4) +
  geom_text(aes(x = ci_hi + 0.03, label = label), hjust = 0, size = 3.6, fontface = "bold",
            show.legend = FALSE) +
  scale_color_manual(values = metric_colors, name = NULL) +
  scale_y_continuous(breaks = seq_along(levels(es_table$comparison)),
                     labels = levels(es_table$comparison)) +
  coord_cartesian(xlim = c(xlim_lo, xlim_hi)) +
  labs(
    #title = "Effect size of temporal change in resistance burden",
    x = "Effect size (rank-biserial r), 95% CI",
    y = NULL
  ) +
  theme_prism(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    legend.position = c(0.78, 0.5),
    legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.text = element_text(face = "bold")
  )

ggsave(file.path(OUT_DIR, "amr_effect_size_forest.png"), forest_plot,
       width = 7.5, height = 5, dpi = 300, bg = "white")

# ----------------------------------------------------------------------
# PART 2: Three-point drug-class dumbbell, ALL classes, using ggalt's
# geom_dumbbell() twice per class (period1->2, period2->3) so the middle
# period's overshoot stays visible -- same fix as the Python version.
# ----------------------------------------------------------------------
class_period_pct <- df %>%
  select(period, all_of(class_cols)) %>%
  pivot_longer(-period, names_to = "drug_class", values_to = "present") %>%
  group_by(period, drug_class) %>%
  summarise(pct = mean(present, na.rm = TRUE) * 100, .groups = "drop") %>%
  pivot_wider(names_from = period, values_from = pct) %>%
  rename(before = !!PERIOD_LABELS[1], mid = !!PERIOD_LABELS[2], after = !!PERIOD_LABELS[3]) %>%
  arrange(drug_class)

n_classes <- nrow(class_period_pct)
fig_height <- max(6, 0.42 * n_classes + 1.5)

class_period_pct <- class_period_pct %>%
  mutate(drug_class = factor(drug_class, levels = rev(sort(unique(drug_class)))))

class_period_pct <- class_period_pct %>%
  mutate(
    spread = pmax(before, mid, after) - pmin(before, mid, after),
    combo_label = case_when(
      abs(mid - before) < 3 & abs(mid - after) < 3 ~ sprintf("%.0f\u2192%.0f%%", before, after),
      TRUE ~ sprintf("%.0f\u2192%.0f\u2192%.0f%%", before, mid, after)
    ),
    label_x = pmax(before, mid, after)
  )

# Tight clusters (spread < 22, matching the Python threshold): separate
# before/mid/after labels would visually collide at this font size, so
# fold them into ONE compact arrow label placed right of the rightmost
# point instead.
tight <- class_period_pct %>% filter(spread < 22)
# Wide spreads: separate labels are fine, but they must sit ABOVE the
# connecting line (vjust pushes them up) rather than centered on it,
# which was causing the line to visually cross through the text.
wide  <- class_period_pct %>% filter(spread >= 22)

# NOTE: for two specific classes (Fluoroquinolone, Third-generation
# cephalosporin) the "mid" value sits close to "after" (within ~9pp),
# so the mid-label (vjust = -1, centered on x = mid) and the after-label
# (vjust = -1, hjust = -0.2, anchored at x = after) end up overlapping
# ("73%<->82%" / "79%<->88%" collide in the rendered figure). Only these
# two rows get a taller vjust to lift the mid-label clear of the
# after-label; every other class keeps the original vjust = -1.
overlap_classes <- c("Fluoroquinolone", "Third-generation cephalosporin")
wide <- wide %>%
  mutate(mid_label_vjust = if_else(as.character(drug_class) %in% overlap_classes, -2.4, -1))

# Dummy invisible layer purely to generate a mapped period legend (the
# real dots above use fixed, unmapped colors so they don't auto-legend).
# alpha = 0 hides the points; guide_legend(override.aes) restores full
# opacity/size in the legend swatches only.
period_dummy <- class_period_pct %>%
  select(drug_class, before, mid, after) %>%
  pivot_longer(-drug_class, names_to = "period_key", values_to = "value") %>%
  mutate(period = factor(
    recode(period_key, before = PERIOD_LABELS[1], mid = PERIOD_LABELS[2], after = PERIOD_LABELS[3]),
    levels = PERIOD_LABELS
  ))

dumbbell_plot <- ggplot(class_period_pct, aes(y = drug_class)) +
  geom_segment(aes(x = before, xend = mid, yend = drug_class),
               color = PERIOD_COLORS[1], linewidth = 1.6) +
  geom_segment(aes(x = mid, xend = after, yend = drug_class),
               color = PERIOD_COLORS[2], linewidth = 1.6) +
  geom_point(aes(x = before), color = PERIOD_COLORS[1], size = 3.4) +
  geom_point(aes(x = mid), color = PERIOD_COLORS[2], size = 3.0) +
  geom_point(aes(x = after), color = PERIOD_COLORS[3], size = 3.4) +
  geom_point(data = period_dummy, aes(x = value, y = drug_class, color = period),
             alpha = 0, size = 0.1) +
  geom_text(data = tight, aes(x = label_x + 3, label = combo_label),
            hjust = 0, size = 3, fontface = "bold", color = "black") +
  geom_text(data = wide, aes(x = before, label = sprintf("%.0f%%", before)),
            hjust = 1.2, vjust = -1, size = 3, fontface = "bold", color = "black") +
  geom_text(data = wide, aes(x = after, label = sprintf("%.0f%%", after)),
            hjust = -0.2, vjust = -1, size = 3, fontface = "bold", color = "black") +
  geom_text(
    data = wide %>% filter(mid > before & mid > after),
    aes(x = mid, label = sprintf("%.0f%%", mid), vjust = mid_label_vjust),
    size = 2.8, fontface = "bold", color = "#C98500"
  ) +
  scale_color_manual(values = PERIOD_COLORS, name = NULL) +
  scale_x_continuous(limits = c(0, 145), expand = expansion(mult = c(0.02, 0.03))) +
  labs(
    title = "Change in drug-class resistance across periods",
    x = "Prevalence of resistance (%)",
    y = NULL
  ) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 4))) +
  theme_prism(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    legend.position = c(0.99, 0.88),
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.text = element_text(face = "bold")
  )

ggsave(file.path(OUT_DIR, "amr_d2_drugclass_dumbbell.png"), dumbbell_plot,
       width = 10, height = fig_height, dpi = 600, bg = "white")

# ======================================================================
# GEOGRAPHIC (SUB-REGION) DYNAMICS  --  add-on section (R)
# ----------------------------------------------------------------------
# Spatial companion to the temporal effect-size / dumbbell section, using
# the SAME `df` (already period-binned and CARD-class-joined earlier in
# the R script) and the `region` column (UN M49 African sub-regions).
#
# Produces four PNGs:
#   geo a) geo_a_resistance_by_region.png  -- AMR score + ARG count by region
#   geo b) geo_b_clones_by_region.png      -- dominant MDR clones/pathotypes by region
#   geo c) geo_c_key_resistance_by_region.png -- carbapenem/3GC + CTX-M-15/OXA-181 by region
#   geo d) geo_d_region_period_heatmap.png -- region x period mean AMR score (+ n)
#
# Every panel annotates n per region; sparse regions kept but read as
# indicative only. Paste after PART 2 of the R script; it reuses df,
# PERIOD_LABELS, PERIOD_COLORS, class_cols, OUT_DIR, theme_prism().
# ======================================================================


library(forcats)
library(ggdist)   # for stat_halfeye / the raincloud half-violin

REGION_ORDER <- c("Northern Africa", "Western Africa", "Middle Africa",
                  "Eastern Africa", "Southern Africa")
REGION_COL <- "region"

REGION_COLORS <- c(
  "Northern Africa" = "#4472A8",
  "Western Africa"  = "#4DAF4A",
  "Middle Africa"   = "#B23A48",
  "Eastern Africa"  = "#F0C27B",
  "Southern Africa" = "#984EA3"
)

TOP_N_STS_GEO   <- 20                                  # geo b: how many STs to show individually
GEO_DRUG_CLASSES <- c("Carbapenem", "Cephalosporin")   # 3GC CARD label(s), substring-matched
GEO_GENES        <- c("CTX-M-15", "OXA-181")

# --- prep: keep only the 5 M49 sub-regions, coerce to ordered factor ---
if (!REGION_COL %in% names(df)) {
  stop(sprintf("Geographic panels need a '%s' column in the input TSV.", REGION_COL))
}

geo_df <- df %>%
  mutate(region = str_trim(as.character(.data[[REGION_COL]])))

unknown_regions <- setdiff(unique(geo_df$region), c(REGION_ORDER, NA, "", "-"))
if (length(unknown_regions) > 0) {
  cat(sprintf("[geo] excluding %d row(s) with non-M49 region(s): %s\n",
              sum(!geo_df$region %in% REGION_ORDER), paste(unknown_regions, collapse = ", ")))
}
geo_df <- geo_df %>%
  filter(region %in% REGION_ORDER) %>%
  mutate(region = factor(region, levels = REGION_ORDER))

region_n <- geo_df %>% count(region, .drop = FALSE) %>% deframe()
region_label <- function(r) sprintf("%s\n(n=%d)", r, region_n[as.character(r)])
cat("[geo] genomes per sub-region:\n"); print(region_n)

DOMINANT_MDR_STS <- c("ST17", "ST101", "ST307", "ST147")
GEO_DRUG_CLASSES <- c("Carbapenem", "Cephalosporin")  # 3GC CARD label(s), substring-matched
GEO_GENES        <- c("CTX-M-15", "OXA-181")

# --- prep: keep only the 5 M49 sub-regions, coerce to ordered factor ---
if (!REGION_COL %in% names(df)) {
  stop(sprintf("Geographic panels need a '%s' column in the input TSV.", REGION_COL))
}

geo_df <- df %>%
  mutate(region = str_trim(as.character(.data[[REGION_COL]])))

unknown_regions <- setdiff(unique(geo_df$region), c(REGION_ORDER, NA, "", "-"))
if (length(unknown_regions) > 0) {
  cat(sprintf("[geo] excluding %d row(s) with non-M49 region(s): %s\n",
              sum(!geo_df$region %in% REGION_ORDER), paste(unknown_regions, collapse = ", ")))
}
geo_df <- geo_df %>%
  filter(region %in% REGION_ORDER) %>%
  mutate(region = factor(region, levels = REGION_ORDER))

region_n <- geo_df %>% count(region, .drop = FALSE) %>% deframe()
region_label <- function(r) sprintf("%s\n(n=%d)", r, region_n[as.character(r)])
cat("[geo] genomes per sub-region:\n"); print(region_n)

# ----------------------------------------------------------------------
# geo a) Resistance burden by sub-region  (AMR score + ARG count)
# ----------------------------------------------------------------------
kw_p <- tryCatch(kruskal.test(resistance_score ~ region, data = geo_df)$p.value,
                 error = function(e) NA_real_)
cat(sprintf("[geo] Kruskal-Wallis (AMR score across regions): p=%.3g\n", kw_p))

geo_long_burden <- geo_df %>%
  select(region, `AMR score` = resistance_score, `Number of ARGs` = num_resistance_genes) %>%
  pivot_longer(-region, names_to = "metric", values_to = "value") %>%
  filter(!is.na(value))

geo_a <- ggplot(geo_long_burden, aes(x = region, y = value, fill = region)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.65) +
  geom_jitter(width = 0.12, size = 0.5, alpha = 0.25) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2, fill = "white") +
  facet_wrap(~ metric, scales = "free_y") +
  scale_fill_manual(values = REGION_COLORS, guide = "none") +
  scale_x_discrete(labels = region_label) +
  labs(title = "Resistance burden by sub-region",
       subtitle = sprintf("AMR score: Kruskal-Wallis p = %.2g", kw_p),
       x = NULL, y = NULL) +
  theme_prism(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"),
        plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "geo_a_resistance_by_region.png"), geo_a,
       width = 11, height = 5.6, dpi = 600, bg = "white")

# ----------------------------------------------------------------------
# geo b) Clonal composition by sub-region
# ----------------------------------------------------------------------
bucket_levels <- c(DOMINANT_MDR_STS, "Other MDR", "Hypervirulent", "Other")
bucket_palette <- c(ST17 = "#1f77b4", ST101 = "#ff7f0e", ST307 = "#2ca02c",
                    ST147 = "#d62728", "Other MDR" = "#9edae5",
                    Hypervirulent = "#9467bd", Other = "lightgrey")

geo_clones <- geo_df %>%
  mutate(clone_bucket = case_when(
    ST %in% DOMINANT_MDR_STS ~ as.character(ST),
    is_MDR_ST %in% c(TRUE, "TRUE") ~ "Other MDR",
    is_HV_ST  %in% c(TRUE, "TRUE") ~ "Hypervirulent",
    TRUE ~ "Other"
  )) %>%
  count(region, clone_bucket, .drop = FALSE) %>%
  group_by(region) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  mutate(clone_bucket = factor(clone_bucket, levels = rev(bucket_levels)))

geo_b <- ggplot(geo_clones, aes(x = pct, y = fct_rev(region), fill = clone_bucket)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = bucket_palette, name = "Clone / group",
                    breaks = bucket_levels) +
  scale_y_discrete(labels = function(r) region_label(r)) +
  labs(title = "Dominant MDR clones & pathotypes by sub-region",
       x = "Composition within sub-region (%)", y = NULL) +
  theme_prism(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        axis.text = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "geo_b_clones_by_region.png"), geo_b,
       width = 10, height = 5.6, dpi = 600, bg = "white")

# ----------------------------------------------------------------------
# geo b) Clonal composition by sub-region  --  TOP 20 STs, grouped
#         MDR -> Other -> hvKp (like the streamgraph / heatmap), rest = "Others"
# ----------------------------------------------------------------------
st_counts <- geo_df %>% count(ST, sort = TRUE)
top_sts   <- head(st_counts$ST, TOP_N_STS_GEO)

# per-ST group + is_* flags (take the first observed flag per ST)
st_flags <- geo_df %>%
  mutate(is_MDR = is_MDR_ST %in% c(TRUE, "TRUE"),
         is_HV  = is_HV_ST  %in% c(TRUE, "TRUE")) %>%
  group_by(ST) %>%
  summarise(is_MDR = any(is_MDR), is_HV = any(is_HV), n = n(), .groups = "drop")

st_group <- function(st) {
  fl <- st_flags[st_flags$ST == st, ]
  if (nrow(fl) == 0) return("Other")
  if (isTRUE(fl$is_MDR)) return("MDR")
  if (isTRUE(fl$is_HV))  return("HV")
  "Other"
}

grp_rank <- c(MDR = 0, Other = 1, HV = 2)
top_tbl <- st_flags %>%
  filter(ST %in% top_sts) %>%
  mutate(grp = vapply(ST, st_group, character(1)),
         grp_rank = grp_rank[grp]) %>%
  arrange(grp_rank, desc(n))

# final legend / stack order: grouped STs in order, then Others last
ordered_sts <- top_tbl$ST
level_order <- c(ordered_sts, "Others")

# colour STs by group block: MDR = Blues, Other = Greens, hvKp = Purples;
# Others = grey. Distinct shade per ST within its block so neighbours differ.
mdr_sts <- top_tbl$ST[top_tbl$grp == "MDR"]
oth_sts <- top_tbl$ST[top_tbl$grp == "Other"]
hv_sts  <- top_tbl$ST[top_tbl$grp == "HV"]

# ---- distinct colour per ST (replaces the per-group gradient blocks) ----
# ordered_sts still fixes the MDR -> other -> hvKp stack/legend order; group
# membership is now shown only via the "(MDR)/(other)/(hvKp)" legend labels,
# while colour is used purely to tell STs apart.
n_st <- length(ordered_sts)

distinct_pal <- function(n) {
  # prefer a proper qualitative palette if 'pals' is installed:
  # glasbey() is engineered for maximum distinguishability on white.
  if (requireNamespace("pals", quietly = TRUE)) {
    return(unname(pals::glasbey(n + 1)[-1]))  # drop the near-black first colour
  }
  # dependency-free fallback: 24 hand-picked distinct colours (grey/black
  # left out so they don't clash with "Others"); interpolates if n > 24.
  base <- c("#e6194b","#3cb44b","#4363d8","#f58231","#911eb4","#42d4f4",
            "#f032e6","#bfef45","#469990","#9a6324","#800000","#808000",
            "#000075","#e6beff","#fabed4","#ffd8b1","#aaffc3","#1f78b4",
            "#33a02c","#6a3d9a","#b15928","#a65628","#f781bf","#17becf")
  if (n <= length(base)) base[seq_len(n)] else colorRampPalette(base)(n)
}

st_cols    <- distinct_pal(n_st)
st_palette <- c(setNames(st_cols, ordered_sts), Others = "lightgrey")

geo_clones <- geo_df %>%
  mutate(st_bucket = ifelse(ST  %in% ordered_sts, as.character(ST), "Others")) %>%
  count(region, st_bucket, .drop = FALSE) %>%
  group_by(region) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  mutate(st_bucket = factor(st_bucket, levels = rev(level_order)))

cat(sprintf("[geo] top %d STs shown individually; grouped MDR(%d)/Other(%d)/hvKp(%d), rest -> Others\n",
            TOP_N_STS_GEO, length(mdr_sts), length(oth_sts), length(hv_sts)))

# build a small annotation frame for the MDR / Other / hvKp group brackets
# (drawn as text under the legend title via a secondary guide is fiddly;
#  instead we tag the legend labels with their group in parentheses)
grp_of <- setNames(top_tbl$grp, top_tbl$ST)
legend_labels <- function(x) {
  ifelse(x == "Others", "Others",
         sprintf("%s (%s)", x, dplyr::recode(grp_of[x], MDR = "MDR", Other = "other", HV = "hvKp")))
}

geo_b <- ggplot(geo_clones, aes(x = pct, y = fct_rev(region), fill = st_bucket)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = st_palette, name = "Sequence type",
                    breaks = level_order, labels = legend_labels) +
  scale_y_discrete(labels = function(r) region_label(r)) +
  labs(title = sprintf("Top %d sequence types by sub-region", TOP_N_STS_GEO),
       subtitle = "Grouped MDR \u2192 other \u2192 hypervirulent; remaining STs pooled as 'Others'",
       x = "Composition within sub-region (%)", y = NULL) +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(0.9, "lines"))) +
  theme_prism(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(face = "plain", size = 9),
        axis.text = element_text(face = "bold"),
        legend.text = element_text(size = 8))

ggsave(file.path(OUT_DIR, "geo_b_clones_by_region.png"), geo_b,
       width = 11, height = 5.8, dpi = 600, bg = "white")

# ----------------------------------------------------------------------
# geo c) Key resistance determinants by sub-region   (unchanged)
# ----------------------------------------------------------------------
det_list <- list()

for (wanted in GEO_DRUG_CLASSES) {
  hit <- class_cols[str_detect(str_to_lower(class_cols), str_to_lower(wanted))][1]
  if (is.na(hit)) { cat(sprintf("[geo] drug class '%s' not found - skipping\n", wanted)); next }
  det_list[[hit]] <- geo_df %>%
    group_by(region) %>%
    summarise(pct = mean(.data[[hit]], na.rm = TRUE) * 100, .groups = "drop") %>%
    mutate(determinant = hit)
}

norm_key <- function(x) str_replace_all(str_to_lower(str_trim(x)), "[\u2019\u2018\u2032\u00b4`]", "'")
if ("amr_genotypes_core" %in% names(geo_df)) {
  for (wanted in GEO_GENES) {
    key <- norm_key(wanted)
    present <- map_lgl(geo_df$amr_genotypes_core, function(s) {
      if (is.na(s) || s == "-") return(FALSE)
      toks <- str_split(s, ",")[[1]]
      toks <- norm_key(str_remove(str_remove(toks, "=.*$"), "\\.v\\d+$"))
      key %in% toks
    })
    tmp <- tibble(region = geo_df$region, present = present) %>%
      group_by(region) %>% summarise(pct = mean(present) * 100, .groups = "drop") %>%
      mutate(determinant = wanted)
    if (sum(present) == 0) { cat(sprintf("[geo] gene '%s' not detected - skipping\n", wanted)); next }
    det_list[[wanted]] <- tmp
  }
}

if (length(det_list) > 0) {
  geo_det <- bind_rows(det_list) %>%
    mutate(region = factor(region, levels = REGION_ORDER),
           determinant = factor(determinant, levels = unique(determinant)))
  
  det_colors <- setNames(
    scales::hue_pal()(nlevels(geo_det$determinant)), levels(geo_det$determinant)
  )
  if ("Carbapenem" %in% names(det_colors)) det_colors["Carbapenem"] <- "#E41A1C"
  
  geo_c <- ggplot(geo_det, aes(x = region, y = pct, fill = determinant)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75,
             color = "black", linewidth = 0.3) +
    scale_fill_manual(values = det_colors, name = "Determinant") +
    scale_x_discrete(labels = region_label) +
    ylim(0, 105) +
    labs(title = "Key resistance determinants by sub-region",
         x = NULL, y = "Prevalence (%)") +
    theme_prism(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"),
          plot.title = element_text(face = "bold"))
  
  ggsave(file.path(OUT_DIR, "geo_c_key_resistance_by_region.png"), geo_c,
         width = 11, height = 5.6, dpi = 600, bg = "white")
} else {
  cat("[geo] no requested determinants available - skipping panel c\n")
}

# ----------------------------------------------------------------------
# geo d) Region x period heatmap (disentangle space from time)  (unchanged)
# ----------------------------------------------------------------------
geo_rp <- geo_df %>%
  group_by(region, period) %>%
  summarise(mean_score = mean(resistance_score, na.rm = TRUE),
            n = sum(!is.na(resistance_score)), .groups = "drop") %>%
  complete(region = factor(REGION_ORDER, levels = REGION_ORDER),
           period = factor(PERIOD_LABELS, levels = PERIOD_LABELS)) %>%
  mutate(lab = ifelse(is.na(mean_score), "", sprintf("%.2f\n(n=%d)", mean_score, replace_na(n, 0))))

geo_d <- ggplot(geo_rp, aes(x = period, y = fct_rev(region), fill = mean_score)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = lab), size = 3, fontface = "bold") +
  scale_fill_gradient(low = "#FDE0DD", high = "#7A0177", na.value = "grey90",
                      name = "Mean AMR score") +
  labs(title = "Resistance by sub-region and period", x = NULL, y = NULL) +
  theme_prism(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        axis.text = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "geo_d_region_period_heatmap.png"), geo_d,
       width = 8.5, height = 5.2, dpi = 600, bg = "white")

cat("\n[geo] Saved geographic panels:\n")
cat(" -", file.path(OUT_DIR, "geo_a_resistance_by_region.png"), "(raincloud)\n")
cat(" -", file.path(OUT_DIR, "geo_a2_resistance_ridges.png"), "(ridgeline)\n")
cat(" -", file.path(OUT_DIR, "geo_b_clones_by_region.png"), "(top 20 STs, grouped)\n")
cat(" -", file.path(OUT_DIR, "geo_c_key_resistance_by_region.png"), "\n")
cat(" -", file.path(OUT_DIR, "geo_d_region_period_heatmap.png"), "\n")

cat("\nSaved:\n")
cat(" -", file.path(OUT_DIR, "amr_effect_size_forest.png"), "\n")
cat(" -", file.path(OUT_DIR, "amr_effect_size_table.csv"), "\n")
cat(" -", file.path(OUT_DIR, "amr_d2_drugclass_dumbbell.png"), "\n")