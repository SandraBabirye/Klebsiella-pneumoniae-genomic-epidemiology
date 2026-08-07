# ============================================================
# FIGURE 1 – GraphPad Prism-inspired style
# Uses ggprism theme + palettes for a publication-quality look
# Panels:
#   (a) Africa choropleth map with country labels
#   (b) Pie chart – time periods
#   (c) Donut chart – source of specimen
#   (d) Waffle-pie grid 10×10 – Top 20 Sequence Types
#   (e) Horizontal bar chart – isolates by country
#   (f) Stacked bar chart – AST susceptibility profile (S/I/R)
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(patchwork)
  library(sf)
  library(rnaturalearth)
  library(rnaturalearthdata)
  library(ggrepel)
  library(ggforce)
  library(ggprism)    # ← GraphPad Prism theme & palettes
})
# ── 1. Load data ──────────────────────────────────────────────────────────────
# Metadata for genomes that passed QC from qc analysis pipeline
# STs with < 10 isolates are lumped into "Other" directly in the ST column.

TOP_N <- 20

# Load files
data      <- read_csv("Results/QC_results/metadata_qc_passed.csv",  show_col_types = FALSE)
kleborate <- read_csv("Results/QC_results/kleborate_qc_passed.csv", show_col_types = FALSE)

# Keep the top 20 STs by frequency; everything else becomes "Other"
top_sts <- kleborate %>%
  count(ST, sort = TRUE) %>%
  slice_head(n = TOP_N) %>%
  pull(ST)

kleborate <- kleborate %>%
  mutate(ST = if_else(ST %in% top_sts, ST, "Other STs"))

df_raw <- data %>%
  filter(!is.na(collection_year)) %>%
  left_join(kleborate %>% select(assembly, ST), by = "assembly") %>%
  mutate(
    period = case_when(
      collection_year < 2010                           ~ "Before 2010",
      collection_year >= 2010 & collection_year < 2020 ~ "2010-2019",
      collection_year >= 2020                          ~ "2020-onwards"
    ),
    period = factor(period, levels = c("Before 2010", "2010-2019", "2020-onwards")),
    source_label = recode(updated_source_type,
                          human         = "Human",
                          animal        = "Animal",
                          food          = "Food",
                          environmental = "Environmental",
                          unknown       = "Unknown"),
    source_label = factor(source_label,
                          levels = c("Human", "Animal", "Food", "Environmental", "Unknown"))
  )

TOTAL    <- nrow(df_raw)
df       <- df_raw
st_clean <- df_raw

# ── 2. Colour palettes (Prism-inspired) ───────────────────────

# Prism uses vivid, saturated, clean colours with no gradients.
# These are drawn from ggprism's "colors" palette family.

period_pal <- c(
  "Before 2010" = "#F5CBA7",   # warm peach
  "2010-2019"       = "#E59866",   # amber orange
  "2020-onwards"       = "#CA6F1E"    # dark burnt orange
)

src_pal <- c(
  Human         = "#F4D03F",   # Prism yellow
  Animal        = "#E74C3C",   # Prism red
  Food          = "#8E44AD",   # Prism purple
  Environmental = "#27AE60",   # Prism green
  Unknown       = "#2980B9"    # Prism blue
)

# Prism "colors" 20-colour palette approximation
st_pal <- c(
  ST39   = "#E64B35", ST2621 = "#4DBBD5", ST17  = "#00A087", ST101  = "#3C5488",
  ST307  = "#F39B7F", ST147  = "#8491B4", ST15  = "#91D1C2", ST14   = "#DC0000",
  ST11   = "#7E6148", ST383  = "#B09C85", ST13  = "#CCCCCC", ST219  = "#0072B5",
  ST29   = "#E18727", ST152  = "#20854E", ST48  = "#BC3C29", ST45   = "#58A9CF",
  ST37   = "#6A6599", ST20   = "#EE4C97", ST16  = "#7DC383", ST22   = "#D68910",
  "Other STs" = "#AAAAAA"
)

map_cols <- c(
  "No data" = "#F2F3F4",
  "<10"     = "#FADBD8",
  "10-50"   = "#E74C3C",
  "51-100"  = "#C0392B",
  ">100"    = "#7B241C"
)

# Prism S/I/R: teal / yellow / red
sir_pal <- c(S = "#00A087", I = "#FFDC91", R = "#E64B35")


# ── 3. Shared Prism-style base theme ──────────────────────────
# Replicates key visual hallmarks of GraphPad Prism:
#   - Clean white background
#   - Bold axis lines with tick marks
#   - No minor gridlines
#   - Bold, slightly larger axis titles
#   - Offset axes (L-shaped frame)

prism_base <- theme_prism(
  base_size      = 10,
  base_fontface  = "bold",
  base_line_size = 0.7,
  axis_text_angle = 0
) +
  theme(
    plot.title      = element_text(face = "bold", size = 10, hjust = 0.5,
                                   colour = "#1A1A1A", margin = margin(b = 5)),
    plot.tag        = element_text(face = "bold", size = 11, colour = "#1A1A1A"),
    plot.background = element_rect(fill = "white", colour = NA),
    legend.background = element_rect(fill = "white", colour = NA),
    legend.key        = element_rect(fill = NA, colour = NA)
  )

# Void version for map / pie / donut / waffle panels
prism_void <- theme_void(base_size = 10) +
  theme(
    plot.title      = element_text(face = "bold", size = 10, hjust = 0.5,
                                   colour = "#1A1A1A", margin = margin(b = 5)),
    plot.tag        = element_text(face = "bold", size = 11, colour = "#1A1A1A"),
    plot.background = element_rect(fill = "white", colour = NA),
    legend.background = element_rect(fill = "white", colour = NA),
    legend.key        = element_rect(fill = NA, colour = NA)
  )


# ════════════════════════════════════════════════════════════
# PANEL (a) – Africa choropleth map
# ════════════════════════════════════════════════════════════

country_counts <- df %>%
  mutate(country2 = recode(country, "Tanzania" = "United Republic of Tanzania")) %>%
  count(country2, name = "n_samples")

africa_sf <- ne_countries(continent = "Africa", returnclass = "sf", scale = "medium")

africa_map <- africa_sf %>%
  left_join(country_counts, by = c("name" = "country2")) %>%
  mutate(
    n_samples = replace_na(n_samples, 0),
    count_bin = case_when(
      n_samples == 0  ~ "No data",
      n_samples < 10  ~ "<10",
      n_samples < 50  ~ "10-50",
      n_samples < 100 ~ "51-100",
      TRUE            ~ ">100"
    ),
    count_bin = factor(count_bin, levels = c("No data", "<10", "10-50", "51-100", ">100"))
  )

suppressWarnings({
  label_sf <- africa_map %>%
    filter(n_samples > 0) %>%
    mutate(
      centroid = st_centroid(geometry),
      x        = st_coordinates(centroid)[, 1],
      y        = st_coordinates(centroid)[, 2]
    )
})

p1a <- ggplot() +
  geom_sf(data = africa_map, aes(fill = count_bin),
          colour = "white", linewidth = 0.3) +
  geom_point(data = label_sf, aes(x = x, y = y),
             colour = "#E64B35", size = 2.2, shape = 19) +
  geom_label_repel(data = label_sf,
                   aes(x = x, y = y, label = name),
                   size          = 2.5,
                   fontface      = "bold",
                   fill          = alpha("white", 0.9),
                   colour        = "#1A1A1A",
                   label.size    = 0.25,
                   label.padding = unit(0.1, "lines"),
                   max.overlaps  = 50,
                   box.padding   = 0.35,
                   segment.size  = 0.35,
                   segment.colour = "#555555") +
  scale_fill_manual(values = map_cols, name = "Samples", drop = FALSE) +
  guides(fill = guide_legend(
    override.aes = list(colour = "white", linewidth = 0.3),
    label.theme  = element_text(size = 8, face = "bold")
  )) +
  prism_void +
  theme(legend.position = "right",
        legend.key.size = unit(0.45, "cm")) 
  # labs(tag   = "(a)",
  #      title = NULL)


# ════════════════════════════════════════════════════════════
# PANEL (b) – Pie chart: time periods
# Prism-style: bold slice borders, clean legend, vivid colours
# ════════════════════════════════════════════════════════════

period_counts <- df %>%
  count(period) %>%
  mutate(
    prop    = n / sum(n),
    ymax    = cumsum(prop),
    ymin    = lag(ymax, default = 0),
    label_y = (ymax + ymin) / 2   # midpoint angle for label placement
  )

p1b <- ggplot(period_counts,
              aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 0, fill = period)) +
  # No border (NA colour) → clean reference-style pie
  geom_rect(colour = NA) +
  # Thin white separator lines between slices for definition without heavy borders
  geom_rect(colour = "white", fill = NA, linewidth = 0.8) +
  # Count labels OUTSIDE the pie (x = 4.6 pushes past the pie edge at x = 4)
  # hjust controlled by whether label is on left or right half
  geom_text(aes(x    = 4.6,
                y    = label_y,
                label = scales::comma(n),
                hjust = ifelse(label_y > 0.5, 1, 0)),
            size = 4.2, fontface = "bold", colour = "#1A1A1A") +
  coord_polar(theta = "y") +
  xlim(c(0, 6)) +   # extra x room so outside labels don't clip
  scale_fill_manual(values = period_pal, name = NULL) +
  guides(fill = guide_legend(
    override.aes = list(colour = NA, linewidth = 0),
    label.theme  = element_text(size = 9, face = "bold", colour = "#1A1A1A")
  )) +
  prism_void +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    plot.title      = element_text(face = "bold", size = 11, hjust = 0.5,
                                   colour = "#1A1A1A", margin = margin(b = 2)),
    plot.subtitle   = element_text(size = 10, hjust = 0.5, colour = "#555555",
                                   margin = margin(b = 4))
  ) 
# +
#   labs(tag      = "(b)",
#        title    = "Time periods",
#        subtitle = paste0("Total = ", TOTAL))


# ════════════════════════════════════════════════════════════
# PANEL (c) – Donut chart: source of specimen
# ════════════════════════════════════════════════════════════

src_counts <- df %>%
  count(source_label, name = "n") %>%
  mutate(
    prop    = n / sum(n),
    pct     = round(prop * 100, 1),
    leg_lab = paste0(source_label, "  ", n, " (", pct, "%)")
  ) %>%
  arrange(desc(n)) %>%
  mutate(
    ymax = cumsum(prop),
    ymin = lag(ymax, default = 0)
  ) %>%
  rename(group = source_label)

src_leg_labs <- setNames(src_counts$leg_lab, src_counts$group)

p1c <- ggplot(src_counts,
              aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = group)) +
  geom_rect(colour = "white", linewidth = 0.8) +
  coord_polar(theta = "y") +
  xlim(c(0.5, 4.5)) +
  scale_fill_manual(
    values = src_pal,
    labels = src_leg_labs,
    name   = NULL,
    guide  = guide_legend(
      override.aes = list(colour = "white", linewidth = 0.3),
      label.theme  = element_text(size = 9, face = "bold", colour = "#1A1A1A")
    )
  ) +
  prism_void +
  theme(legend.position  = "right",
        legend.key.size  = unit(0.5, "cm"),
        plot.title       = element_text(face = "bold", size = 11, hjust = 0.5,
                                        colour = "#1A1A1A", margin = margin(b = 2)),
        plot.subtitle    = element_text(size = 10, hjust = 0.5, colour = "#555555",
                                        margin = margin(b = 4)),
        plot.margin      = margin(8, 8, 8, 8)) 
# +
#   labs(tag      = "(c)",
#        title    = "Source of collected specimen",
#        subtitle = paste0("Total = ", TOTAL))


# ════════════════════════════════════════════════════════════
# PANEL (d) – Waffle-pie grid: Top 20 Sequence Types
# ════════════════════════════════════════════════════════════

build_pie_grid <- function(groups_df, n_cols = 10, n_circles = 100, radius = 0.38) {
  groups_df <- groups_df %>%
    arrange(desc(prop)) %>%
    mutate(cum_end   = cumsum(prop) * n_circles,
           cum_start = lag(cum_end, default = 0))
  
  arc_rows <- vector("list", n_circles * nrow(groups_df))
  idx <- 1L
  
  for (k in seq_len(n_circles)) {
    c_s     <- k - 1
    c_e     <- k
    col_pos <-  ((k - 1) %% n_cols) + 1
    row_pos <- -((k - 1) %/% n_cols)
    
    for (i in seq_len(nrow(groups_df))) {
      seg_s <- max(groups_df$cum_start[i], c_s)
      seg_e <- min(groups_df$cum_end[i],   c_e)
      if (seg_e <= seg_s) next
      a_s <- (seg_s - c_s) * 2 * pi - pi / 2
      a_e <- (seg_e - c_s) * 2 * pi - pi / 2
      arc_rows[[idx]] <- data.frame(
        group = groups_df$group[i],
        col = col_pos, row = row_pos,
        r0 = 0, r = radius,
        start = a_s, end = a_e,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  bind_rows(arc_rows[seq_len(idx - 1)])
}

all_st   <- df %>% count(ST, sort = TRUE) %>% filter(!is.na(ST))
top20_st <- all_st %>% slice_head(n = 20)
other_n  <- sum(all_st$n[21:nrow(all_st)])
total_n  <- sum(all_st$n)

st_counts_d <- bind_rows(
  top20_st %>% rename(group = ST),
  tibble(group = "Other STs", n = other_n)
) %>%
  mutate(
    prop  = n / total_n,
    pct   = round(prop * 100, 2),
    label = paste0(pct, "% ", group)
  )

st_pal_use <- st_pal[names(st_pal) %in% st_counts_d$group]
missing_g  <- setdiff(st_counts_d$group, names(st_pal_use))
if (length(missing_g))
  st_pal_use <- c(st_pal_use,
                  setNames(scales::hue_pal()(length(missing_g)), missing_g))

arc_d       <- build_pie_grid(st_counts_d, n_cols = 10, n_circles = 100, radius = 0.38)
st_leg_labs <- setNames(st_counts_d$label, st_counts_d$group)

p1d <- ggplot(arc_d) +
  geom_arc_bar(
    aes(x0 = col, y0 = row, r0 = r0, r = r,
        start = start, end = end, fill = group),
    colour = "white", linewidth = 0.3
  ) +
  scale_fill_manual(values = st_pal_use, labels = st_leg_labs, name = NULL) +
  guides(fill = guide_legend(
    ncol         = 2,
    override.aes = list(colour = "white", linewidth = 0.2),
    label.theme  = element_text(size = 8, face = "bold", colour = "#1A1A1A")
  )) +
  coord_equal(xlim = c(0.3, 10.7), ylim = c(-9.7, 0.7), expand = FALSE) +
  prism_void +
  theme(legend.position = "right",
        legend.key.size = unit(0.45, "cm"),
        plot.title      = element_text(face = "bold", size = 11, hjust = 0.5,
                                       colour = "#1A1A1A", margin = margin(b = 2)),
        plot.subtitle   = element_text(size = 10, hjust = 0.5, colour = "#555555",
                                       margin = margin(b = 4)),
        plot.margin     = margin(8, 8, 8, 8)) 
# +
#   labs(tag      = "(d)",
#        title    = "Top 20 sequence types",
#        subtitle = paste0("Total = ", TOTAL))


# ════════════════════════════════════════════════════════════
# PANEL (e) – Horizontal bar chart: isolates by country
# Prism-style: offset axis, thick bars, bold labels, no gridlines
# ════════════════════════════════════════════════════════════

country_counts_e <- df %>%
  count(country, name = "n") %>%
  arrange(n) %>%
  mutate(country = factor(country, levels = country))

p1e <- ggplot(country_counts_e, aes(x = n, y = country)) +
  geom_bar(stat = "identity", fill = "#00A087",
           width = 0.72, colour = "white") +
  # Prism-style: bold n labels outside bars
  geom_text(aes(label = n), hjust = -0.2,
            size = 2.8, fontface = "bold", colour = "#1A1A1A") +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.14)),
    guide  = "prism_offset"            # ← ggprism offset axis
  ) +
  scale_y_discrete(guide = "prism_bracket") +  # bracket-style y axis
  prism_base +
  theme(
    axis.text.y  = element_text(size = 7.5, colour = "#1A1A1A"),
    axis.text.x  = element_text(size = 7.5),
    axis.title.x = element_text(size = 8.5, face = "bold"),
    plot.margin  = margin(8, 14, 8, 8)
  ) 
# +
#   labs(tag   = "(e)",
#        title = NULL,
#        x     = "Number of isolates",
#        y     = NULL)


# ════════════════════════════════════════════════════════════
# PANEL (f) – Stacked bar chart: AST susceptibility
# Prism-style: vivid S/I/R colours, bold legend, offset axis
# ════════════════════════════════════════════════════════════

ast_raw <- df %>%
  filter(!is.na(ast_phenotypes)) %>%
  select(strain, ast_phenotypes) %>%
  separate_rows(ast_phenotypes, sep = ",") %>%
  mutate(ast_phenotypes = str_trim(ast_phenotypes)) %>%
  filter(str_detect(ast_phenotypes, "=")) %>%
  separate(ast_phenotypes, into = c("drug", "result"), sep = "=", extra = "drop") %>%
  mutate(drug   = str_trim(drug),
         result = str_trim(str_to_upper(result))) %>%
  filter(result %in% c("S", "I", "R"))

drug_labels <- c(
  "meropenem"                     = "Meropenem",
  "imipenem"                      = "Imipenem",
  "cefotaxime"                    = "Cefotaxime",
  "ceftazidime"                   = "Ceftazidime",
  "trimethoprim-sulfamethoxazole" = "Trimethoprim-Sulfamethoxazole",
  "amikacin"                      = "Amikacin",
  "ceftazidime-avibactam"         = "Ceftazidime-Avibactam",
  "colistin"                      = "Colistin",
  "amoxicillin"                   = "Amoxicillin",
  "gentamicin"                    = "Gentamicin",
  "ciprofloxacin"                 = "Ciprofloxacin",
  "nitrofurantoin"                = "Nitrofurantoin",
  "ertapenem"                     = "Ertapenem",
  "doripenem"                     = "Doripenem"
)

drug_order_bottom_top <- rev(names(drug_labels))

ast_long <- ast_raw %>%
  filter(drug %in% names(drug_labels)) %>%
  mutate(
    drug_label = drug_labels[drug],
    drug_label = factor(drug_label, levels = rev(drug_labels[drug_order_bottom_top])),
    result     = factor(result, levels = c("S", "I", "R"))
  )

ast_summary <- ast_long %>%
  group_by(drug_label, result) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(drug_label) %>%
  mutate(n_total = sum(count),
         pct     = round(count / n_total * 100),
         bar_lab = paste0(count, " (", pct, "%)")) %>%
  ungroup()

n_labels <- ast_summary %>%
  distinct(drug_label, n_total) %>%
  mutate(n_lab = paste0("n=", n_total))

p1f <- ggplot(ast_summary, aes(x = pct, y = drug_label, fill = result)) +
  geom_bar(stat = "identity", position = "stack",
           width = 0.7, colour = "white", linewidth = 0.4) +
  geom_text(
    data     = ast_summary %>% filter(pct >= 8),
    aes(label = bar_lab),
    position = position_stack(vjust = 0.5),
    size = 2.6, fontface = "bold", colour = "white"
  ) +
  geom_text(
    data        = n_labels,
    aes(x = 103, y = drug_label, label = n_lab),
    inherit.aes = FALSE,
    size = 2.5, hjust = 0, fontface = "bold", colour = "grey35"
  ) +
  scale_fill_manual(
    values = sir_pal,
    labels = c(S = "Susceptible (S)", I = "Intermediate (I)", R = "Resistant (R)"),
    name   = NULL
  ) +
  scale_x_continuous(
    limits = c(0, 118),
    breaks = seq(0, 100, 25),
    labels = paste0(seq(0, 100, 25), "%"),
    expand = expansion(mult = c(0, 0)),
    guide  = "prism_offset"           # ← ggprism offset axis
  ) +
  guides(fill = guide_legend(
    override.aes = list(colour = "white", linewidth = 0.4),
    label.theme  = element_text(size = 8, face = "bold", colour = "#1A1A1A")
  )) +
  prism_base +
  theme(
    axis.text.y     = element_text(size = 7.5, colour = "#1A1A1A"),
    axis.text.x     = element_text(size = 7.5),
    axis.title.x    = element_text(size = 8.5, face = "bold"),
    axis.line.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "bottom",
    legend.key.size = unit(0.38, "cm"),
    plot.margin     = margin(8, 28, 8, 8)
  ) 
# +
#   labs(tag   = "(f)",
#        title = "Antimicrobial Susceptibility Profile (S / I / R)",
#        x     = "Number of isolates (%)",
#        y     = NULL)


# ════════════════════════════════════════════════════════════
# SAVE individual panels at 600 dpi
# ════════════════════════════════════════════════════════════
ggsave("Results/Metadata_summary/Fig1a_map.png",          p1a, width = 10, height = 11, dpi = 600, bg = "white")
ggsave("Results/Metadata_summary/Fig1b_pie_periods.png",  p1b, width = 5,  height = 5,  dpi = 600, bg = "white")
ggsave("Results/Metadata_summary/Fig1c_donut_source.png", p1c, width = 6,  height = 5,  dpi = 600, bg = "white")
ggsave("Results/Metadata_summary/Fig1d_ST_piegrid.png",   p1d, width = 9,  height = 6,  dpi = 600, bg = "white")
ggsave("Results/Metadata_summary/Fig1e_country_bar.png",  p1e, width = 7,  height = 6,  dpi = 600, bg = "white")
ggsave("Results/Metadata_summary/Fig1f_AST_stacked.png",  p1f, width = 8,  height = 6,  dpi = 600, bg = "white")


# ════════════════════════════════════════════════════════════
# COMBINED FIGURE 1 – Reference-inspired layout
#
# Inspired by the reference figure (Royer et al. style):
#   Top band  : (a) map [left, ~55% width] | (e) + (f) stacked [right, ~45%]
#   Bottom row: (b) pie | (c) donut | (d) ST waffle — equal thirds, full width
#
#  ┌──────────────────────────┬──────────────────────────────┐
#  │                          │  (e) Isolates by Country     │
#  │   (a) Africa map         │  ──────────────────────────  │
#  │   (tall, left)           │  (f) AST Susceptibility      │
#  │                          │      Profile                 │
#  ├──────────┬───────────────┴──────────────────────────────┤
#  │  (b) Pie │    (c) Donut source    │  (d) ST waffle-pie  │
#  └──────────┴────────────────────────┴─────────────────────┘
#
# Heights: top band 62%, bottom strip 38%  (b/c/d are compact circles)
# ════════════════════════════════════════════════════════════

# ── Combined-figure theme tweaks per panel ──────────────────

p1a_co <- p1a + theme(
  legend.key.size = unit(0.42, "cm"),
  legend.text     = element_text(size = 7.5, face = "bold"),
  plot.margin     = margin(4, 8, 4, 4)
)

p1e_co <- p1e + theme(
  axis.text.y     = element_text(size = 7.5, colour = "#1A1A1A"),
  axis.text.x     = element_text(size = 7.5),
  axis.title.x    = element_text(size = 8.5, face = "bold"),
  plot.title      = element_text(size = 10, face = "bold"),
  plot.margin     = margin(6, 20, 2, 8)
)

p1f_co <- p1f + theme(
  axis.text.y     = element_text(size = 7.5, colour = "#1A1A1A"),
  axis.text.x     = element_text(size = 7.5),
  axis.title.x    = element_text(size = 8.5, face = "bold"),
  plot.title      = element_text(size = 10, face = "bold"),
  legend.text     = element_text(size = 7.5, face = "bold"),
  legend.key.size = unit(0.36, "cm"),
  plot.margin     = margin(2, 20, 4, 8)
)

# Legend below pie — matches reference style
p1b_co <- p1b + theme(
  legend.position = "right",
  legend.text     = element_text(size = 8.5, face = "bold"),
  legend.key.size = unit(0.45, "cm"),
  plot.title      = element_text(size = 12, face = "bold", hjust = 0.5),
  plot.subtitle   = element_text(size = 11, hjust = 0.5, colour = "#555555"),
  plot.margin     = margin(6, 4, 6, 4)
)

p1c_co <- p1c + theme(
  legend.position  = "right",
  legend.text      = element_text(size = 8.5, face = "bold"),
  legend.key.size  = unit(0.45, "cm"),
  plot.title       = element_text(size = 12, face = "bold", hjust = 0.5),
  plot.subtitle    = element_text(size = 11, hjust = 0.5, colour = "#555555"),
  plot.margin      = margin(6, 4, 6, 4)
)

p1d_co <- p1d + theme(
  legend.text      = element_text(size = 7.5, face = "bold"),
  legend.key.size  = unit(0.4, "cm"),
  plot.title       = element_text(size = 12, face = "bold", hjust = 0.5),
  plot.subtitle    = element_text(size = 11, hjust = 0.5, colour = "#555555"),
  plot.margin      = margin(6, 4, 6, 4)
)

# ── Assemble nested patchworks ───────────────────────────────

# Right column: (e) country bar on top, (f) AST below
# e is ~20 countries tall, f is ~14 drugs — give f slightly more height
right_col <- p1e_co / p1f_co +
  plot_layout(heights = c(0.9, 1.1))

# Top band: Africa map (left, wider) | right column (e+f)
top_band <- p1a_co | right_col +
  plot_layout(widths = c(1.15, 1))

# Bottom strip: (b) pie | (c) donut | (d) ST waffle — full width, 3 equal cols
# Give (d) a touch more width for its 2-column legend
bottom_strip <- p1b_co + p1c_co + p1d_co +
  plot_layout(ncol = 3, widths = c(0.9, 1.0, 1.4))

# Full combined figure: top band / bottom strip
combined <- top_band / bottom_strip +
  plot_layout(heights = c(1.65, 0.85)) +
  plot_annotation(
    title = expression(paste(
      "African ", italic("K. pneumoniae"),
      " QC-passed assemblies (n\u00a0=\u00a02,208) \u2014 Dataset Overview"
    )),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 13, hjust = 0.5,
                                     margin = margin(b = 8), colour = "#1A1A1A"),
      plot.background = element_rect(fill = "white", colour = NA)
    )
  ) &
  theme(
    plot.tag        = element_text(face = "bold", size = 11, colour = "#1A1A1A"),
    plot.background = element_rect(fill = "white", colour = NA)
  )

# ── Save combined figure at 600 dpi ──────────────────────────
# 13200 × 10800 px @ 600 dpi = 22 × 18 in
# Wide canvas so (e)+(f) have breathing room; height accommodates bottom strip
png("Results/Metadata_summary/Figure1_combined.png",
    width  = 13200,
    height = 10800,
    res    = 600,
    bg     = "white")
print(combined)
dev.off()

cat("All panels saved (600 dpi, Prism style):\n")
cat("  Fig1a_map.png\n")
cat("  Fig1b_pie_periods.png\n")
cat("  Fig1c_donut_source.png\n")
cat("  Fig1d_ST_piegrid.png\n")
cat("  Fig1e_country_bar.png\n")
cat("  Fig1f_AST_stacked.png\n")
cat("  Figure1_combined.png  <- full combined figure\n")
