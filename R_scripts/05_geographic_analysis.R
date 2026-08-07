## ==================================================================
## 05 · Geographic heterogeneity within Africa
## ------------------------------------------------------------------
## Region/country coverage forests, K-locus coverage curves by region,
## and country-level clonal expansion. Uses the Region column assigned
## in script 01 (no separate region lookup here, so labels always match).
##
## Output: C_*.csv + FigC1–FigC5.
## ==================================================================
source("R_scripts/00_utils.R")
d <- readRDS("metadata_with_vaccine_flags.rds")

## Region comes from script 01; re-derive only if somehow absent.
if (!"Region" %in% colnames(d)) d$Region <- map_region(d$country)
cat("Genomes per region:\n"); print(sort(table(d$Region), decreasing = TRUE))

## Countries with >= 20 genomes get their own country-level estimates.
big_countries <- d %>% count(country) %>% filter(n >= 20) %>% pull(country)
overall_O_pct <- 100 * mean(d$covered_by_O)

# ## ---- C1. Coverage by region (O tetravalent + K top-20) -----------
# region_cov <- d %>%
#   group_by(Region) %>%
#   summarise(n = n(), O = list(boot_ci(covered_by_O)), K = list(boot_ci(covered_by_K)), .groups = "drop") %>%
#   unnest_wider(O, names_sep = "_") %>% unnest_wider(K, names_sep = "_")
# write_csv(region_cov, "C_region_coverage.csv")
# 
# region_cov_long <- region_cov %>%
#   select(Region, n, starts_with("O_"), starts_with("K_")) %>%
#   pivot_longer(-c(Region, n), names_to = c("vaccine", ".value"), names_pattern = "^(O|K)_(.*)$")
# 
# fig_c1 <- ggplot(region_cov_long, aes(coverage_pct, fct_reorder(Region, coverage_pct), colour = vaccine)) +
#   geom_vline(xintercept = overall_O_pct, linetype = "dashed", colour = "grey50") +
#   geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.15, position = position_dodge(0.5)) +
#   geom_point(size = 3, position = position_dodge(0.5)) +
#   scale_colour_manual(values = VACCINE_COLOURS,
#                       labels = c(O = "O-vaccine (tetravalent)", K = "K-vaccine (top-20)")) +
#   labs(x = "Coverage (%)", y = NULL, colour = NULL,
#        title = "Vaccine coverage by African region",
#        subtitle = sprintf("Dashed line = overall O-vaccine estimate (%.1f%%)", overall_O_pct))
# save_plot("FigC1_region_coverage_forest.png", fig_c1, width = 9, height = 5)

## ---- C1. Coverage by region (O tetravalent + K top-20) -----------
region_cov <- d %>%
  group_by(Region) %>%
  summarise(n = n(), O = list(boot_ci(covered_by_O)), K = list(boot_ci(covered_by_K)), .groups = "drop") %>%
  unnest_wider(O, names_sep = "_") %>% unnest_wider(K, names_sep = "_")
write_csv(region_cov, "C_region_coverage.csv")

region_cov_long <- region_cov %>%
  select(Region, n, starts_with("O_"), starts_with("K_")) %>%
  pivot_longer(-c(Region, n), names_to = c("vaccine", ".value"), names_pattern = "^(O|K)_(.*)$")

## Lock in ONE region order (by O-vaccine coverage) before faceting,
## so both panels share the same y-axis ordering instead of each
## facet re-sorting itself via fct_reorder().
region_order <- region_cov %>% arrange(O_coverage_pct) %>% pull(Region)
region_cov_long <- region_cov_long %>%
  mutate(Region = factor(Region, levels = region_order))

fig_c1 <- ggplot(region_cov_long, aes(coverage_pct, Region, colour = vaccine)) +
  geom_vline(xintercept = overall_O_pct, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.15) +
  geom_point(size = 3) +
  facet_wrap(~vaccine, scales = "free_x",
             labeller = as_labeller(c(O = "O vaccine (tetravalent O-family)",
                                      K = "K vaccine (top-20 K-locus)"))) +
  scale_colour_manual(values = VACCINE_COLOURS, guide = "none") +
  labs(x = "Adjusted coverage (%)", y = NULL)
# title = "Vaccine coverage by region"  (removed for Frontiers; caption)
save_plot("FigC1_region_coverage_forest.png", fig_c1, width = 9, height = 5)

## ---- C2. Coverage by country (n >= 20) ---------------------------
country_cov <- d %>%
  filter(country %in% big_countries) %>%
  group_by(country, Region) %>%
  summarise(n = n(), ci = list(boot_ci(covered_by_O)), .groups = "drop") %>%
  unnest_wider(ci)
write_csv(country_cov, "C_country_coverage.csv")

fig_c2 <- ggplot(country_cov, aes(coverage_pct, fct_reorder(country, coverage_pct), colour = Region)) +
  geom_vline(xintercept = overall_O_pct, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.2) +
  geom_point(size = 3) +
  scale_colour_manual(values = region_colours(d$Region)) +
  labs(x = "Tetravalent O1/O2/O3/O5 coverage (%)", y = NULL, colour = "Region")
# title    = "Tetravalent O-vaccine coverage by country (n \u2265 20)"                  (removed for Frontiers; caption)
# subtitle = sprintf("Dashed line = pooled African estimate (%.1f%%)", overall_O_pct)  (removed for Frontiers; caption)
save_plot("FigC2_country_coverage_forest.png", fig_c2, width = 9, height = 6)

## ---- C3. K-locus cumulative coverage curve by region -------------
k_top20 <- top_levels(d$K_locus_clean, 20)
region_curve <- coverage_curve(d, "K_locus_clean", k_top20, group_col = "Region", n_boot = 500)
write_csv(region_curve, "C_region_K_coverage_curve.csv")

fig_c3 <- ggplot(region_curve, aes(rank, cum_coverage, colour = group, fill = group)) +
  geom_hline(yintercept = 70, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.6) +
  scale_x_continuous(breaks = seq_along(k_top20), labels = k_top20) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  scale_colour_manual(values = region_colours(d$Region)) +
  scale_fill_manual(values = region_colours(d$Region)) +
  labs(x = NULL, y = "Cumulative coverage (%)", colour = NULL, fill = NULL) +
  # title = "K-locus cumulative coverage by African region (global top-20)"  (removed for Frontiers; caption)
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 11))
save_plot("FigC3_K_coverage_by_region.png", fig_c3, width = 9, height = 5.5)

## ---- C4. Dominant clonal group per country -----------------------
cg_country <- d %>%
  filter(country %in% big_countries) %>%
  count(country, clonal_group) %>%
  group_by(country) %>% mutate(pct = 100 * n / sum(n)) %>%
  slice_max(pct, n = 1) %>% ungroup() %>% arrange(desc(pct))
write_csv(cg_country, "C_dominant_CG_by_country.csv")

fig_c4 <- ggplot(cg_country, aes(pct, fct_reorder(country, pct))) +
  geom_col(fill = "#d6336c", alpha = 0.85, width = 0.6) +
  geom_text(aes(label = paste0(clonal_group, " (", round(pct, 0), "%)")), hjust = -0.05, size = LABEL_SIZE) +
  scale_x_continuous(limits = c(0, 110)) +
  labs(x = "% of country's isolates in dominant clonal group", y = NULL)
# title    = "Country-level clonal expansion"               (removed for Frontiers; caption)
# subtitle = "Label = dominant clonal group and its share"  (removed for Frontiers; caption)
save_plot("FigC4_dominant_clone_by_country.png", fig_c4, width = 9, height = 5.5)

## ---- C5. Clonal-group x country heatmap (top-20 CGs) -------------
top_cgs <- top_levels(d$clonal_group, 20)
heat_df <- d %>%
  filter(country %in% big_countries, clonal_group %in% top_cgs) %>%
  count(country, clonal_group) %>%
  group_by(country) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()

fig_c5 <- ggplot(heat_df, aes(clonal_group, country, fill = pct)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(pct >= 5, round(pct, 0), "")), size = LABEL_SIZE - 0.6) +
  scale_fill_gradient(low = "white", high = "#c92a2a", name = "% of country's\nisolates") +
  labs(x = NULL, y = NULL) +   # title = "Clonal group composition by country (top-20 CGs)"  (removed for Frontiers; caption)
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot("FigC5_CG_country_heatmap.png", fig_c5, width = 10, height = 6)
cat("Saved FigC1-FigC5 + C_*.csv\n")