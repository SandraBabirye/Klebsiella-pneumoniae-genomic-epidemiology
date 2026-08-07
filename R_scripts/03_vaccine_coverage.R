## ==================================================================
## 03 · Vaccine coverage — tables + figures   (Objectives 2 & 4 preview)
## ------------------------------------------------------------------
## O-antigen coverage uses O_type_clean (serotype-defined vaccines);
## K-antigen coverage uses K_locus_clean, since Kaptive K-serotype
## prediction is unreliable for many loci. Wilson-score CIs throughout.
## The clustering-adjusted Bayesian versions live in 04.
##
## Output: metadata_with_vaccine_flags.rds, coverage CSVs, Fig1–Fig7.
## ==================================================================
source("R_scripts/00_utils.R")
suppressMessages({
  library(patchwork)
  library(VennDiagram)
  library(grid)
})

d <- readRDS("metadata_clean.rds")
n_total <- nrow(d)
stopifnot(all(c("K_locus_clean", "O_locus_clean", "K_type_clean", "O_type_clean") %in% colnames(d)))

## ==================================================================
## PART A — TABLES
## ==================================================================

## ---- A1. O-antigen serogroup-FAMILY coverage (O1/O2/O3/O5) --------
## A strain counts toward a family if its O_type expresses that antigen
## (O1/O2 hybrids count for both). Stepwise valency = cumulative union.
d <- d %>%
  mutate(
    has_O1 = str_detect(O_type_clean, "^O1"),
    has_O2 = str_detect(O_type_clean, "^O2") | str_detect(O_type_clean, ",2"),
    has_O3 = str_detect(O_type_clean, "^O3"),
    has_O5 = str_detect(O_type_clean, "^O5")
  )
step_o1    <- d$has_O1
step_o12   <- d$has_O1 | d$has_O2
step_o123  <- d$has_O1 | d$has_O2 | d$has_O3
step_o1235 <- d$has_O1 | d$has_O2 | d$has_O3 | d$has_O5

valency_tab <- bind_rows(
  data.frame(vaccine = "O1 only",                   t(boot_ci(step_o1))),
  data.frame(vaccine = "O1+O2 (bivalent)",          t(boot_ci(step_o12))),
  data.frame(vaccine = "O1+O2+O3 (trivalent)",      t(boot_ci(step_o123))),
  data.frame(vaccine = "O1+O2+O3+O5 (tetravalent)", t(boot_ci(step_o1235)))
)
write_csv(valency_tab, "O_vaccine_valency_coverage.csv")

## ---- A2. Coverage by clinical subgroup (tetravalent O, top-20 K) --
subgroups <- list(
  All               = rep(TRUE, n_total),
  Sepsis            = d$Sepsis_status == "Sepsis",
  `Neonatal sepsis` = d$NeoSepsis_status == "Neonatal sepsis",
  ESBL              = d$ESBL_status == "ESBL",
  CP                = d$CP_status == "CP"
)
coverage_by_subgroup <- function(covered) {
  bind_rows(lapply(names(subgroups), function(g) {
    m <- subgroups[[g]]
    data.frame(group = g, n = sum(m), t(boot_ci(covered[m])))
  }))
}

k_top20         <- top_levels(d$K_locus_clean, 20)
covered_K_top20 <- d$K_locus_clean %in% k_top20

subgrp_tetra <- coverage_by_subgroup(step_o1235)      # reused for Fig 4
write_csv(subgrp_tetra,                        "O_tetravalent_coverage_by_subgroup.csv")
write_csv(coverage_by_subgroup(covered_K_top20), "K_top20_coverage_by_subgroup.csv")

## ---- A4. Minimal K-locus set to reach coverage thresholds --------
k_freq <- read_csv("K_locus_frequency_table.csv", show_col_types = FALSE)
n_for  <- function(th) which(k_freq$cum_pct >= th)[1]
threshold_tab <- data.frame(
  threshold_pct    = c(70, 80, 90),
  n_K_types_needed = c(n_for(70), n_for(80), n_for(90)),
  actual_cum_pct   = k_freq$cum_pct[c(n_for(70), n_for(80), n_for(90))]
)
write_csv(threshold_tab, "K_locus_threshold_table.csv")

## ---- A5. K (top-20) + O (tetravalent) overlap / complementarity --
d$covered_by_K <- covered_K_top20
d$covered_by_O <- step_o1235
combo_tab <- data.frame(
  metric = c("K-vaccine only", "O-vaccine only", "Covered by both",
             "Covered by neither", "Union (K OR O)", "K-vaccine alone", "O-vaccine alone"),
  pct = 100 * c(
    mean(d$covered_by_K & !d$covered_by_O),
    mean(d$covered_by_O & !d$covered_by_K),
    mean(d$covered_by_K &  d$covered_by_O),
    mean(!d$covered_by_K & !d$covered_by_O),
    mean(d$covered_by_K |  d$covered_by_O),
    mean(d$covered_by_K),
    mean(d$covered_by_O)
  )
)
write_csv(combo_tab, "K_O_combined_coverage.csv")

## ---- A6. Leaner combined formulation: top-10 K + top-5 O-types ---
k_top10     <- top_levels(d$K_locus_clean, 10)
o_top5      <- top_levels(d$O_type_clean, 5)
covered_K10 <- d$K_locus_clean %in% k_top10
covered_O5  <- d$O_type_clean %in% o_top5
combo10_tab <- bind_rows(
  data.frame(vaccine = "K-only (top-10 KL)",            t(boot_ci(covered_K10))),
  data.frame(vaccine = "O-only (top-5 O-types)",        t(boot_ci(covered_O5))),
  data.frame(vaccine = "Combined (top-10 K + top-5 O)", t(boot_ci(covered_K10 | covered_O5)))
)
write_csv(combo10_tab, "K10_O5_combined_coverage.csv")

## ---- A7. Subgroup-DERIVED K formulations (re-optimised per subset)-
## Ranks the top-20 K-loci WITHIN a subset, then asks how well that
## bespoke set covers the subset vs the global top-20 set.
derived_formulation <- function(mask, label) {
  covered_sub <- d$K_locus_clean %in% top_levels(d$K_locus_clean[mask], 20)
  bind_rows(
    data.frame(vaccine = sprintf("%s-derived top-20 K, in %s isolates", label, label), t(boot_ci(covered_sub[mask]))),
    data.frame(vaccine = sprintf("Global top-20 K, in %s isolates", label),            t(boot_ci(covered_K_top20[mask]))),
    data.frame(vaccine = sprintf("%s-derived top-20 K, whole collection", label),       t(boot_ci(covered_sub)))
  )
}
amr_mask <- d$ESBL_status == "ESBL" | d$CP_status == "CP"
neo_mask <- d$NeoSepsis_status == "Neonatal sepsis"
write_csv(derived_formulation(amr_mask, "AMR"),      "K_AMR_derived_formulation.csv")
write_csv(derived_formulation(neo_mask, "Neonatal"), "K_neonatal_derived_formulation.csv")

saveRDS(d, "metadata_with_vaccine_flags.rds")
cat("Saved coverage tables + metadata_with_vaccine_flags.rds\n")

## ==================================================================
## PART B — FIGURES
## ==================================================================
o_freq  <- read_csv("O_locus_frequency_table.csv", show_col_types = FALSE)
div_tab <- read_csv("diversity_overall.csv",       show_col_types = FALSE)


pareto_chart <- function(freq_df, locus_col, top_n, title, threshold_tab = NULL) {
  df   <- freq_df %>% slice_head(n = top_n) %>% mutate(type = fct_inorder(.data[[locus_col]]))
  ymax <- max(df$pct) * 1.15
  
  p <- ggplot(df, aes(type)) +
    geom_col(aes(y = pct), colour = "#1971c2", fill = NA, linewidth = 0.9, width = 0.7) +
    geom_line(aes(y = cum_pct * ymax / 100, group = 1), colour = "#f08c00", linewidth = 1.4) +
    geom_point(aes(y = cum_pct * ymax / 100), colour = "#f08c00", size = 1.8) +
    scale_y_continuous(
      name = "% of isolates", limits = c(0, ymax),
      sec.axis = sec_axis(~ . * 100 / ymax, name = "Cumulative coverage (%)", breaks = seq(0, 100, 25))
    ) +
    labs(x = NULL) +   # title = title  (removed for Frontiers; put in figure caption)
    theme(
      axis.text.x        = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 13, face = "bold", colour = "black"),
      axis.text.y         = element_text(face = "bold", colour = "black"),
      axis.title.y        = element_text(face = "bold", colour = "black"),
      axis.text.y.right    = element_text(face = "bold", colour = "black"),
      axis.title.y.right   = element_text(face = "bold", colour = "black"),
      plot.title          = element_text(face = "bold", size = 12),
      legend.position      = "none"
    )
  
  if (!is.null(threshold_tab)) {
    for (i in seq_len(nrow(threshold_tab))) {
      th <- threshold_tab$threshold_pct[i]; nn <- threshold_tab$n_K_types_needed[i]
      if (nn <= top_n) {
        p <- p +
          geom_hline(yintercept = th * ymax / 100, linetype = "dashed", colour = "black", linewidth = 0.9) +
          annotate("text", x = top_n, y = th * ymax / 100, label = paste0(th, "% (n=", nn, ")"),
                   vjust = -0.4, hjust = 1, size = LABEL_SIZE, colour = "black", fontface = "bold")
      }
    }
  }
  p
}
save_plot("Fig1_K_locus_pareto.png",
          pareto_chart(k_freq, "K_locus", 30, "K-locus diversity and cumulative coverage", threshold_tab),
          width = 8, height = 5)

n_for_o <- function(th) which(o_freq$cum_pct >= th)[1]
threshold_tab_o <- data.frame(
  threshold_pct    = c(70, 80, 90),
  n_K_types_needed = c(n_for_o(70), n_for_o(80), n_for_o(90)),
  actual_cum_pct   = o_freq$cum_pct[c(n_for_o(70), n_for_o(80), n_for_o(90))]
)

save_plot("Fig2_O_locus_pareto.png",
          pareto_chart(o_freq, "O_locus", nrow(o_freq), "O-locus diversity and cumulative coverage", threshold_tab_o),
          width = 5, height = 5)


## ---- Fig 3. Stepwise O-family valency ----------------------------
fig3 <- valency_tab %>% mutate(vaccine = fct_inorder(vaccine)) %>%
  ggplot(aes(vaccine, coverage_pct)) +
  geom_col(fill = "#2a9d8f", alpha = 0.85, width = 0.6) +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.15, colour = "grey20") +
  geom_text(aes(label = paste0(round(coverage_pct, 1), "%")), vjust = -1.4, size = LABEL_SIZE, fontface = "bold") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Cumulative population coverage (%)") +
  # title = "O-antigen valency coverage"
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 8),
        axis.text.y = element_text(size = 7.5),
        plot.title  = element_text(face = "bold", size = 10))
save_plot("Fig3_O_valency_stepwise.png", fig3, width = 5, height = 5)

## ---- Fig 4. Coverage across clinical subgroups (forest) ----------
all_est <- subgrp_tetra$coverage_pct[subgrp_tetra$group == "All"]
fig4 <- subgrp_tetra %>%
  mutate(group = fct_relevel(group, "CP", "ESBL", "Neonatal sepsis", "Sepsis", "All")) %>%
  ggplot(aes(coverage_pct, group)) +
  geom_vline(xintercept = all_est, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0.15, colour = "#1971c2") +
  geom_point(size = 3, colour = "#1971c2") +
  geom_text(aes(label = paste0(round(coverage_pct, 1), "%")), vjust = -1.1, size = LABEL_SIZE) +
  scale_x_continuous(limits = c(80, 100)) +
  labs(x = "Tetravalent O1/O2/O3/O5 coverage (%)", y = NULL)
# title    = "Vaccine coverage across clinical / AMR subgroups"        (removed for Frontiers; caption)
# subtitle = "Points = observed coverage, bars = 95% Wilson CI"        (removed for Frontiers; caption)
save_plot("Fig4_subgroup_forest.png", fig4, width = 8, height = 5)

## ---- Fig 5. Venn: K (top-20) vs O (tetravalent) ------------------
n_K <- sum(d$covered_by_K); n_O <- sum(d$covered_by_O); n_both <- sum(d$covered_by_K & d$covered_by_O)
venn <- draw.pairwise.venn(
  area1 = n_K, area2 = n_O, cross.area = n_both,
  category = c(paste0("K-vaccine (top-20 KL)\n", round(100 * n_K / n_total, 1), "%"),
               paste0("O-vaccine (tetravalent)\n", round(100 * n_O / n_total, 1), "%")),
  fill = c("#f08c00", "#1971c2"), alpha = 0.55,
  cat.pos = c(-30, 30), cat.dist = 0.055, cex = 1.6, cat.cex = 1.3, ind = FALSE
)
png("Fig5_K_O_venn.png", width = 2400, height = 2000, res = PLOT_DPI)
grid.newpage(); grid.draw(venn)
# Title removed for Frontiers (put in figure caption):
# grid.text("K-antigen vs O-antigen vaccine coverage overlap",
#           y = unit(0.97, "npc"), gp = gpar(fontsize = 16, fontface = "bold"))
dev.off()

## ---- Fig 6. Diversity comparison K vs O --------------------------
div_long <- div_tab %>%
  select(locus, n_types, shannon, simpson_1mD) %>%
  pivot_longer(-locus, names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric,
                         n_types     = "Number of distinct types",
                         shannon     = "Shannon diversity (H')",
                         simpson_1mD = "Simpson's diversity (1-D)"),
         metric = factor(metric, levels = c("Number of distinct types",
                                            "Shannon diversity (H')",
                                            "Simpson's diversity (1-D)")))
fig6 <- ggplot(div_long, aes(locus, value, fill = locus)) +
  geom_col(width = 0.6, alpha = 0.85) +
  geom_text(aes(label = round(value, 2)), vjust = -0.5, size = LABEL_SIZE) +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = c(K_locus = "#f08c00", O_locus = "#1971c2")) +
  labs(x = NULL, y = NULL) +   # title = "Antigenic diversity: capsule (K) vs LPS (O) loci"  (removed for Frontiers; caption)
  theme(legend.position = "none")
save_plot("Fig6_diversity_comparison.png", fig6, width = 10, height = 5)

## ---- Fig 7. Pathotype coverage + top K-loci in hvKp/Convergent ---
patho_cov <- d %>%
  group_by(pathotype_clean) %>%
  summarise(n = n(),
            `O-vaccine (tetravalent)` = 100 * mean(covered_by_O),
            `K-vaccine (top-20)`      = 100 * mean(covered_by_K), .groups = "drop") %>%
  pivot_longer(c(`O-vaccine (tetravalent)`, `K-vaccine (top-20)`),
               names_to = "vaccine", values_to = "pct")


pd <- position_dodge(width = 0.6)

p7a <- ggplot(patho_cov, aes(fct_reorder(pathotype_clean, pct, max), pct, colour = vaccine)) +
  geom_col(position = pd, width = 0.6, fill = NA, linewidth = 0.9) +
  # ADD group = vaccine inside aes() below:
  geom_text(aes(label = round(pct, 0), group = vaccine), position = pd,
            vjust = -0.5, hjust = 0.5, size = LABEL_SIZE - 0.4, colour = "black", fontface = "bold") +
  scale_colour_manual(values = c(`O-vaccine (tetravalent)` = "#1971c2", `K-vaccine (top-20)` = "#f08c00")) +
  scale_y_continuous(limits = c(0, 108)) +
  labs(x = NULL, y = "Coverage (%)", colour = NULL) +   # title = "Vaccine coverage by pathotype"  (removed for Frontiers; caption)
  theme(legend.position = "top",
        legend.text = element_text(size = 10, face = "bold"),
        axis.text  = element_text(face = "bold", colour = "black"),
        axis.text.x = element_text(angle = 15, hjust = 1),
        axis.title = element_text(face = "bold", colour = "black"),
        plot.title  = element_text(face = "bold", size = 12))


hv_conv <- d %>% filter(pathotype_clean %in% c("hvKp", "Convergent"))
k_top8 <- hv_conv %>% count(K_locus_clean, sort = TRUE) %>% slice_head(n = 8) %>% pull(K_locus_clean)
k_hv <- hv_conv %>%
  filter(K_locus_clean %in% k_top8) %>%
  count(K_locus_clean, pathotype_clean) %>%
  rename(K_locus = K_locus_clean)

p7b <- ggplot(k_hv, aes(fct_reorder(K_locus, n, sum), n, fill = pathotype_clean)) +
  geom_col(width = 0.6, position = "stack") +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5),
            colour = "white", fontface = "bold", size = 3.5) +
  coord_flip() +
  scale_fill_manual(values = c(hvKp = "#d6336c", Convergent = "#6a4c93")) +
  labs(x = NULL, y = "N isolates", fill = NULL) +
  # title = paste0("Top K-loci: hvKp + Convergent (n=", nrow(hv_conv), ")")  (removed for Frontiers; caption)
  theme(legend.position = "top",
        legend.text = element_text(size = 10, face = "bold"),
        axis.text  = element_text(face = "bold", colour = "black"),
        axis.title = element_text(face = "bold", colour = "black"),
        axis.text.x = element_text(angle = 20, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        plot.title  = element_text(face = "bold", size = 12))

save_plot("Fig7_pathotype_panel.png", p7a + p7b + plot_layout(widths = c(1.2, 1)), width = 10, height = 5)
cat("Saved Fig1-Fig7\n")