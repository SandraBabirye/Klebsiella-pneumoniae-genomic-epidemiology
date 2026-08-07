## ==================================================================
## 00_utils.R
## Shared helpers for the Klebsiella pneumoniae vaccine-coverage
## pipeline. Every analysis script sources this file (sourcing it more
## than once is harmless). It defines: the output directory, one
## plotting theme, one figure-saving function that enforces 600 dpi,
## the single country -> Region lookup, shared colour palettes, and the
## small analysis helpers that used to be duplicated across scripts.
## ==================================================================

Sys.setlocale("LC_ALL", "C.UTF-8")

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(forcats)
  library(scales)
  library(purrr)
  library(ggplot2)
  library(binom)     # Wilson-score confidence intervals for coverage proportions
})

set.seed(42)

## ------------------------------------------------------------------
## Plot appearance
## One theme and one save function are used everywhere so that axis
## titles, axis text, legends and on-plot data labels are all large
## enough to read, and every figure is written at 600 dpi.
## ------------------------------------------------------------------
LABEL_SIZE <- 4.2   # geom_text() size for on-plot value / percent labels
PLOT_DPI   <- 300   # resolution for every saved figure

## ------------------------------------------------------------------
## Output directory
## All pipeline OUTPUTS (figures, tables, .rds, brms cache) go here.
## Raw INPUTS are still read from the project root (Results/,
## Kaptive_test/, the eggNOG / Rtab files) -- do NOT wrap those in out().
## Wrap every pipeline-produced write/read: out("file.csv") ->
## "Vaccine_coverage/file.csv".
## ------------------------------------------------------------------
OUTPUT_DIR <- "Results/Vaccine_coverage"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
out <- function(file) file.path(OUTPUT_DIR, file)

## Save a ggplot at the shared resolution, into OUTPUT_DIR. Use this
## instead of ggsave() so no figure can accidentally be written outside
## the output folder or below the target dpi.
## Frontiers requires figures in RGB colour mode: PNG output is written
## in RGB(A) by definition, so every figure produced here already meets
## that requirement (no CMYK conversion happens anywhere in the pipeline).
## NOTE: PLOT_DPI is currently 300 (Frontiers' minimum for colour art);
## raise it to 600 above if you want to match the header's stated target.
save_plot <- function(filename, plot, width, height) {
  ggsave(out(filename), plot, width = width, height = height,
         dpi = PLOT_DPI, device = "png")
  invisible(out(filename))
}

## Axis titles/text and legend title/text are bold + black on every
## plot (no grey text anywhere in the base theme). Individual plots
## may still layer a specific colour on top (e.g. the pareto charts'
## dual y-axes in script 03) -- those overrides already carry
## face = "bold", so they stay bold in their own colour.
theme_pub <- function(base_size = 14) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title       = element_text(size = base_size + 3, face = "bold", colour = "black"),
      plot.subtitle    = element_text(size = base_size, colour = "black"),
      axis.title       = element_text(size = base_size + 1, face = "bold", colour = "black"),
      axis.text        = element_text(size = base_size, face = "bold", colour = "black"),
      legend.title     = element_text(size = base_size, face = "bold", colour = "black"),
      legend.text      = element_text(size = base_size - 1, face = "bold", colour = "black"),
      strip.text       = element_text(size = base_size, face = "bold", colour = "black"),
      strip.background = element_rect(fill = "grey90"),
      panel.grid.minor = element_blank()
    )
}
theme_set(theme_pub())

## ------------------------------------------------------------------
## Geography: single source of truth for country -> Region
## UN M49 African sub-regions, restricted to the countries present in
## this (exclusively African) collection. Cameroon uses the official
## UN M49 label "Middle Africa". Defined ONCE here so no two scripts
## can disagree on a region label.
## ------------------------------------------------------------------
AFRICA_REGION <- c(
  # Northern Africa
  Algeria = "Northern Africa", Egypt = "Northern Africa", Libya = "Northern Africa",
  Morocco = "Northern Africa", Tunisia = "Northern Africa",
  # Eastern Africa
  Ethiopia = "Eastern Africa", Kenya = "Eastern Africa", Madagascar = "Eastern Africa",
  Malawi = "Eastern Africa", Rwanda = "Eastern Africa", Tanzania = "Eastern Africa",
  Uganda = "Eastern Africa", Zambia = "Eastern Africa",
  # Middle Africa
  Cameroon = "Middle Africa",
  # Southern Africa
  Botswana = "Southern Africa", `South Africa` = "Southern Africa",
  # Western Africa
  Ghana = "Western Africa", Nigeria = "Western Africa", Senegal = "Western Africa"
)

## Map country names to Region. Trims whitespace and drops any
## ":subregion" suffix (e.g. "Nigeria: Lagos"). Unmatched -> "Unknown".
map_region <- function(country) {
  std <- trimws(sub(":.*$", "", trimws(country)))
  region <- unname(AFRICA_REGION[std])
  ifelse(is.na(region), "Unknown", region)
}

## ------------------------------------------------------------------
## Shared colour palettes (identical colours across all figures)
## ------------------------------------------------------------------
GROUP_COLOURS <- c(All = "#1a1a1a", Sepsis = "#d6336c",
                   `Neonatal sepsis` = "#f08c00", ESBL = "#1971c2", CP = "#2f9e44")

VACCINE_COLOURS <- c(O = "#1971c2", K = "#f08c00")

REGION_PALETTE <- c("#1971c2", "#e8590c", "#2f9e44", "#c92a2a",
                    "#9c36b5", "#f08c00", "#0c8599", "#495057")

## Named region -> colour map for whatever regions are present.
region_colours <- function(regions) {
  regions <- sort(unique(as.character(regions)))
  setNames(REGION_PALETTE[seq_along(regions)], regions)
}

## ------------------------------------------------------------------
## Small analysis helpers
## ------------------------------------------------------------------

## The n most frequent levels of a vector (used for "top-20 K-loci" etc).
top_levels <- function(x, n) {
  tab <- sort(table(x), decreasing = TRUE)
  names(tab)[seq_len(min(n, length(tab)))]
}

## 95% CI for the coverage (% TRUE) of a logical vector.
## Coverage is a single binomial proportion, so we use the Wilson-score
## interval (binom::binom.confint, method = "wilson") rather than a
## bootstrap. Wilson is the preferred interval for a proportion: it is
## exact-free, behaves correctly near 0% / 100% (where a percentile
## bootstrap collapses), and is trivially citable (Wilson 1927; the
## binom package, Dorai-Raj). Returns the SAME named vector as the old
## bootstrap version -- coverage_pct, lo95, hi95, all on the 0-100 scale
## -- so every downstream table/figure keeps working unchanged.
coverage_ci <- function(x_logical, conf.level = 0.95) {
  x <- as.logical(x_logical)
  x <- x[!is.na(x)]
  n <- length(x)
  if (n == 0) return(c(coverage_pct = NA_real_, lo95 = NA_real_, hi95 = NA_real_))
  k  <- sum(x)
  ci <- binom.confint(k, n, conf.level = conf.level, methods = "wilson")
  c(coverage_pct = 100 * k / n,
    lo95 = 100 * ci$lower,
    hi95 = 100 * ci$upper)
}

## Backward-compatible alias: older scripts call boot_ci(). It now
## returns the Wilson interval (the n_boot argument is accepted but
## ignored, since Wilson is analytic and needs no resampling).
boot_ci <- function(x_logical, n_boot = NULL) coverage_ci(x_logical)

## Diversity indices for a categorical vector (Shannon, Simpson, Pielou).
diversity_stats <- function(x) {
  tab <- table(x)
  p <- tab / sum(tab)
  n_types <- length(tab)
  shannon <- -sum(p * log(p))
  simpson_D <- sum(p^2)                # P(two random isolates share a type)
  data.frame(
    n_isolates = sum(tab), n_types = n_types,
    shannon = shannon, simpson_D = simpson_D,
    simpson_1mD = 1 - simpson_D,       # higher = more diverse
    pielou_evenness = shannon / log(n_types)
  )
}

## Cumulative-coverage curve. As locus types are added in `type_order`,
## what % of isolates are covered? Optionally split by a grouping column.
## At each rank the "covered / not covered" split is a binomial
## proportion, so the ribbon (lo / hi) is now a Wilson-score interval
## per rank (binom::binom.confint), consistent with coverage_ci(). No
## resampling is involved. `n_boot` is accepted but ignored, purely so
## existing calls that still pass n_boot = ... keep working.
coverage_curve <- function(data, locus_col, type_order,
                           group_col = NULL, n_boot = NULL) {
  grp_vals <- if (is.null(group_col)) rep("All", nrow(data)) else data[[group_col]]
  
  map_dfr(unique(grp_vals), function(g) {
    x_obs   <- data[[locus_col]][grp_vals == g]
    n       <- length(x_obs)
    covered <- rep(FALSE, n)
    rows    <- vector("list", length(type_order))
    for (i in seq_along(type_order)) {
      covered <- covered | (x_obs == type_order[i])
      k  <- sum(covered)
      ci <- if (n > 0) binom.confint(k, n, methods = "wilson") else
        data.frame(lower = NA_real_, upper = NA_real_)
      rows[[i]] <- data.frame(
        group        = g,
        locus_type   = type_order[i],
        rank         = i,
        cum_coverage = if (n > 0) 100 * k / n else NA_real_,
        lo           = 100 * ci$lower,
        hi           = 100 * ci$upper,
        n_group      = n
      )
    }
    out <- do.call(rbind, rows)
    out$locus_type <- factor(out$locus_type, levels = type_order)
    out
  })
}