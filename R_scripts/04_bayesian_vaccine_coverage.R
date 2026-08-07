## ==================================================================
## 04 · Bayesian hierarchical vaccine coverage   (Objective 3 + gaps)
## ------------------------------------------------------------------
## brms + tidybayes. Every model follows the same 5 steps:
##   1. binary outcome -> bernoulli()
##   2. fit with brm() (cached in MODEL_DIR)
##   3. check convergence (Rhat, divergences)
##   4. posterior predictive check
##   5. extract draws ONCE, reuse for every table and plot
##
## Questions: Q1 coverage adj. for sampling; Q2 ~Region (incl. combined
## K-locus vs O-antigen forest plot + publication table); Q5 ~ESBL+CP;
## Q6 ~Neonatal; Q6b ~Sepsis; Q7 ~Year; full multivariable model
## (Region + Year + ESBL + CP + FastBAPS); KL prevalence; region gaps.
## ==================================================================
source("R_scripts/00_utils.R")
suppressMessages({
  library(brms)
  library(posterior)
  library(bayesplot)   # pp_check() only
  library(tidybayes)
})

## ---- MCMC config (named once, used by every brm() call) ----------
N_CHAINS <- 4
N_ITER   <- 4000
N_WARMUP <- 1000
N_CORES  <- max(1, parallel::detectCores() - 1)
N_DRAWS  <- NULL                          # NULL = use all post-warmup draws
STAN_CONTROL <- list(adapt_delta = 0.95, max_treedepth = 12)
MODEL_DIR    <- "models_bayesian"
dir.create(MODEL_DIR, showWarnings = FALSE)
options(mc.cores = N_CORES)

## ---- Load data ---------------------------------------------------
d <- readRDS("metadata_with_vaccine_flags.rds")
n_total <- nrow(d)
cat("Loaded", n_total, "genomes with vaccine-coverage flags\n")
stopifnot(all(c("K_locus_clean", "O_type_clean", "covered_by_K", "covered_by_O",
                "ESBL_status", "CP_status", "NeoSepsis_status", "Region") %in% colnames(d)))

## ---- Column availability: set has_* flags, skip cleanly if missing
resolve_column <- function(data, candidates, label) {
  hit <- candidates[candidates %in% colnames(data)]
  if (length(hit) >= 1) {
    cat(sprintf("  [OK]      %-18s -> '%s'\n", label, hit[1]))
    list(present = TRUE, values = data[[hit[1]]])
  } else {
    cat(sprintf("  [MISSING] %-18s -> skipped\n", label))
    list(present = FALSE, values = rep(NA, nrow(data)))
  }
}
cat("\n--- Column availability ---\n")
r_fastbaps <- resolve_column(d, c("FastBAPS", "fastbaps", "FastBAPS_cluster"), "FastBAPS")
r_country  <- resolve_column(d, c("Country", "country"), "Country")
r_year     <- resolve_column(d, c("collection_year", "Collection_Year", "Year", "year"), "Collection year")

has_fastbaps <- r_fastbaps$present
has_country  <- r_country$present
has_year     <- r_year$present

d$Region   <- factor(d$Region)
d$FastBAPS <- if (has_fastbaps) factor(r_fastbaps$values) else NA
d$Country  <- if (has_country)  factor(r_country$values)  else NA
if (has_year) {
  d$collection_year_num <- suppressWarnings(as.numeric(as.character(r_year$values)))
  d$collection_year_c   <- d$collection_year_num - median(d$collection_year_num, na.rm = TRUE)
} else {
  d$collection_year_c <- NA
}

## ---- Binary predictors / outcomes --------------------------------
d <- d %>%
  mutate(
    covered_by_K       = as.numeric(covered_by_K),
    covered_by_O       = as.numeric(covered_by_O),
    is_ESBL            = as.numeric(ESBL_status == "ESBL"),
    is_CP              = as.numeric(CP_status == "CP"),
    is_neonatal_sepsis = as.numeric(NeoSepsis_status == "Neonatal sepsis"),
    is_sepsis          = as.numeric(Sepsis_status == "Sepsis")
  )

## The two outcomes every question is fitted for.
outcome_defs <- list(
  K_vaccine = list(col = "covered_by_K", label = "K-vaccine (top-20 K-locus)",   plot_label = "K vaccine (top-20 K-locus)"),
  O_vaccine = list(col = "covered_by_O", label = "O-vaccine (tetravalent O-family)", plot_label = "O vaccine (tetravalent O-family)")
)

region_levels  <- sort(unique(as.character(d$Region)))
REGION_COLOURS <- region_colours(d$Region)
results_log    <- list()

## ==================================================================
## SECTION 1 — HELPERS
## 1a-1d: brms mechanics.  1e onwards: tidybayes (draws in/out).
## ==================================================================

## -- 1a. Weakly-informative priors, built from the formula RHS --
default_priors <- function(include_b = TRUE, include_sd = TRUE) {
  priors <- list(
    if (include_b)  prior(normal(0, 1.5), class = "b"),
    prior(normal(0, 2), class = "Intercept"),
    if (include_sd) prior(exponential(1), class = "sd")
  )
  Reduce(`+`, Filter(Negate(is.null), priors))
}
make_priors <- function(rhs) {
  has_re    <- grepl("\\([^|]*\\|[^)]*\\)", rhs)
  fixed     <- trimws(gsub("\\s+", " ", gsub("\\+", " ", gsub("\\([^|]*\\|[^)]*\\)", "", rhs))))
  has_b     <- !(fixed == "" || fixed == "1")
  default_priors(include_b = has_b, include_sd = has_re)
}
formula_vars <- function(rhs) all.vars(as.formula(paste0("~ ", rhs)))

## -- 1b. Fit (or load cached) one brms model --
fit_bayes <- function(rhs, data, file, priors = NULL) {
  data <- as.data.frame(dplyr::ungroup(data))
  missing_vars <- setdiff(setdiff(formula_vars(rhs), "y"), colnames(data))
  if (length(missing_vars) > 0)
    stop(sprintf("fit_bayes('%s'): missing columns: %s (delete stale cache in %s and re-run)",
                 rhs, paste(missing_vars, collapse = ", "), MODEL_DIR), call. = FALSE)
  brm(
    formula = as.formula(paste0("y ~ ", rhs)),
    data = data, family = bernoulli(),
    prior = if (is.null(priors)) make_priors(rhs) else priors,
    chains = N_CHAINS, iter = N_ITER, warmup = N_WARMUP, cores = N_CORES,
    control = STAN_CONTROL, seed = 42, refresh = 0, silent = 2,
    file = file.path(MODEL_DIR, file), file_refit = "on_change"
  )
}

## -- 1c. Convergence check (Rhat + divergences) --
check_convergence <- function(fit, label) {
  bad <- brms::rhat(fit); bad <- bad[!is.na(bad) & bad > 1.01]
  cat(if (length(bad)) sprintf("  [WARN] %s: %d Rhat > 1.01\n", label, length(bad))
      else sprintf("  [OK]   %s: Rhat <= 1.01\n", label))
  ndiv <- sum(subset(nuts_params(fit), Parameter == "divergent__")$Value)
  cat(if (ndiv) sprintf("  [WARN] %s: %d divergent transitions\n", label, ndiv)
      else sprintf("  [OK]   %s: no divergences\n", label))
  invisible(ndiv)
}

## -- 1d. Posterior predictive check --
check_fit <- function(fit, label, filename, ndraws = 100) {
  p <- pp_check(fit, ndraws = ndraws)   # + labs(title = sprintf("Posterior predictive check: %s", label))  (removed for Frontiers)
  save_plot(filename, p, width = 6, height = 4)
  invisible(p)
}

## -- 1e. Fixed-effect draws / summaries (tidybayes) --
gather_fixef_draws <- function(fit) {
  fit %>% gather_draws(`b_.*`, regex = TRUE) %>% ungroup() %>%
    mutate(term = str_remove(.variable, "^b_"))
}
tidy_fixef <- function(fit, model_label) {
  gather_fixef_draws(fit) %>% group_by(term) %>% mean_qi(.value, .width = 0.95) %>%
    transmute(model = model_label, term,
              log_odds = .value, log_odds_lo95 = .lower, log_odds_hi95 = .upper,
              or = exp(.value), or_lo95 = exp(.lower), or_hi95 = exp(.upper))
}
tidy_ranef_sd <- function(fit, model_label) {
  fit %>% gather_draws(`sd_.*`, regex = TRUE) %>% ungroup() %>%
    group_by(.variable) %>% mean_qi(.value, .width = 0.95) %>%
    transmute(model = model_label, term = .variable,
              sd_estimate = .value, sd_lo95 = .lower, sd_hi95 = .upper)
}

## -- 1f. Adjusted probability per level (the core reusable object) --
level_draws <- function(fit, newdata, level_col, ndraws = N_DRAWS) {
  newdata %>% add_epred_draws(fit, re_formula = NA, ndraws = ndraws) %>% ungroup() %>%
    transmute(level = as.character(.data[[level_col]]), pct = 100 * .epred, .draw)
}
level_summary <- function(draws) {
  draws %>% group_by(level) %>% mean_qi(pct, .width = 0.95) %>%
    rename(mean_pct = pct, lo95_pct = .lower, hi95_pct = .upper) %>% arrange(mean_pct)
}
overall_draws <- function(fit, ndraws = N_DRAWS) {
  data.frame(.dummy = 1) %>% add_epred_draws(fit, re_formula = NA, ndraws = ndraws) %>%
    ungroup() %>% transmute(pct = 100 * .epred, .draw)
}
overall_summary <- function(draws) {
  draws %>% mean_qi(pct, .width = 0.95) %>%
    transmute(mean_pct = pct, lo95_pct = .lower, hi95_pct = .upper)
}

## -- 1g. Posterior pairwise level gaps (credible or not) --
level_pairwise_gaps <- function(draws, control = NULL) {
  draws %>%
    compare_levels(pct, by = level,
                   comparison = if (is.null(control)) "pairwise" else "control",
                   control = control) %>%
    group_by(level) %>% mean_qi(pct, .width = 0.95) %>%
    rename(comparison = level, diff_pct = pct, diff_lo95 = .lower, diff_hi95 = .upper) %>%
    arrange(diff_pct)
}

## -- 1i. Plot helpers (all take level_draws() output directly) --
forest_plot_levels_faceted <- function(draws, title, xlab, region_lookup = NULL, level_order = NULL) {
  if (is.null(level_order)) {
    draws <- draws %>% group_by(vaccine) %>% mutate(level_o = fct_reorder(level, pct)) %>% ungroup()
  } else {
    draws <- draws %>% mutate(level_o = factor(level, levels = level_order))
  }
  if (!is.null(region_lookup)) {
    draws <- draws %>% left_join(region_lookup, by = "level") %>%
      mutate(region = ifelse(is.na(region), "Unknown", region))
    p <- ggplot(draws, aes(pct, level_o, colour = region)) +
      scale_colour_manual(values = c(REGION_COLOURS, Unknown = "grey60"), name = "Dominant\nregion")
  } else {
    p <- ggplot(draws, aes(pct, level_o))
  }
  p + stat_pointinterval(.width = c(0.5, 0.95), point_interval = mean_qi, point_size = 2.4,
                         colour = if (is.null(region_lookup)) "#1971c2" else NULL) +
    facet_wrap(~vaccine, ncol = 2, scales = "free_y") +
    labs(x = xlab, y = NULL)   # title = title  (removed for Frontiers; caption)
}

half_eye_plot_levels_faceted <- function(draws, title, region_lookup = NULL, level_order = NULL) {
  draws <- draws %>%
    group_by(vaccine, level) %>% mutate(med = median(pct)) %>% ungroup()
  
  if (is.null(level_order)) {
    draws <- draws %>% group_by(vaccine) %>% mutate(level_o = fct_reorder(level, med)) %>% ungroup()
  } else {
    draws <- draws %>% mutate(level_o = factor(level, levels = level_order))
  }
  
  if (!is.null(region_lookup)) {
    draws <- draws %>% left_join(region_lookup, by = "level") %>%
      mutate(region = ifelse(is.na(region), "Unknown", region))
    p <- ggplot(draws, aes(pct, level_o, fill = region)) +
      scale_fill_manual(values = c(REGION_COLOURS, Unknown = "grey60"), name = "Region")
  } else {
    p <- ggplot(draws, aes(pct, level_o))
  }
  p + stat_halfeye(.width = c(0.5, 0.95), point_interval = median_qi, alpha = 0.75, colour = "grey20") +
    facet_wrap(~vaccine, ncol = 2, scales = "fixed") +   # <-- changed from "free_y"
    labs(x = "Adjusted coverage (%)", y = NULL)   # title = title  (removed for Frontiers; caption)
}

## -- 1i-bis. Combined K-locus vs O-antigen forest plot + pub. table --
## Single dodged forest plot: one row per region, both vaccines overlaid
## (in place of the old per-vaccine facets / ridgelines).
combined_forest_plot_region <- function(tab, level_order, vaccine_colours) {
  tab %>%
    mutate(level = factor(level, levels = level_order)) %>%
    ggplot(aes(x = mean_pct, y = level, colour = vaccine)) +
    geom_errorbarh(aes(xmin = lo95_pct, xmax = hi95_pct), height = 0,
                   position = position_dodge(width = 0.5), linewidth = 0.8) +
    geom_point(position = position_dodge(width = 0.5), size = 3) +
    scale_colour_manual(values = vaccine_colours, name = NULL) +
    labs(x = "Adjusted coverage (%), mean and 95% credible interval", y = NULL) +
    theme(legend.position = "top")
}

## Wide, publication-ready table: one row per region, both vaccines side
## by side as "mean (95% CrI)" strings with their own n column.
publication_table_region <- function(tab, level_order, vaccine_short) {
  tab %>%
    mutate(vaccine_key = recode(vaccine, !!!vaccine_short),
           ci_label     = sprintf("%.1f (%.1f\u2013%.1f)", mean_pct, lo95_pct, hi95_pct)) %>%
    select(level, vaccine_key, ci_label, n) %>%
    pivot_wider(names_from = vaccine_key, values_from = c(ci_label, n), names_glue = "{vaccine_key}_{.value}") %>%
    mutate(level = factor(level, levels = level_order)) %>%
    arrange(level) %>%
    rename(Region = level)
}
or_forest_plot <- function(fit, title, xlab = "Odds ratio (mean, 50% / 95% CI)") {
  gather_fixef_draws(fit) %>% filter(term != "Intercept") %>%
    mutate(or = exp(.value), term = fct_reorder(term, or)) %>%
    ggplot(aes(or, term)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    stat_pointinterval(.width = c(0.5, 0.95), point_interval = mean_qi, colour = "#c92a2a", point_size = 2.6) +
    labs(x = xlab, y = NULL)   # title = title  (removed for Frontiers; caption)
}
half_eye_or_plot <- function(fits_named, terms_named, title, xlab = "Odds ratio (posterior density)") {
  bind_rows(lapply(names(fits_named), function(nm) {
    gather_fixef_draws(fits_named[[nm]]) %>% filter(term == terms_named[[nm]]) %>%
      transmute(or = exp(.value), term_label = nm)
  })) %>%
    ggplot(aes(or, fct_reorder(term_label, or, .fun = median))) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    stat_halfeye(.width = c(0.5, 0.95), point_interval = median_qi, fill = "#c92a2a", alpha = 0.75, colour = "grey20") +
    labs(x = xlab, y = NULL)   # title = title  (removed for Frontiers; caption)
}
gap_forest_plot <- function(gap_tab, title, xlab = "Difference in adjusted coverage (pp)") {
  gap_tab %>% mutate(comparison = fct_reorder(comparison, diff_pct)) %>%
    ggplot(aes(diff_pct, comparison)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbarh(aes(xmin = diff_lo95, xmax = diff_hi95), height = 0.15, colour = "#9c36b5") +
    geom_point(size = 2.6, colour = "#9c36b5") +
    labs(x = xlab, y = NULL)   # title = title  (removed for Frontiers; caption)
}

## ==================================================================
## SECTION 2 — Q1: true coverage adjusted for uneven sampling
## y ~ 1 + (1|Country)
## ==================================================================
cat("\n=== Q1: true coverage adjusted for sampling ===\n")
if (!has_country) {
  cat("  [SKIPPED] no Country column\n"); results_log$Q1 <- "skipped: no Country"
} else {
  q1_results <- list()
  for (oc in names(outcome_defs)) {
    lbl <- outcome_defs[[oc]]$label
    dat <- d %>% transmute(y = .data[[outcome_defs[[oc]]$col]], Country)
    fit <- fit_bayes("1 + (1|Country)", dat, file = paste0("Q1_", oc))
    check_convergence(fit, paste("Q1", lbl))
    check_fit(fit, paste("Q1", lbl), sprintf("ppcheck_Q1_%s.png", oc))
    est <- overall_summary(overall_draws(fit))
    q1_results[[oc]] <- est %>% mutate(vaccine = outcome_defs[[oc]]$plot_label)
    cat(sprintf("  %s: %.1f%% [%.1f, %.1f]\n", lbl, est$mean_pct, est$lo95_pct, est$hi95_pct))
  }
  q1_tab <- bind_rows(q1_results)
  write_csv(q1_tab, "Bayesian_Q1_true_coverage_adjusted.csv")
  p_q1 <- ggplot(q1_tab, aes(mean_pct, vaccine)) +
    geom_errorbarh(aes(xmin = lo95_pct, xmax = hi95_pct), height = 0.15, colour = "#2f9e44") +
    geom_point(size = 3.2, colour = "#2f9e44") +
    labs(x = "Adjusted coverage (%)", y = NULL)   # title = "True vaccine coverage adjusted for uneven sampling"  (removed for Frontiers; caption)
  save_plot("FigB1_overall_coverage_adjusted.png", p_q1, width = 8, height = 3)
  results_log$Q1 <- "run"
}


## ==================================================================
## SECTION 3 — Q2: coverage by Region
## y ~ Region + (1|Country)
## ==================================================================
cat("\n=== Q2: coverage ~ Region ===\n")
if (!has_country) {
  cat("  [SKIPPED] no Country column\n"); results_log$Q2 <- "skipped: no Country"
} else {
  q2_draws_list <- list(); q2_tabs <- list()
  for (oc in names(outcome_defs)) {
    lbl <- outcome_defs[[oc]]$label
    dat <- d %>% transmute(y = .data[[outcome_defs[[oc]]$col]], Region, Country)
    fit <- fit_bayes("Region + (1|Country)", dat, file = paste0("Q2_", oc))
    check_convergence(fit, paste("Q2", lbl))
    check_fit(fit, paste("Q2", lbl), sprintf("ppcheck_Q2_%s.png", oc))
    draws <- level_draws(fit, data.frame(Region = region_levels), "Region")
    q2_draws_list[[oc]] <- draws %>% mutate(vaccine = outcome_defs[[oc]]$plot_label)
    n_by_level <- as.data.frame(table(Region = dat$Region), responseName = "n") %>%
      transmute(level = as.character(Region), n)
    tab <- level_summary(draws) %>% left_join(n_by_level, by = "level")
    write_csv(tab, sprintf("Bayesian_Q2_coverage_by_region_%s.csv", oc))
    q2_tabs[[oc]] <- tab %>% mutate(vaccine = outcome_defs[[oc]]$plot_label)
  }
  
  q2_draws_all       <- bind_rows(q2_draws_list)
  region_self_lookup <- data.frame(level = region_levels, region = region_levels)
  n_region_levels    <- n_distinct(q2_draws_all$level)
  
  save_plot("FigB2_coverage_by_region.png",
            forest_plot_levels_faceted(q2_draws_all, "Vaccine coverage by region", "Adjusted coverage (%)",
                                       region_lookup = region_self_lookup) +
              geom_vline(xintercept = 90, linetype = "dotted", colour = "grey40"),
            width = 11.5, height = max(4.5, 1.2 + 0.3 * n_region_levels))
  
  ## Lock in ONE region order (e.g. by O-vaccine median coverage) so
  ## both facets share the same y-axis, and drop the legend since the
  ## fill colour duplicates the y-axis labels here.
  region_level_order <- q2_draws_all %>%
    filter(vaccine == outcome_defs$O_vaccine$plot_label) %>%
    group_by(level) %>% summarise(med = median(pct), .groups = "drop") %>%
    arrange(med) %>% pull(level)
  
  save_plot("FigB2b_coverage_by_region_halfeye.png",
            half_eye_plot_levels_faceted(q2_draws_all, "Vaccine coverage by region",
                                         region_lookup = region_self_lookup,
                                         level_order = region_level_order) +
              theme(legend.position = "none"),
            width = 12, height = max(4, 0.7 * n_region_levels))
  
  ## ---- Combined forest plot: K locus vs O antigen, both on one axis ----
  q2_all <- bind_rows(q2_tabs)   # level, mean_pct, lo95_pct, hi95_pct, n, vaccine
  vaccine_colours <- setNames(c("#f08c00", "#1971c2"),
                              c(outcome_defs$K_vaccine$plot_label, outcome_defs$O_vaccine$plot_label))
  save_plot("FigB2c_coverage_by_region_combined.png",
            combined_forest_plot_region(q2_all, region_level_order, vaccine_colours),
            width = 8, height = max(3.5, 0.7 * n_region_levels))
  
  ## ---- Publication-ready wide table: Region | K locus % (CrI) | n | O antigen % (CrI) | n ----
  vaccine_short <- c("K_locus", "O_antigen")
  names(vaccine_short) <- c(outcome_defs$K_vaccine$plot_label, outcome_defs$O_vaccine$plot_label)
  pub_tab_region <- publication_table_region(q2_all, region_level_order, vaccine_short) %>%
    select(Region, K_locus_ci_label, K_locus_n, O_antigen_ci_label, O_antigen_n) %>%
    rename(`K locus, % (95% CrI)` = K_locus_ci_label, n_K_locus = K_locus_n,
           `O antigen, % (95% CrI)` = O_antigen_ci_label, n_O_antigen = O_antigen_n)
  write_csv(pub_tab_region, "Table1_vaccine_coverage_by_region_publication.csv")
  print(pub_tab_region)
  
  results_log$Q2 <- "run"
}

## ==================================================================
## SECTION 4 — Q5/Q6/Q6b/Q7: simple fixed-effect models
## ==================================================================
run_fixef_question <- function(rhs, file_prefix, header) {
  cat(sprintf("\n=== %s ===\n", header))
  tabs <- list(); fits <- list()
  for (oc in names(outcome_defs)) {
    lbl <- outcome_defs[[oc]]$label
    vars <- setdiff(formula_vars(rhs), "y")
    dat  <- d %>% transmute(y = .data[[outcome_defs[[oc]]$col]], across(all_of(vars)))
    dat  <- dat[complete.cases(dat), ]        # drop rows with NA predictors (e.g. missing year)
    fit  <- fit_bayes(rhs, dat, file = paste0(file_prefix, "_", oc))
    check_convergence(fit, paste(header, lbl))
    check_fit(fit, paste(header, lbl), sprintf("ppcheck_%s_%s.png", file_prefix, oc))
    tabs[[oc]] <- tidy_fixef(fit, lbl); fits[[oc]] <- fit
  }
  write_csv(bind_rows(tabs), sprintf("Bayesian_%s.csv", file_prefix))
  fits
}
q5_fits  <- run_fixef_question("is_ESBL + is_CP",   "Q5",  "Q5: covered ~ ESBL + CP")
q6_fits  <- run_fixef_question("is_neonatal_sepsis", "Q6",  "Q6: covered ~ neonatal sepsis")
q6b_fits <- run_fixef_question("is_sepsis",          "Q6b", "Q6b: covered ~ sepsis")
results_log$Q5 <- results_log$Q6 <- results_log$Q6b <- "run"

if (has_year) {
  q7_fits <- run_fixef_question("collection_year_c", "Q7", "Q7: covered ~ collection year")
  results_log$Q7 <- "run"
} else {
  cat("\n=== Q7 ===\n  [SKIPPED] no collection_year column\n")
  results_log$Q7 <- "skipped: no year"
}

## ---- Predictors panel (odds-ratio half-eye per vaccine) ----------
for (oc in names(outcome_defs)) {
  fits_named  <- list(ESBL = q5_fits[[oc]], CP = q5_fits[[oc]],
                      `Neonatal sepsis` = q6_fits[[oc]], Sepsis = q6b_fits[[oc]])
  terms_named <- list(ESBL = "is_ESBL", CP = "is_CP",
                      `Neonatal sepsis` = "is_neonatal_sepsis", Sepsis = "is_sepsis")
  save_plot(sprintf("FigB6b_predictors_halfeye_%s.png", oc),
            half_eye_or_plot(fits_named, terms_named,
                             sprintf("Predictors of vaccine coverage - %s", outcome_defs[[oc]]$plot_label)),
            width = 8, height = 4)
}

## ==================================================================
## SECTION 5 — full multivariable model
## y ~ Region + Year + ESBL + CP +(1|Country)
## ==================================================================
cat("\n=== Full multivariable model ===\n")
fixed_terms <- c("Region", if (has_year) "collection_year_c", "is_ESBL", "is_CP")
full_rhs <- paste(c(fixed_terms, if (has_country) "(1|Country)"), collapse = " + ")
cat("  RHS:", full_rhs, "\n")
for (oc in names(outcome_defs)) {
  lbl <- outcome_defs[[oc]]$label
  dat <- d %>%
    transmute(y = .data[[outcome_defs[[oc]]$col]], Region, collection_year_c, is_ESBL, is_CP, Country) %>%
    filter(if (has_year) !is.na(collection_year_c) else TRUE)
  fit <- fit_bayes(full_rhs, dat, file = paste0("Full_", oc))
  check_convergence(fit, paste("Full", lbl))
  check_fit(fit, paste("Full", lbl), sprintf("ppcheck_Full_%s.png", oc))
  write_csv(tidy_fixef(fit, lbl), sprintf("Bayesian_full_model_fixef_%s.csv", oc))
  if (has_country) write_csv(tidy_ranef_sd(fit, lbl), sprintf("Bayesian_full_model_ranef_%s.csv", oc))
  save_plot(sprintf("FigB5_full_model_fixef_%s.png", oc),
            or_forest_plot(fit, sprintf("Full model fixed effects (OR) - %s", outcome_defs[[oc]]$plot_label)),
            width = 8, height = 5)
}
results_log$Full_model <- "run"

## ==================================================================
## SECTION 6 — multilevel prevalence models for key K-loci
## y ~ Region + Year + (1|Country) + (1|FastBAPS)
## ==================================================================
cat("\n=== K-locus prevalence models (KL2, KL24, KL64, KL102) ===\n")
prev_re    <- c(if (has_country) "(1|Country)")
prev_fixed <- c("Region", if (has_year) "collection_year_c")
if (length(prev_re) == 0) {
  cat("  [SKIPPED] no clustering variable\n"); results_log$prevalence <- "skipped"
} else {
  prev_rhs <- paste(c(prev_fixed, prev_re), collapse = " + ")
  prev_results <- list()
  for (ag in c("KL2", "KL24", "KL64", "KL102")) {
    n_obs <- sum(d$K_locus_clean == ag, na.rm = TRUE)
    if (n_obs == 0) { cat(sprintf("  [SKIPPED] %s: 0 observed\n", ag)); next }
    dat <- d %>% transmute(y = as.numeric(K_locus_clean == ag), Region, collection_year_c, Country, FastBAPS) %>%
      filter(if (has_year) !is.na(collection_year_c) else TRUE)
    fit <- fit_bayes(prev_rhs, dat, file = paste0("Prevalence_", ag))
    check_convergence(fit, paste("Prevalence", ag))
    est <- overall_summary(overall_draws(fit))
    prev_results[[ag]] <- est %>% mutate(K_locus = ag, n_observed = n_obs)
    cat(sprintf("  %s: %.2f%% [%.2f, %.2f] (n=%d)\n", ag, est$mean_pct, est$lo95_pct, est$hi95_pct, n_obs))
  }
  if (length(prev_results) > 0) {
    prev_tab <- bind_rows(prev_results)
    write_csv(prev_tab, "Bayesian_key_Klocus_prevalence.csv")
    p_prev <- ggplot(prev_tab, aes(mean_pct, fct_reorder(K_locus, mean_pct))) +
      geom_errorbarh(aes(xmin = lo95_pct, xmax = hi95_pct), height = 0.15, colour = "#e8590c") +
      geom_point(size = 3.2, colour = "#e8590c") +
      labs(x = "Adjusted prevalence (%)", y = NULL)   # title = "Adjusted prevalence of key K-loci"  (removed for Frontiers; caption)
    save_plot("FigB10_key_Klocus_prevalence.png", p_prev, width = 8, height = 3)
  }
  results_log$prevalence <- "run"
}

## ==================================================================
## SECTION 7 — Objective 4 gap analysis + run log
## ==================================================================
cat("\n=== Objective 4: coverage gap analysis ===\n")

## Lowest-coverage groups per dimension (O-vaccine).
gap_files <- c(region = "Bayesian_Q2_coverage_by_region_O_vaccine.csv")
gap_tabs <- lapply(names(gap_files), function(nm) {
  fp <- gap_files[[nm]]
  if (file.exists(fp))
    read_csv(fp, show_col_types = FALSE) %>% mutate(dimension = nm) %>%
    arrange(mean_pct) %>% slice_head(n = 3) %>%
    transmute(dimension, level, mean_pct, lo95_pct, hi95_pct)
})
gap_tabs <- gap_tabs[!vapply(gap_tabs, is.null, logical(1))]
if (length(gap_tabs) > 0) {
  gap_summary <- bind_rows(gap_tabs) %>% arrange(mean_pct)
  write_csv(gap_summary, "Objective4_vaccine_gap_summary.csv")
  print(gap_summary)
}

## Credible region gaps vs the best-covered region (O-vaccine).
if (exists("q2_draws_all")) {
  o_draws     <- q2_draws_all %>% filter(vaccine == outcome_defs$O_vaccine$plot_label)
  best_region <- level_summary(o_draws) %>% slice_max(mean_pct, n = 1) %>% pull(level)
  region_gaps <- level_pairwise_gaps(o_draws, control = best_region)
  write_csv(region_gaps, "Objective4_region_gaps_vs_best_Ovaccine.csv")
  save_plot("FigB11_region_gaps_vs_best.png",
            gap_forest_plot(region_gaps, sprintf("O-vaccine coverage gap vs best region ('%s')", best_region)),
            width = 8, height = max(3, 0.5 * n_region_levels))
  results_log$objective4_region_gaps <- sprintf("run vs '%s'", best_region)
}

cat("\n=== RUN SUMMARY ===\n")
for (nm in names(results_log)) cat(sprintf("  %-22s : %s\n", nm, results_log[[nm]]))
cat("\nModels cached in", MODEL_DIR, "; tables + figures written to working directory.\n")