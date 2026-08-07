## ==================================================================
## run_all.R — Master runner for the Klebsiella pneumoniae
## vaccine-coverage pipeline.
##
## Sources the shared helpers, then runs each analysis stage in order.
## Run from the project root (the folder holding these scripts and the
## Results/, Kaptive_test/ inputs):
##
##     Rscript run_all.R
##
## Dependencies (install once):
##   install.packages(c("dplyr","tidyr","readr","stringr","forcats",
##     "scales","purrr","ggplot2","patchwork","VennDiagram",
##     "brms","posterior","bayesplot","tidybayes"))
##
## Notes:
##   - 00_utils.R is sourced first; each stage also sources it, so the
##     stages can still be run individually.
##   - brms models in stage 04 are cached in models_bayesian/, so a
##     re-run only refits models whose formula/data changed.
##   - Stage 10's Q14 is skipped automatically if the Rtab file is
##     absent (see RTAB_PATH in 10_functional_layer_q13b_q14.R).
## ==================================================================
source("R_scripts/00_utils.R")

scripts <- c(
  "R_scripts/01_prep_and_diversity.R",
  "R_scripts/02_coverage_curves.R",
  "R_scripts/03_vaccine_coverage.R",
  "R_scripts/04_bayesian_vaccine_coverage.R",
  "R_scripts/05_geographic_analysis.R",
  "R_scripts/06_within_type_gene_conservation.R",
  "R_scripts/07_pangenome_cazy_enrichment.R"
)

for (s in scripts) {
  cat("\n==================================================\n")
  cat("RUNNING:", s, "\n")
  cat("==================================================\n")
  source(s, echo = FALSE)
}
cat("\nPipeline complete.\n")
