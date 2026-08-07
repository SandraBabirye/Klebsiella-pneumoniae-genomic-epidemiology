## ==================================================================
## 01 · Data prep + antigenic diversity            (Objective 1)
## ------------------------------------------------------------------
## Loads the FastBAPS-clustered metadata, cleans the four Kaptive
## antigen columns, adds Region and the clinical/AMR grouping flags,
## and computes K/O-locus diversity + frequency tables.
##
## Column convention used throughout the pipeline:
##   *_locus_clean  -> genetic locus id   (diversity / lineage work)
##   *_type_clean   -> predicted serotype (vaccine serogroup coverage)
##
## Output: metadata_clean.rds, diversity_overall.csv,
##         K_locus_frequency_table.csv, O_locus_frequency_table.csv
## ==================================================================
source("R_scripts/00_utils.R")

d <- read_tsv("Results/Kleborate_analysis/Merged_kleborate_metadata.tsv",
              show_col_types = FALSE)
cat("Loaded", nrow(d), "genomes,", ncol(d), "columns\n")

## ---- Clean K/O locus and type calls ------------------------------
d <- d %>%
  mutate(
    K_locus_clean = ifelse(is.na(K_locus) | K_locus == "", "Untypeable", K_locus),
    O_locus_clean = ifelse(is.na(O_locus) | O_locus == "", "Untypeable", O_locus),
    K_type_clean  = ifelse(is.na(K_type)  | K_type  == "", "Untypeable", K_type),
    O_type_clean  = ifelse(is.na(O_type)  | O_type  == "", "Untypeable", O_type)
  )

## ---- Region (UN M49 African sub-regions) -------------------------
## Country column is `country`; mapped via the shared AFRICA_REGION
## lookup so scripts 01 and 05 can never disagree on a label.
stopifnot("country" %in% colnames(d))
d$Region <- map_region(d$country)

unmapped <- sort(unique(d$country[d$Region == "Unknown"]))
if (length(unmapped) > 0) {
  warning("Countries not in AFRICA_REGION (set to 'Unknown'): ",
          paste(unmapped, collapse = ", "))
}
cat("Region counts:\n"); print(sort(table(d$Region), decreasing = TRUE))

## ---- Clustering / surveillance-source columns (used in script 04)-
d <- d %>%
  mutate(
    collected_by = ifelse(is.na(collected_by) | collected_by == "", "Unknown", collected_by)
  )

## ---- Clinical / epidemiological grouping variables ---------------
d <- d %>%
  mutate(
    ESBL_status      = ifelse(!is.na(Bla_ESBL_acquired) & Bla_ESBL_acquired != "-", "ESBL", "Non-ESBL"),
    CP_status        = ifelse(!is.na(Bla_Carb_acquired) & Bla_Carb_acquired != "-", "CP", "Non-CP"),
    Sepsis_status    = ifelse(Sepsis_grouped == "Sepsis", "Sepsis", "Non-sepsis"),
    NeoSepsis_status = ifelse(Neonatal_sepsis_grouped == "neonatal_sepsis", "Neonatal sepsis", "Non-neonatal"),
    HV_status        = ifelse(is_HV_ST  %in% c("True", TRUE), "HV-ST",  "Non-HV-ST"),
    MDR_status       = ifelse(is_MDR_ST %in% c("True", TRUE), "MDR-ST", "Non-MDR-ST"),
    pathotype_clean  = ifelse(is.na(pathotype) | pathotype == "", "Unassigned", pathotype)
  )

## ---- Diversity: K-locus vs O-locus -------------------------------
## Diversity is a property of the genetic locus, so use *_locus_clean.
div_table <- bind_rows(
  K_locus = diversity_stats(d$K_locus_clean),
  O_locus = diversity_stats(d$O_locus_clean),
  .id = "locus"
)
cat("\nDiversity (K-locus vs O-locus):\n"); print(div_table)
write_csv(div_table, "diversity_overall.csv")

## ---- Frequency + cumulative-coverage tables ----------------------
freq_table <- function(x) {
  tab <- sort(table(x), decreasing = TRUE)
  data.frame(type = names(tab), n = as.integer(tab)) %>%
    mutate(pct     = round(100 * n / sum(n), 2),
           cum_pct = round(cumsum(n) / sum(n) * 100, 2))
}
k_freq <- freq_table(d$K_locus_clean) %>% rename(K_locus = type)
o_freq <- freq_table(d$O_locus_clean) %>% rename(O_locus = type)
write_csv(k_freq, "K_locus_frequency_table.csv")
write_csv(o_freq, "O_locus_frequency_table.csv")

saveRDS(d, "metadata_clean.rds")
cat("\nSaved metadata_clean.rds + diversity / frequency tables\n")