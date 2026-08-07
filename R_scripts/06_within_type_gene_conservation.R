## ==================================================================
## 09 · Functional layer, part 1 (Q13)
## ------------------------------------------------------------------
## Within-type sequence conservation of the K/O biosynthesis genes,
## from Kaptive per-gene output, plus Kaptive "Problems" QC flags.
## Asks: within isolates sharing the same locus call, how conserved is
## each gene at sequence level?
##
## Uses: Kaptive_test/kaptive_out_{K,O}.tsv, metadata_with_vaccine_flags.rds
## Output: kaptive_gene_level.rds + F_*.csv + FigF1/FigF2.
## ==================================================================
source("R_scripts/00_utils.R")

## Parse Kaptive's "<category>, details" gene lists into long rows.
## Each record is "geneID,pct_identity%,pct_coverage%[,flag]" and the
## records are ";"-separated. geneID = <locus>_<index>_<symbol>, where
## the symbol may itself contain underscores (e.g. "wzy_KL112").
parse_gene_details <- function(assembly_vec, field_vec) {
  map2_dfr(assembly_vec, field_vec, function(asm, field) {
    if (is.na(field) || field == "") return(NULL)
    items <- str_split(field, ";")[[1]]; items <- items[items != ""]
    map_dfr(items, function(it) {
      parts <- str_split(it, ",")[[1]]
      if (length(parts) < 3) return(NULL)
      gene_base <- str_remove(parts[1], "^[^_]+_[0-9]+_")                        # strip "KL112_06_"
      data.frame(
        assembly     = asm,
        gene_id      = parts[1],
        gene_symbol  = str_remove(gene_base, "_(KL|OL)[0-9A-Za-z\u03b1\u03b2\u03b3.]*$"),  # strip trailing "_KL112"
        pct_identity = suppressWarnings(as.numeric(str_remove(parts[2], "%"))),
        pct_coverage = suppressWarnings(as.numeric(str_remove(parts[3], "%"))),
        flag         = ifelse(length(parts) >= 4, parts[4], NA_character_),
        stringsAsFactors = FALSE
      )
    })
  })
}

kap_k <- read_tsv("Kaptive_test/kaptive_out_K.tsv", show_col_types = FALSE, locale = locale(encoding = "UTF-8"))
kap_o <- read_tsv("Kaptive_test/kaptive_out_O.tsv", show_col_types = FALSE, locale = locale(encoding = "UTF-8"))
meta  <- readRDS("metadata_with_vaccine_flags.rds") %>% select(assembly, K_locus_clean, O_locus_clean)

## Parse the "Expected genes in locus" set for K and O, keep the best-
## covered fragment per gene per genome (partial hits are usually
## contig-break artefacts), then attach the genome's overall locus call.
all_genes_best <- bind_rows(
  parse_gene_details(kap_k$Assembly, kap_k$`Expected genes in locus, details`) %>% mutate(locus_type = "K"),
  parse_gene_details(kap_o$Assembly, kap_o$`Expected genes in locus, details`) %>% mutate(locus_type = "O")
) %>%
  group_by(assembly, locus_type, gene_symbol) %>%
  slice_max(pct_coverage, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  left_join(meta, by = "assembly") %>%
  mutate(locus_call = ifelse(locus_type == "K", K_locus_clean, O_locus_clean))

write_csv(all_genes_best, "F_kaptive_gene_identity_long.csv")
saveRDS(all_genes_best, "kaptive_gene_level.rds")
cat("Parsed", nrow(all_genes_best), "gene x genome records\n")

## ---- Q13a. Within-type conservation per gene ---------------------
gene_conservation <- all_genes_best %>%
  filter(!is.na(locus_call)) %>%
  group_by(locus_type, locus_call, gene_symbol) %>%
  summarise(
    n_genomes     = n(),
    mean_identity = round(mean(pct_identity, na.rm = TRUE), 2),
    min_identity  = round(min(pct_identity, na.rm = TRUE), 2),
    pct_below_100 = round(100 * mean(pct_identity < 100, na.rm = TRUE), 1),
    pct_below_99  = round(100 * mean(pct_identity < 99,  na.rm = TRUE), 1),
    pct_partial   = round(100 * mean(!is.na(flag) & flag == "partial"), 1),
    .groups = "drop"
  ) %>%
  filter(n_genomes >= 10) %>%
  arrange(locus_type, desc(pct_below_99))
write_csv(gene_conservation, "F_gene_conservation_by_locus.csv")

## ---- Fig F1/F2. Within-type identity boxplots (best-powered types)-
identity_boxplot <- function(lt, fill, title) {
  call_col   <- if (lt == "K") "K_locus_clean" else "O_locus_clean"
  top_types  <- meta %>% count(.data[[call_col]], sort = TRUE) %>% filter(n >= 30) %>% pull(1)
  all_genes_best %>%
    filter(locus_type == lt, locus_call %in% head(top_types, 6)) %>%
    ggplot(aes(fct_reorder(gene_symbol, pct_identity, median), pct_identity)) +
    geom_boxplot(outlier.size = 0.5, fill = fill) +
    coord_flip() +
    facet_wrap(~locus_call, scales = "free_y", ncol = 3) +
    labs(x = NULL, y = "% identity to Kaptive reference allele")
  # title    = title                                                             (removed for Frontiers; caption)
  # subtitle = "Each box = one gene's identity across genomes sharing that type"  (removed for Frontiers; caption)
}
save_plot("FigF1_K_gene_identity_boxplot.png",
          identity_boxplot("K", "#a5d8ff", "Within-type conservation of K-locus genes"),
          width = 12, height = 8)
save_plot("FigF2_O_gene_identity_boxplot.png",
          identity_boxplot("O", "#ffd8a8", "Within-type conservation of O-locus genes"),
          width = 12, height = 6)

## ---- Q13b. Kaptive "Problems" flag summary -----------------------
## Problems encodes: '-' truncated gene, '+' extra copy, '?' low-ID
## match, '*' unusual gene count.
flag_summary <- function(kap_df, label) {
  kap_df %>%
    mutate(P = ifelse(is.na(Problems), "-", Problems)) %>%
    summarise(
      locus_type = label, n = n(),
      pct_any_problem        = round(100 * mean(P != "-"), 1),
      pct_truncated_gene     = round(100 * mean(P != "-" & str_detect(P, "-")), 1),
      pct_extra_gene_copy    = round(100 * mean(str_detect(P, "\\+")), 1),
      pct_low_identity_flag  = round(100 * mean(str_detect(P, "\\?")), 1),
      pct_unusual_gene_count = round(100 * mean(str_detect(P, "\\*")), 1)
    )
}
problem_summary <- bind_rows(flag_summary(kap_k, "K-locus"), flag_summary(kap_o, "O-locus"))
write_csv(problem_summary, "F_kaptive_problem_flag_summary.csv")
print(problem_summary)
cat("Saved F_*.csv, FigF1/FigF2, kaptive_gene_level.rds\n")