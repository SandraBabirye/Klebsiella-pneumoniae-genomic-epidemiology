## ==================================================================
## 10 · Functional layer, part 2 (Q13b + Q14)
## ------------------------------------------------------------------
## Q13b: how many distinct pangenome clusters (eggNOG Preferred_name)
##       hide under each K/O biosynthesis gene symbol — a pangenome
##       view of allelic diversity, independent of Kaptive identity.
## Q14:  accessory CAZy genes enriched in specific K-types
##       (Fisher's exact test, BH-corrected). Needs the Rtab file.
##
## Uses: 2208_Kp.emapper.annotations, kaptive_gene_level.rds (script 09),
##       metadata_with_vaccine_flags.rds, and a gene_presence_absence.Rtab.
## ==================================================================
source("R_scripts/00_utils.R")

## eggNOG-mapper output: skip "##" comment lines; header is "#query".
egg <- read_tsv("2208_Kp.emapper.annotations", comment = "##", show_col_types = FALSE, na = "-")
colnames(egg)[1] <- "query"
kap_genes <- readRDS("kaptive_gene_level.rds")
cat("Loaded", nrow(egg), "pangenome clusters;",
    sum(!is.na(egg$CAZy)), "with a CAZy annotation\n")

## ---- Q13b. Pangenome clusters per K/O gene symbol ----------------
locus_gene_symbols <- kap_genes %>%
  distinct(locus_type, gene_symbol) %>%
  group_by(gene_symbol) %>%
  summarise(locus_types = paste(sort(unique(locus_type)), collapse = "/"), .groups = "drop")

pangenome_diversity <- egg %>%
  filter(!is.na(Preferred_name), Preferred_name %in% locus_gene_symbols$gene_symbol) %>%
  group_by(Preferred_name) %>%
  summarise(n_pangenome_clusters = n_distinct(query),
            CAZy_families = paste(sort(unique(na.omit(CAZy))), collapse = ";"),
            .groups = "drop") %>%
  left_join(locus_gene_symbols, by = c("Preferred_name" = "gene_symbol")) %>%
  arrange(desc(n_pangenome_clusters))
write_csv(pangenome_diversity, "F_pangenome_cluster_diversity_per_gene.csv")

fig_f3 <- pangenome_diversity %>%
  filter(n_pangenome_clusters >= 2) %>% slice_max(n_pangenome_clusters, n = 25) %>%
  ggplot(aes(fct_reorder(Preferred_name, n_pangenome_clusters), n_pangenome_clusters, fill = locus_types)) +
  geom_col(width = 0.65) + coord_flip() +
  scale_fill_manual(values = c(K = "#f08c00", O = "#1971c2", `K/O` = "#2f9e44")) +
  labs(x = NULL, y = "N distinct pangenome clusters per gene symbol", fill = "Used in locus")
# title    = "Pangenome-level allelic diversity behind K/O gene symbols"     (removed for Frontiers; caption)
# subtitle = "High bar = one gene symbol is really many divergent variants"  (removed for Frontiers; caption)
save_plot("FigF3_pangenome_gene_diversity.png", fig_f3, width = 9, height = 7)

## ==================================================================
## Q14. Accessory CAZy-gene enrichment by K-type (needs the Rtab file)
## ==================================================================
RTAB_PATH <- "2208_Kp_round_two.gene_presence_absence.Rtab"   # <- edit if needed

if (!file.exists(RTAB_PATH)) {
  cat("\n[SKIPPED] Q14: '", RTAB_PATH, "' not found. Set RTAB_PATH and re-run.\n", sep = "")
} else {
  rtab <- read_tsv(RTAB_PATH, show_col_types = FALSE)
  colnames(rtab)[1] <- "Gene"
  meta <- readRDS("metadata_with_vaccine_flags.rds") %>% select(assembly, K_locus_clean, O_locus_clean)
  
  matched <- intersect(colnames(rtab)[-1], meta$assembly)
  cat("Rtab genomes:", ncol(rtab) - 1, "| matched to metadata:", length(matched), "\n")
  if (length(matched) < 0.5 * (ncol(rtab) - 1))
    warning("Fewer than half of Rtab genome columns matched metadata$assembly - check accession formatting.")
  
  ## CAZy-annotated, non-canonical-locus, accessory (1-95% prevalence) genes.
  cazy_genes        <- egg %>% filter(!is.na(CAZy)) %>% select(Gene = query, Preferred_name, CAZy)
  canonical_symbols <- unique(kap_genes$gene_symbol)
  rtab_cazy <- rtab %>%
    semi_join(cazy_genes, by = "Gene") %>%
    left_join(cazy_genes, by = "Gene") %>%
    filter(is.na(Preferred_name) | !(Preferred_name %in% canonical_symbols))
  prevalence <- rowSums(rtab_cazy[, matched, drop = FALSE]) / length(matched)
  rtab_cazy  <- rtab_cazy[prevalence > 0.01 & prevalence < 0.95, ]
  cat("Accessory CAZy genes retained:", nrow(rtab_cazy), "\n")
  
  presence_long <- rtab_cazy %>%
    select(Gene, CAZy, all_of(matched)) %>%
    pivot_longer(all_of(matched), names_to = "assembly", values_to = "present") %>%
    mutate(present = as.integer(present > 0)) %>%
    left_join(meta, by = "assembly")
  
  ## Fisher's exact test: gene presence in K-type X vs all others.
  top_k_types <- meta %>% count(K_locus_clean, sort = TRUE) %>% filter(n >= 30) %>% pull(K_locus_clean)
  run_fisher <- function(gene, ktype) {
    sub <- presence_long %>% filter(Gene == gene, !is.na(K_locus_clean))
    tab <- table(factor(sub$present, c(0, 1)), factor(sub$K_locus_clean == ktype, c(FALSE, TRUE)))
    ft  <- tryCatch(fisher.test(tab), error = function(e) NULL)
    if (is.null(ft)) NA_real_ else ft$p.value
  }
  test_grid <- expand_grid(Gene = unique(presence_long$Gene), K_locus_clean = top_k_types)
  cat("Running", nrow(test_grid), "Fisher tests...\n")
  test_grid$p_value <- pmap_dbl(test_grid, function(Gene, K_locus_clean) run_fisher(Gene, K_locus_clean))
  test_grid$fdr     <- p.adjust(test_grid$p_value, method = "BH")
  
  enrichment_results <- test_grid %>% left_join(cazy_genes, by = "Gene") %>%
    filter(!is.na(p_value)) %>% arrange(fdr)
  write_csv(enrichment_results, "F_CAZy_Ktype_enrichment.csv")
  
  top_hits <- enrichment_results %>% filter(fdr < 0.05) %>% slice_min(fdr, n = 30)
  if (nrow(top_hits) > 0) {
    fig_f4 <- ggplot(top_hits, aes(K_locus_clean, fct_reorder(paste0(Gene, " (", CAZy, ")"), -fdr), fill = -log10(fdr))) +
      geom_tile(colour = "white") +
      scale_fill_gradient(low = "white", high = "#c92a2a", name = "-log10(FDR)") +
      labs(x = "K-type", y = NULL) +
      # title    = "Accessory CAZy genes enriched in specific K-types"  (removed for Frontiers; caption)
      # subtitle = "FDR < 0.05, top 30 hits"                            (removed for Frontiers; caption)
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot("FigF4_CAZy_Ktype_enrichment_heatmap.png", fig_f4, width = 10, height = 8)
  } else {
    cat("No hits at FDR < 0.05.\n")
  }
  cat("Saved F_CAZy_Ktype_enrichment.csv\n")
}