###############################################################################
## Pangenome + functional analysis of a Panaroo / eggNOG-mapper pangenome
## -----------------------------------------------------------------------------
## MERGED VERSION with statistically-backed enrichment:
##   * Accessory-vs-core enrichment (COG, CAZy class, CAZy family) now reports a
##     Fisher log2 odds ratio (LOR) with p (integer table) + BH and Bonferroni.
##   * Heaps' law openness fit (alpha + 95% CI) added for the accumulation claim.
##   * ST COG boxplot p-values corrected (p from integer table, LOR Haldane).
##   * Annotation coverage chi-square test added.
##   * A STATS_*.csv is written behind every manuscript-panel figure.
##
## STATISTICAL CONVENTIONS (state in Methods)
##   Accessory-vs-core enrichment: 2x2 Fisher's exact test,
##       table = | acc_with   acc_without |
##               | core_with  core_without|
##       p    : from the raw INTEGER table (exact, uncorrected)
##       LOR  : log2 odds ratio from a Haldane-Anscombe (+0.5/cell) table
##       padj : Benjamini-Hochberg (FDR) AND Bonferroni (FWER) both reported
##   Openness: Heaps' law new(k)=kappa*k^(-alpha); alpha<1 => open pangenome.
##
## DEPENDENCIES
##   CRAN         ggplot2 dplyr tidyr tibble stringr forcats scales patchwork
##                ggprism ggrepel purrr
##   Bioconductor GO.db AnnotationDbi KEGGREST
##   Optional     vegan (PERMANOVA), micropan (Heaps cross-check), png/grid
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr);    library(tidyr);   library(tibble)
  library(stringr); library(forcats);  library(scales);  library(patchwork)
  library(ggprism)
})

# ============================================================================
# 1. CONFIGURATION
# ============================================================================
RTAB_PATH <- "2208_Kp_round_two.gene_presence_absence.Rtab"   # Panaroo binary matrix
CSV_PATH  <- "2208_Kp_round_two.gene_presence_absence.csv"    # only used if EMAP_KEY=="member"
EMAP_PATH <- "2208_Kp.emapper.annotations"          # eggNOG-mapper output
META_PATH <- "Results/Kleborate_analysis/Merged_kleborate_metadata.tsv"        # optional (ST figures)
OUT_DIR   <- "Results/Functional_analysis_figures"

EMAP_KEY  <- "family"     # "family": eggNOG run on pan_genome_reference.fa
# "member": eggNOG run on per-isolate proteins (uses csv)
set.seed(42)
dir.create(OUT_DIR, showWarnings = FALSE)

# Partition thresholds (fraction of genomes a family is present in) - Panaroo
CORE_FRAC <- 0.99; SOFTCORE_FRAC <- 0.95; SHELL_FRAC <- 0.15
CORE_LIKE <- c("core", "soft_core")     # "core side" for accessory-vs-core tests

# Functional options
GO_ASPECT         <- "BP"      # keep this GO aspect ("BP"/"MF"/"CC"; NA = all)
KEGG_PARTITIONS   <- c("core", "soft_core", "shell", "cloud")
KEGG_USE_KEGGREST <- TRUE
KEGG_CACHE        <- "kegg_pathway_names.tsv"
MIN_ST_SIZE       <- 20        # min genomes per ST (ST figures)
N_TOP_COGS        <- 8         # COG letters per panel in the ST boxplot

# CAZy display options. Some CAZy classes (e.g. PL - polysaccharide lyases)
# are naturally rare in a Klebsiella pangenome, so a strict significance /
# minimum-count threshold can hide them entirely.
CAZY_MIN_TOTAL <- 1

# Heatmap down-sampling (panel C) for very large pangenomes / limited RAM
MAX_HEATMAP_GENES <- 3000; MAX_HEATMAP_GENOMES <- 800

# ---- palettes --------------------------------------------------------------
CAT_LEVELS <- c("core", "soft_core", "shell", "cloud")
CAT_LABELS <- c(core = "Core", soft_core = "Soft core",
                shell = "Shell", cloud = "Cloud")
CAT_COLS   <- c(core = "#3C5488", soft_core = "#00A087",   # NPG palette
                shell = "#F39B7F", cloud = "#E64B35")
PRESENCE_COLS <- c(`1` = "#3C5488", `0` = "#E64B35")            # present / absent
ANNOT_COLS    <- c(annotated = "#3C5488", unannotated = "#F39B7F")
ACC_CORE_COLS <- c("Accessory-enriched" = "#E64B35", "Core-enriched" = "#3C5488")

# CAZy class display names (used as both id and label)
CAZY_CLASSES <- c(
  GH = "GH - Glycoside hydrolases",     GT = "GT - Glycosyltransferases",
  PL = "PL - Polysaccharide lyases",    CE = "CE - Carbohydrate esterases",
  AA = "AA - Auxiliary activities",     CBM = "CBM - Carbohydrate-binding modules",
  Other = "Other / unclassified")

# ---- publication theme (ggprism, with a fallback if versions clash) --------
prism_theme <- tryCatch(theme_prism(base_size = 12), error = function(e) NULL)
if (is.null(prism_theme)) {
  prism_theme <- theme_classic(base_size = 12) +
    theme(axis.line = element_line(colour = "black", linewidth = 0.8),
          axis.ticks = element_line(colour = "black", linewidth = 0.8),
          axis.ticks.length = unit(0.25, "cm"),
          axis.text = element_text(colour = "black", face = "bold"),
          axis.title = element_text(colour = "black", face = "bold"),
          panel.grid = element_blank())
}
base_theme <- prism_theme +
  theme(legend.title = element_text(face = "bold"),
        plot.tag = element_text(face = "bold", size = 16),
        plot.title = element_text(hjust = 0.5, face = "bold"))

k_fmt <- label_number(scale = 1e-3, suffix = "k", accuracy = 1)

# Save a figure as PNG (300 dpi), clamped to ggsave's 50-inch limit if needed.
save_fig <- function(plot, name, w, h) {
  if (w > 49 || h > 49) {
    message(sprintf("Note: %s requested at %.1fx%.1f in - clamped to fit under ggsave's 50in limit.", name, w, h))
    w <- min(w, 49); h <- min(h, 49)
  }
  png_path <- file.path(OUT_DIR, paste0(name, ".png"))
  ggsave(png_path, plot, width = w, height = h, dpi = 300, bg = "white")
  message(sprintf("Saved: %s", png_path))
  invisible(plot)
}

# significance-star helper (shared by all tested figures)
stars_of <- function(p) as.character(cut(
  p, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", ""), right = TRUE))

# ============================================================================
# 2. HELPERS
# ============================================================================
# Assign a family to a partition from its presence frequency.
classify <- function(freq, n) {
  r <- freq / n
  dplyr::case_when(r >= CORE_FRAC ~ "core", r >= SOFTCORE_FRAC ~ "soft_core",
                   r >= SHELL_FRAC ~ "shell", TRUE ~ "cloud")
}

# Explode a comma-separated eggNOG field into tidy (gene, term) rows.
explode_field <- function(df, field, sep = ",") {
  df %>% transmute(gene = gene, raw = .data[[field]]) %>%
    filter(!is.na(raw), !raw %in% c("-", "")) %>%
    separate_rows(raw, sep = sep) %>% filter(nzchar(raw)) %>%
    mutate(raw = str_trim(raw)) %>% rename(term = raw)
}
add_category <- function(tbl) inner_join(tbl, select(fam, gene, category),
                                         by = "gene")

# COG reference (letter -> description + super-class) and label helper.
cog_tbl <- tibble::tribble(
  ~letter, ~name,                                            ~class,
  "J","Translation, ribosomal structure & biogenesis","Information storage & processing",
  "A","RNA processing and modification",               "Information storage & processing",
  "K","Transcription",                                 "Information storage & processing",
  "L","Replication, recombination and repair",         "Information storage & processing",
  "B","Chromatin structure and dynamics",              "Information storage & processing",
  "D","Cell cycle control and division",               "Cellular processes & signalling",
  "Y","Nuclear structure",                             "Cellular processes & signalling",
  "V","Defense mechanisms",                            "Cellular processes & signalling",
  "T","Signal transduction mechanisms",                "Cellular processes & signalling",
  "M","Cell wall/membrane/envelope biogenesis",        "Cellular processes & signalling",
  "N","Cell motility",                                 "Cellular processes & signalling",
  "Z","Cytoskeleton",                                  "Cellular processes & signalling",
  "W","Extracellular structures",                      "Cellular processes & signalling",
  "U","Intracellular trafficking & secretion",         "Cellular processes & signalling",
  "O","Post-translational modification & chaperones",  "Cellular processes & signalling",
  "X","Mobilome: prophages, transposons",              "Cellular processes & signalling",
  "C","Energy production and conversion",              "Metabolism",
  "G","Carbohydrate transport and metabolism",         "Metabolism",
  "E","Amino acid transport and metabolism",           "Metabolism",
  "F","Nucleotide transport and metabolism",           "Metabolism",
  "H","Coenzyme transport and metabolism",             "Metabolism",
  "I","Lipid transport and metabolism",                "Metabolism",
  "P","Inorganic ion transport and metabolism",        "Metabolism",
  "Q","Secondary metabolites biosynthesis",            "Metabolism",
  "R","General function prediction only",              "Poorly characterised",
  "S","Function unknown",                              "Poorly characterised")
cog_label <- function(l) paste0(l, ": ", cog_tbl$name[match(l, cog_tbl$letter)])

# CAZy family string (e.g. "GT2", "GH13") -> broad class code.
cazy_class <- function(fam) dplyr::case_when(
  grepl("^GH",  fam) ~ "GH",  grepl("^GT",  fam) ~ "GT",
  grepl("^PL",  fam) ~ "PL",  grepl("^CE",  fam) ~ "CE",
  grepl("^AA",  fam) ~ "AA",  grepl("^CBM", fam) ~ "CBM",
  TRUE ~ "Other")

## -- generic accessory-vs-core statistics + plots (shared by COG and CAZy) --
# `long` must have columns: gene, id, category.  Returns per-id family counts
# by partition plus a Fisher (BH-adjusted) accessory-vs-core significance flag.
partition_counts <- function(long) {
  totals <- c(Core = sum(fam$category %in% CORE_LIKE),
              Accessory = sum(!fam$category %in% CORE_LIKE))
  counts <- long %>% distinct(gene, id, category) %>% count(id, category, name = "n")
  wide <- long %>%
    mutate(grp = ifelse(category %in% CORE_LIKE, "Core", "Accessory")) %>%
    distinct(gene, id, grp) %>% count(id, grp) %>%
    pivot_wider(names_from = grp, values_from = n, values_fill = 0)
  if (!"Core" %in% names(wide))      wide$Core <- 0L
  if (!"Accessory" %in% names(wide)) wide$Accessory <- 0L
  sig <- wide %>% rowwise() %>%
    mutate(p = fisher.test(matrix(c(Accessory, totals[["Accessory"]] - Accessory,
                                    Core,      totals[["Core"]]      - Core),
                                  nrow = 2))$p.value) %>%
    ungroup() %>% mutate(padj = p.adjust(p, "BH"), sig = padj < 0.05)
  list(counts = counts, sig = sig)
}

# Horizontal grouped bar: families per category, per id; full names on the axis;
# "*" marks ids significantly enriched in accessory vs core.
abundance_bar <- function(long, lab_map, title, show_all_ids = NULL) {
  pc  <- partition_counts(long)
  ord <- pc$counts %>% count(id, wt = n, sort = TRUE) %>% pull(id)   # biggest first
  if (!is.null(show_all_ids)) ord <- union(ord, show_all_ids)
  
  counts <- pc$counts
  if (!is.null(show_all_ids))
    counts <- counts %>%
    complete(id = show_all_ids, category = factor(CAT_LEVELS, levels = CAT_LEVELS),
             fill = list(n = 0))
  counts <- counts %>% mutate(id = factor(id, levels = rev(ord)))
  
  star <- pc$counts %>% group_by(id) %>% summarise(x = max(n), .groups = "drop") %>%
    inner_join(filter(pc$sig, sig) %>% select(id), by = "id") %>%
    mutate(id = factor(id, levels = rev(ord)))
  
  p <- ggplot(counts, aes(n, id, fill = category)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72,
             colour = "white", linewidth = 0.2) +
    scale_y_discrete(labels = lab_map, drop = FALSE) +
    scale_fill_manual(values = CAT_COLS, labels = CAT_LABELS, name = "Partition") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12)), labels = comma) +
    labs(title = NULL, x = "Gene families", y = NULL) +
    base_theme + theme(legend.position = "right")
  if (nrow(star))
    p <- p + geom_text(data = star, aes(x = x, y = id, label = "*"),
                       inherit.aes = FALSE, hjust = -0.4, size = 5, fontface = "bold")
  p
}

## -- TESTED accessory-vs-core enrichment (replaces old accessory_enrichment) --
# Full statistics table: per id, a 2x2 Fisher test with p from the INTEGER
# table and LOR from a Haldane-Anscombe (+0.5) table; both BH and Bonferroni
# adjusted p-values reported.
enrichment_table <- function(long, lab_map, min_total = 5) {
  n_acc  <- sum(!fam$category %in% CORE_LIKE)   # total accessory gene families
  n_core <- sum(fam$category %in% CORE_LIKE)    # total core-side gene families
  wide <- long %>%
    mutate(grp = ifelse(category %in% CORE_LIKE, "Core", "Accessory")) %>%
    distinct(gene, id, grp) %>% count(id, grp) %>%
    pivot_wider(names_from = grp, values_from = n, values_fill = 0)
  if (!"Core" %in% names(wide))      wide$Core <- 0L
  if (!"Accessory" %in% names(wide)) wide$Accessory <- 0L
  wide %>%
    transmute(id, acc_with = Accessory, core_with = Core,
              acc_without = n_acc - Accessory, core_without = n_core - Core) %>%
    rowwise() %>%
    mutate(
      p   = fisher.test(matrix(c(acc_with, acc_without,
                                 core_with, core_without), nrow = 2, byrow = TRUE))$p.value,
      OR  = fisher.test(matrix(c(acc_with, acc_without,
                                 core_with, core_without), nrow = 2, byrow = TRUE))$estimate,
      LOR = log2(((acc_with + 0.5) * (core_without + 0.5)) /
                   ((acc_without + 0.5) * (core_with + 0.5)))) %>%
    ungroup() %>%
    mutate(total_with = acc_with + core_with,
           padj_BH   = p.adjust(p, "BH"),
           padj_bonf = p.adjust(p, "bonferroni"),
           sig_BH    = padj_BH   < 0.05,
           sig_bonf  = padj_bonf < 0.05,
           direction = ifelse(LOR > 0, "Accessory-enriched", "Core-enriched"),
           stars_BH  = stars_of(padj_BH),
           stars_bonf= stars_of(padj_bonf),
           label     = lab_map[as.character(id)]) %>%
    filter(total_with >= min_total) %>%
    arrange(padj_BH, desc(abs(LOR)))
}

# Lollipop of the Fisher LOR; star + filled point mark significance under the
# chosen correction ("BH" or "bonferroni").
plot_enrichment <- function(tab, title, correction = c("BH", "bonferroni")) {
  correction <- match.arg(correction)
  sig_col  <- if (correction == "BH") "sig_BH"   else "sig_bonf"
  star_col <- if (correction == "BH") "stars_BH" else "stars_bonf"
  tab <- tab %>% mutate(label = fct_reorder(label, LOR),
                        .sig = .data[[sig_col]], .star = .data[[star_col]])
  x_pad <- 0.05 * diff(range(c(tab$LOR, 0)))
  ggplot(tab, aes(LOR, label, colour = direction)) +
    geom_segment(aes(x = 0, xend = LOR, yend = label), linewidth = 0.9) +
    geom_point(aes(size = total_with, shape = .sig)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_text(aes(x = LOR + ifelse(LOR >= 0, x_pad, -x_pad), label = .star),
              colour = "black", fontface = "bold", size = 4,
              hjust = ifelse(tab$LOR >= 0, 0, 1), show.legend = FALSE) +
    scale_colour_manual(values = ACC_CORE_COLS, name = NULL) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                       name = sprintf("q < 0.05 (%s)", correction),
                       labels = c(`TRUE` = "yes", `FALSE` = "no")) +
    scale_size_continuous(name = "Families with term", range = c(3, 9)) +
    scale_x_continuous(expand = expansion(mult = c(0.12, 0.12))) +
    labs(title = NULL, y = NULL,
         x = expression(Log[2]~"odds ratio (accessory vs core)")) +
    base_theme + theme(legend.position = "right")
}

# ============================================================================
# 3. LOAD PRESENCE/ABSENCE MATRIX + CLASSIFY FAMILIES
# ============================================================================
rtab <- read.table(RTAB_PATH, header = TRUE, sep = "\t",
                   check.names = FALSE, comment.char = "", quote = "")
rownames(rtab) <- rtab[[1]]
pa <- as.matrix(rtab[, -1, drop = FALSE]); storage.mode(pa) <- "integer"
n_genomes <- ncol(pa)
message(sprintf("Loaded %d families x %d genomes", nrow(pa), n_genomes))

fam <- tibble(gene = rownames(pa), freq = rowSums(pa)) %>%
  mutate(category = factor(classify(freq, n_genomes), levels = CAT_LEVELS))

# member-gene-ID -> family map (only for EMAP_KEY == "member")
member_to_family <- function(csv_path) {
  cs <- read.csv(csv_path, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("Gene", "Non-unique Gene name", "Annotation", "No. isolates",
            "No. sequences", "Avg sequences per isolate", "Genome Fragment",
            "Order within Fragment", "Accessory Fragment",
            "Accessory Order with Fragment", "QC", "Min group size nuc",
            "Max group size nuc", "Avg group size nuc")
  cs %>% select(family = Gene, all_of(setdiff(names(cs), meta))) %>%
    pivot_longer(-family, values_to = "members") %>%
    filter(!is.na(members), members != "") %>%
    separate_rows(members, sep = ";") %>%
    transmute(member = str_trim(members), family) %>% filter(nzchar(member))
}

# ============================================================================
# 4. LOAD eggNOG ANNOTATIONS + BUILD TIDY FUNCTIONAL TABLES
# ============================================================================
read_emapper <- function(path) {
  lines  <- readLines(path)
  header <- grep("^#query", lines)
  cols   <- strsplit(sub("^#", "", lines[header]), "\t")[[1]]
  body   <- lines[(header + 1):length(lines)]
  body   <- body[!grepl("^##", body) & nzchar(body)]
  df <- read.table(text = body, sep = "\t", quote = "", comment.char = "",
                   col.names = cols, stringsAsFactors = FALSE, fill = TRUE)
  names(df)[1] <- "query"; df
}
emap <- read_emapper(EMAP_PATH)

# resolve query IDs to family names
if (EMAP_KEY == "member") {
  emap <- emap %>%
    left_join(member_to_family(CSV_PATH), by = c("query" = "member")) %>%
    mutate(gene = ifelse(is.na(family), query, family))
} else {
  emap <- emap %>% mutate(gene = query)
}
emap <- emap %>%
  mutate(annotated = !(is.na(seed_ortholog) | seed_ortholog %in% c("-", "")))

# flag each family as annotated (any eggNOG hit)
fam <- fam %>%
  left_join(emap %>% group_by(gene) %>%
              summarise(annotated = any(annotated), .groups = "drop"), by = "gene") %>%
  mutate(annotated = ifelse(is.na(annotated), FALSE, annotated))

# ---- GO id -> term name (GO.db) --------------------------------------------
map_go_names <- function(go_tbl, aspect = GO_ASPECT) {
  if (!requireNamespace("GO.db", quietly = TRUE)) return(go_tbl)
  ann <- suppressMessages(AnnotationDbi::select(
    GO.db::GO.db, keys = unique(go_tbl$term),
    columns = c("TERM", "ONTOLOGY"), keytype = "GOID"))
  out <- go_tbl %>% left_join(ann, by = c("term" = "GOID")) %>% filter(!is.na(TERM))
  if (!is.na(aspect)) out <- filter(out, ONTOLOGY == aspect)
  out %>% mutate(term = sprintf("%s (%s)", TERM, term)) %>%
    select(gene, term, category)
}

# ---- KEGG pathway id -> name (KEGGREST cached; else built-in fallback) ------
KEGG_FALLBACK_NAMES <- c(
  "00010"="Glycolysis / Gluconeogenesis","00020"="Citrate cycle (TCA cycle)",
  "00030"="Pentose phosphate pathway","00190"="Oxidative phosphorylation",
  "00230"="Purine metabolism","00240"="Pyrimidine metabolism",
  "00330"="Arg & Pro metabolism","00500"="Starch & sucrose metabolism",
  "00520"="Amino & nucleotide sugar metab.","00550"="Peptidoglycan biosynthesis",
  "00564"="Glycerophospholipid metabolism","00620"="Pyruvate metabolism",
  "00970"="Aminoacyl-tRNA biosynthesis","01100"="Metabolic pathways",
  "01110"="Biosynth. of secondary metabolites","01120"="Microbial metab. in diverse env.",
  "01200"="Carbon metabolism","01230"="Biosynthesis of amino acids",
  "02010"="ABC transporters","02020"="Two-component system",
  "02024"="Quorum sensing","03010"="Ribosome","03060"="Protein export",
  "03070"="Bacterial secretion system","03430"="Mismatch repair",
  "03440"="Homologous recombination","02026"="Biofilm formation")

kegg_name_map <- function(ids) {
  key <- unique(sub("^(path:map|path:|ko|map)", "", ids))
  m   <- KEGG_FALLBACK_NAMES
  if (file.exists(KEGG_CACHE)) {
    d <- tryCatch(read.delim(KEGG_CACHE, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(d)) { dk <- sub("^(path:map|map|ko)", "", d$id)
    m <- c(setNames(d$name, dk), m[setdiff(names(m), dk)]) }
  } else if (KEGG_USE_KEGGREST && requireNamespace("KEGGREST", quietly = TRUE)) {
    kl <- tryCatch(KEGGREST::keggList("pathway"), error = function(e) NULL)
    if (!is.null(kl)) {
      v <- setNames(sub("\\s-\\s.*$", "", unname(kl)), sub("^path:map", "", names(kl)))
      utils::write.table(data.frame(id = names(v), name = v), KEGG_CACHE,
                         sep = "\t", row.names = FALSE, quote = FALSE)
      m <- c(v, m[setdiff(names(m), names(v))])
    }
  }
  setNames(ifelse(key %in% names(m), m[key], key), key)
}

# tidy tables (built once, reused by all functional figures)
go_tbl   <- explode_field(emap, "GOs")   %>% add_category() %>% map_go_names()
pfam_tbl <- explode_field(emap, "PFAMs") %>% add_category()
kegg_tbl <- explode_field(emap, "KEGG_Pathway") %>%
  filter(str_detect(term, "^ko\\d+")) %>% add_category()
cog_long <- explode_field(emap, "COG_category", sep = "") %>%   # letters, no sep
  filter(term %in% cog_tbl$letter) %>% distinct(gene, term) %>%
  add_category() %>% rename(letter = term) %>% left_join(cog_tbl, by = "letter")
cazy_long <- explode_field(emap, "CAZy", sep = "[,+|]") %>%
  mutate(class = cazy_class(term)) %>%
  distinct(gene, class) %>% add_category()

# ============================================================================
# 5. PANELS A-E  (main pangenome figure)  -- every panel has a legend
# ============================================================================

## Panel A - pan / core accumulation (rarefaction) ---------------------------
compute_curves <- function(pa, n_perm = 20) {
  n <- ncol(pa); ng <- nrow(pa); res <- vector("list", n_perm)
  for (p in seq_len(n_perm)) {
    ord <- sample(n); rs <- integer(ng); pan <- integer(n); core <- integer(n)
    for (k in seq_len(n)) {
      rs <- rs + pa[, ord[k]]; pan[k] <- sum(rs > 0); core[k] <- sum(rs == k)
    }
    res[[p]] <- data.frame(perm = p, k = seq_len(n), pan = pan, core = core)
  }
  do.call(rbind, res)
}
curves <- compute_curves(pa, n_perm = if (n_genomes > 200) 10 else 20) %>%
  pivot_longer(c(pan, core), names_to = "type", values_to = "families") %>%
  mutate(type = factor(type, levels = c("pan", "core")))
curve_mean <- curves %>% group_by(type, k) %>%
  summarise(families = mean(families), .groups = "drop")

## ---- HEAPS' LAW openness fit (the statistic behind the accumulation curve) --
# new(k) = kappa * k^(-alpha), fitted by log-log regression across permutations.
# alpha < 1 => open pangenome. Reports alpha with a 95% CI; if the CI is wholly
# below 1 the pangenome is open. Writes tables for the manuscript.
fit_heaps <- function(curves) {
  new_tbl <- curves %>% filter(type == "pan") %>% arrange(perm, k) %>%
    group_by(perm) %>% mutate(new = families - dplyr::lag(families)) %>%
    ungroup() %>% filter(k >= 2, !is.na(new), new > 0)   # log() needs new > 0
  fit <- lm(log(new) ~ log(k), data = new_tbl)
  co  <- coef(fit); ci <- confint(fit)
  alpha    <- -co[["log(k)"]]
  alpha_ci <- -rev(ci["log(k)", ])
  kappa    <- exp(co[["(Intercept)"]])
  primary <- tibble(
    parameter = c("alpha (openness exponent)", "kappa (scaling constant)"),
    estimate  = c(alpha, kappa),
    ci_low    = c(alpha_ci[1], NA_real_),
    ci_high   = c(alpha_ci[2], NA_real_),
    method    = "pooled log-log regression",
    interpretation = c(
      ifelse(alpha_ci[2] < 1, "OPEN (95% CI of alpha entirely below 1)",
             ifelse(alpha_ci[1] > 1, "CLOSED (95% CI entirely above 1)",
                    "CI spans 1 - not conclusively open or closed")),
      NA_character_))
  per_perm_a <- new_tbl %>% group_by(perm) %>%
    summarise(alpha = -coef(lm(log(new) ~ log(k)))[["log(k)"]], .groups = "drop")
  robust <- tibble(parameter = "alpha (per-permutation distribution)",
                   mean_alpha = mean(per_perm_a$alpha), sd_alpha = sd(per_perm_a$alpha),
                   q2.5 = quantile(per_perm_a$alpha, 0.025),
                   q97.5 = quantile(per_perm_a$alpha, 0.975), n_perm = nrow(per_perm_a))
  list(primary = primary, per_perm = robust)
}
heaps <- fit_heaps(curves)
write.csv(heaps$primary,  file.path(OUT_DIR, "STATS_heaps_law_openness.csv"),            row.names = FALSE)
write.csv(heaps$per_perm, file.path(OUT_DIR, "STATS_heaps_law_alpha_by_permutation.csv"), row.names = FALSE)
message("Heaps' law openness fit:"); print(heaps$primary)
if (requireNamespace("micropan", quietly = TRUE)) {
  mp <- tryCatch(micropan::heaps(t(pa), n.perm = 100), error = function(e) NULL)
  if (!is.null(mp)) {
    message(sprintf("micropan::heaps cross-check: alpha = %.3f", unname(mp["alpha"])))
    write.csv(data.frame(t(mp)), file.path(OUT_DIR, "STATS_heaps_law_micropan.csv"), row.names = FALSE)
  }
}

pA <- ggplot(curves, aes(k, families, colour = type)) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.30, size = 1.1) +
  geom_line(data = curve_mean, linewidth = 1) +
  geom_point(data = curve_mean, aes(shape = type), size = 2) +
  scale_colour_manual(values = c(pan = "#3C5488", core = "#E64B35"),
                      labels = c(pan = "Pan", core = "Core"), name = NULL) +
  scale_shape_manual(values = c(pan = 17, core = 16),
                     labels = c(pan = "Pan", core = "Core"), name = NULL) +
  scale_y_continuous(labels = k_fmt) +
  labs(x = "Sample number", y = "Family number") +
  base_theme + theme(legend.position = c(0.82, 0.55))

## Panel B - frequency spectrum + composition pie (inset) -------------------
freq_tab <- fam %>% count(freq, category)
pie_df   <- fam %>% count(category) %>% mutate(pct = 100 * n / sum(n))

pPie <- ggplot(pie_df, aes("", pct, fill = category)) +
  geom_col(width = 1, colour = "white", linewidth = 0.5) +
  coord_polar("y") +
  scale_fill_manual(values = CAT_COLS, labels = CAT_LABELS, name = "Partition") +
  geom_text(aes(label = ifelse(pct >= 2, sprintf("%.1f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = 4, fontface = "bold") +
  theme_void() +
  theme(legend.position = "none")

pB_main <- ggplot(freq_tab, aes(freq, n, fill = category)) +
  geom_col(width = 0.9) +
  scale_fill_manual(values = CAT_COLS, labels = CAT_LABELS, name = "Partition") +
  scale_x_continuous(breaks = seq(0, n_genomes, by = 500),
                     expand = expansion(mult = c(0.01, 0.03))) +
  scale_y_sqrt(labels = comma,
               breaks = c(0, 100, 500, 1000, 2000, 3000, 4000),
               expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Frequency (number of genomes)",
       y = "Number of gene families\n(square-root scale)") +
  base_theme +
  theme(legend.position = "right")

pB <- pB_main + inset_element(pPie, left = 0.45, bottom = 0.40,
                              right = 0.95, top = 1.00, align_to = "panel",
                              ignore_tag = TRUE)

## Panel C - presence/absence heatmap (down-sampled) -------------------------
thin <- function(x, keep) if (is.na(keep) || length(x) <= keep) x else
  x[round(seq(1, length(x), length.out = keep))]
hm_fam    <- thin(fam %>% arrange(desc(freq)) %>% pull(gene), MAX_HEATMAP_GENES)
hm_genome <- thin(names(sort(colSums(pa))), MAX_HEATMAP_GENOMES)

pa_long <- as.data.frame(pa[hm_fam, hm_genome, drop = FALSE]) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "genome", values_to = "present") %>%
  mutate(gene = factor(gene, levels = hm_fam),
         genome = factor(genome, levels = hm_genome),
         present = factor(present, levels = c(1, 0)))

pC <- ggplot(pa_long, aes(gene, genome, fill = present)) +
  geom_raster() +
  scale_fill_manual(values = PRESENCE_COLS,
                    labels = c(`1` = "Present", `0` = "Absent"), name = NULL) +
  labs(x = NULL, y = NULL, tag = "C") +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 16))

## Panel D - per-genome composition, WITH legend -----------------------------
comp <- lapply(CAT_LEVELS, function(cl) {
  idx <- which(fam$category == cl)
  tibble(genome = colnames(pa), category = cl,
         n = if (length(idx)) colSums(pa[idx, , drop = FALSE]) else 0)
}) %>% bind_rows() %>% mutate(category = factor(category, levels = CAT_LEVELS))
genome_by_total <- comp %>% group_by(genome) %>%
  summarise(t = sum(n), .groups = "drop") %>% arrange(t) %>% pull(genome)

pD <- comp %>% mutate(genome = factor(genome, levels = genome_by_total)) %>%
  ggplot(aes(n, genome, fill = category)) +
  geom_col(width = 1) +
  scale_fill_manual(values = CAT_COLS, labels = CAT_LABELS, name = "Partition") +
  scale_x_continuous(labels = k_fmt, expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Gene number", y = NULL, tag = "D") +
  base_theme +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "bottom")

## Panel E - annotation coverage per partition, WITH legend ------------------
cov <- fam %>%
  mutate(status = ifelse(annotated, "annotated", "unannotated")) %>%
  count(category, status) %>%
  group_by(category) %>% mutate(prop = n / sum(n)) %>% ungroup() %>%
  mutate(status = factor(status, levels = c("unannotated", "annotated")))
annot_line <- cov %>% filter(status == "annotated") %>% mutate(x = as.integer(category))

pE <- ggplot(cov, aes(category, prop, fill = status)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = comma(n)), position = position_stack(vjust = 0.5), size = 3) +
  geom_line(data = annot_line, aes(x, prop), inherit.aes = FALSE, linewidth = 0.9) +
  geom_point(data = annot_line, aes(x, prop), inherit.aes = FALSE, size = 1.5) +
  scale_fill_manual(values = ANNOT_COLS,
                    labels = c(annotated = "Annotated", unannotated = "Unannotated"),
                    name = NULL) +
  scale_x_discrete(labels = CAT_LABELS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Proportion of gene families") +
  base_theme + theme(legend.position = "top",
                     legend.margin = margin(t = 0, b = 2),
                     plot.tag = element_text(margin = margin(b = 4)))

## ---- ANNOTATION COVERAGE chi-square (the test behind Panel E) --------------
annot_mat <- fam %>%
  mutate(status = ifelse(annotated, "annotated", "unannotated")) %>%
  count(category, status) %>%
  pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
  arrange(factor(category, levels = CAT_LEVELS))
annot_chisq <- chisq.test(as.matrix(annot_mat[, c("annotated", "unannotated")]))
annot_mat %>% mutate(prop_annotated = annotated / (annotated + unannotated)) %>%
  write.csv(file.path(OUT_DIR, "STATS_annotation_coverage_by_partition.csv"), row.names = FALSE)
write.csv(data.frame(
  test = "Pearson chi-square (annotated vs unannotated across partitions)",
  statistic = unname(annot_chisq$statistic), df = unname(annot_chisq$parameter),
  p_value = annot_chisq$p.value),
  file.path(OUT_DIR, "STATS_annotation_coverage_chisq.csv"), row.names = FALSE)
message(sprintf("Annotation coverage chi-square: X2 = %.1f, df = %d, p = %.3g",
                annot_chisq$statistic, annot_chisq$parameter, annot_chisq$p.value))

## save each panel, then the composite -------------------------------------
save_fig(pA, "panel_A_rarefaction", 5, 4)
save_fig(pB, "panel_B_spectrum",    6, 4.5)
save_fig(pC, "panel_C_presence",    8, 4)
save_fig(pD, "panel_D_composition", 5, 5)
save_fig(pE, "panel_E_annotation",  6, 4)

one_row <- pA + pB + pE + plot_layout(widths = c(0.8, 1, 1))
save_fig(one_row, "pangenome_ABC_onerow", 14, 4)

# ============================================================================
# 6. FUNCTIONAL COMPOSITION (GO / PFAM) + KEGG (bubble + composition)
# ============================================================================
composition_data <- function(tbl, top_n = 15, min_count = 15) {
  bg_core <- mean(fam$category %in% CORE_LIKE)
  comp <- tbl %>% distinct(gene, term, category) %>%
    count(term, category, name = "n") %>%
    complete(term, category = factor(CAT_LEVELS, levels = CAT_LEVELS),
             fill = list(n = 0)) %>%
    group_by(term) %>% mutate(total = sum(n), pct = 100 * n / total) %>%
    ungroup() %>% filter(total >= min_count)
  core_p <- comp %>% filter(category %in% CORE_LIKE) %>%
    group_by(term) %>% summarise(core_p = sum(pct) / 100, .groups = "drop") %>%
    mutate(enrichment = factor(
      ifelse(core_p >= bg_core, "Core enrichment", "Accessory enrichment"),
      levels = c("Core enrichment", "Accessory enrichment")))
  keep <- core_p %>% group_by(enrichment) %>% arrange(desc(core_p), .by_group = TRUE) %>%
    { bind_rows(filter(., enrichment == "Core enrichment")      %>% slice_head(n = top_n),
                filter(., enrichment == "Accessory enrichment") %>% slice_tail(n = top_n)) } %>%
    ungroup()
  comp %>% inner_join(keep, by = "term") %>%
    mutate(category = factor(category, levels = CAT_LEVELS))
}

plot_composition <- function(tbl, title, top_n = 15, min_count = 15) {
  d <- composition_data(tbl, top_n, min_count)
  d$term <- factor(d$term, levels = d %>% distinct(term, core_p) %>%
                     arrange(core_p) %>% pull(term))
  ggplot(d, aes(pct, term, fill = category)) +
    geom_col(width = 0.82) +
    geom_vline(xintercept = c(25, 50, 75), linetype = "dashed",
               colour = "grey30", linewidth = 0.3) +
    facet_grid(enrichment ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = CAT_COLS, labels = CAT_LABELS, name = "Partition") +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 25, 50, 75, 100)) +
    labs(x = "Percentage (%)", y = NULL, title = title) +
    base_theme +
    theme(strip.background = element_rect(fill = "grey85", colour = NA),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 90),
          panel.spacing = unit(6, "pt"), legend.position = "right")
}

save_fig(plot_composition(pfam_tbl, "Pfam items", top_n = 15),
         "functional_PFAM_enrichment", 9, 7)
save_fig(plot_composition(go_tbl, "GO items", top_n = 10),
         "functional_GO_enrichment", 10, 5.5)

# KEGG bubble: hypergeometric over-representation per (pathway, partition).
kegg_bubble_data <- function(tbl, partitions = KEGG_PARTITIONS, q_cut = 0.05, top_paths = 40) {
  N <- nrow(fam)
  cat_size <- fam %>% count(category, name = "cat_size")
  path_tot <- tbl %>% distinct(gene, term) %>% count(term, name = "K")
  d <- tbl %>% distinct(gene, term, category) %>% count(term, category, name = "k") %>%
    left_join(path_tot, by = "term") %>% left_join(cat_size, by = "category") %>%
    filter(category %in% partitions) %>%
    mutate(ratio = (k / cat_size) / (K / N),
           p = phyper(k - 1, K, N - K, cat_size, lower.tail = FALSE)) %>%
    group_by(category) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>% filter(q < q_cut)
  keep <- d %>% group_by(term) %>% summarise(m = min(q), .groups = "drop") %>%
    arrange(m) %>% slice_head(n = top_paths) %>% pull(term)
  filter(d, term %in% keep)
}
plot_kegg_bubble <- function(tbl) {
  d  <- kegg_bubble_data(tbl); nm <- kegg_name_map(d$term)
  d  <- d %>% mutate(name = nm[sub("^(ko|map)", "", term)],
                     label = sprintf("%s (%d)", name, K),
                     partition = factor(CAT_LABELS[as.character(category)],
                                        levels = CAT_LABELS[KEGG_PARTITIONS]))
  d$label <- factor(d$label, levels = d %>% group_by(label) %>%
                      summarise(m = min(q), .groups = "drop") %>% arrange(desc(m)) %>% pull(label))
  ggplot(d, aes(partition, label, size = ratio, colour = q)) +
    geom_point() +
    scale_colour_gradientn(colours = c("#08306B", "#6A51A3", "#B2182B"), name = "q-value") +
    scale_size_continuous(name = "Num/Background", range = c(2, 8)) +
    labs(x = NULL, y = NULL, title = "KEGG items") +
    base_theme +
    theme(panel.grid.major = element_line(linetype = "dotted", colour = "grey80"),
          panel.border = element_rect(fill = NA, colour = "black"),
          axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "right")
}
save_fig(plot_kegg_bubble(kegg_tbl), "functional_KEGG_bubble", 8, 8)

# KEGG composition bars (accessory-visible alternative to the bubble)
kegg_named <- kegg_tbl %>%
  mutate(term = unname(kegg_name_map(term)[sub("^(ko|map)", "", term)]))
save_fig(plot_composition(kegg_named, "KEGG items", top_n = 15),
         "functional_KEGG_composition", 10, 10)

# ============================================================================
# 7. COG  -- abundance (counts) + TESTED accessory-vs-core enrichment
# ============================================================================
cog_id  <- cog_long %>% transmute(gene, id = letter, category)
cog_map <- setNames(cog_label(cog_tbl$letter), cog_tbl$letter)

save_fig(abundance_bar(cog_id, cog_map, "COG functional category abundance"),
         "functional_COG_abundance", 11, 9)

# tested enrichment: Fisher LOR + p (integer table) + BH & Bonferroni.
# Star uses Bonferroni to match the reference paper (FWER < 0.05).
cog_enrich_tab <- enrichment_table(cog_id, cog_map, min_total = 5)
write.csv(cog_enrich_tab, file.path(OUT_DIR, "STATS_COG_accessory_vs_core.csv"), row.names = FALSE)
message("COG accessory-vs-core enrichment (BH + Bonferroni):")
print(cog_enrich_tab %>% select(id, LOR, p, padj_BH, padj_bonf, direction))
save_fig(plot_enrichment(cog_enrich_tab, "COG enrichment: accessory vs core", "bonferroni"),
         "functional_COG_enrichment", 11, 7)

# ============================================================================
# 8. CAZy  -- distribution (counts) + TESTED accessory-vs-core enrichment
# ============================================================================
cazy_id  <- cazy_long %>% transmute(gene, id = class, category)
cazy_map <- CAZY_CLASSES

save_fig(abundance_bar(cazy_id, cazy_map, "CAZy class distribution",
                       show_all_ids = names(CAZY_CLASSES)),
         "functional_CAZy_distribution", 10, 5)

# tested CAZy CLASS enrichment (BH star; classes are few and often small).
cazy_class_tab <- enrichment_table(cazy_id, cazy_map, min_total = CAZY_MIN_TOTAL)
write.csv(cazy_class_tab, file.path(OUT_DIR, "STATS_CAZy_class_accessory_vs_core.csv"), row.names = FALSE)
save_fig(plot_enrichment(cazy_class_tab, "CAZy enrichment: accessory vs core", "BH"),
         "functional_CAZy_enrichment", 10, 5)

# ============================================================================
# 9. SEQUENCE-TYPE (ST) FIGURES  -- optional (needs metadata TSV)
# ============================================================================
if (file.exists(META_PATH)) {
  meta_raw <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand     <- c("assembly", "sample", "genome", "isolate", "strain")
  asm_name <- names(meta_raw)[match(cand, tolower(names(meta_raw)))]
  asm_name <- asm_name[!is.na(asm_name)][1]
  stopifnot(!is.na(asm_name), "ST" %in% names(meta_raw))
  
  meta <- meta_raw %>% rename(assembly = all_of(asm_name)) %>%
    filter(assembly %in% colnames(pa)) %>% select(assembly, ST)
  top_sts <- meta %>% count(ST, sort = TRUE) %>%
    filter(n >= MIN_ST_SIZE) %>% pull(ST)
  message(length(top_sts), " STs with >= ", MIN_ST_SIZE, " genomes")
  
  ## core vs accessory genome size per ST (scatter) --------------------------
  core_like <- fam$category %in% CORE_LIKE
  st_sizes <- lapply(top_sts, function(st) {
    asm <- intersect(meta$assembly[meta$ST == st], colnames(pa))
    present <- rowSums(pa[, asm, drop = FALSE]) > 0
    tibble(ST = st, Core = sum(present & core_like),
           Accessory = sum(present & !core_like))
  }) %>% bind_rows() %>% mutate(Core_jit = Core + runif(n(), -0.35, 0.35))
  n_st   <- length(top_sts)
  pal_st <- setNames(grDevices::hcl(
    h = seq(15, 375, length.out = n_st + 1)[seq_len(n_st)],
    c = rep(c(95, 75, 60), length.out = n_st),
    l = rep(c(45, 60, 70), length.out = n_st)), top_sts)
  
  p_st_scatter <- ggplot(st_sizes, aes(Core_jit, Accessory, colour = ST, label = ST)) +
    geom_point(size = 3.6, alpha = 0.95) +
    ggrepel::geom_text_repel(size = 2.7, max.overlaps = Inf, force = 3,
                             box.padding = 0.45, segment.colour = "grey60") +
    scale_colour_manual(values = pal_st, name = "ST") +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(0.12, 0.15))) +
    scale_y_continuous(labels = comma) +
    labs(title = "Core vs accessory genome size by sequence type",
         x = "Core genome (gene families)", y = "Accessory genome (gene families)") +
    base_theme + theme(legend.position = "right")
  save_fig(p_st_scatter, "ST_core_vs_accessory_scatter", 8, 7)
  
  ## per-ST COG enrichment boxplots (Core / Accessory), labelled -------------
  ## CORRECTED: p from the INTEGER 2x2 table, LOR from the Haldane (+0.5) table.
  gene_cog <- cog_long %>% distinct(gene, letter)
  per_st_enrich <- lapply(top_sts, function(st) {
    asm <- intersect(meta$assembly[meta$ST == st], colnames(pa))
    if (length(asm) < 3) return(NULL)
    f <- rowSums(pa[, asm, drop = FALSE]); n <- length(asm)
    cls <- ifelse(f == 0, NA_character_, ifelse(f >= 0.95 * n, "Core", "Accessory"))
    d <- tibble(gene = rownames(pa), cls) %>% filter(!is.na(cls)) %>%
      inner_join(gene_cog, by = "gene", relationship = "many-to-many")
    if (!nrow(d)) return(NULL)
    lapply(c("Core", "Accessory"), function(clx) {
      lapply(cog_tbl$letter, function(cg) {
        inc <- d$cls == clx; hasc <- d$letter == cg
        a <- sum(inc & hasc); b <- sum(!inc & hasc)
        cc <- sum(inc & !hasc); dd <- sum(!inc & !hasc)
        if ((a + b) == 0 || (a + cc) == 0) return(NULL)
        m_int <- matrix(c(a, b, cc, dd),       nrow = 2)   # p from integer table
        m_cor <- matrix(c(a, b, cc, dd) + 0.5, nrow = 2)   # LOR from Haldane table
        tibble(ST = st, COG = cg, freq_class = clx,
               LOR = log2((m_cor[1,1]*m_cor[2,2]) / (m_cor[1,2]*m_cor[2,1])),
               p   = fisher.test(m_int)$p.value)
      }) %>% bind_rows()
    }) %>% bind_rows()
  }) %>% bind_rows() %>%
    group_by(freq_class, COG) %>%
    mutate(padj = p.adjust(p, "bonferroni"), sig = padj < 0.05) %>% ungroup()
  
  # per-ST stats table (every ST x COG x class result) for the manuscript
  write.csv(per_st_enrich, file.path(OUT_DIR, "STATS_ST_COG_per_ST.csv"), row.names = FALSE)
  
  cog_summ <- per_st_enrich %>% group_by(COG, freq_class) %>%
    summarise(mean_LOR = mean(LOR, na.rm = TRUE),
              n_sig = sum(sig, na.rm = TRUE), n_sts = n(), .groups = "drop")
  # summary: mean LOR + n_sig/n_sts (the one-pangenome analogue of "11/12 species")
  write.csv(cog_summ %>% arrange(freq_class, desc(mean_LOR)),
            file.path(OUT_DIR, "STATS_ST_COG_summary.csv"), row.names = FALSE)
  
  pick_cogs <- function(cls) cog_summ %>% filter(freq_class == cls) %>%
    arrange(desc(mean_LOR)) %>% slice_head(n = N_TOP_COGS) %>% pull(COG)
  prep_box <- function(cls) {
    cogs <- pick_cogs(cls); lmap <- setNames(cog_label(cogs), cogs)
    per_st_enrich %>% filter(freq_class == cls, COG %in% cogs) %>%
      left_join(filter(cog_summ, freq_class == cls) %>% select(COG, n_sig, n_sts), by = "COG") %>%
      mutate(COG_label = factor(lmap[COG], levels = rev(unname(lmap))),
             sig_label = paste0(n_sig, "/", n_sts, " sig"))
  }
  make_box <- function(dat, fill, xlim, show_x, corner, title = NULL) {
    ann <- distinct(dat, COG_label, sig_label)
    p <- ggplot(dat, aes(LOR, COG_label)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
      geom_boxplot(fill = fill, colour = "black", outlier.size = 1.5,
                   width = 0.55, linewidth = 0.4) +
      geom_text(data = ann, aes(x = Inf, label = sig_label), hjust = -0.05,
                size = 3, fontface = "bold") +
      annotate("text", x = Inf, y = -Inf, label = corner, colour = fill,
               hjust = 1.1, vjust = -0.6, size = 4.5, fontface = "bold") +
      scale_x_continuous(limits = xlim, expand = expansion(mult = c(.05, .02))) +
      coord_cartesian(clip = "off") + labs(title = title, x = NULL, y = NULL) +
      base_theme + theme(plot.margin = margin(4, 90, 4, 4),
                         panel.border = element_rect(colour = "black", fill = NA))
    if (!show_x) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    p
  }
  d_core <- prep_box("Core"); d_acc <- prep_box("Accessory")
  xr <- range(c(d_core$LOR, d_acc$LOR, 0), na.rm = TRUE); xr <- xr + c(-1, 1) * 0.1 * diff(xr)
  p_st_cog <- make_box(d_core, "#3C5488", xr, FALSE, "Core", "COG enrichment across STs") /
    (make_box(d_acc, "#E64B35", xr, TRUE, "Accessory") +
       labs(x = expression(Log[2]~"odds ratio")))
  save_fig(p_st_cog, "ST_COG_enrichment_boxplots", 8, 7)
} else {
  message("Metadata not found (", META_PATH, ") - skipping ST figures.")
}

# ============================================================================
# 10. SUMMARY TABLES + CONSOLE REPORT
# ============================================================================
write.csv(count(go_tbl,   term, sort = TRUE), file.path(OUT_DIR, "GO_counts.csv"),   row.names = FALSE)
write.csv(count(pfam_tbl, term, sort = TRUE), file.path(OUT_DIR, "PFAM_counts.csv"), row.names = FALSE)
write.csv(count(kegg_tbl, term, sort = TRUE), file.path(OUT_DIR, "KEGG_counts.csv"), row.names = FALSE)
write.csv(count(cog_long, letter, sort = TRUE), file.path(OUT_DIR, "COG_counts.csv"), row.names = FALSE)
write.csv(count(cazy_long, class, sort = TRUE), file.path(OUT_DIR, "CAZy_counts.csv"), row.names = FALSE)
write.csv(fam, file.path(OUT_DIR, "family_classification.csv"), row.names = FALSE)

cat("\n==== Pangenome composition ====\n")
print(pie_df %>% transmute(partition = CAT_LABELS[as.character(category)],
                           n, pct = round(pct, 2)))
cat(sprintf("\nFigures & tables written to: %s/\n", OUT_DIR))


# ---- CAZy family-level tidy table (keeps e.g. "GT4", "GH13", not just class) ----
cazy_fam_long <- explode_field(emap, "CAZy", sep = "[,+|]") %>%
  mutate(family = str_remove(term, "_.*$"),      # collapse subfamily suffix, e.g. GT4_1 -> GT4
         class  = cazy_class(family)) %>%
  distinct(gene, family, class) %>% add_category()

CAZY_TOP_PER_CLASS <- 6   # top N families shown per broad class, for readability
CAZY_STRIP_SIZE  <- 13
CAZY_LEGEND_TITLE_SIZE <- 13
CAZY_LEGEND_TEXT_SIZE  <- 12
CAZY_BAR_LABEL_SIZE    <- 4.2

# Family-level abundance (counts) faceted by broad class.
cazy_family_plot <- function(long, top_per_class = CAZY_TOP_PER_CLASS) {
  totals <- long %>% distinct(gene, family, class) %>% count(family, class, sort = TRUE)
  keep <- totals %>% group_by(class) %>%
    slice_max(n, n = top_per_class, with_ties = FALSE) %>% ungroup() %>% pull(family)
  d <- long %>% filter(family %in% keep) %>%
    distinct(gene, family, class, category) %>% count(family, class, category)
  ord <- totals %>% filter(family %in% keep) %>% arrange(class, desc(n)) %>% pull(family)
  d <- d %>% mutate(family = factor(family, levels = rev(ord)))
  ggplot(d, aes(n, family, fill = category)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72,
             colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(n > 0, comma(n), "")),
              position = position_dodge(width = 0.8), hjust = -0.15,
              size = CAZY_BAR_LABEL_SIZE, colour = "black", fontface = "bold") +
    facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = CAT_COLS, labels = CAT_LABELS, name = "Partition") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.18)), labels = comma) +
    labs(title = sprintf("CAZy family distribution (top %d per class)", top_per_class),
         x = "Gene families", y = NULL) +
    base_theme +
    theme(strip.background = element_rect(fill = "grey85", colour = NA),
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90, face = "bold", size = CAZY_STRIP_SIZE),
          panel.spacing = unit(6, "pt"),
          legend.position = "right",
          legend.title = element_text(face = "bold", size = CAZY_LEGEND_TITLE_SIZE),
          legend.text  = element_text(size = CAZY_LEGEND_TEXT_SIZE))
}
save_fig(cazy_family_plot(cazy_fam_long), "functional_CAZy_family_distribution", 9, 11)

## -- TESTED CAZy FAMILY enrichment (replaces the old count-ratio version) --
# Fisher LOR + p (integer table) + BH & Bonferroni, per CAZy family, faceted
# by broad class. Top-N families per class kept for the figure.
cazy_family_enrichment_table <- function(long, min_total = CAZY_MIN_TOTAL) {
  n_acc  <- sum(!fam$category %in% CORE_LIKE)
  n_core <- sum(fam$category %in% CORE_LIKE)
  long %>%
    distinct(gene, family, class, category) %>%
    mutate(grp = ifelse(category %in% CORE_LIKE, "Core", "Accessory")) %>%
    distinct(gene, family, class, grp) %>%
    count(family, class, grp) %>%
    pivot_wider(names_from = grp, values_from = n, values_fill = 0) %>%
    { if (!"Core" %in% names(.)) mutate(., Core = 0L) else . } %>%
    { if (!"Accessory" %in% names(.)) mutate(., Accessory = 0L) else . } %>%
    transmute(family, class,
              acc_with = Accessory, core_with = Core,
              acc_without = n_acc - Accessory, core_without = n_core - Core) %>%
    rowwise() %>%
    mutate(
      p   = fisher.test(matrix(c(acc_with, acc_without,
                                 core_with, core_without), nrow = 2, byrow = TRUE))$p.value,
      OR  = fisher.test(matrix(c(acc_with, acc_without,
                                 core_with, core_without), nrow = 2, byrow = TRUE))$estimate,
      LOR = log2(((acc_with + 0.5) * (core_without + 0.5)) /
                   ((acc_without + 0.5) * (core_with + 0.5)))) %>%
    ungroup() %>%
    mutate(total_with = acc_with + core_with,
           padj_BH   = p.adjust(p, "BH"),
           padj_bonf = p.adjust(p, "bonferroni"),
           sig_BH    = padj_BH < 0.05,
           direction = ifelse(LOR > 0, "Accessory-enriched", "Core-enriched"),
           stars_BH  = stars_of(padj_BH)) %>%
    filter(total_with >= min_total)
}

plot_cazy_family_enrichment <- function(tab, top_per_class = CAZY_TOP_PER_CLASS) {
  keep <- tab %>% group_by(class) %>%
    slice_max(total_with, n = top_per_class, with_ties = FALSE) %>% ungroup() %>%
    group_by(class) %>% mutate(family = fct_reorder(family, LOR)) %>% ungroup()
  x_pad <- 0.05 * diff(range(c(keep$LOR, 0)))
  ggplot(keep, aes(LOR, family, colour = direction)) +
    geom_segment(aes(x = 0, xend = LOR, yend = family), linewidth = 0.9) +
    geom_point(aes(size = total_with, shape = sig_BH)) +
    geom_text(aes(x = LOR + ifelse(LOR >= 0, x_pad, -x_pad), label = stars_BH),
              colour = "black", fontface = "bold", size = 3.6,
              hjust = ifelse(keep$LOR >= 0, 0, 1), show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = ACC_CORE_COLS, name = NULL) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "q < 0.05 (BH)",
                       labels = c(`TRUE` = "yes", `FALSE` = "no")) +
    scale_size_continuous(name = "Families with term", range = c(3, 9)) +
    labs(title = "CAZy family enrichment: accessory vs core", y = NULL,
         x = expression(Log[2]~"odds ratio (accessory vs core)")) +
    base_theme +
    theme(strip.background = element_rect(fill = "grey85", colour = NA),
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90, face = "bold", size = CAZY_STRIP_SIZE),
          legend.position = "right",
          legend.title = element_text(face = "bold", size = CAZY_LEGEND_TITLE_SIZE),
          legend.text  = element_text(size = CAZY_LEGEND_TEXT_SIZE))
}
cazy_fam_tab <- cazy_family_enrichment_table(cazy_fam_long)
write.csv(cazy_fam_tab, file.path(OUT_DIR, "STATS_CAZy_family_accessory_vs_core.csv"), row.names = FALSE)
save_fig(plot_cazy_family_enrichment(cazy_fam_tab), "functional_CAZy_family_enrichment", 9, 11)

# ============================================================================
# 11. TRAIT-ASSOCIATED FUNCTIONAL ENRICHMENT (lineage-adjusted)
#     (Sepsis_grouped / Neonatal_sepsis_grouped)
# ============================================================================
GROUP_COLS          <- c("Sepsis_grouped", "Neonatal_sepsis_grouped")
MIN_GROUP_SIZE      <- 10     # min genomes per group level
GENE_ASSOC_Q        <- 0.05   # gene-level association cutoff (BH-adjusted)
TERM_ENRICH_Q       <- 0.02   # term-level hypergeometric cutoff
TOP_TERMS_PER_GROUP <- 25
CMH_MIN_STRATA      <- 2      # need >=2 informative ST strata to run CMH
CMH_MIN_STRATUM_N   <- 5      # ignore ST strata smaller than this

if (file.exists(META_PATH)) {
  meta_raw2 <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand      <- c("assembly", "sample", "genome", "isolate", "strain")
  asm_name2 <- names(meta_raw2)[match(cand, tolower(names(meta_raw2)))]
  asm_name2 <- asm_name2[!is.na(asm_name2)][1]
  meta2     <- meta_raw2 %>% rename(assembly = all_of(asm_name2))
  
  cmh_one_gene <- function(present, in_grp, strata) {
    ok <- strata %in% names(which(tapply(seq_along(strata), strata, function(i)
      length(unique(in_grp[i])) == 2 &&
        length(unique(present[i])) == 2 &&
        length(i) >= CMH_MIN_STRATUM_N)))
    if (sum(ok) == 0 || length(unique(strata[ok])) < CMH_MIN_STRATA)
      return(c(OR = NA_real_, p = NA_real_))
    tab <- table(factor(present[ok], c(TRUE, FALSE)),
                 factor(in_grp[ok],  c(TRUE, FALSE)),
                 droplevels(factor(strata[ok])))
    res <- tryCatch(mantelhaen.test(tab, exact = FALSE, correct = TRUE),
                    error = function(e) NULL)
    if (is.null(res)) return(c(OR = NA_real_, p = NA_real_))
    c(OR = unname(res$estimate), p = res$p.value)
  }
  
  gene_group_assoc <- function(pa, meta, group_col) {
    m <- meta %>% filter(!is.na(.data[[group_col]]), !is.na(ST),
                         assembly %in% colnames(pa))
    lv <- m %>% count(.data[[group_col]], name = "n") %>%
      filter(n >= MIN_GROUP_SIZE) %>% pull(1)
    if (length(lv) < 2) return(NULL)
    pa_sub  <- pa[, m$assembly, drop = FALSE]
    strata  <- as.character(m$ST)
    lapply(lv, function(level) {
      in_grp <- m[[group_col]] == level
      stats  <- t(apply(pa_sub, 1, function(row)
        cmh_one_gene(row > 0, in_grp, strata)))
      tibble(gene = rownames(pa_sub), level = level,
             OR = stats[, "OR"], p = stats[, "p"]) %>%
        filter(!is.na(p)) %>%
        mutate(q = p.adjust(p, "BH"))
    }) %>% bind_rows()
  }
  
  term_enrichment <- function(assoc_tbl, annot_tbl, id_col, N_bg = nrow(fam)) {
    assoc_tbl %>% group_by(level) %>% group_modify(function(d, ...) {
      genes <- d %>% filter(q < GENE_ASSOC_Q, OR > 1) %>% pull(gene)
      if (length(genes) < 3) return(tibble())
      path_tot <- annot_tbl %>% distinct(gene, .data[[id_col]]) %>%
        count(.data[[id_col]], name = "K")
      hit <- annot_tbl %>% filter(gene %in% genes) %>%
        distinct(gene, .data[[id_col]]) %>% count(.data[[id_col]], name = "k")
      inner_join(hit, path_tot, by = id_col) %>%
        mutate(n_assoc = length(genes),
               p = phyper(k - 1, K, N_bg - K, n_assoc, lower.tail = FALSE),
               fold = (k / n_assoc) / (K / N_bg),
               q = p.adjust(p, "BH"))
    }) %>% ungroup() %>% filter(q < TERM_ENRICH_Q)
  }
  
  plot_group_bubble <- function(d, id_col, name_map = NULL, title) {
    d <- d %>% mutate(term_id = .data[[id_col]],
                      label = if (!is.null(name_map)) unname(name_map[term_id]) else term_id)
    d$label <- factor(d$label, levels = d %>% group_by(label) %>%
                        summarise(m = min(q), .groups = "drop") %>%
                        arrange(desc(m)) %>% pull(label))
    keep <- d %>% group_by(label) %>% summarise(m = min(q), .groups = "drop") %>%
      arrange(m) %>% slice_head(n = TOP_TERMS_PER_GROUP * dplyr::n_distinct(d$level)) %>%
      pull(label)
    d <- filter(d, label %in% keep)
    ggplot(d, aes(level, label, size = fold, colour = q)) +
      geom_point() +
      scale_colour_gradientn(colours = c("#08306B", "#6A51A3", "#B2182B"), name = "q-value") +
      scale_size_continuous(name = "Fold enrichment", range = c(2, 8)) +
      labs(x = NULL, y = NULL, title = title) +
      base_theme +
      theme(panel.grid.major = element_line(linetype = "dotted", colour = "grey80"),
            panel.border = element_rect(fill = NA, colour = "black"),
            axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "right")
  }
  
  cmh_assoc_results <- list()   # retain CMH tables for Section 18
  
  for (gc in GROUP_COLS) {
    if (!gc %in% names(meta2)) {
      message(sprintf("Column '%s' not found in metadata - skipping.", gc)); next
    }
    if (!"ST" %in% names(meta2)) {
      message("No ST column - cannot lineage-adjust; skipping trait enrichment."); break
    }
    assoc <- gene_group_assoc(pa, meta2, gc)
    if (is.null(assoc) || !nrow(assoc)) {
      message(sprintf("'%s': no genes testable by CMH (need >=2 informative ST strata) - skipping.", gc))
      next
    }
    message(sprintf("CMH gene-level association done for '%s' (%d levels, %d genes tested).",
                    gc, dplyr::n_distinct(assoc$level), dplyr::n_distinct(assoc$gene)))
    write.csv(assoc, file.path(OUT_DIR, sprintf("trait_%s_gene_association_CMH.csv", gc)),
              row.names = FALSE)
    
    cmh_assoc_results[[gc]] <- assoc
    
    cog_e <- term_enrichment(assoc, cog_id, "id")
    if (nrow(cog_e))
      save_fig(plot_group_bubble(cog_e, "id", cog_map, sprintf("COG enrichment by %s (ST-adjusted)", gc)),
               sprintf("trait_%s_COG_enrichment", gc), 9, 8)
    
    kegg_e <- term_enrichment(assoc, kegg_tbl, "term")
    if (nrow(kegg_e)) {
      nm <- kegg_name_map(kegg_e$term)
      save_fig(plot_group_bubble(kegg_e, "term", nm, sprintf("KEGG enrichment by %s (ST-adjusted)", gc)),
               sprintf("trait_%s_KEGG_enrichment", gc), 9, 8)
    }
    
    go_e <- term_enrichment(assoc, go_tbl, "term")
    if (nrow(go_e))
      save_fig(plot_group_bubble(go_e, "term", title = sprintf("GO enrichment by %s (ST-adjusted)", gc)),
               sprintf("trait_%s_GO_enrichment", gc), 9, 8)
    
    cazy_class_e <- term_enrichment(assoc, cazy_id, "id")
    if (nrow(cazy_class_e))
      save_fig(plot_group_bubble(cazy_class_e, "id", cazy_map, sprintf("CAZy class enrichment by %s (ST-adjusted)", gc)),
               sprintf("trait_%s_CAZy_class_enrichment", gc), 8, 6)
  }
} else {
  message("Metadata not found (", META_PATH, ") - skipping trait enrichment.")
}

# ============================================================================
# 8b. CAZy FAMILY DISTRIBUTION ACROSS K-LOCUS / O-LOCUS
# ============================================================================
TOP_LOCI       <- 10
MIN_LOCUS_SIZE <- 10

cazy_top_families <- cazy_fam_long %>% distinct(gene, family, class) %>%
  count(family, class, sort = TRUE) %>%
  group_by(class) %>% slice_max(n, n = CAZY_TOP_PER_CLASS, with_ties = FALSE) %>%
  ungroup() %>% select(family, class)

if (file.exists(META_PATH)) {
  meta_raw3 <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand      <- c("assembly", "sample", "genome", "isolate", "strain")
  asm_name3 <- names(meta_raw3)[match(cand, tolower(names(meta_raw3)))]
  asm_name3 <- asm_name3[!is.na(asm_name3)][1]
  meta3     <- meta_raw3 %>% rename(assembly = all_of(asm_name3))
  
  pick_locus_col <- function(preferred, fallback) {
    hit <- names(meta3)[match(tolower(preferred), tolower(names(meta3)))]
    if (!is.na(hit)) return(hit)
    names(meta3)[match(tolower(fallback), tolower(names(meta3)))]
  }
  k_col <- pick_locus_col("K_type", "K_locus")
  o_col <- pick_locus_col("O_type", "O_locus")
  
  gene_fam_map <- cazy_fam_long %>% distinct(gene, family, class) %>%
    inner_join(cazy_top_families, by = c("family", "class"))
  family_genome_presence <- function(pa, gene_fam_map) {
    lapply(split(gene_fam_map, list(gene_fam_map$family, gene_fam_map$class), drop = TRUE),
           function(d) {
             genes <- intersect(d$gene, rownames(pa))
             if (!length(genes)) return(NULL)
             present <- if (length(genes) == 1) pa[genes, ] > 0 else colSums(pa[genes, , drop = FALSE]) > 0
             tibble(genome = colnames(pa), family = d$family[1], class = d$class[1], present = present)
           }) %>% bind_rows()
  }
  fam_presence <- family_genome_presence(pa, gene_fam_map)
  
  plot_cazy_by_locus <- function(locus_col, locus_label, top_n = TOP_LOCI) {
    if (is.na(locus_col)) {
      message(sprintf("No %s-type column found in metadata - skipping.", locus_label))
      return(NULL)
    }
    m <- meta3 %>% filter(!is.na(.data[[locus_col]]), assembly %in% colnames(pa)) %>%
      rename(locus = all_of(locus_col))
    keep_loci <- m %>% count(locus, sort = TRUE) %>%
      filter(n >= MIN_LOCUS_SIZE) %>% slice_head(n = top_n) %>% pull(locus)
    m <- filter(m, locus %in% keep_loci)
    
    d <- fam_presence %>% filter(genome %in% m$assembly) %>%
      inner_join(m %>% select(genome = assembly, locus), by = "genome") %>%
      group_by(family, class, locus) %>% summarise(n = sum(present), .groups = "drop")
    
    ord <- d %>% group_by(family, class) %>% summarise(tot = sum(n), .groups = "drop") %>%
      arrange(class, desc(tot)) %>% pull(family)
    d <- d %>% mutate(family = factor(family, levels = rev(unique(ord))),
                      locus = factor(locus, levels = keep_loci))
    
    ggplot(d, aes(n, family, fill = locus)) +
      geom_col(position = position_dodge(width = 0.85), width = 0.78,
               colour = "white", linewidth = 0.15) +
      geom_text(aes(label = ifelse(n > 0, n, "")),
                position = position_dodge(width = 0.85), hjust = -0.2, size = 2.2,
                colour = "grey20") +
      facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
      scale_fill_manual(values = setNames(
        grDevices::hcl(h = seq(15, 375, length.out = length(keep_loci) + 1)[seq_along(keep_loci)],
                       c = 70, l = 60), keep_loci), name = locus_label) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
      labs(title = sprintf("CAZy family carriage by %s (top %d loci)", locus_label, length(keep_loci)),
           x = "Number of genomes", y = NULL) +
      base_theme +
      theme(strip.background = element_rect(fill = "grey85", colour = NA),
            strip.placement = "outside", strip.text.y.left = element_text(angle = 90),
            panel.spacing = unit(6, "pt"), legend.position = "right")
  }
  
  p_k <- plot_cazy_by_locus(k_col, "K-locus")
  if (!is.null(p_k)) save_fig(p_k, "functional_CAZy_by_Klocus", 11, 11)
  
  p_o <- plot_cazy_by_locus(o_col, "O-locus")
  if (!is.null(p_o)) save_fig(p_o, "functional_CAZy_by_Olocus", 11, 11)
} else {
  message("Metadata not found (", META_PATH, ") - skipping CAZy-by-locus figures.")
}

if (exists("k_col") && !is.na(k_col)) {
  save_fig(plot_cazy_by_locus(k_col, "K-type"), "functional_CAZy_by_Ktype", 11, 11)
} else {
  message("No K_type/K_locus column found in metadata - skipping.")
}

if (exists("o_col") && !is.na(o_col)) {
  save_fig(plot_cazy_by_locus(o_col, "O-type"), "functional_CAZy_by_Otype", 11, 11)
} else {
  message("No O_type/O_locus column found in metadata - skipping.")
}


# ============================================================================
# CONFIG - column names in Merged_kleborate_metadata.tsv used by sections 12-15
# ============================================================================
K_TYPE_COL     <- "K_type"
O_TYPE_COL     <- "O_type"
COUNTRY_COL    <- "Country"
VIR_SCORE_COL  <- "virulence_score"
RES_SCORE_COL  <- "resistance_score"
CONVERGENCE_COL <- "convergence_class"

# ============================================================================
# 12. GT FAMILY SPECIFICITY TO K-TYPE
# ============================================================================
MIN_CARRIERS_FOR_SPECIFICITY <- 5
MIN_CARRIERS_PER_KTYPE       <- 3
LOG2OR_PLOT_LIMIT            <- 8

family_genome_presence_all <- function(pa, cazy_fam_long, class_filter) {
  fam_genes <- cazy_fam_long %>% filter(class == class_filter) %>% distinct(gene, family)
  fams <- unique(fam_genes$family)
  lapply(fams, function(fm) {
    genes <- intersect(fam_genes$gene[fam_genes$family == fm], rownames(pa))
    if (!length(genes)) return(NULL)
    present <- if (length(genes) == 1) pa[genes, ] > 0 else colSums(pa[genes, , drop = FALSE]) > 0
    tibble(genome = colnames(pa), family = fm, present = present)
  }) %>% bind_rows()
}

if (file.exists(META_PATH)) {
  meta_raw12 <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand12     <- c("assembly", "sample", "genome", "isolate", "strain")
  asm12      <- names(meta_raw12)[match(cand12, tolower(names(meta_raw12)))]
  asm12      <- asm12[!is.na(asm12)][1]
  meta12     <- meta_raw12 %>% rename(assembly = all_of(asm12))
  
  if (!K_TYPE_COL %in% names(meta12)) {
    message(sprintf("Column '%s' not found - skipping GT specificity analysis.", K_TYPE_COL))
  } else {
    
    is_unresolved_ktype <- function(x) {
      x_clean <- trimws(tolower(x))
      is.na(x) |
        x_clean %in% c("-", "na", "n/a", "", "unknown", "unassigned", "not typeable", "nt") |
        str_detect(x_clean, "unknown")
    }
    
    meta12_clean <- meta12 %>%
      filter(!is_unresolved_ktype(.data[[K_TYPE_COL]])) %>%
      transmute(genome = assembly, ktype = .data[[K_TYPE_COL]])
    
    ktype_background <- meta12_clean %>%
      count(ktype, name = "n_genomes_ktype") %>%
      mutate(bg_frac = n_genomes_ktype / sum(n_genomes_ktype))
    
    n_genomes_total <- nrow(meta12_clean)
    message(sprintf("12. GT specificity: %d genomes with resolved K-type (of %d total in metadata).",
                    n_genomes_total, nrow(meta12)))
    
    gt_pa_full <- family_genome_presence_all(pa, cazy_fam_long, "GT")
    
    gt_presence <- gt_pa_full %>%
      filter(present) %>%
      inner_join(meta12_clean, by = "genome")
    
    fam_ktype_counts <- gt_presence %>%
      count(family, ktype, name = "n_family_ktype") %>%
      group_by(family) %>%
      mutate(n_carriers = sum(n_family_ktype)) %>%
      ungroup() %>%
      filter(n_carriers >= MIN_CARRIERS_FOR_SPECIFICITY,
             n_family_ktype >= MIN_CARRIERS_PER_KTYPE) %>%
      left_join(ktype_background %>% select(ktype, bg_frac), by = "ktype") %>%
      mutate(family_frac_in_ktype = n_family_ktype / n_carriers,
             enrichment = family_frac_in_ktype / bg_frac)
    
    gt_specificity <- fam_ktype_counts %>%
      group_by(family) %>%
      slice_max(enrichment, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      rename(best_ktype = ktype, best_ktype_frac = family_frac_in_ktype,
             best_ktype_carriers = n_family_ktype) %>%
      mutate(specificity = case_when(
        enrichment >= 5   ~ "Highly enriched (>=5x background)",
        enrichment >= 2   ~ "Enriched (2-5x background)",
        enrichment >= 1.2 ~ "Mildly enriched",
        TRUE              ~ "Tracks background (not specific)"
      )) %>%
      arrange(desc(enrichment))
    
    write.csv(gt_specificity, file.path(OUT_DIR, "GT_family_Ktype_specificity_enrichment.csv"), row.names = FALSE)
    print(gt_specificity %>%
            select(family, n_carriers, best_ktype, best_ktype_carriers, best_ktype_frac, enrichment, specificity))
    
    label_data <- gt_specificity %>%
      filter(specificity != "Tracks background (not specific)") %>%
      mutate(point_label = paste0(family, " (", best_ktype, ", ", round(enrichment, 1), "x)"))
    
    p_gt_spec <- ggplot(gt_specificity, aes(n_carriers, enrichment, size = best_ktype_carriers, colour = specificity)) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
      geom_point(alpha = 0.85) +
      ggrepel::geom_text_repel(data = label_data, aes(label = point_label), size = 2.6,
                               max.overlaps = Inf, colour = "black", box.padding = 0.6,
                               point.padding = 0.3, min.segment.length = 0, force = 3, seed = 42) +
      scale_colour_manual(values = c("Highly enriched (>=5x background)" = "#00A087",
                                     "Enriched (2-5x background)" = "#3C5488",
                                     "Mildly enriched" = "#F39B7F",
                                     "Tracks background (not specific)" = "#E64B35"),
                          name = "Specificity") +
      scale_size_continuous(name = "Carriers in\nbest K-type", range = c(2, 8)) +
      scale_y_log10() +
      labs(title = "GT family enrichment for its most-associated K-type",
           x = "Total carrier genomes for this family",
           y = "Enrichment over background (log scale)") +
      base_theme + theme(legend.position = "right")
    save_fig(p_gt_spec, "GT_family_Ktype_enrichment", 10, 7.5)
    
    K2_LABEL <- "K2"
    
    if (K2_LABEL %in% ktype_background$ktype) {
      k2_genomes    <- meta12_clean %>% filter(ktype == K2_LABEL) %>% pull(genome)
      nonk2_genomes <- meta12_clean %>% filter(ktype != K2_LABEL) %>% pull(genome)
      
      gt_fisher <- gt_pa_full %>%
        mutate(group = case_when(genome %in% k2_genomes ~ "K2",
                                 genome %in% nonk2_genomes ~ "non_K2",
                                 TRUE ~ NA_character_)) %>%
        filter(!is.na(group)) %>%
        group_by(family) %>%
        summarise(
          a = sum(present & group == "K2"),
          b = sum(!present & group == "K2"),
          c = sum(present & group == "non_K2"),
          d = sum(!present & group == "non_K2"),
          .groups = "drop"
        ) %>%
        filter((a + c) >= MIN_CARRIERS_FOR_SPECIFICITY) %>%
        rowwise() %>%
        mutate(
          fisher      = list(fisher.test(matrix(c(a, b, c, d), nrow = 2))),
          p_value     = fisher$p.value,
          odds_ratio_corrected = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        ) %>%
        ungroup() %>%
        select(-fisher) %>%
        mutate(
          frac_K2     = a / (a + b),
          frac_non_K2 = c / (c + d),
          q_value     = p.adjust(p_value, method = "BH"),
          direction   = if_else(odds_ratio_corrected >= 1, "Enriched in K2", "Depleted in K2")
        ) %>%
        arrange(q_value)
      
      write.csv(gt_fisher, file.path(OUT_DIR, "GT_family_K2_vs_nonK2_fisher.csv"), row.names = FALSE)
      print(gt_fisher %>%
              filter(q_value < 0.05) %>%
              select(family, frac_K2, frac_non_K2, odds_ratio_corrected, p_value, q_value, direction))
      
      gt_fisher_plot <- gt_fisher %>%
        mutate(
          log2_or_true = log2(odds_ratio_corrected),
          clipped      = abs(log2_or_true) > LOG2OR_PLOT_LIMIT,
          log2_or_plot = pmin(pmax(log2_or_true, -LOG2OR_PLOT_LIMIT), LOG2OR_PLOT_LIMIT),
          neglog10_q   = -log10(pmax(q_value, 1e-300)),
          sig          = q_value < 0.05 & abs(log2_or_true) >= 1
        )
      
      volcano_labels <- gt_fisher_plot %>%
        filter(sig) %>%
        mutate(point_label = if_else(clipped,
                                     paste0(family, " (true log2OR=", round(log2_or_true, 1), ")"),
                                     family))
      
      p_gt_fisher <- ggplot(gt_fisher_plot, aes(log2_or_plot, neglog10_q)) +
        geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey60") +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey60") +
        geom_point(aes(colour = sig, shape = clipped), alpha = 0.75, size = 2.5) +
        ggrepel::geom_text_repel(data = volcano_labels, aes(label = point_label), size = 2.6,
                                 colour = "black", max.overlaps = Inf, seed = 42,
                                 box.padding = 0.5) +
        scale_colour_manual(values = c(`TRUE` = "#00A087", `FALSE` = "grey70"), guide = "none") +
        scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16), guide = "none") +
        scale_x_continuous(limits = c(-LOG2OR_PLOT_LIMIT, LOG2OR_PLOT_LIMIT)) +
        labs(title = "GT families significantly associated with K2 (Fisher's exact test)",
             x = expression(log[2]~"(odds ratio, K2 vs non-K2, continuity-corrected)"),
             y = expression(-log[10]~"(BH-adjusted q-value)")) +
        base_theme
      save_fig(p_gt_fisher, "GT_family_K2_vs_nonK2_volcano", 9, 7)
      
    } else {
      message(sprintf("K-type label '%s' not found in %s column - skipping K2 contrast. Check the exact label used (e.g. 'K2' vs 'KL2').", K2_LABEL, K_TYPE_COL))
    }
  }
} else {
  message("Metadata not found - skipping GT specificity analysis.")
}

# ============================================================================
# 14. GH FAMILY ENRICHMENT BY DOMINANT K-TYPE
# ============================================================================
TOP_KTYPES_GH  <- 8
MIN_KTYPE_SIZE <- 15

if (file.exists(META_PATH)) {
  meta_raw14 <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand14     <- c("assembly", "sample", "genome", "isolate", "strain")
  asm14      <- names(meta_raw14)[match(cand14, tolower(names(meta_raw14)))]
  asm14      <- asm14[!is.na(asm14)][1]
  meta14     <- meta_raw14 %>% rename(assembly = all_of(asm14))
  
  if (!K_TYPE_COL %in% names(meta14)) {
    message(sprintf("Column '%s' not found - skipping GH/K-type enrichment.", K_TYPE_COL))
  } else {
    gh_presence <- family_genome_presence_all(pa, cazy_fam_long, "GH")
    m14 <- meta14 %>% select(genome = assembly, ktype = all_of(K_TYPE_COL)) %>%
      filter(!is.na(ktype), !ktype %in% c("-", "unknown", "NA"))
    top_kt <- m14 %>% count(ktype, sort = TRUE) %>%
      filter(n >= MIN_KTYPE_SIZE) %>% slice_head(n = TOP_KTYPES_GH) %>% pull(ktype)
    
    gh_kt_enrich <- lapply(top_kt, function(kt) {
      d <- gh_presence %>% inner_join(m14, by = "genome")
      d %>% group_by(family) %>%
        summarise(a = sum(present & ktype == kt), b = sum(present & ktype != kt),
                  c = sum(!present & ktype == kt), dd = sum(!present & ktype != kt),
                  .groups = "drop") %>%
        filter(a >= 5) %>%
        rowwise() %>%
        mutate(OR = fisher.test(matrix(c(a, b, c, dd), nrow = 2))$estimate,
               p  = fisher.test(matrix(c(a, b, c, dd), nrow = 2))$p.value,
               ktype = kt) %>% ungroup()
    }) %>% bind_rows() %>%
      group_by(ktype) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>%
      filter(q < 0.05, OR > 1) %>% arrange(ktype, q)
    
    if (nrow(gh_kt_enrich)) {
      write.csv(gh_kt_enrich, file.path(OUT_DIR, "GH_family_Ktype_enrichment.csv"), row.names = FALSE)
      p_gh_kt <- ggplot(gh_kt_enrich, aes(ktype, family, size = OR, colour = q)) +
        geom_point() +
        scale_colour_gradientn(colours = c("#08306B", "#6A51A3", "#B2182B"), name = "q-value") +
        scale_size_continuous(name = "Odds ratio", range = c(2, 8)) +
        labs(title = sprintf("GH family enrichment across top %d K-types", length(top_kt)),
             x = "K-type", y = NULL) +
        base_theme + theme(panel.border = element_rect(fill = NA, colour = "black"),
                           axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "right")
      save_fig(p_gh_kt, "GH_family_Ktype_enrichment", 9, 8)
    } else {
      message("No GH families significantly enriched in any top K-type at q<0.05.")
    }
  }
} else {
  message("Metadata not found - skipping GH/K-type enrichment.")
}


# ============================================================================
# 15. PERMANOVA + PCoA: CAZy FAMILY PROFILE ~ K_TYPE + ST + COUNTRY + RESISTANCE
# ============================================================================
if (!requireNamespace("vegan", quietly = TRUE)) {
  message("Package 'vegan' not installed - skipping PERMANOVA/PCoA (install.packages('vegan')).")
} else if (file.exists(META_PATH)) {
  library(vegan)
  meta_raw15 <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand15     <- c("assembly", "sample", "genome", "isolate", "strain")
  asm15      <- names(meta_raw15)[match(cand15, tolower(names(meta_raw15)))]
  asm15      <- asm15[!is.na(asm15)][1]
  meta15     <- meta_raw15 %>% rename(assembly = all_of(asm15))
  
  needed <- c(K_TYPE_COL, "ST", COUNTRY_COL, RES_SCORE_COL)
  missing_cols <- setdiff(needed, names(meta15))
  if (length(missing_cols)) {
    message("Missing columns for PERMANOVA: ", paste(missing_cols, collapse = ", "),
            " - skipping. Adjust CONFIG at top of script.")
  } else {
    all_fam_presence <- lapply(c("GT", "GH", "PL", "CE", "AA", "CBM"), function(cl) {
      family_genome_presence_all(pa, cazy_fam_long, cl)
    }) %>% bind_rows()
    
    fam_wide <- all_fam_presence %>%
      mutate(present = as.integer(present)) %>%
      pivot_wider(names_from = family, values_from = present, values_fill = 0) %>%
      column_to_rownames("genome")
    
    meta_complete <- meta15 %>%
      select(genome = assembly, ktype = all_of(K_TYPE_COL), ST,
             country = all_of(COUNTRY_COL), resistance = all_of(RES_SCORE_COL)) %>%
      filter(!is.na(ktype), !is.na(ST), !is.na(country), !is.na(resistance),
             genome %in% rownames(fam_wide))
    
    st_keep <- meta_complete %>% count(ST, sort = TRUE) %>% filter(n >= MIN_ST_SIZE) %>% pull(ST)
    meta_complete <- meta_complete %>% filter(ST %in% st_keep) %>%
      mutate(ktype = factor(ktype), ST = factor(ST), country = factor(country))
    
    mat <- as.matrix(fam_wide[meta_complete$genome, , drop = FALSE])
    mat <- mat[, colSums(mat) > 0, drop = FALSE]
    
    message(sprintf("PERMANOVA on %d genomes x %d CAZy families", nrow(mat), ncol(mat)))
    dist_jac <- vegdist(mat, method = "jaccard")
    
    set.seed(42)
    perm_res <- adonis2(dist_jac ~ ktype + ST + country + resistance,
                        data = meta_complete, permutations = 999, by = "margin")
    write.csv(as.data.frame(perm_res), file.path(OUT_DIR, "CAZy_PERMANOVA_results.csv"))
    print(perm_res)
    
    pcoa <- cmdscale(dist_jac, k = 2, eig = TRUE)
    var_exp <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
    pcoa_df <- as.data.frame(pcoa$points) %>% setNames(c("PCo1", "PCo2")) %>%
      rownames_to_column("genome") %>%
      left_join(meta_complete, by = "genome")
    
    top_kt_pcoa <- pcoa_df %>% count(ktype, sort = TRUE) %>% slice_head(n = 10) %>% pull(ktype)
    pcoa_df <- pcoa_df %>% mutate(ktype_plot = ifelse(ktype %in% top_kt_pcoa, as.character(ktype), "Other"))
    
    p_pcoa <- ggplot(pcoa_df, aes(PCo1, PCo2, colour = ktype_plot)) +
      geom_point(alpha = 0.75, size = 1.8) +
      scale_colour_manual(values = setNames(
        c(grDevices::hcl(h = seq(15, 375, length.out = length(top_kt_pcoa) + 1)[seq_along(top_kt_pcoa)],
                         c = 75, l = 55), "grey70"),
        c(top_kt_pcoa, "Other")), name = "K-type") +
      labs(title = "PCoA of CAZy family presence/absence (Jaccard)",
           x = sprintf("PCo1 (%.1f%%)", var_exp[1]), y = sprintf("PCo2 (%.1f%%)", var_exp[2])) +
      base_theme + theme(legend.position = "right")
    save_fig(p_pcoa, "CAZy_PCoA_by_Ktype", 8, 7)
  }
} else {
  message("Metadata not found - skipping PERMANOVA/PCoA.")
}

# ============================================================================
# 16. GROUP-COMPARISON DIVERGING KEGG PATHWAY BARPLOTS
# ============================================================================
GROUP_TOP_PATHWAYS <- 20
GROUP_MIN_GENES    <- 3
MIN_GROUP_SIZE     <- 15

KEGG_LEVEL2_CACHE <- "kegg_level2_pathway_map.tsv"

fetch_kegg_level2_hierarchy <- function() {
  lines <- tryCatch(readLines("https://rest.kegg.jp/get/br:ko00001", warn = FALSE),
                    error = function(e) NULL)
  if (is.null(lines) || !length(lines)) return(NULL)
  level2 <- NA_character_; ids <- character(0); l2s <- character(0)
  for (ln in lines) {
    if (grepl("^B\\s+\\d", ln)) {
      level2 <- trimws(sub("^B\\s+\\d+\\s*", "", gsub("<[^>]+>", "", ln)))
    } else if (grepl("^C\\s+\\d{5}", ln) && !is.na(level2)) {
      ids <- c(ids, sub("^C\\s+(\\d{5}).*$", "\\1", ln)); l2s <- c(l2s, level2)
    }
  }
  if (!length(ids)) return(NULL)
  tibble(id = ids, level2 = l2s) %>% distinct(id, .keep_all = TRUE)
}

classify_kegg_range <- function(id5) {
  n <- suppressWarnings(as.integer(id5))
  dplyr::case_when(
    is.na(n) ~ "Unclassified",
    n %in% c(1100,1110,1120,1130,1200,1210,1212,1230,1232,1250,1240) ~ "Global and overview maps",
    n %in% c(10,20,30,40,51,52,53,500,520,562,620,630,640,650,660)   ~ "Carbohydrate metabolism",
    n %in% c(190,195,196,680,710,720,910,920)                       ~ "Energy metabolism",
    n %in% c(61,62,71,72,73,100,120,121,140,561,564,565,590,591,600) ~ "Lipid metabolism",
    n %in% c(230,240)                                               ~ "Nucleotide metabolism",
    n %in% c(220,250,260,270,280,290,300,310,330,340,350,360,380,400) ~ "Amino acid metabolism",
    n %in% c(410,430,440,450,460,470,480)                           ~ "Metabolism of other amino acids",
    n %in% c(510,511,512,513,514,532,533,534,540,550,552,563,601,602,603,604) ~ "Glycan biosynthesis and metabolism",
    n %in% c(130,670,730,740,750,760,770,780,785,790,830,860)       ~ "Metabolism of cofactors and vitamins",
    n %in% c(900,902,904,906,908,909,981)                           ~ "Metabolism of terpenoids and polyketides",
    n %in% c(232,261,311,332,333,401,402,403,404,405,940,941,942,943,944,945,946,950,960,965,966) ~ "Biosynthesis of other secondary metabolites",
    n %in% c(362,363,364,625,626,627,633,642,643,791,930,980,998,999) ~ "Xenobiotics biodegradation and metabolism",
    n %in% c(3020,3022)                                             ~ "Transcription",
    n %in% c(970,3008,3010,3012,3013,3015,3016,3018)                ~ "Translation",
    n %in% c(3050,3060,3064,4141,4130,4120,4122)                    ~ "Folding, sorting and degradation",
    n %in% c(3030,3410,3420,3430,3440,3450,3460)                    ~ "Replication and repair",
    n %in% c(2010,2020,2060,3070)                                   ~ "Membrane transport",
    n %in% c(2024,2025,2026,5111,4510,4520)                         ~ "Cellular community - prokaryotes",
    n %in% c(2030,2040)                                             ~ "Cell motility",
    n %in% c(4112,4113,4114,4210,4215,4216,4217)                    ~ "Cell growth and death",
    n >= 4000 & n < 5000                                            ~ "Signal transduction",
    n >= 5000 & n < 6000                                            ~ "Human Diseases",
    TRUE ~ "Unclassified"
  )
}

kegg_level2_lookup <- function() {
  if (file.exists(KEGG_LEVEL2_CACHE)) {
    d <- tryCatch(
      read.delim(KEGG_LEVEL2_CACHE, stringsAsFactors = FALSE,
                 colClasses = c(id = "character", level2 = "character")),
      error = function(e) NULL)
    if (!is.null(d) && nrow(d)) return(setNames(d$level2, d$id))
  }
  d <- fetch_kegg_level2_hierarchy()
  if (!is.null(d)) {
    utils::write.table(d, KEGG_LEVEL2_CACHE, sep = "\t", row.names = FALSE, quote = FALSE)
    message(sprintf("Fetched KEGG level2 hierarchy from KEGG REST: %d pathway IDs cached to %s.",
                    nrow(d), KEGG_LEVEL2_CACHE))
    return(setNames(d$level2, d$id))
  }
  message("Could not reach KEGG REST (rest.kegg.jp) for the live level2 hierarchy - ",
          "falling back to the offline range-based classifier (classify_kegg_range).")
  character(0)
}

if (!file.exists(META_PATH)) {
  message("Metadata not found (", META_PATH, ") - skipping group-comparison figures.")
} else {
  meta_raw16 <- readr::read_tsv(META_PATH, show_col_types = FALSE)
  cand16     <- c("assembly", "sample", "genome", "isolate", "strain")
  asm16      <- names(meta_raw16)[match(cand16, tolower(names(meta_raw16)))]
  asm16      <- asm16[!is.na(asm16)][1]
  meta16     <- meta_raw16 %>% rename(assembly = all_of(asm16)) %>%
    filter(assembly %in% colnames(pa))
  
  l2_map <- kegg_level2_lookup()
  
  gene_kegg <- kegg_tbl %>% distinct(gene, term) %>%
    mutate(
      id5     = str_replace(term, "^(path:map|path:ko|path:|ko|map)", ""),
      pathway = unname(kegg_name_map(term)[id5]),
      pathway = ifelse(is.na(pathway) | pathway == id5, paste0("KEGG:", id5), pathway),
      level2  = ifelse(id5 %in% names(l2_map), unname(l2_map[id5]), classify_kegg_range(id5))
    ) %>%
    select(gene, term, pathway, level2)
}

group_freq <- function(genomes) {
  genomes <- intersect(genomes, colnames(pa))
  if (length(genomes) < 3) return(NULL)
  tibble(gene = rownames(pa),
         freq = rowSums(pa[, genomes, drop = FALSE]) / length(genomes))
}

group_geneset <- function(genomes, mode) {
  gf <- group_freq(genomes)
  if (is.null(gf)) return(character(0))
  if (mode == "core") gf %>% filter(freq >= SOFTCORE_FRAC) %>% pull(gene)
  else                gf %>% filter(freq > 0, freq < SOFTCORE_FRAC) %>% pull(gene)
}

pathway_counts <- function(genes) {
  gene_kegg %>% filter(gene %in% genes) %>% distinct(gene, term, pathway, level2) %>%
    count(term, pathway, level2, name = "n_genes")
}

GROUP_ENRICH_MIN_TOTAL <- 5

group_pathway_enrichment <- function(genomes_A, genomes_B, label_A, label_B,
                                     mode, min_total = GROUP_ENRICH_MIN_TOTAL) {
  genes_A <- group_geneset(genomes_A, mode)
  genes_B <- group_geneset(genomes_B, mode)
  totA <- length(genes_A); totB <- length(genes_B)
  if (totA == 0 || totB == 0) return(NULL)
  cnt_A <- pathway_counts(genes_A) %>% rename(nA = n_genes)
  cnt_B <- pathway_counts(genes_B) %>% rename(nB = n_genes)
  d <- full_join(cnt_A, cnt_B, by = c("term", "pathway", "level2")) %>%
    mutate(nA = ifelse(is.na(nA), 0, nA), nB = ifelse(is.na(nB), 0, nB),
           total = nA + nB) %>%
    filter(total >= min_total)
  if (!nrow(d)) return(NULL)
  ft <- purrr::map2(d$nB, d$nA, function(nb, na)
    fisher.test(matrix(c(nb, totB - nb, na, totA - na), nrow = 2)))
  d %>%
    mutate(OR = purrr::map_dbl(ft, ~ unname(.x$estimate)),
           p  = purrr::map_dbl(ft, ~ .x$p.value),
           q  = p.adjust(p, "BH"),
           enrichment = log2(((nB + 1) / (totB + 1)) / ((nA + 1) / (totA + 1))),
           direction  = ifelse(enrichment > 0,
                               paste0(label_B, "-enriched"), paste0(label_A, "-enriched")),
           sig   = q < 0.05,
           stars = case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ ""))
}

KEGG_LEGEND_WRAP_WIDTH <- 60

build_kegg_legend <- function(level2_id, level2_name, wrap_width = KEGG_LEGEND_WRAP_WIDTH,
                              gap = 0.5) {
  wrapped  <- str_wrap(level2_name, width = wrap_width)
  n_lines  <- str_count(wrapped, "\n") + 1
  height   <- n_lines + gap
  y_bottom <- rev(cumsum(rev(height)))
  y_center <- y_bottom - height / 2 + gap / 2
  total_h  <- sum(height) + 1.2
  labels   <- sprintf("%d  %s", level2_id, wrapped)
  ggplot() +
    annotate("text", x = 0, y = total_h, label = "Level 2 category",
             hjust = 0, fontface = "bold", colour = "black", size = 3.6) +
    annotate("text", x = 0, y = y_center, label = labels,
             hjust = 0, fontface = "bold", colour = "black", size = 3.2, lineheight = 0.95) +
    xlim(0, 10) + ylim(0, total_h + 0.6) + theme_void()
}

plot_group_divergence <- function(genomes_A, genomes_B, label_A, label_B,
                                  mode, title, enrich = NULL, n_A = NA, n_B = NA) {
  genes_A <- group_geneset(genomes_A, mode)
  genes_B <- group_geneset(genomes_B, mode)
  cnt_A <- pathway_counts(genes_A) %>% rename(nA = n_genes)
  cnt_B <- pathway_counts(genes_B) %>% rename(nB = n_genes)
  d <- full_join(cnt_A, cnt_B, by = c("term", "pathway", "level2")) %>%
    mutate(nA = ifelse(is.na(nA), 0, nA), nB = ifelse(is.na(nB), 0, nB),
           total = nA + nB) %>%
    filter(total >= GROUP_MIN_GENES) %>%
    arrange(desc(total)) %>% slice_head(n = GROUP_TOP_PATHWAYS)
  if (!nrow(d)) return(NULL)
  
  lvl2_order <- d %>% distinct(level2) %>%
    arrange(level2 == "Unclassified", level2) %>% pull(level2)
  lvl2_id <- setNames(seq_along(lvl2_order), lvl2_order)
  d <- d %>% mutate(level2_id = lvl2_id[level2]) %>% arrange(level2_id, pathway)
  d$pathway <- factor(d$pathway, levels = unique(d$pathway))
  d$pos <- as.integer(d$pathway)
  
  d_long <- bind_rows(
    d %>% transmute(pathway, pos, group = label_B, n = nB),
    d %>% transmute(pathway, pos, group = label_A, n = -nA))
  d_long$group <- factor(d_long$group, levels = c(label_B, label_A))
  
  bounds <- d %>% group_by(level2_id, level2) %>%
    summarise(lo = min(pos), hi = max(pos), .groups = "drop")
  y_top  <- max(abs(d_long$n)) * 1.18
  y_lims <- c(-max(abs(d_long$n)) * 1.08, y_top * 1.28)
  axis_lu <- d %>% distinct(pos, pathway) %>% arrange(pos)
  
  star_df <- NULL
  if (!is.null(enrich) && nrow(enrich)) {
    star_df <- d %>%
      inner_join(enrich %>% select(term, stars, sig, enrichment), by = "term") %>%
      filter(sig, nzchar(stars)) %>%
      mutate(star_y = ifelse(enrichment >= 0, nB, -nA) + sign(enrichment) * y_top * 0.035)
  }
  n_sig <- if (is.null(star_df)) 0 else nrow(star_df)
  
  p_legend <- build_kegg_legend(bounds$level2_id, bounds$level2)
  
  label_x <- min(axis_lu$pos) - 0.5
  
  p_main <- ggplot(d_long, aes(pos, n, fill = group)) +
    geom_col(width = 0.72, position = "identity") +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.6) +
    { if (nrow(bounds) > 1) geom_vline(xintercept = bounds$lo[-1] - 0.5,
                                       linetype = "dashed", colour = "grey40", linewidth = 0.35) } +
    geom_text(data = bounds, aes(x = (lo + hi) / 2, y = y_top, label = level2_id),
              inherit.aes = FALSE, fontface = "bold", size = 3.6) +
    { if (n_sig > 0) geom_text(data = star_df, aes(x = pos, y = star_y, label = stars),
                               inherit.aes = FALSE, fontface = "bold", size = 3.4) } +
    annotate("text", x = label_x, y =  y_top * 0.45, label = label_B, hjust = 1, fontface = "bold") +
    annotate("text", x = label_x, y = -y_top * 0.45, label = label_A, hjust = 1, fontface = "bold") +
    scale_fill_manual(values = setNames(c("#3C5488", "#E64B35"), c(label_B, label_A)), name = NULL) +
    scale_x_continuous(breaks = axis_lu$pos, labels = axis_lu$pathway,
                       expand = expansion(add = c(3.6, 0.6))) +
    scale_y_continuous(labels = function(x) abs(x), limits = y_lims,
                       expand = expansion(mult = c(0, 0))) +
    labs(title = title,
         x = "KEGG pathway (level 3)",
         y = sprintf("Number of %s genes", mode)) +
    base_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, margin = margin(t = 1)),
          axis.ticks.length.x = unit(2, "pt"),
          plot.margin = margin(t = 5, r = 5, b = 130, l = 70),
          legend.position = "none")
  
  p_main + p_legend + patchwork::plot_layout(widths = c(4.2, 1.6))
}

run_group_comparison <- function(group_col, level_A, level_B,
                                 label_A = level_A, label_B = level_B, tag) {
  if (!group_col %in% names(meta16)) {
    message(sprintf("Column '%s' not found - skipping %s comparison.", group_col, tag)); return(invisible(NULL))
  }
  genomes_A <- meta16$assembly[meta16[[group_col]] == level_A]
  genomes_B <- meta16$assembly[meta16[[group_col]] == level_B]
  nA <- length(genomes_A); nB <- length(genomes_B)
  message(sprintf("%s: %s n=%d vs %s n=%d", tag, label_A, nA, label_B, nB))
  for (mode in c("core", "accessory")) {
    enrich <- group_pathway_enrichment(genomes_A, genomes_B, label_A, label_B, mode)
    p <- plot_group_divergence(genomes_A, genomes_B, label_A, label_B, mode,
                               title = sprintf("%s KEGG pathways: %s vs %s",
                                               tools::toTitleCase(mode), label_B, label_A),
                               enrich = enrich, n_A = nA, n_B = nB)
    if (!is.null(p)) save_fig(p, sprintf("group_%s_%s", tag, mode), 15, 9)
    else message(sprintf("No pathways passed GROUP_MIN_GENES for %s (%s) - figure skipped.", tag, mode))
  }
}

if (exists("meta16")) {
  run_group_comparison("cg_category", "Hypervirulent clonal groups", "MDR clonal groups",
                       label_A = "Hypervirulent CGs", label_B = "MDR CGs",
                       tag = "hv_vs_mdr_cg")
} else {
  message("meta16 not available - skipping Section 16 driver calls.")
}

# ============================================================================
# 17. LINEAGE-COMPARISON KEGG PATHWAY ENRICHMENT (Fisher's exact, BH q-value)
# ============================================================================
GROUP_ENRICH_TOP_PATHWAYS <- 20

plot_group_pathway_enrichment <- function(d, label_A, label_B, title) {
  d <- d %>% mutate(pathway = fct_reorder(pathway, enrichment))
  cols <- setNames(c("#3C5488", "#E64B35"),
                   c(paste0(label_A, "-enriched"), paste0(label_B, "-enriched")))
  x_pad <- 0.06 * diff(range(d$enrichment, 0))
  ggplot(d, aes(enrichment, pathway, colour = direction)) +
    geom_segment(aes(x = 0, xend = enrichment, yend = pathway), linewidth = 0.9) +
    geom_point(aes(size = total, shape = sig)) +
    geom_text(aes(x = enrichment + ifelse(enrichment >= 0, x_pad, -x_pad), label = stars),
              colour = "black", fontface = "bold", size = 3.6,
              hjust = ifelse(d$enrichment >= 0, 0, 1), show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    facet_grid(level2 ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = cols, name = NULL) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "q < 0.05",
                       labels = c(`TRUE` = "yes", `FALSE` = "no")) +
    scale_size_continuous(name = "Total genes", range = c(3, 9)) +
    scale_x_continuous(expand = expansion(mult = c(0.12, 0.12))) +
    labs(
      #title = title, 
         y = NULL,
         x = expression(Log[2]~"enrichment (proportion in group B / group A)")) +
    base_theme +
    theme(strip.background = element_rect(fill = "grey85", colour = NA),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 7),
          panel.spacing = unit(4, "pt"), legend.position = "right")
}

run_group_enrichment <- function(group_col, level_A, level_B,
                                 label_A = level_A, label_B = level_B, tag) {
  if (!group_col %in% names(meta16)) {
    message(sprintf("Column '%s' not found - skipping %s enrichment.", group_col, tag))
    return(invisible(NULL))
  }
  genomes_A <- meta16$assembly[meta16[[group_col]] == level_A]
  genomes_B <- meta16$assembly[meta16[[group_col]] == level_B]
  for (mode in c("core", "accessory")) {
    d <- group_pathway_enrichment(genomes_A, genomes_B, label_A, label_B, mode)
    if (is.null(d)) {
      message(sprintf("No pathways passed GROUP_ENRICH_MIN_TOTAL for %s (%s) - skipped.", tag, mode))
      next
    }
    write.csv(d %>% select(level2, pathway, nA, nB, total, OR, p, q, enrichment, direction, sig),
              file.path(OUT_DIR, sprintf("group_enrichment_%s_%s.csv", tag, mode)),
              row.names = FALSE)
    
    d_plot <- d %>% arrange(q, desc(total)) %>% slice_head(n = GROUP_ENRICH_TOP_PATHWAYS)
    if (nrow(d_plot) < nrow(d))
      message(sprintf("%s (%s): %d pathways tested - plotting top %d by q-value (full list in CSV).",
                      tag, mode, nrow(d), nrow(d_plot)))
    p_fig <- plot_group_pathway_enrichment(
      d_plot, label_A, label_B,
      title = sprintf("%s KEGG pathway enrichment: %s vs %s (top %d, Fisher, BH q)",
                      tools::toTitleCase(mode), label_B, label_A, nrow(d_plot)))
    fig_h <- min(40, max(8, 0.9 * dplyr::n_distinct(d_plot$level2) + 0.15 * nrow(d_plot)))
    save_fig(p_fig, sprintf("group_enrichment_%s_%s_top%d", tag, mode, GROUP_ENRICH_TOP_PATHWAYS), 9, fig_h)
    
    d_sig <- d %>% filter(sig)
    if (nrow(d_sig)) {
      p_sig <- plot_group_pathway_enrichment(
        d_sig, label_A, label_B,
        title = sprintf("%s KEGG pathway enrichment: %s vs %s (significant only, q<0.05)",
                        tools::toTitleCase(mode), label_B, label_A))
      fig_h_sig <- min(40, max(6, 0.9 * dplyr::n_distinct(d_sig$level2) + 0.15 * nrow(d_sig)))
      save_fig(p_sig, sprintf("group_enrichment_%s_%s_sigonly", tag, mode), 9, fig_h_sig)
    } else {
      message(sprintf("%s (%s): no pathways significant at q<0.05 - sig-only figure skipped.", tag, mode))
    }
  }
}

if (exists("meta16")) {
  run_group_enrichment("cg_category", "Hypervirulent clonal groups", "MDR clonal groups",
                       label_A = "Hypervirulent CGs", label_B = "MDR CGs",
                       tag = "hv_vs_mdr_cg")
} else {
  message("meta16 not available - skipping Section 17.")
}

## ---- STATS table behind the divergence panel (HV vs MDR accessory) --------
# The divergence bars are already tested (Fisher per pathway + BH, stars on the
# bars). This writes the tidy OR/LOR/q table for the exact panel-F comparison.
if (exists("meta16") && exists("group_pathway_enrichment")) {
  .g_HV  <- meta16$assembly[meta16$cg_category == "Hypervirulent clonal groups"]
  .g_MDR <- meta16$assembly[meta16$cg_category == "MDR clonal groups"]
  .div <- group_pathway_enrichment(.g_HV, .g_MDR, "Hypervirulent CGs", "MDR CGs", "accessory")
  if (!is.null(.div)) {
    .div %>%
      transmute(level2, pathway, term, n_HV = nA, n_MDR = nB, total,
                OR, LOR = enrichment, p, padj_BH = q, direction, sig) %>%
      arrange(padj_BH, desc(total)) %>%
      write.csv(file.path(OUT_DIR, "STATS_divergence_HV_vs_MDR_accessory.csv"), row.names = FALSE)
    message("Divergence bar (HV vs MDR accessory) stats table written.")
  }
}

# ============================================================================
# 18. DISEASE DIVERGENCE FIGURES (lineage-adjusted, association axis)
# ============================================================================
SEPSIS_LEVEL_LABEL    <- "Sepsis"
NEONATAL_LEVEL_LABEL  <- "neonatal_sepsis"

DISEASE_TOP_PATHWAYS <- 20
DISEASE_MIN_GENES    <- 3
DISEASE_ENRICH_MIN   <- 5

gene_partition <- fam %>%
  transmute(gene, partition = ifelse(category %in% CORE_LIKE, "Core", "Accessory"))

disease_pathway_enrichment <- function(assoc_genes, N_bg = nrow(fam),
                                       min_total = DISEASE_ENRICH_MIN) {
  if (length(assoc_genes) < 3) return(NULL)
  path_tot <- gene_kegg %>% distinct(gene, term, pathway, level2) %>%
    count(term, pathway, level2, name = "K")
  hit <- gene_kegg %>% filter(gene %in% assoc_genes) %>%
    distinct(gene, term, pathway, level2) %>% count(term, pathway, level2, name = "k")
  d <- inner_join(hit, path_tot, by = c("term", "pathway", "level2")) %>%
    filter(K >= min_total)
  if (!nrow(d)) return(NULL)
  d %>% mutate(n_assoc = length(assoc_genes),
               p = phyper(k - 1, K, N_bg - K, n_assoc, lower.tail = FALSE),
               q = p.adjust(p, "BH"),
               sig = q < 0.05,
               stars = case_when(q < 0.001 ~ "***", q < 0.01 ~ "**",
                                 q < 0.05 ~ "*", TRUE ~ ""))
}

plot_disease_divergence <- function(assoc_tbl, label_grp, label_other, title,
                                    label_expand = 3.6, left_margin = 70,
                                    legend_gap = 0.4, bottom_margin = 80) {
  up   <- assoc_tbl %>% filter(q < GENE_ASSOC_Q, OR > 1) %>% pull(gene)
  down <- assoc_tbl %>% filter(q < GENE_ASSOC_Q, OR < 1) %>% pull(gene)
  if (length(up) + length(down) == 0) {
    message(sprintf("%s: no CMH-significant genes - divergence figure skipped.", title))
    return(NULL)
  }
  
  gk <- gene_kegg %>% distinct(gene, term, pathway, level2) %>%
    inner_join(gene_partition, by = "gene")
  cnt <- bind_rows(
    gk %>% filter(gene %in% up)   %>% mutate(side = label_grp),
    gk %>% filter(gene %in% down) %>% mutate(side = label_other)) %>%
    count(term, pathway, level2, side, partition, name = "n")
  if (!nrow(cnt)) return(NULL)
  
  tot <- cnt %>% group_by(term, pathway, level2) %>%
    summarise(total = sum(n), .groups = "drop") %>%
    filter(total >= DISEASE_MIN_GENES) %>%
    arrange(desc(total)) %>% slice_head(n = DISEASE_TOP_PATHWAYS)
  cnt <- semi_join(cnt, tot, by = c("term", "pathway", "level2"))
  if (!nrow(cnt)) return(NULL)
  
  lvl2_order <- tot %>% distinct(level2) %>%
    arrange(level2 == "Unclassified", level2) %>% pull(level2)
  lvl2_id <- setNames(seq_along(lvl2_order), lvl2_order)
  tot <- tot %>% mutate(level2_id = lvl2_id[level2]) %>% arrange(level2_id, pathway)
  path_levels <- unique(tot$pathway)
  cnt <- cnt %>% mutate(pathway = factor(pathway, levels = path_levels),
                        pos = as.integer(pathway),
                        level2_id = lvl2_id[level2],
                        signed = ifelse(side == label_grp, n, -n),
                        fill_key = paste(side, partition))
  bounds <- tot %>% mutate(pos = as.integer(factor(pathway, levels = path_levels))) %>%
    group_by(level2_id, level2) %>%
    summarise(lo = min(pos), hi = max(pos), .groups = "drop")
  
  y_rng <- cnt %>% group_by(pos, sign = signed > 0) %>%
    summarise(s = sum(signed), .groups = "drop")
  y_top  <- max(abs(y_rng$s)) * 1.18
  y_lims <- c(-max(abs(y_rng$s)) * 1.08, y_top * 1.28)
  axis_lu <- tot %>% mutate(pos = as.integer(factor(pathway, levels = path_levels))) %>%
    distinct(pos, pathway) %>% arrange(pos)
  
  enr <- disease_pathway_enrichment(up)
  star_df <- NULL
  if (!is.null(enr) && any(enr$sig)) {
    up_tot <- cnt %>% filter(side == label_grp) %>%
      group_by(term, pos) %>% summarise(y = sum(signed), .groups = "drop")
    star_df <- enr %>% filter(sig, nzchar(stars)) %>%
      inner_join(up_tot, by = "term") %>%
      mutate(star_y = y + y_top * 0.035)
  }
  n_sig <- if (is.null(star_df)) 0 else nrow(star_df)
  
  fill_cols <- setNames(
    c("#3C5488", "#8DA0C2", "#E64B35", "#F2A392"),
    c(paste(label_grp, "Core"), paste(label_grp, "Accessory"),
      paste(label_other, "Core"), paste(label_other, "Accessory")))
  
  p_legend <- build_kegg_legend(bounds$level2_id, bounds$level2, gap = legend_gap)
  
  label_x <- min(axis_lu$pos) - 0.5
  
  p_main <- ggplot(cnt, aes(pos, signed, fill = fill_key)) +
    geom_col(width = 0.72, position = "stack") +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.6) +
    { if (nrow(bounds) > 1) geom_vline(xintercept = bounds$lo[-1] - 0.5,
                                       linetype = "dashed", colour = "grey40", linewidth = 0.35) } +
    geom_text(data = bounds, aes(x = (lo + hi) / 2, y = y_top, label = level2_id),
              inherit.aes = FALSE, fontface = "bold", size = 3.6) +
    { if (n_sig > 0) geom_text(data = star_df, aes(x = pos, y = star_y, label = stars),
                               inherit.aes = FALSE, fontface = "bold", size = 3.4) } +
    { if (n_sig == 0) annotate("text", x = 0.6, y = y_top * 0.92,
                               label = "No pathway significant (q<0.05, hypergeometric, BH-adjusted)",
                               hjust = 0, fontface = "italic", size = 3, colour = "grey30") } +
    annotate("text", x = label_x, y =  y_top * 0.45, label = label_grp,   hjust = 1, fontface = "bold") +
    annotate("text", x = label_x, y = -y_top * 0.45, label = label_other, hjust = 1, fontface = "bold") +
    scale_fill_manual(values = fill_cols, name = NULL) +
    scale_x_continuous(breaks = axis_lu$pos, labels = axis_lu$pathway,
                       expand = expansion(add = c(label_expand, 0.6))) +
    scale_y_continuous(labels = function(x) abs(x), limits = y_lims,
                       expand = expansion(mult = c(0, 0))) +
    coord_cartesian(clip = "off") +
    labs(
      #title = title,
         x = "KEGG pathway (level 3)",
         y = "Number of associated genes") +
    base_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, margin = margin(t = 1)),
          axis.ticks.length.x = unit(2, "pt"),
          plot.margin = margin(t = 5, r = 5, b = bottom_margin, l = left_margin),
          legend.position = "right")
  
  p_main + p_legend + patchwork::plot_layout(widths = c(4.2, 1.6))
}

run_disease_divergence <- function(gc, level_grp, label_grp, label_other, tag,
                                   label_expand = 3.6, left_margin = 70,
                                   legend_gap = 0.5, bottom_margin = 100,
                                   fig_h = 6) {
  assoc <- cmh_assoc_results[[gc]]
  if (is.null(assoc)) {
    message(sprintf("No CMH results for '%s' - skipping disease divergence.", gc)); return(invisible(NULL))
  }
  a <- assoc %>% filter(level == level_grp)
  if (!nrow(a)) {
    message(sprintf("Level '%s' not found in CMH results for '%s' - skipping.", level_grp, gc)); return(invisible(NULL))
  }
  p <- plot_disease_divergence(a, label_grp, label_other,
                               title = sprintf("Disease-associated KEGG pathways: %s", label_grp),
                               label_expand = label_expand, left_margin = left_margin,
                               legend_gap = legend_gap, bottom_margin = bottom_margin)
  if (!is.null(p)) save_fig(p, sprintf("disease_divergence_%s", tag), 15, fig_h)
}

if (exists("cmh_assoc_results") && length(cmh_assoc_results) && exists("gene_kegg")) {
  run_disease_divergence("Sepsis_grouped", SEPSIS_LEVEL_LABEL,
                         "Sepsis-associated", "Non-sepsis-associated", tag = "sepsis",
                         label_expand = 7.5, left_margin = 120,
                         bottom_margin = 90, fig_h = 7)
  run_disease_divergence("Neonatal_sepsis_grouped", NEONATAL_LEVEL_LABEL,
                         "Neonatal-sepsis-associated", "Non-neonatal-associated", tag = "neonatal_sepsis",
                         legend_gap = 0.25, bottom_margin = 80, fig_h = 6.5)
} else {
  message("cmh_assoc_results / gene_kegg not available - skipping Section 18.")
}

# ============================================================================
# POST-HOC: extract genes driving significant pathways in HV vs MDR accessory
# ============================================================================
hv_mdr_acc <- read.csv(file.path(OUT_DIR, "group_enrichment_hv_vs_mdr_cg_accessory.csv"),
                       stringsAsFactors = FALSE)

hv_mdr_acc %>%
  filter(sig) %>%
  select(level2, pathway, nA, nB, OR, q, enrichment, direction) %>%
  arrange(q)

genomes_HV  <- meta16$assembly[meta16$cg_category == "Hypervirulent clonal groups"]
genomes_MDR <- meta16$assembly[meta16$cg_category == "MDR clonal groups"]

genes_HV_acc  <- group_geneset(genomes_HV,  "accessory")
genes_MDR_acc <- group_geneset(genomes_MDR, "accessory")

tcs_genes_HV <- gene_kegg %>%
  filter(gene %in% genes_HV_acc, grepl("Two-component system", pathway, ignore.case = TRUE)) %>%
  distinct(gene, pathway) %>%
  left_join(fam %>% select(gene, freq, category), by = "gene") %>%
  mutate(freq_pct_HV  = round(rowSums(pa[gene, genomes_HV,  drop = FALSE]) / length(genomes_HV)  * 100, 1),
         freq_pct_MDR = round(rowSums(pa[gene, genomes_MDR, drop = FALSE]) / length(genomes_MDR) * 100, 1)) %>%
  arrange(desc(freq_pct_HV))
print(tcs_genes_HV, n = 30)

mm_genes_HV <- gene_kegg %>%
  filter(gene %in% genes_HV_acc, grepl("Microbial metabolism", pathway, ignore.case = TRUE)) %>%
  distinct(gene, pathway) %>%
  left_join(fam %>% select(gene, freq, category), by = "gene") %>%
  mutate(freq_pct_HV  = round(rowSums(pa[gene, genomes_HV,  drop = FALSE]) / length(genomes_HV)  * 100, 1),
         freq_pct_MDR = round(rowSums(pa[gene, genomes_MDR, drop = FALSE]) / length(genomes_MDR) * 100, 1)) %>%
  arrange(desc(freq_pct_HV))
print(mm_genes_HV, n = 30)


pertusis_genes_HV <- gene_kegg %>%
  filter(gene %in% genes_HV_acc, grepl("Pertussis", pathway, ignore.case = TRUE)) %>%
  distinct(gene, pathway) %>%
  left_join(fam %>% select(gene, freq, category), by = "gene") %>%
  mutate(freq_pct_HV  = round(rowSums(pa[gene, genomes_HV,  drop = FALSE]) / length(genomes_HV)  * 100, 1),
         freq_pct_MDR = round(rowSums(pa[gene, genomes_MDR, drop = FALSE]) / length(genomes_MDR) * 100, 1)) %>%
  arrange(desc(freq_pct_HV))
print(pertusis_genes_HV, n = 30)

write.csv(tcs_genes_HV, file.path(OUT_DIR, "genes_TwoComponentSystem_HV_accessory.csv"), row.names = FALSE)
write.csv(mm_genes_HV,  file.path(OUT_DIR, "genes_MicrobialMetabolism_HV_accessory.csv"), row.names = FALSE)
write.csv(pertusis_genes_HV, file.path(OUT_DIR, "genes_Pertussis_HV_accessory.csv"), row.names = FALSE)
# ============================================================================
# POST-HOC: extract genes driving significant pathways in sepsis (CMH-adjusted)
# ============================================================================
sepsis_cmh <- read.csv(file.path(OUT_DIR, "trait_Sepsis_grouped_gene_association_CMH.csv"),
                       stringsAsFactors = FALSE)

sepsis_assoc_genes <- sepsis_cmh %>%
  filter(level == SEPSIS_LEVEL_LABEL, q < 0.05, OR > 1) %>%
  pull(gene)

message(sprintf("%d genes significantly associated with Sepsis after CMH + BH correction",
                length(sepsis_assoc_genes)))

sepsis_pathway_genes <- gene_kegg %>%
  filter(gene %in% sepsis_assoc_genes) %>%
  distinct(gene, pathway, level2) %>%
  left_join(sepsis_cmh %>% filter(level == SEPSIS_LEVEL_LABEL) %>%
              select(gene, OR, q), by = "gene") %>%
  left_join(fam %>% select(gene, category), by = "gene") %>%
  arrange(pathway, q)

sepsis_pathway_genes %>%
  count(level2, pathway, sort = TRUE) %>%
  print(n = 30)

betalactam_genes <- sepsis_pathway_genes %>%
  filter(grepl("beta.Lactam|Lactam|lactam|beta-lactam|penicillin|cephalosporin",
               pathway, ignore.case = TRUE)) %>%
  arrange(q)
print(betalactam_genes, n = 50)
write.csv(betalactam_genes, file.path(OUT_DIR, "genes_betaLactam_sepsis_associated.csv"), row.names = FALSE)

betalactam_annotated <- betalactam_genes %>%
  left_join(emap %>% select(gene, Preferred_name, Description, COG_category),
            by = "gene") %>%
  arrange(q)
print(betalactam_annotated %>%
        select(gene, Preferred_name, Description, COG_category, pathway, OR, q, category),
      n = 50)
write.csv(betalactam_annotated,
          file.path(OUT_DIR, "genes_betaLactam_sepsis_annotated.csv"), row.names = FALSE)

# ============================================================================
# POST-HOC: annotate the HV two-component system genes with eggNOG descriptions
# ============================================================================
tcs_annotated <- tcs_genes_HV %>%
  left_join(emap %>% select(gene, Preferred_name, Description, COG_category),
            by = "gene") %>%
  arrange(desc(freq_pct_HV))
print(tcs_annotated %>%
        select(gene, Preferred_name, Description, COG_category,
               freq_pct_HV, freq_pct_MDR, category),
      n = 50)
write.csv(tcs_annotated,
          file.path(OUT_DIR, "genes_TwoComponentSystem_HV_annotated.csv"), row.names = FALSE)

# ============================================================================
# COMPOSITE FIGURE: overview (a-c) + functional enrichment (d-f)
#   a = Panel A  (pan/core rarefaction)   b = Panel B  (spectrum + pie)
#   c = Panel E  (annotation coverage)    d = COG enrichment (TESTED)
#   e = CAZy family enrichment (TESTED)   f = Accessory KEGG divergence
# ============================================================================
message("\n=== Composite figure: overview + functional enrichment (a-f) ===")

library(png)
library(grid)
library(patchwork)

lock_panel <- function(plot, name, w, h) {
  save_fig(plot, name, w = w, h = h)
  img <- readPNG(file.path(OUT_DIR, paste0(name, ".png")))
  wrap_elements(full = rasterGrob(img, interpolate = TRUE))
}

FINAL_WIDTH <- 20

## row 1: a = pA, b = pB, c = pE
pA_tagged <- pA + labs(tag = "A")
pB_tagged <- pB + labs(tag = "B")
pE_tagged <- pE + labs(tag = "C")

one_row <- pA_tagged + pB_tagged + pE_tagged + plot_layout(widths = c(0.8, 1, 1)) &
  theme(plot.tag = element_text(face = "bold", size = 16))

row1_panel <- lock_panel(one_row, "row1_abc_standalone", w = FINAL_WIDTH, h = 5)

## row 2: d = TESTED COG enrichment, e = TESTED CAZy family enrichment
comp_d <- plot_enrichment(cog_enrich_tab, "COG enrichment: accessory vs core", "bonferroni") +
  labs(tag = "D")
comp_e <- plot_cazy_family_enrichment(cazy_fam_tab) + labs(tag = "E")

row2_de <- (comp_d | comp_e) &
  theme(plot.tag = element_text(face = "bold", size = 16))

row2_panel <- lock_panel(row2_de, "row2_de_standalone", w = FINAL_WIDTH, h = 8)

## row 3: f = KEGG pathway divergence (HV vs MDR accessory)
genomes_HV_f  <- meta16$assembly[meta16$cg_category == "Hypervirulent clonal groups"]
genomes_MDR_f <- meta16$assembly[meta16$cg_category == "MDR clonal groups"]

enrich_f <- group_pathway_enrichment(genomes_HV_f, genomes_MDR_f,
                                     "Hypervirulent CGs", "MDR CGs", "accessory")

comp_f <- plot_group_divergence(genomes_HV_f, genomes_MDR_f,
                                "Hypervirulent CGs", "MDR CGs", "accessory",
                                title = "Accessory KEGG pathways: MDR CGs vs Hypervirulent CGs",
                                enrich = enrich_f) +
  labs(tag = "F") +
  theme(axis.title.y = element_text(margin = margin(r = 4)),
        plot.tag = element_text(face = "bold", size = 16))

row3_panel <- lock_panel(comp_f, "row3_f_standalone", w = FINAL_WIDTH, h = 10)

## final assembly
fig_composite_abcdef <- (row1_panel / row2_panel / row3_panel) +
  plot_layout(heights = c(5, 8, 10))

save_fig(fig_composite_abcdef, "Fig_overview_functional_composite",
         w = FINAL_WIDTH, h = 5 + 8 + 10)

message("\nManuscript-panel statistics written as STATS_*.csv in: ", OUT_DIR)