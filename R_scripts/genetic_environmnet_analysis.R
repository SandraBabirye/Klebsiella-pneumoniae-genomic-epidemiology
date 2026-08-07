#!/usr/bin/env Rscript
# =====================================================================
# Genetic context of specified AMR genes across many samples (no Bakta)
#
# INPUTS (combined, one file each, already concatenated over all samples):
#   - AMRFinderPlus TSV   : anchors (target gene + coords) & nearby AMR genes
#   - ISEScan CSV         : flanking insertion sequences
#   - MOB-suite report TSV: replicon type + predicted mobility per contig
#
# OUTPUT (in out_dir):
#   - one gggenes figure per target gene (.pdf and .png)
#   - genetic_context_summary.csv  (one row per target-gene locus)
#
# The three tools MUST have been run on the SAME assemblies, so that
# sample IDs and contig accessions match across files.
# =====================================================================

## ---- 0. CONFIG (edit these) -----------------------------------------
amr_file <- "all_amrfinder_results.tsv"   # AMRFinderPlus combined TSV
ise_file <- "ise_all_filtered.csv"        # ISEScan combined CSV
mob_file <- "all_contig_report.txt"       # MOB-suite contig report

target_genes      <- c("OXA-181", "NDM-5", "CTX-M-15", "KPC-2", "mrc")  # genes of interest (bla- optional)
window            <- 10000                  # bp scanned each side of the gene
neighbor_types    <- c("AMR")               # AMRFinder Type(s) to show as neighbours
max_loci_per_gene <- 5                      # loci shown per gene figure
orient_by_target  <- TRUE                   # flip loci so the target always points right
require_plasmid   <- FALSE                  # TRUE = also drop molecule_type != "plasmid"
out_dir           <- "genetic_context_out"

## ---- 1. Packages ----------------------------------------------------
pkgs <- c("readr","dplyr","tidyr","stringr","purrr","ggplot2","janitor","gggenes","ggrepel")
#need <- pkgs[!pkgs %in% rownames(installed.packages())]
#if (length(need)) install.packages(need, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))
dir.create(out_dir, showWarnings = FALSE)

## ---- 2. Helpers -----------------------------------------------------
first_token <- function(x) sub("\\s.*$", "", x)   # MOB contig_id -> accession only
norm_gene   <- function(x) sub("^bla", "", tolower(trimws(x)))  # OXA-181 == blaOXA-181

## ---- 3. Read + normalise --------------------------------------------
amr <- read_tsv(amr_file, show_col_types = FALSE, guess_max = 1e5) %>%
  clean_names() %>%
  filter(name != "Name") %>%                       # drop stray repeated headers
  mutate(sample = name,
         contig = contig_id,
         start  = suppressWarnings(as.numeric(start)),
         stop   = suppressWarnings(as.numeric(stop)),
         gstart = pmin(start, stop),
         gend   = pmax(start, stop),
         symbol = element_symbol) %>%
  filter(!is.na(gstart))

ise <- read_csv(ise_file, show_col_types = FALSE, guess_max = 1e5) %>%
  clean_names() %>%
  filter(seqid != "seqid") %>%
  mutate(sample   = assembly,
         contig   = seqid,
         is_begin = suppressWarnings(as.numeric(is_begin)),
         is_end   = suppressWarnings(as.numeric(is_end)),
         gstart   = pmin(is_begin, is_end),
         gend     = pmax(is_begin, is_end)) %>%
  filter(!is.na(gstart))

mob <- read_tsv(mob_file, show_col_types = FALSE, guess_max = 1e5) %>%
  clean_names() %>%
  filter(sample != "sample") %>%
  mutate(contig   = first_token(contig_id),          # strip the defline text
         rep_type = ifelse(is.na(rep_type_s) | rep_type_s == "-", "no rep", rep_type_s),
         mobility = ifelse(is.na(predicted_mobility) | predicted_mobility == "-",
                           "?", predicted_mobility)) %>%
  select(sample, contig, molecule_type, rep_type, mobility)

## ---- 4. Anchor on the target genes ----------------------------------
tg_norm <- norm_gene(target_genes)
anchors <- amr %>%
  mutate(gnorm = norm_gene(symbol)) %>%
  filter(gnorm %in% tg_norm) %>%
  mutate(locus_id = paste(sample, contig, symbol, gstart, sep = "|"),
         mid      = (gstart + gend) / 2,
         win_lo   = gstart - window,
         win_hi   = gend   + window) %>%
  select(locus_id, sample, contig, a_symbol = symbol,
         a_start = gstart, a_end = gend, a_strand = strand,
         mid, win_lo, win_hi)

if (nrow(anchors) == 0)
  stop("None of the target genes were found in the AMRFinder table.")

# report which requested genes matched at all (before the replicon filter)
missing <- target_genes[!tg_norm %in% norm_gene(anchors$a_symbol)]
if (length(missing))
  message("Requested but not found (check spelling): ", paste(missing, collapse = ", "))

# attach MOB-suite replicon / mobility, then KEEP ONLY replicon-bearing loci
# ('no rep' contigs can't be assigned to a plasmid type, so we drop them)
anchors <- anchors %>%
  left_join(mob, by = c("sample", "contig")) %>%
  mutate(molecule_type = coalesce(molecule_type, "unknown"),
         rep_type      = coalesce(rep_type, "no rep"),
         mobility      = coalesce(mobility, "?")) %>%
  filter(rep_type != "no rep")

# optional: also drop contigs MOB-recon didn't bin as a plasmid.
# NB a typed replicon called 'chromosome' is usually a mis-binned plasmid
# contig on short-read drafts, so this is off by default.
if (require_plasmid)
  anchors <- anchors %>% filter(molecule_type == "plasmid")

if (nrow(anchors) == 0)
  stop("No target-gene loci had a typed replicon (all were 'no rep').")
message(sprintf("Kept %d replicon-bearing loci across %d samples.",
                nrow(anchors), n_distinct(anchors$sample)))

## ---- 5. Collect features inside each window -------------------------
# 5a. the target gene itself (always drawn)
target_feat <- anchors %>%
  transmute(locus_id, sample, contig, mid,
            f_start = a_start, f_end = a_end, f_strand = a_strand,
            label = a_symbol, category = "Target")

# 5b. other AMR genes nearby
amr_neigh <- amr %>%
  filter(type %in% neighbor_types) %>%
  inner_join(anchors, by = c("sample", "contig")) %>%
  filter(gend >= win_lo, gstart <= win_hi,
         !(gstart == a_start & gend == a_end & symbol == a_symbol)) %>%
  transmute(locus_id, sample, contig, mid,
            f_start = gstart, f_end = gend, f_strand = strand,
            label = symbol, category = "AMR gene")

# 5c. insertion sequences nearby (with side + gap to the target)
is_neigh <- ise %>%
  inner_join(anchors, by = c("sample", "contig")) %>%
  filter(gend >= win_lo, gstart <= win_hi) %>%
  mutate(side = case_when(gstart > a_end  ~ "downstream",
                          gend   < a_start ~ "upstream",
                          TRUE             ~ "overlapping"),
         gap  = case_when(gstart > a_end  ~ gstart - a_end,
                          gend   < a_start ~ a_start - gend,
                          TRUE             ~ 0)) %>%
  mutate(f_start = gstart, f_end = gend, f_strand = strand,
         label = family, category = "IS element")

# 5d. combine for plotting, recentred on the target gene midpoint
feat <- bind_rows(
  target_feat,
  amr_neigh,
  is_neigh %>% select(locus_id, sample, contig, mid,
                      f_start, f_end, f_strand, label, category)
) %>%
  mutate(xmin     = f_start - mid,
         xmax     = f_end   - mid,
         forward  = f_strand == "+",
         category = factor(category, levels = c("Target", "AMR gene", "IS element")))

# optionally flip whole loci so every target points right (publication style):
# where the target is on the '-' strand, mirror x and invert every arrow.
if (orient_by_target) {
  flip_ids <- anchors %>% filter(a_strand == "-") %>% pull(locus_id)
  feat <- feat %>%
    mutate(new_xmin = if_else(locus_id %in% flip_ids, -xmax, xmin),
           new_xmax = if_else(locus_id %in% flip_ids, -xmin, xmax),
           forward  = if_else(locus_id %in% flip_ids, !forward, forward),
           xmin = new_xmin, xmax = new_xmax) %>%
    select(-new_xmin, -new_xmax)
}

## ---- 6. Per-locus metadata (replicon / mobility for the strip) ------
loc_meta <- anchors %>%
  mutate(y_label = sprintf("%s\n%s | %s | %s | %s",
                           sample, contig, molecule_type, rep_type, mobility)) %>%
  select(locus_id, a_symbol, sample, contig,
         molecule_type, rep_type, mobility, y_label)

## ---- 7. One figure per target gene ----------------------------------
fill_cols <- c("Target" = "#D1495B", "AMR gene" = "#0F6E56", "IS element" = "#3A6EA5")

plot_gene <- function(gsym) {
  loci_g <- loc_meta %>% filter(a_symbol == gsym)
  if (nrow(loci_g) == 0) { message("No loci for ", gsym); return(invisible()) }
  if (nrow(loci_g) > max_loci_per_gene) {
    message(sprintf("%s: %d loci, plotting first %d (see CSV for all).",
                    gsym, nrow(loci_g), max_loci_per_gene))
    loci_g <- slice_head(loci_g, n = max_loci_per_gene)
  }
  fd      <- feat %>% filter(locus_id %in% loci_g$locus_id)
  lab_map <- setNames(loci_g$y_label, loci_g$locus_id)
  fd_is   <- fd %>% filter(category == "IS element")   # wide enough for in-arrow text
  fd_gene <- fd %>% filter(category != "IS element")   # short genes -> label above
  
  p <- ggplot(fd, aes(xmin = xmin, xmax = xmax, y = locus_id,
                      fill = category, forward = forward)) +
    geom_gene_arrow(arrowhead_height  = grid::unit(4, "mm"),
                    arrow_body_height = grid::unit(3, "mm")) +
    # IS names inside their (longer) arrows
    geom_gene_label(data = fd_is, aes(label = label),
                    align = "centre", min.size = 3) +
    # target + AMR gene names ABOVE the arrow (arrow width no longer matters)
    ggrepel::geom_text_repel(
      data = fd_gene,
      aes(x = (xmin + xmax) / 2, y = locus_id, label = label, colour = category),
      inherit.aes = FALSE, size = 2.5, nudge_y = 0.32, direction = "both",
      segment.size = 0.2, segment.colour = "grey55", min.segment.length = 0,
      box.padding = 0.25, max.overlaps = Inf, show.legend = FALSE) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60") +
    scale_fill_manual(values = fill_cols, drop = FALSE, name = NULL) +
    scale_colour_manual(values = fill_cols, guide = "none") +
    scale_y_discrete(labels = lab_map) +
    labs(title = paste0("Genetic context of ", gsym),
         subtitle = sprintf("%d loci  \u00b7  window \u00b1%s bp  \u00b7  centred on target%s",
                            nrow(loci_g), format(window, big.mark = ","),
                            if (orient_by_target) ", oriented 5'\u21923'" else ""),
         x = "distance from target gene centre (bp)", y = NULL) +
    theme_genes() +
    theme(legend.position = "top",
          axis.text.y  = element_text(size = 7, lineheight = 0.9),
          plot.title   = element_text(face = "bold"))
  
  h  <- max(3, 0.55 * nrow(loci_g) + 1.5)
  fn <- file.path(out_dir, paste0("genetic_context_",
                                  gsub("[^A-Za-z0-9._-]", "_", gsym), ".pdf"))
  ggsave(fn, p, width = 12, height = h, limitsize = FALSE)
  ggsave(sub("\\.pdf$", ".png", fn), p, width = 12, height = h,
         dpi = 150, limitsize = FALSE)
  message("wrote ", fn)
}

walk(sort(unique(anchors$a_symbol)), plot_gene)   # actual matched symbols

## ---- 8. Summary table (all loci, not capped) ------------------------
is_summary <- is_neigh %>%
  group_by(locus_id) %>%
  summarise(n_flank_IS    = n(),
            nearest_IS    = label[which.min(gap)],
            nearest_IS_bp = min(gap),
            IS_families   = paste(sort(unique(label)), collapse = ";"),
            composite_tn  = {
              same <- intersect(unique(label[side == "upstream"]),
                                unique(label[side == "downstream"]))
              if (length(same)) paste(same, collapse = ";") else NA_character_
            },
            .groups = "drop")

amr_summary <- amr_neigh %>%
  group_by(locus_id) %>%
  summarise(n_nearby_AMR = n(),
            nearby_AMR   = paste(sort(unique(label)), collapse = ";"),
            .groups = "drop")

summary_tbl <- loc_meta %>%
  left_join(is_summary,  by = "locus_id") %>%
  left_join(amr_summary, by = "locus_id") %>%
  mutate(across(c(n_flank_IS, n_nearby_AMR), ~ replace_na(., 0))) %>%
  select(sample, contig, gene = a_symbol,
         molecule_type, rep_type, mobility,
         n_flank_IS, nearest_IS, nearest_IS_bp, composite_tn, IS_families,
         n_nearby_AMR, nearby_AMR)

write_csv(summary_tbl, file.path(out_dir, "genetic_context_summary.csv"))
message(sprintf("wrote summary (%d loci): %s",
                nrow(summary_tbl),
                file.path(out_dir, "genetic_context_summary.csv")))