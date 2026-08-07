# =============================================================================
# GENETIC ENVIRONMENT MAPS — auto-selects the richest contig per target gene
#   Targets: blaOXA-181 and blaCTX-M-15 (extend TARGET_GENES to add more)
#
#   For each target gene the script:
#     1. finds every contig carrying it (AMRFinderPlus),
#     2. scores each contig = (# AMR genes) + (# IS elements) on that contig,
#     3. picks the highest-scoring contig (the richest environment),
#     4. CLUSTERS all AMR genes + IS elements on that contig by proximity
#        (features within GAP_BP of each other share a cluster), then draws
#        each cluster as its own locally-scaled sub-panel, side by side, with
#        panel width proportional to cluster span and a visible gap between
#        clusters that are far apart on the contig ("broken axis" style).
#        This keeps every feature visible and readable regardless of whether
#        the contig is a 90 kb plasmid or a 5 Mb chromosome, instead of either
#        stretching everything to one huge linear scale (crowded/sparse) or
#        cropping to a fixed window around the target gene (loses real
#        neighbours further away).
#     5. resistance genes (arrows, by strand, target outlined bold) on the
#        upper lane, IS elements (arrows, by family) on the lower lane.
#   The two genes' figures are stacked (patchwork) into one figure. Each
#   contig keeps its own bp axis (different contigs, different lengths).
#
#   Join key: AMRFinder `Contig id` == ISEScan `seqid` (GenBank accessions).
#   Prophage (PhiSpy) omitted: local contig_N names don't map to accessions.
#
#   Frontiers-ready: no baked-in panel titles (describe in legend), 300 dpi,
#   TIFF (LZW) + PNG. Labels de-collided with ggrepel.
# =============================================================================

library(dplyr)
library(readr)
library(stringr)
library(ggplot2)
library(tidyr)
library(purrr)
library(patchwork)
# ggrepel used for non-overlapping labels; install.packages("ggrepel") if missing
stopifnot(requireNamespace("ggrepel", quietly = TRUE))

# ── Paths — UPDATE THESE ──────────────────────────────────────────────────────
AMRFINDER_FILE <- "all_amrfinder_results.tsv"
ISESCAN_FILE   <- "ise_all_filtered.csv"
OUT_DIR        <- "Results/Genetic_environment"

# ── Targets: display name -> regex matched against AMRFinder Element symbol ──
#   (bla prefix optional; the regex is applied to the raw Element symbol)
TARGET_GENES <- tibble::tribble(
  ~display,       ~regex,
  "blaOXA-181",   "OXA-181",
  "blaCTX-M-15",  "CTX-M-15"
)

# ── Clustering controls ────────────────────────────────────────────────────
# GAP_BP: features (AMR genes or IS elements) more than this far apart on the
#   contig are placed in SEPARATE clusters (= separate sub-panels with a
#   visible break between them). Smaller GAP_BP -> more, tighter clusters.
#   Larger GAP_BP -> fewer, wider clusters (GAP_BP = Inf collapses everything
#   on the contig into one cluster, i.e. the original whole-contig behaviour).
GAP_BP <- 15000

# CLUSTER_PAD_BP: padding added on each side of a cluster's own feature span.
CLUSTER_PAD_BP <- 1500

# MIN_CLUSTER_BP: a cluster is never drawn narrower than this (keeps a single
#   isolated small gene from becoming a tiny illegible sliver).
MIN_CLUSTER_BP <- 4000

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── IS-family palette (auto-extended for any family not listed) ───────────────
IS_COLS <- c(
  "IS6"    = "#C0392B",  "ISKRA4" = "#E67E22",  "IS3"    = "#2471A3",
  "ISL3"   = "#8E44AD",  "IS1"    = "#16A085",  "IS5"    = "#D4AC0D",
  "IS21"   = "#7F8C8D",  "IS110"  = "#2ECC71",  "IS30"   = "#CB4335",
  "IS4"    = "#A569BD",  "IS66"   = "#5D6D7E",  "IS630"  = "#48C9B0",
  "IS1380" = "#F1948A",  "IS91"   = "#F5B041",  "ISNCY"  = "#85929E",
  "IS200/IS605" = "#EC7063", "ISKRA4|ISKRA4||WP_014028225" = "#E67E22",
  "new"    = "#BDC3C7"
)
GENE_STRAND_COL <- c("+" = "#1A5276", "-" = "#922B21")

# =============================================================================
# LOAD (once)
# =============================================================================
message("=== Genetic environment maps ===")

amr <- read_tsv(AMRFINDER_FILE, show_col_types = FALSE) %>%
  rename(assembly = Name, contig = `Contig id`, start = Start, stop = Stop,
         strand = Strand, gene = `Element symbol`, elem_type = Type,
         elem_subtype = Subtype) %>%
  filter(!is.na(contig), elem_subtype != "POINT")     # drop chromosomal point mutations

ise <- read_csv(ISESCAN_FILE, show_col_types = FALSE)

# ensure every IS family has a colour (assign greys to any unlisted family)
fams <- unique(ise$family)
missing_fams <- setdiff(fams, names(IS_COLS))
if (length(missing_fams) > 0) {
  extra <- setNames(grDevices::grey.colors(length(missing_fams), 0.4, 0.8), missing_fams)
  IS_COLS <- c(IS_COLS, extra)
  message("  Assigned grey to unlisted IS families: ", paste(missing_fams, collapse = ", "))
}

# =============================================================================
# CONTIG SELECTOR — richest contig per target gene
# =============================================================================
pick_richest_contig <- function(regex) {
  hits <- amr %>% filter(str_detect(gene, regex))
  if (nrow(hits) == 0) return(NULL)
  
  # candidate contigs (genome+contig) carrying the gene
  cand <- hits %>% distinct(assembly, contig)
  
  # score each candidate = #AMR genes on contig + #IS elements on contig
  amr_counts <- amr %>% semi_join(cand, by = c("assembly", "contig")) %>%
    count(assembly, contig, name = "n_amr")
  ise_counts <- ise %>% filter(seqid %in% cand$contig) %>%
    count(seqid, name = "n_is") %>% rename(contig = seqid)
  
  scored <- cand %>%
    left_join(amr_counts, by = c("assembly", "contig")) %>%
    left_join(ise_counts, by = "contig") %>%
    mutate(n_amr = replace_na(n_amr, 0L), n_is = replace_na(n_is, 0L),
           score = n_amr + n_is) %>%
    arrange(desc(score), desc(n_amr))
  
  best <- scored %>% slice_head(n = 1)
  message("  ", regex, " -> best contig ", best$contig, " (", best$assembly,
          "): ", best$n_amr, " AMR genes + ", best$n_is, " IS elements")
  list(contig = best$contig, genome = best$assembly, table = scored)
}

# =============================================================================
# CLUSTERING — group nearby features into locally-scaled sub-panels
# =============================================================================
# Merges AMR-gene and IS-element intervals from the same contig into clusters:
# any two features within GAP_BP of each other end up in the same cluster.
# Returns cluster bounds (with padded plotting window per cluster) plus the
# input AMR/IS tables with a `cluster` id (and that cluster's window `width`,
# used later for arrow-head sizing) attached to each row.
cluster_features <- function(df_amr, df_ise, gap_bp, pad_bp, min_width_bp) {
  ranges <- bind_rows(df_amr %>% transmute(xmin, xmax),
                      df_ise %>% transmute(xmin, xmax)) %>%
    arrange(xmin)
  
  # NOTE: this branch only runs when ranges is genuinely empty, which means
  # df_amr and df_ise are both 0-row too — so mutate(cluster = integer(0)) is
  # valid here. (Building this as a stand-alone `empty_out` variable ahead of
  # the check was the earlier bug: list() evaluates all of its arguments
  # immediately, so that mutate ran on every call — including when df_amr
  # had real rows — instead of only when actually needed.)
  if (nrow(ranges) == 0) {
    return(list(
      bounds = tibble(cluster = integer(0), win_min = numeric(0),
                      win_max = numeric(0), width = numeric(0)),
      amr = df_amr %>% mutate(cluster = integer(0), width = numeric(0)),
      ise = df_ise %>% mutate(cluster = integer(0), width = numeric(0))))
  }
  
  # sequential merge: start a new cluster whenever the gap to the previous
  # feature's running end exceeds gap_bp
  cid <- 1L
  cur_end <- ranges$xmax[1]
  cluster_id <- integer(nrow(ranges)); cluster_id[1] <- cid
  if (nrow(ranges) > 1) {
    for (i in 2:nrow(ranges)) {
      if (ranges$xmin[i] - cur_end > gap_bp) {
        cid <- cid + 1L
        cur_end <- ranges$xmax[i]
      } else {
        cur_end <- max(cur_end, ranges$xmax[i])
      }
      cluster_id[i] <- cid
    }
  }
  ranges$cluster <- cluster_id
  
  bounds <- ranges %>% group_by(cluster) %>%
    summarise(cmin = min(xmin), cmax = max(xmax), .groups = "drop") %>%
    arrange(cmin) %>%
    mutate(mid   = (cmin + cmax) / 2,
           half  = pmax(cmax - cmin, min_width_bp) / 2 + pad_bp,
           win_min = mid - half,
           win_max = mid + half,
           width   = win_max - win_min)
  
  # assign each original (unmerged) AMR/IS row to the cluster whose bounds
  # contain it, then attach that cluster's plotting width
  assign_cluster <- function(df) {
    if (nrow(df) == 0) return(df %>% mutate(cluster = integer(0), width = numeric(0)))
    df$cluster <- map_int(seq_len(nrow(df)), function(i) {
      hit <- which(bounds$cmin <= df$xmax[i] & bounds$cmax >= df$xmin[i])
      if (length(hit) == 0) hit <- which.min(abs(bounds$mid - (df$xmin[i] + df$xmax[i]) / 2))
      bounds$cluster[hit[1]]
    })
    df %>% left_join(bounds %>% select(cluster, width), by = "cluster")
  }
  
  list(bounds = bounds, amr = assign_cluster(df_amr), ise = assign_cluster(df_ise))
}

# =============================================================================
# ARROW GEOMETRY
# =============================================================================
H <- 0.34
make_arrow <- function(xmin, xmax, y, strand, span, h = H, head_frac = 0.35) {
  w <- xmax - xmin
  head <- min(head_frac * w, 0.02 * span)
  if (strand == "-") {
    data.frame(
      x = c(xmax, xmin + head, xmin + head, xmin, xmin + head, xmin + head, xmax),
      y = c(y + h, y + h,      y + h*1.7,   y,    y - h*1.7,   y - h,        y - h))
  } else {
    data.frame(
      x = c(xmin, xmax - head, xmax - head, xmax, xmax - head, xmax - head, xmin),
      y = c(y + h, y + h,      y + h*1.7,   y,    y - h*1.7,   y - h,        y - h))
  }
}

# =============================================================================
# PANEL BUILDER — returns list(plot = <ggplot>, n_clusters = <int>)
# =============================================================================
build_panel <- function(target_contig, target_genome, target_regex, target_display) {
  LANE_GENE <- 1.0; LANE_IS <- 0.0
  
  amr_contig <- amr %>%
    filter(contig == target_contig, assembly == target_genome) %>%
    transmute(label = str_remove(gene, "^bla"),
              xmin = pmin(start, stop), xmax = pmax(start, stop),
              strand = strand, is_target = str_detect(gene, target_regex))
  
  ise_contig <- ise %>%
    filter(seqid == target_contig) %>%
    transmute(label = family, xmin = pmin(isBegin, isEnd),
              xmax = pmax(isBegin, isEnd), strand = strand, family = family)
  
  cl <- cluster_features(amr_contig, ise_contig, GAP_BP, CLUSTER_PAD_BP, MIN_CLUSTER_BP)
  amr_contig <- cl$amr
  ise_contig <- cl$ise
  bounds     <- cl$bounds
  n_clusters <- nrow(bounds)
  
  gene_polys <- amr_contig %>% mutate(id = row_number()) %>% rowwise() %>%
    do({ r <- .; p <- make_arrow(r$xmin, r$xmax, LANE_GENE, r$strand, r$width)
    p$id <- r$id; p$is_target <- r$is_target; p$strand <- r$strand; p$cluster <- r$cluster; p }) %>%
    ungroup()
  is_polys <- ise_contig %>% mutate(id = row_number()) %>% rowwise() %>%
    do({ r <- .; p <- make_arrow(r$xmin, r$xmax, LANE_IS, r$strand, r$width, h = H*0.9)
    p$id <- r$id; p$family <- r$family; p$cluster <- r$cluster; p }) %>%
    ungroup()
  
  gene_lab <- amr_contig %>% mutate(x = (xmin + xmax)/2, y = LANE_GENE + H*2.2)
  is_lab   <- ise_contig %>% mutate(x = (xmin + xmax)/2, y = LANE_IS   - H*2.2)
  
  # invisible anchors: force each facet's x-range to the padded cluster
  # window (win_min/win_max) even where no feature sits exactly at the edge —
  # this is what gives each sub-panel its breathing room and, combined with
  # facet_grid(space = "free_x"), makes panel widths proportional to span.
  anchors <- bounds %>% select(cluster, win_min, win_max) %>%
    pivot_longer(c(win_min, win_max), values_to = "x") %>%
    mutate(y = (LANE_GENE + LANE_IS) / 2)
  
  ggplot() +
    geom_blank(data = anchors, aes(x = x, y = y)) +
    annotate("segment", x = -Inf, xend = Inf, y = LANE_GENE, yend = LANE_GENE,
             colour = "grey80", linewidth = 0.4) +
    annotate("segment", x = -Inf, xend = Inf, y = LANE_IS, yend = LANE_IS,
             colour = "grey80", linewidth = 0.4) +
    geom_polygon(data = is_polys, aes(x, y, group = id, fill = family),
                 colour = "grey20", linewidth = 0.25) +
    geom_polygon(data = gene_polys,
                 aes(x, y, group = id, fill = strand,
                     colour = is_target, linewidth = is_target)) +
    ggrepel::geom_text_repel(
      data = gene_lab, aes(x, y, label = label,
                           fontface = ifelse(is_target, "bold.italic", "italic")),
      size = 3, direction = "x", angle = 30, hjust = 0, vjust = 0,
      segment.size = 0.2, segment.colour = "grey60",
      box.padding = 0.25, max.overlaps = Inf, seed = 1) +
    ggrepel::geom_text_repel(
      data = is_lab, aes(x, y, label = label), size = 2.6, colour = "grey25",
      direction = "x", hjust = 1, vjust = 1, segment.size = 0.2,
      segment.colour = "grey70", box.padding = 0.2, max.overlaps = Inf, seed = 1) +
    scale_fill_manual(values = c(IS_COLS, GENE_STRAND_COL),
                      breaks = intersect(names(IS_COLS), ise_contig$family),
                      name = "IS family") +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = NA), guide = "none") +
    scale_linewidth_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.25), guide = "none") +
    scale_x_continuous(labels = scales::label_comma(),
                       expand = expansion(mult = 0.04)) +
    scale_y_continuous(limits = c(LANE_IS - H*4.5, LANE_GENE + H*4.5),
                       breaks = c(LANE_IS, LANE_GENE),
                       labels = c("IS elements\n(ISEScan)",
                                  "Resistance genes\n(AMRFinderPlus)")) +
    facet_grid(~ cluster, scales = "free_x", space = "free_x") +
    coord_cartesian(clip = "off") +
    labs(x = paste0("Position on ", target_contig,
                    " (bp) \u2014 clusters separated where features are >",
                    format(GAP_BP, big.mark = ","), " bp apart")) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
          axis.title.y = element_blank(),
          axis.text.y = element_text(face = "bold", size = 9),
          axis.text.x = element_text(size = 7, angle = 30, hjust = 1),
          strip.text = element_blank(), strip.background = element_blank(),
          panel.spacing.x = unit(0.7, "lines"),
          panel.border = element_rect(colour = "grey75", fill = NA, linewidth = 0.3),
          legend.position = "right",
          plot.margin = margin(t = 16, r = 14, b = 10, l = 10)) -> p
  
  list(plot = p, n_clusters = n_clusters)
}

# =============================================================================
# RUN: select + build a panel per target gene, save individually + stacked
# =============================================================================
panels <- list()
n_clusters_list <- list()
for (i in seq_len(nrow(TARGET_GENES))) {
  disp <- TARGET_GENES$display[i]; rgx <- TARGET_GENES$regex[i]
  sel <- pick_richest_contig(rgx)
  if (is.null(sel)) { message("  ", disp, ": not found — skipping."); next }
  
  built <- build_panel(sel$contig, sel$genome, rgx, disp)
  panels[[disp]] <- built$plot
  n_clusters_list[[disp]] <- built$n_clusters
  message("  ", disp, ": ", built$n_clusters, " cluster(s) plotted")
  
  panel_width <- max(9.5, 1.6 * built$n_clusters + 2)
  ggsave(file.path(OUT_DIR, paste0(gsub("[^A-Za-z0-9]", "", disp),
                                   "_", sel$contig, "_env.png")),
         built$plot, width = panel_width, height = 3.6, dpi = 300, bg = "white")
  write_csv(sel$table,
            file.path(OUT_DIR, paste0(gsub("[^A-Za-z0-9]", "", disp),
                                      "_contig_scores.csv")))
}

# stacked figure (one gene per row); width follows the wider of the two panels
if (length(panels) >= 2) {
  max_clusters <- max(unlist(n_clusters_list))
  fig_width <- max(10, 1.6 * max_clusters + 2)
  fig <- wrap_plots(panels, ncol = 1) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right")
  ggsave(file.path(OUT_DIR, "Genetic_environments_OXA181_CTXM15.png"),
         fig, width = fig_width, height = 7.5, dpi = 300, bg = "white")
  ggsave(file.path(OUT_DIR, "Genetic_environments_OXA181_CTXM15.tiff"),
         fig, width = fig_width, height = 7.5, dpi = 300, bg = "white",
         compression = "lzw", type = "cairo")
  message("\n  Saved stacked figure: Genetic_environments_OXA181_CTXM15.png / .tiff")
}

message("\n  Done. Panels + per-gene contig-score tables in ", OUT_DIR)
message("  Legend template:")
message("   \"Genetic environment of key resistance genes. For each gene, the")
message("    richest resistance-gene-carrying contig was selected (most AMR")
message("    genes plus IS elements). Resistance genes (AMRFinderPlus, upper")
message("    lane; arrows = strand; target gene outlined) and insertion")
message("    sequences (ISEScan, lower lane; coloured by family) are grouped")
message("    into clusters of features within ", format(GAP_BP, big.mark = ","),
        " bp of one another; each cluster is")
message("    drawn to its own local scale, with panel width proportional to")
message("    cluster span, and a visible break between clusters that are far")
message("    apart on the contig. Contig accession and genome are given on")
message("    each x-axis.\"")