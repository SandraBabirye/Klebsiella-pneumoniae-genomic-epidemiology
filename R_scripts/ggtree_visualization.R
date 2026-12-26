# =============================================================================
# Circular phylogenetic tree with annotation rings (ggtree + ggtreeExtra)
#
# Draws a fan-layout tree for a K. pneumoniae genome collection with concentric rings
# (clade, region, clonal group, pathotype, ESBL, carbapenemase, vaccine K/O, predicted
# plasmid mobility, top plasmid replicons), plus rectangular and circular zoomed views of
# two isolate subsets ("Convergent" and "CG147+CG258").
#
# Implementation notes:
#   1. Ring labels are placed from each ring's rendered position, read back after
#      ggplot_build(), because ggtreeExtra rescales nominal width/offset values when many
#      rings are stacked.
#   2. Each replicon gets its own geom_fruit() ring: ggtreeExtra ignores width/offset when
#      several categories share one geom_fruit() call.
#
# Setup:
#   install.packages(c("ape", "dplyr", "readr", "tidyr", "tibble", "forcats",
#                      "ggplot2", "ggnewscale", "magick", "BiocManager"))
#   BiocManager::install(c("ggtree", "ggtreeExtra"))
#
# Inputs (paths set in Section 1): core-SNP tree, annotation table, FastBAPS clades,
# replicon ring columns, and MOB-suite mob_typer results.
#
# Run with `Rscript ggtree_visualization_clean.R` or source() in RStudio. Outputs: the main
# annotated tree (PNG, 300 dpi TIFF, PDF) and rectangular + circular zoomed trees for each
# subset (PNG + PDF). Runtime is ~8-10 minutes, dominated by rasterising the main figure.
# PNG/TIFF margins are trimmed with 'magick'; no external tools are required.
# =============================================================================

suppressPackageStartupMessages({
  library(ape); library(dplyr); library(readr); library(tidyr)
  library(tibble); library(forcats); library(ggplot2)
  library(ggtree); library(ggtreeExtra); library(ggnewscale)
})

## ---- 1. Inputs & settings --------------------------------------------------

TREE_FILE     <- "kpsc_core.treefile"
ANNOT_FILE    <- "annotation_base_for_ggtree.csv"
CLADE_FILE    <- "~/KP-Project/KP_Project/Nov_Results/Population_structure/FastBAPS_clusters_with_clades.csv"
REP_COLS_FILE <- "ggtree_replicon_ring_columns.csv"
MOBTYPER_FILE <- "all_mobtyper_results.txt"
OUT_DIR       <- "Nov_results/Phylogenetic_tree"

TOP_N_CG  <- 12   # keep this many of the most common clonal groups; rest -> "Other"
TOP_N_REP <- 5    # keep this many of the most prevalent replicons (file is pre-sorted)
OPEN_ANGLE <- 30  # degrees left open for ring labels, centred due east (3 o'clock)
MONOPHYLETIC_CLADES <- c("L1_6", "L1_13")  # optional manual override (FastBAPS L1 ids); arcs are auto-detected in Section 7

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- 2. Colour palettes (colourblind-safe) ---------------------------------

clade_palette <- c(C1="#E69F00", C2="#56B4E9", C3="#009E73", C4="#08306B",
                   C5="#D55E00", C6="#CC79A7", C7="#D4AC0D", C8="#000000")
OTHER_COL   <- "#999999"
region_palette <- c(
  "Northern Africa" = "#EE6677", # TOL_ROSE
  "Western Africa"  = "#CCBB44", # TOL_SAND
  "Eastern Africa"  = "#44AA99", # TOL_TEAL
  "Middle Africa"   = "#999933", # TOL_OLIVE
  "Southern Africa" = "#332288", # TOL_INDIGO
  "Other/unknown"   = "#BBBBBB"  # TOL_GREY
)
cg_pool     <- c("#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02",
                 "#1F78B4","#A6761D","#6A3D9A","#FDBF6F","#8B4513","#5254A3")

patho_cols <- c(
  "non-MDR cKp" = "#D9D9D9",
  "MDR-cKp"     = "#969696",
  hvKp          = "#0072B2",
  Convergent    = "#D55E00",
  Unassigned    = "#F2F2F2"
)
esbl_cols  <- c(ESBL="#C0392B", non_ESBL="grey90")
cpe_cols   <- c(CPE="#8E44AD", non_CPE="grey90")
locus_palette <- function(x) {
  values <- sort(unique(as.character(x)))
  values <- values[!is.na(values) & values != ""]
  known <- setdiff(values, "Unknown")
  
  cols <- if (length(known)) {
    setNames(grDevices::hcl.colors(length(known), palette = "Dynamic"), known)
  } else {
    character()
  }
  
  if ("Unknown" %in% values) c(cols, Unknown = "grey85") else cols
}
rep_palette <- c(Present = "#2166AC", Absent = "#F7F7F7")
mobility_cols <- c(conjugative="#CB181D", mobilizable="#FD8D3C",
                   `non-mobilizable`="#74A9CF", none_detected="grey90")

## ---- 3. Load and prepare the data ------------------------------------------

tree   <- read.tree(TREE_FILE)
annot  <- read_csv(ANNOT_FILE, show_col_types = FALSE) %>% select(-any_of("Predicted_mobility"))

clade_available <- FALSE

if (file.exists(CLADE_FILE)) {
  clades <- read_csv(CLADE_FILE, show_col_types = FALSE)
  # BAPS_L1 holds the raw FastBAPS Level-1 label for every cluster; Clade is the collapsed
  # major-clade + Other labelling. Rings, arcs and inset use BAPS_L1; fall back to Clade if
  # an older CSV lacks it.
  if (!"BAPS_L1" %in% names(clades)) clades$BAPS_L1 <- clades$Clade
  clades <- clades %>% select(assembly, Clade, BAPS_L1)
  
  clade_available <- any(
    !is.na(clades$Clade) &
      trimws(as.character(clades$Clade)) != "" &
      !trimws(as.character(clades$Clade)) %in% c("-", "Unassigned")
  )
  
  dat <- annot %>% left_join(clades, by = "assembly")
  dat$Clade[is.na(dat$Clade) | trimws(dat$Clade) == ""] <- "Unassigned"
  dat$BAPS_L1[is.na(dat$BAPS_L1) | trimws(as.character(dat$BAPS_L1)) == ""] <- "Unassigned"
  
  # Report the total number of FastBAPS clusters identified (raw BAPS_L1 labels, unassigned excluded)
  baps_all <- setdiff(unique(trimws(as.character(dat$BAPS_L1))),
                      c("", "-", "Unassigned", NA))
  message("FastBAPS clusters identified in total: ", length(baps_all),
          " (", paste(sort(baps_all), collapse = ", "), ")")
} else {
  warning("FastBAPS file not found; clade ring and inset will be omitted.")
  dat <- annot %>% mutate(Clade = "Unassigned", BAPS_L1 = "Unassigned")
}
dat <- dat %>%
  mutate(across(c(K_locus, O_locus), ~ {
    x <- trimws(as.character(.x))
    ifelse(is.na(x) | x %in% c("", "-"), "Unknown", x)
  }))

top_loci <- function(x, n) {
  counts <- tibble(locus = x) %>%
    filter(!locus %in% c("Unknown", "Other")) %>%
    count(locus, sort = TRUE) %>%
    arrange(desc(n), locus)
  
  head(counts$locus, n)
}

top_k_loci <- top_loci(dat$K_locus, 10)
top_o_loci <- top_loci(dat$O_locus, 5)

dat <- dat %>%
  mutate(
    K_locus = ifelse(
      K_locus == "Unknown", "Unknown",
      ifelse(K_locus %in% top_k_loci, K_locus, "Other")
    ),
    O_locus = ifelse(
      O_locus == "Unknown", "Unknown",
      ifelse(O_locus %in% top_o_loci, O_locus, "Other")
    )
  )

# Distinct Tol-inspired qualitative colours for K and O locus rings.
K_LOCUS_PALETTE <- c(
  "#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE",
  "#AA3377", "#332288", "#44AA99", "#117733", "#999933"
)
O_LOCUS_PALETTE <- c(
  "#DDCC77", "#CC6677", "#882255", "#AA4499", "#77AADD"
)

locus_palette <- function(x, palette) {
  values <- sort(unique(as.character(x)))
  known <- setdiff(values, c("Unknown", "Other"))
  
  if (length(known) > length(palette)) {
    stop("There are more locus categories than colours in the palette.")
  }
  
  cols <- setNames(palette[seq_along(known)], known)
  if ("Other" %in% values) cols <- c(cols, Other = "#999999")
  if ("Unknown" %in% values) cols <- c(cols, Unknown = "#D9D9D9")
  cols
}

k_locus_cols <- locus_palette(dat$K_locus, K_LOCUS_PALETTE)
o_locus_cols <- locus_palette(dat$O_locus, O_LOCUS_PALETTE)

replicon_cols <- head(read_csv(REP_COLS_FILE, show_col_types = FALSE)$rep_clean, TOP_N_REP)

# Region: order by frequency, give each a colour
region_order <- names(sort(table(dat$Region), decreasing = TRUE))
dat$Region <- factor(dat$Region, levels = region_order)

missing_regions <- setdiff(region_order, names(region_palette))
if (length(missing_regions)) {
  region_palette <- c(
    region_palette,
    stats::setNames(rep("#BBBBBB", length(missing_regions)), missing_regions)
  )
}
region_cols <- region_palette[region_order]
# Clonal group: keep the top N, bin everything else as "Other"
top_cg <- dat %>% count(Clonal_group, sort = TRUE) %>% slice_head(n = TOP_N_CG) %>% pull(Clonal_group)
dat <- dat %>%
  mutate(CG_top = ifelse(Clonal_group %in% top_cg, Clonal_group, "Other"),
         CG_top = fct_relevel(factor(CG_top), "Other", after = Inf))
cg_levels <- levels(dat$CG_top)

# Report what each "Other" legend bin collapses so the caption can state it. These are minor
# type bins (CG/KL/OL), not BAPS clusters; the BAPS ring and inset show every cluster.
report_other_bin <- function(x, kept, label) {
  x <- as.character(x); x <- x[!is.na(x) & x != ""]
  pooled <- setdiff(unique(x), kept)
  n_pool <- sum(x %in% pooled)
  message(sprintf("'Other' in the %s ring collapses %d categories = %d genomes (%.1f%%).",
                  label, length(pooled), n_pool, 100 * n_pool / length(x)))
}
report_other_bin(dat$Clonal_group, top_cg,     "Clonal group")
report_other_bin(dat$K_locus,      top_k_loci, "K locus")
report_other_bin(dat$O_locus,      top_o_loci, "O locus")
cg_cols   <- setNames(c(cg_pool[seq_len(length(cg_levels) - 1)], OTHER_COL), cg_levels)

# Clade

clade_levels <- intersect(
  c(paste0("C", 1:8), "Other", "Unassigned"),
  unique(dat$Clade)
)
dat$Clade <- factor(dat$Clade, levels = clade_levels)
clade_cols <- c(
  clade_palette[intersect(names(clade_palette), clade_levels)],
  if ("Other" %in% clade_levels) c(Other = OTHER_COL),
  if ("Unassigned" %in% clade_levels) c(Unassigned = OTHER_COL)
)

# BAPS_L1: every FastBAPS Level-1 cluster, largest first ("Unassigned" last), with a 20-colour
# palette (recycled beyond 20). Edit BAPS_L1_PALETTE to recolour.
l1_order <- dat %>% count(BAPS_L1, name = "n") %>% arrange(desc(n)) %>% pull(BAPS_L1)
l1_order <- c(setdiff(as.character(l1_order), "Unassigned"),
              if ("Unassigned" %in% l1_order) "Unassigned")
dat$BAPS_L1 <- factor(as.character(dat$BAPS_L1), levels = l1_order)
BAPS_L1_PALETTE <- c(
  "#E6194B","#3CB44B","#4363D8","#F58231","#911EB4","#46F0F0","#F032E6",
  "#BCF60C","#FABEBE","#008080","#9A6324","#800000","#808000","#000075",
  "#E6BEFF","#AAFFC3","#FFD8B1","#FFE119","#A9A9A9","#808080"
)
l1_named <- setdiff(l1_order, "Unassigned")
l1_cols  <- setNames(
  BAPS_L1_PALETTE[((seq_along(l1_named) - 1) %% length(BAPS_L1_PALETTE)) + 1],
  l1_named
)
if ("Unassigned" %in% l1_order) l1_cols <- c(l1_cols, Unassigned = OTHER_COL)

# Replicons: turn each 0/1 column into a Present/Absent factor, in place
for (col in replicon_cols) {
  dat[[col]] <- factor(ifelse(dat[[col]] == 1, "Present", "Absent"),
                       levels = c("Absent", "Present"))
}

# Predicted mobility: take the most mobile MOB-typer call across each
# genome's replicon-bearing contigs, so the ring shows its highest-risk
# plasmid mobility.
mobility_rank <- c(`non-mobilizable` = 1, mobilizable = 2, conjugative = 3)

mobility_by_genome <- read_tsv(MOBTYPER_FILE, show_col_types = FALSE) %>%
  filter(`rep_type(s)` != "-") %>%
  mutate(rank = mobility_rank[predicted_mobility]) %>%
  filter(!is.na(rank)) %>%
  group_by(sample) %>%
  summarise(rank = max(rank), .groups = "drop") %>%
  mutate(Predicted_mobility = names(mobility_rank)[match(rank, mobility_rank)]) %>%
  select(sample, Predicted_mobility)

dat <- dat %>%
  left_join(mobility_by_genome, by = c(assembly = "sample")) %>%
  mutate(Predicted_mobility = ifelse(is.na(Predicted_mobility), "none_detected", Predicted_mobility),
         Predicted_mobility = factor(Predicted_mobility,
                                     levels = c("conjugative", "mobilizable", "non-mobilizable", "none_detected")))

annot %>%
  left_join(dat %>% select(assembly, Predicted_mobility), by = "assembly") %>%
  write_csv(ANNOT_FILE)

## ---- 4. Base tree: plain black bold branches -------------------------------
# Branches are plain black; Clade is shown as its own ring (Section 5) rather
# than branch colour or tip points, for consistency with the other
# annotations and legibility at 2208 tips.

p <- ggtree(tree, layout = "fan",branch.length = "none", open.angle = OPEN_ANGLE, linewidth = 0.35,
            colour = "grey35") +   # branches a little grey, not solid black (lighten to grey50 / darken to grey20)
  theme(legend.position    = "right",
        legend.box         = "vertical",
        legend.title       = element_text(face = "bold", size = 22),
        legend.text        = element_text(size = 20),
        legend.key.size    = unit(0.8, "cm"),
        legend.spacing.y   = unit(0.15, "cm"),
        legend.box.spacing = unit(0.01, "cm"),
        plot.margin        = margin(0, 0, 0, 0))
p <- p %<+% dat

## ---- 5. Ring definitions ----------------------------------------------------
# Each entry is one concentric ring: `col` = data column, `name` = label, `pal` = fill scale,
# `width`/`offset` = ring thickness and gap from the previous ring.
#
# ggtreeExtra quirk: `width` sets only a ring's own thickness; the gap to the next ring is set
# by `offset` (rescaled internally as offset * 2*max(tip_x)). "Touching, no gap" therefore
# means solving width = offset * 2*max(tip_x) for offset (RING_OFFSET_TOUCH below).
#
# width/offset are in the tree's x data units, so each ring is set as a fraction of
# max(tip_x) (RING_WIDTH_FRAC); this renders the same with branch lengths or as a cladogram.
# The zoom figures reuse RING_WIDTH_FRAC.
RING_TREE_MAXX    <- max(p$data$x, na.rm = TRUE)
RING_WIDTH_FRAC   <- 0.045                            # each ring = 3% of the tree radius
RING_WIDTH        <- RING_WIDTH_FRAC * RING_TREE_MAXX
RING_OFFSET_TOUCH <- RING_WIDTH_FRAC / 2             # touching rings, scale-invariant

ring_specs <- list(
  list(col="Region",        name="Region",        width=RING_WIDTH, offset=RING_OFFSET_TOUCH, pal=region_cols, ncol=2),
  list(col="CG_top",        name="Clonal group",  width=RING_WIDTH, offset=RING_OFFSET_TOUCH, pal=cg_cols,      ncol=2, xcat="Clonal group"),
  list(col="Pathotype",     name="Pathotype",     width=RING_WIDTH, offset=RING_OFFSET_TOUCH, pal=patho_cols,   ncol=2),
  list(col="ESBL",          name="ESBL",          width=RING_WIDTH, offset=RING_OFFSET_TOUCH, pal=esbl_cols,    ncol=1,
       labels=c(ESBL="ESBL +", non_ESBL="ESBL \u2013")),
  list(col="Carbapenemase", name="Carbapenemase", width=RING_WIDTH, offset=RING_OFFSET_TOUCH, pal=cpe_cols,     ncol=1,
       labels=c(CPE="CPE +", non_CPE="CPE \u2013")),
  list(col="K_locus", name="K locus", width=RING_WIDTH,
       offset=RING_OFFSET_TOUCH, pal=k_locus_cols, ncol=2),
  list(col="O_locus", name="O locus", width=RING_WIDTH,
       offset=RING_OFFSET_TOUCH, pal=o_locus_cols, ncol=2),
  list(col="Predicted_mobility", name="Predicted mobility", width=RING_WIDTH, offset=RING_OFFSET_TOUCH,
       pal=mobility_cols, ncol=2,
       labels=c(conjugative="Conjugative", mobilizable="Mobilizable",
                `non-mobilizable`="Non-mobilizable", none_detected="None detected"))
)

if (clade_available) {
  ring_specs <- c(
    list(list(
      col = "BAPS_L1", name = "BAPS cluster",
      width = RING_WIDTH, offset = 0.06,
      pal = l1_cols, ncol = 3
    )),
    ring_specs
  )
}
# One ring per replicon, drawn as presence/absence dots (filled = present, open = absent).
# All rings share one legend (only the first has `legend = TRUE`). `dot = TRUE` makes the
# ring loops use geom_point instead of geom_tile.
DOT_SIZE        <- 1.6        # replicon dot size on the main 2208-tip fan figure
DOT_STROKE      <- 0.25       # replicon dot border thickness
DOT_BORDER      <- "grey30"   # replicon dot outline colour
ZOOM_DOT_SIZE   <- 3.0        # larger dots for the zoomed sub-trees (fewer tips)
rep_dot_palette <- c(Absent = "#FFFFFF", Present = "#1A1A1A")  # hollow vs filled
rep_specs <- lapply(seq_along(replicon_cols), function(i) {
  list(col = replicon_cols[i], name = replicon_cols[i], width = RING_WIDTH, offset = RING_OFFSET_TOUCH,
       pal = rep_dot_palette, ncol = 1, legend = (i == 1), legend_name = "Replicon (present)",
       dot = TRUE)
})
ring_specs <- c(ring_specs, rep_specs)

## ---- 6. Draw every ring, then label each from its real rendered radius ----

ring_layer <- integer(0)    # ggplot layer index of each ring, in order added
ring_name  <- character(0)  # the label text that goes with that layer
leg_order  <- 0L            # legends are ordered to match ring order (inside -> outside)

for (rs in ring_specs) {
  xcat        <- if (!is.null(rs$xcat)) rs$xcat else rs$name
  show_legend <- if (is.null(rs$legend)) TRUE else rs$legend
  legend_name <- if (!is.null(rs$legend_name)) rs$legend_name else rs$name
  leg_order   <- leg_order + 1L
  
  p <- p + new_scale_fill()
  if (isTRUE(rs$dot)) {
    # presence/absence dots: filled = Present, hollow = Absent (shape 21 =
    # circle with separate fill/border); spacing is set by offset, not width.
    p <- p + geom_fruit(geom = geom_point,
                        mapping = aes(y = assembly, x = xcat, fill = .data[[rs$col]]),
                        shape = 21, size = DOT_SIZE, stroke = DOT_STROKE, colour = DOT_BORDER,
                        offset = rs$offset)
  } else {
    p <- p + geom_fruit(geom = geom_tile,
                        mapping = aes(y = assembly, x = xcat, fill = .data[[rs$col]]),
                        width = rs$width, offset = rs$offset)
  }
  
  # dot rings get a point-shaped legend key (override.aes) so the swatch reads
  # as a filled circle rather than a filled square.
  guide_obj <- if (show_legend) {
    if (isTRUE(rs$dot))
      guide_legend(ncol = rs$ncol, order = leg_order, override.aes = list(shape = 21, size = 3.5, stroke = 0.4))
    else guide_legend(ncol = rs$ncol, order = leg_order)
  } else "none"
  fill_args <- list(values = rs$pal, name = legend_name, guide = guide_obj)
  if (!is.null(rs$labels)) fill_args$labels <- rs$labels
  p <- p + do.call(scale_fill_manual, fill_args)
  
  ring_layer <- c(ring_layer, length(p$layers))
  ring_name  <- c(ring_name, rs$name)
}

# Read back each ring's true rendered radius (nominal width/offset get
# rescaled once many rings are stacked) to place its label.
built <- ggplot_build(p)
ring_radius <- vapply(ring_layer, function(i) {
  mean(range(built$data[[i]]$x, na.rm = TRUE))
}, numeric(1))

# Labels sit just inside the open sector, at the point where the rings end.
Ntip_tree <- Ntip(tree)
gap_span  <- Ntip_tree / (1 - OPEN_ANGLE / 360) - Ntip_tree
label_y   <- Ntip_tree + gap_span * 0.12

p <- p + geom_text(data = data.frame(x = ring_radius, y = label_y, label = ring_name),
                   aes(x = x, y = y, label = label), inherit.aes = FALSE,
                   angle = 90, hjust = 0, vjust = 0.5, size = 4.2, fontface = "bold")

## ---- 7. Clade arcs outside the last ring (monophyletic clades only) -------

tip_r      <- max(p$data$x, na.rm = TRUE)
max_radius <- max(sapply(built$data, function(d) {
  if ("x" %in% names(d)) suppressWarnings(max(d$x, na.rm = TRUE)) else NA_real_
}), na.rm = TRUE)
arc_offset <- (max_radius - tip_r) * 1.12  # 12% margin beyond the outermost ring
arc_text_offset <- arc_offset * 0.22       # gap so "Clade N" text clears the arc bar

# Arcs are drawn only for clades whose members form a single monophyletic group:
# geom_cladelab() brackets the MRCA's whole descendant set, so an arc for a non-monophyletic
# clade would span unrelated tips. Monophyly is auto-detected and printed.
clade_arc_levels <- setdiff(levels(dat$BAPS_L1), c("Unassigned"))
clade_is_mono <- vapply(clade_arc_levels, function(cl) {
  tips <- intersect(dat$assembly[dat$BAPS_L1 == cl], tree$tip.label)
  length(tips) > 2 && ape::is.monophyletic(tree, tips)
}, logical(1))
message("BAPS cluster monophyly in this tree (arc drawn only where TRUE):")
for (cl in clade_arc_levels)
  message(sprintf("  %-10s %-5s (n=%d)", cl, clade_is_mono[[cl]],
                  sum(dat$BAPS_L1 == cl, na.rm = TRUE)))

arc_clades <- clade_arc_levels[clade_is_mono]
# To force a specific subset instead of all monophyletic clusters, uncomment:

for (cl in arc_clades) {
  tips <- intersect(dat$assembly[dat$BAPS_L1 == cl], tree$tip.label)
  # Label each arc by its FastBAPS cluster id (the monophyletic cluster the arc delineates),
  # coloured by the BAPS palette to match the innermost ring. The "Clonal group" ring carries
  # the per-tip CG/ST composition.
  arc_col <- l1_cols[[cl]]
  p <- p + geom_cladelab(node = getMRCA(tree, tips), label = cl,
                         align = TRUE, offset = arc_offset, offset.text = arc_text_offset,
                         barsize = 2.4, fontsize = 6, fontface = "bold",
                         barcolour = arc_col, textcolour = arc_col)
}

## ---- 8. Save, then trim the plain-white margin down to a small border -----
# ggsave's canvas reserves space for the full circle. PNG/TIFF outputs are auto-trimmed with
# magick at the call sites; vector PDFs are left at full canvas.

suppressPackageStartupMessages(library(magick))

# crop_pdf() and tighten_gap() need no external tools; call sites are unchanged.

crop_pdf <- function(path, border_pt = 10) {
  # Leave the vector PDF at full canvas (trim in Inkscape/Illustrator if the margin matters).
  invisible(path)
}

tighten_gap <- function(path, target_gap_px = 90, min_gap_px = 150) {
  # No-op: the open sector is left as laid out by OPEN_ANGLE (where the ring-name labels sit);
  # the outer margin is trimmed by image_trim() at the call sites.
  invisible(path)
}

# Removes the empty white band between the plot panel and the right-side legend
# on the rectangular zooms. Pure magick; wrapped so failure leaves the image as-is.
trim_legend_gap <- function(path, white_thresh = 250, min_gap_px = 150, keep_px = 60) {
  tryCatch({
    img   <- image_read(path)
    info  <- image_info(img); W <- info$width; H <- info$height
    strip <- image_convert(image_resize(img, geometry_size_pixels(W, 1, preserve_aspect = FALSE)),
                           colorspace = "Gray")
    v <- as.integer(image_data(strip, channels = "gray"))
    v <- v[seq_len(min(length(v), W))]
    is_white <- v >= white_thresh
    r <- rle(is_white); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    centers <- (starts + ends) / 2
    cand <- which(r$values & r$lengths >= min_gap_px &
                    starts > keep_px & ends < (W - keep_px) & centers > W * 0.40)
    if (!length(cand)) {
      message("trim_legend_gap: no band. W=", W, " v=", min(v), "-", max(v),
              " nwhite=", sum(is_white), " maxrun=", max(c(0, r$lengths[r$values])))
      return(invisible(path))
    }
    g <- cand[which.max(r$lengths[cand])]; gs <- starts[g]; ge <- ends[g]
    left  <- image_crop(img, geometry_area(gs + keep_px, H, 0, 0))
    right <- image_crop(img, geometry_area(W - ge + keep_px, H, ge - keep_px, 0))
    image_write(image_append(c(left, right)), path)
    message("trim_legend_gap: removed ", ge - gs, " px band from ", basename(path))
    invisible(path)
  }, error = function(e) { message("trim_legend_gap skipped (", conditionMessage(e), ")"); invisible(path) })
}
# Inset pie chart: the 6 largest BAPS clusters, everything else pooled as "Others",
# each slice labelled with its genome count and percentage.
baps_counts <- dat %>% count(BAPS_L1, name = "n") %>% arrange(desc(n))
top6_baps   <- baps_counts %>%
  filter(!as.character(BAPS_L1) %in% c("Unassigned")) %>%
  slice_head(n = 6) %>% pull(BAPS_L1) %>% as.character()

pie_levels  <- c(top6_baps, "Others")   # 6 largest FastBAPS clusters (by count), Others last
baps_pie_df <- dat %>%
  mutate(grp = ifelse(as.character(BAPS_L1) %in% top6_baps, as.character(BAPS_L1), "Others")) %>%
  count(grp, name = "n") %>%
  mutate(grp = factor(grp, levels = pie_levels)) %>%
  arrange(grp) %>%
  mutate(pct = n / sum(n) * 100,
         leg = paste0(grp, " (n=", n, ", ", round(pct, 1), "%)"))

# Colour each slice by its BAPS-cluster ring colour; "Others" uses the grey OTHER_COL.
pie_cols <- vapply(pie_levels,
                   function(g) if (g %in% names(l1_cols)) l1_cols[[g]] else OTHER_COL,
                   character(1))

# --- Inset bar chart: distribution of all FastBAPS clusters -----------------
# Horizontal bars (largest at top) in one colour, each labelled with genome count and
# percentage; per-cluster ring colours are carried on the y-axis tick labels.
baps_bar_df <- baps_counts %>%
  filter(!as.character(BAPS_L1) %in% c("Unassigned")) %>%
  mutate(BAPS_L1 = factor(as.character(BAPS_L1),
                          levels = rev(as.character(BAPS_L1))),   # largest at top
         pct = n / sum(baps_counts$n) * 100,
         lab = paste0(n, " (", round(pct, 1), "%)"))

# y-axis label colours, in the same order as the (reversed) factor levels.
ytext_cols <- unname(l1_cols[levels(baps_bar_df$BAPS_L1)])

clade_inset <- ggplot(baps_bar_df, aes(x = n, y = BAPS_L1)) +
  geom_col(fill = "steelblue", width = 0.8) +
  geom_text(aes(label = lab), hjust = -0.05, size = 4.8, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(title = "BAPS cluster distribution", x = "Genomes", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(plot.title         = element_text(face = "bold", size = 16, hjust = 0),
        # All inset labels black + bold: colouring the y labels by cluster made
        # some (pale) clusters unreadable. (ytext_cols is left defined but unused.)
        axis.text.y        = element_text(size = 11, colour = "black", face = "bold"),
        axis.text.x        = element_text(size = 10, colour = "black", face = "bold"),
        axis.title.x       = element_text(size = 11, colour = "black", face = "bold"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        plot.background    = element_rect(fill = "white", colour = "grey40", linewidth = 0.4),
        plot.margin        = margin(6, 10, 6, 8))

# Inset position, as a fraction of the canvas (grid npc units, (0,0) = bottom-left): top-left
# corner, clear of the cluster arcs.
INSET_W <- 0.27; INSET_H <- 0.21
INSET_X <- 0.005; INSET_Y <- 1 - 0.005 - INSET_H

## ---- BAPS-cluster & clonal-group composition: ESBL / CPE / pathotype / plasmids --
# Three tables, written to TSV and printed:
#   (0) baps_inventory: every BAPS cluster with size (n, %), tips in the tree and a monophyly
#       test (ape::is.monophyletic on the loaded tree)
#   (1) baps_summary: per BAPS cluster, ESBL/CPE prevalence and enrichment (cluster / overall
#       prevalence), dominant clonal groups, pathotype mix, mean plasmid burden, dominant K/O locus
#   (2) cg_summary: per clonal group, ESBL/CPE prevalence, pathotype, plasmid burden and its
#       BAPS cluster, ranked by carbapenemase/ESBL burden
if (clade_available) {
  
  mode_val <- function(x) {                 # most common value (ignoring Unknown)
    x <- as.character(x); x <- x[!is.na(x) & x != "Unknown"]
    if (!length(x)) return(NA_character_)
    names(sort(table(x), decreasing = TRUE))[1]
  }
  
  # (0) Inventory of all BAPS clusters with a monophyly test (ape::is.monophyletic on the
  # loaded tree); "Other"/"Unassigned" and clusters with <3 tips are NA.
  mono_test <- function(cl) {
    if (cl %in% c("Unassigned")) return(NA)
    tips <- intersect(dat$assembly[as.character(dat$BAPS_L1) == cl], tree$tip.label)
    if (length(tips) > 2) ape::is.monophyletic(tree, tips) else NA
  }
  baps_inventory <- dat %>%
    count(BAPS_L1, name = "n") %>%
    mutate(BAPS_cluster = as.character(BAPS_L1),
           pct          = round(100 * n / sum(n), 2),
           n_in_tree    = vapply(BAPS_cluster, function(cl)
             length(intersect(dat$assembly[as.character(dat$BAPS_L1) == cl],
                              tree$tip.label)), integer(1)),
           monophyletic = vapply(BAPS_cluster, mono_test, logical(1))) %>%
    arrange(desc(n)) %>%
    select(BAPS_cluster, n, pct, n_in_tree, monophyletic)
  
  write_tsv(baps_inventory, file.path(OUT_DIR, "BAPS_cluster_inventory.tsv"))
  n_named <- sum(!baps_inventory$BAPS_cluster %in% c("Other", "Unassigned"))
  n_mono  <- sum(baps_inventory$monophyletic, na.rm = TRUE)
  message("\n== All identified BAPS clusters: ", n_named, " named clusters, of which ",
          n_mono, " are monophyletic in the tree (full inventory below) ==")
  print(as.data.frame(baps_inventory), row.names = FALSE)
  top_cats <- function(x, k = 3) {          # "CG15 (62%), CG307 (21%)"
    x <- as.character(x); x <- x[!is.na(x)]
    if (!length(x)) return(NA_character_)
    tb <- sort(table(x), decreasing = TRUE); k <- min(k, length(tb))
    paste(paste0(names(tb)[1:k], " (", round(100 * as.integer(tb[1:k]) / length(x)), "%)"),
          collapse = ", ")
  }
  
  # Plasmid burden = number of the tracked replicons present per genome.
  dat$replicon_load <- rowSums(sapply(replicon_cols, function(cn) dat[[cn]] == "Present"),
                               na.rm = TRUE)
  
  baps_major <- dat %>%
    mutate(BAPS = ifelse(as.character(BAPS_L1) %in% top6_baps, as.character(BAPS_L1), "Others"),
           BAPS = factor(BAPS, levels = pie_levels))
  
  overall_esbl <- mean(baps_major$ESBL == "ESBL", na.rm = TRUE) * 100
  overall_cpe  <- mean(baps_major$Carbapenemase == "CPE", na.rm = TRUE) * 100
  
  # (1) per BAPS cluster
  baps_summary <- baps_major %>%
    group_by(BAPS) %>%
    summarise(
      n              = dplyr::n(),
      ESBL_pct       = round(100 * mean(ESBL == "ESBL", na.rm = TRUE), 1),
      ESBL_enrich    = round(ESBL_pct / overall_esbl, 2),
      CPE_pct        = round(100 * mean(Carbapenemase == "CPE", na.rm = TRUE), 1),
      CPE_enrich     = round(CPE_pct / overall_cpe, 2),
      top_CGs        = top_cats(Clonal_group, 3),
      top_pathotype  = mode_val(Pathotype),
      pct_convergent = round(100 * mean(Pathotype == "Convergent", na.rm = TRUE), 1),
      plasmid_burden = round(mean(replicon_load, na.rm = TRUE), 2),
      top_K_locus    = mode_val(K_locus),
      top_O_locus    = mode_val(O_locus),
      .groups = "drop"
    ) %>%
    arrange(factor(BAPS, levels = pie_levels))
  
  write_tsv(baps_summary, file.path(OUT_DIR, "BAPS_group_summary.tsv"))
  message("\n== BAPS-cluster composition (overall ESBL+ = ", round(overall_esbl, 1),
          "%, CPE+ = ", round(overall_cpe, 1), "%; enrich >1 = disproportionately high) ==")
  print(as.data.frame(baps_summary), row.names = FALSE)
  
  # (2) per clonal group - which lineages drive ESBL / carbapenemase
  cg_summary <- dat %>%
    group_by(Clonal_group) %>%
    summarise(
      n              = dplyr::n(),
      ESBL_pct       = round(100 * mean(ESBL == "ESBL", na.rm = TRUE), 1),
      CPE_pct        = round(100 * mean(Carbapenemase == "CPE", na.rm = TRUE), 1),
      top_pathotype  = mode_val(Pathotype),
      pct_convergent = round(100 * mean(Pathotype == "Convergent", na.rm = TRUE), 1),
      plasmid_burden = round(mean(replicon_load, na.rm = TRUE), 2),
      top_BAPS       = mode_val(BAPS_L1),
      .groups = "drop"
    ) %>%
    filter(n >= 10) %>%                      # only reasonably sampled lineages
    arrange(desc(CPE_pct), desc(ESBL_pct))
  
  write_tsv(cg_summary, file.path(OUT_DIR, "CG_resistance_summary.tsv"))
  message("\n== Clonal groups driving resistance (n>=10, ranked by CPE then ESBL) ==")
  print(as.data.frame(head(cg_summary, 15)), row.names = FALSE)
}

# Prints the tree, then overlays the inset in its own viewport on the same device. Plain
# print() is used rather than ggsave()/cowplot, which rebuild the gtable and truncated some
# legend text.
draw_main_with_inset <- function() {
  print(p)
  vp <- grid::viewport(x = INSET_X, y = INSET_Y, width = INSET_W, height = INSET_H,
                       just = c("left", "bottom"))
  if (clade_available) {
    print(clade_inset, vp = vp)
  }
}

out_png  <- file.path(OUT_DIR, "Fig_circular_tree_annotated.png")
out_tiff <- file.path(OUT_DIR, "Fig_circular_tree_annotated.tiff")
out_pdf  <- file.path(OUT_DIR, "Fig_circular_tree_annotated.pdf")

png(out_png, width = 21, height = 20, units = "in", res = 300, bg = "white")
draw_main_with_inset(); dev.off()

tiff(out_tiff, width = 21, height = 20, units = "in", res = 300, bg = "white", compression = "lzw")
draw_main_with_inset(); dev.off()

cairo_pdf(out_pdf, width = 21, height = 20, bg = "white")
draw_main_with_inset(); dev.off()

BORDER_PX <- 40  # even breathing room left after cropping to content

for (f in c(out_png, out_tiff)) {
  img <- image_trim(image_read(f), fuzz = 1)
  img <- image_border(img, "white", paste0(BORDER_PX, "x", BORDER_PX))
  image_write(img, f)
}
crop_pdf(out_pdf)

message("Saved ", out_png, ", ", out_tiff, " and ", out_pdf)

## ---- 9. Zoomed sub-trees for specific isolate groups -----------------------
# Focused views of the Convergent pathotype and the CG147+CG258 high-risk
# clonal groups: same rings and colours as the main figure, each drawn as a
# rectangular tree (readable genome names) and a circular/fan tree.

# Adds every ring to a zoomed ggtree object, using the same `legend`/`legend_name` fields as
# the main figure so the replicon rings share one "Replicon (present)" legend entry.
# Same width/offset quirk as Section 5, solved per subtree because the two isolate groups have
# different depths. The first ring keeps its own larger offset to clear the tip labels.
ZOOM_RING_WIDTH   <- 0.07   # legacy default (unused; callers now pass a radius-scaled width)
ZOOM_FIRST_OFFSET <- 0.55    # legacy default (unused; callers pass first_offset explicitly)
# Zoom rings scale to each subtree's radius via RING_WIDTH_FRAC (as in the main figure). Only
# the gap before the first ring differs by layout: rectangular trees carry long tip labels, so
# they use a larger gap fraction. Tune these if the first ring sits too close to or far from
# the tips.
ZOOM_RECT_FIRST_GAP_FRAC <- 1.20   # gap before first ring (rect), as a fraction of tree radius
ZOOM_CIRC_FIRST_GAP_FRAC <- 0.40   # gap before first ring (circular)
# The rectangular tree has horizontal room, so its annotation columns are drawn wider than the
# circular rings, which also spreads the column-name labels. Raise to widen further.
ZOOM_RECT_WIDTH_FRAC <- 0.30       # rect column width as a fraction of tree radius

add_zoom_rings <- function(
    zp, tree_depth, axis_labels = TRUE,
    width = ZOOM_RING_WIDTH,
    first_offset = ZOOM_FIRST_OFFSET,
    specs = ring_specs
) {
  ring_offset_touch <- width / (2 * tree_depth)
  first <- TRUE
  leg_order <- 0L            # order zoom legends to match ring order (inside -> outside)
  for (rs in specs) {
    leg_order <- leg_order + 1L
    xcat <- if (!is.null(rs$xcat)) rs$xcat else rs$name
    ring_offset <- if (first) first_offset else ring_offset_touch
    first <- FALSE
    axis_params <- if (axis_labels)
      list(axis = "x", text.angle = -45, text.size = 3.6, hjust = 0) else NULL
    zp <- zp + new_scale_fill()
    if (isTRUE(rs$dot)) {
      # Presence/absence dots on the zoomed subtrees. Do not pass pwidth: it is a fraction of
      # the tree width (default 0.2), and an absolute value collapses the panels on the
      # rectangular tree, whose branch-length x-range is tiny.
      zp <- zp + geom_fruit(geom = geom_point,
                            mapping = aes(y = assembly, x = xcat, fill = .data[[rs$col]]),
                            shape = 21, size = ZOOM_DOT_SIZE, stroke = 0.3, colour = DOT_BORDER,
                            offset = ring_offset,
                            axis.params = axis_params)
    } else {
      zp <- zp + geom_fruit(geom = geom_tile,
                            mapping = aes(y = assembly, x = xcat, fill = .data[[rs$col]]),
                            width = width, offset = ring_offset,   # no pwidth (see note above)
                            axis.params = axis_params)
    }
    show_legend  <- if (is.null(rs$legend)) TRUE else rs$legend
    legend_name  <- if (!is.null(rs$legend_name)) rs$legend_name else rs$name
    guide_obj <- if (show_legend) {
      if (isTRUE(rs$dot))
        guide_legend(ncol = rs$ncol %||% 1, order = leg_order, override.aes = list(shape = 21, size = 3.5, stroke = 0.4))
      else guide_legend(ncol = rs$ncol %||% 1, order = leg_order)
    } else "none"
    fill_args <- list(values = rs$pal, name = legend_name, guide = guide_obj)
    if (!is.null(rs$labels)) fill_args$labels <- rs$labels
    zp <- zp + do.call(scale_fill_manual, fill_args)
  }
  zp
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# Ring specs for a zoomed tree, omitting any rings named in `drop_rings`
# (e.g. "Pathotype" when every isolate in the subset shares the same pathotype).
zoom_ring_specs <- function(drop_rings = NULL) {
  Filter(function(rs) !rs$name %in% drop_rings, ring_specs)
}

# Labels the tips in each level of group_col (e.g. "CG147", "CG258") with a
# bracket + name just beyond the outermost ring.
add_group_labels <- function(zp, sub_tree, sub_dat, group_col, built, tip_x,
                             offset_mult = 1.06, text_mult = 0.15, fontsize = 9,
                             circular = FALSE) {
  max_x <- max(sapply(built$data, function(d) {
    if ("xmax" %in% names(d)) suppressWarnings(max(d$xmax, na.rm = TRUE))
    else if ("x" %in% names(d)) suppressWarnings(max(d$x, na.rm = TRUE))
    else NA_real_
  }), na.rm = TRUE)
  grp_offset <- (max_x - tip_x) * offset_mult
  for (grp in unique(sub_dat[[group_col]])) {
    g_tips <- intersect(sub_dat$assembly[sub_dat[[group_col]] == grp], sub_tree$tip.label)
    if (length(g_tips) < 2) next
    nd <- getMRCA(sub_tree, g_tips)
    if (is.null(nd)) next
    if (circular) {
      # Draw the bar via geom_cladelab (label suppressed - its own label
      # centres on the MRCA's full descendant span, not just this group's
      # tips) and place the text by hand at this group's true angular midpoint.
      zp <- zp + geom_cladelab(node = nd, label = "", align = TRUE,
                               offset = grp_offset, barsize = 2)
      g_y <- zp$data$y[zp$data$label %in% g_tips & zp$data$isTip]
      mid_y <- mean(range(g_y, na.rm = TRUE))
      lab_x <- tip_x + grp_offset * (1 + text_mult)
      zp <- zp + geom_text(data = data.frame(x = lab_x, y = mid_y, label = grp),
                           aes(x = x, y = y, label = label), inherit.aes = FALSE,
                           hjust = 0.5, vjust = 0.5, size = fontsize, fontface = "bold")
    } else {
      zp <- zp + geom_cladelab(node = nd, label = grp, align = TRUE,
                               offset = grp_offset, offset.text = grp_offset * text_mult,
                               barsize = 2, fontsize = fontsize, fontface = "bold")
    }
  }
  zp
}

draw_zoom_rect <- function(tips, title, out_file, group_col = NULL, tiplab_size = 3.2,
                           drop_rings = NULL) {
  # `title` is accepted but not drawn (no ggtitle()) - kept so call sites
  # stay self-documenting about which isolate group each file is.
  sub_tree   <- keep.tip(tree, intersect(tips, tree$tip.label))
  # Dropping unused factor levels matters: a ring whose factor still carries
  # levels absent from this subset makes ggtreeExtra silently skip the
  # column-name text for every ring, not just that one.
  sub_dat    <- dat %>% filter(assembly %in% sub_tree$tip.label) %>%
    mutate(across(any_of(c("Clade", "BAPS_L1", "Region", "CG_top")), droplevels))
  tree_depth <- max(node.depth.edgelength(sub_tree))
  
  zp <- ggtree(sub_tree, linewidth = 0.9, colour = "black") %<+% sub_dat +
    geom_tiplab(size = tiplab_size, align = TRUE, linetype = "dotted",
                linesize = 0.25, offset = tree_depth * 0.01) +
    theme(legend.title      = element_text(face = "bold", size = 22),
          legend.text       = element_text(size = 20),
          legend.key.size   = unit(0.8, "cm"),
          legend.spacing.y  = unit(0.18, "cm"),
          legend.justification = "top",
          legend.box.spacing = unit(-3, "cm"),
          # Bottom margin sized for the angle=90 ring-name labels below the panel
          # (coord_cartesian(clip = "off") does not extend the device canvas); unused margin
          # is cropped by image_trim().
          plot.margin = margin(t = 10, r = 5, b = 380, l = 35)) +
    coord_cartesian(clip = "off")   # let rotated column headers draw below the panel
  
  # ggtreeExtra's axis.params labelling stops rendering at these tall aspect ratios, so ring
  # names are placed manually from the rendered positions, as in the main figure.
  n_before <- length(zp$layers)
  # Scale ring width/spacing to this subtree's rendered radius; rect tip labels are long, so
  # the first ring clears them via ZOOM_RECT_FIRST_GAP_FRAC.
  tree_maxx <- max(zp$data$x, na.rm = TRUE)
  specs <- zoom_ring_specs(drop_rings)
  zp <- add_zoom_rings(
    zp, tree_depth = tree_maxx, axis_labels = FALSE,
    width = ZOOM_RECT_WIDTH_FRAC * tree_maxx,   # wider columns than the circular rings
    first_offset = ZOOM_RECT_FIRST_GAP_FRAC / 2,
    specs = specs
  )
  ring_layer <- n_before + seq_along(specs)
  ring_name  <- vapply(specs, function(rs) rs$name, character(1))
  
  built   <- ggplot_build(zp)
  ring_x  <- vapply(ring_layer, function(i) mean(range(built$data[[i]]$x, na.rm = TRUE)), numeric(1))
  label_y <- min(zp$data$y, na.rm = TRUE) - 2
  # Vertical (angle=90) labels: with 19 narrow columns, diagonal text from
  # neighbouring columns would overlap, but a vertical label's footprint in
  # the column direction is just its line thickness.
  zp <- zp + geom_text(data = data.frame(x = ring_x, y = label_y, label = ring_name),
                       aes(x = x, y = y, label = label), inherit.aes = FALSE,
                       angle = 90, hjust = 1, vjust = 0.5, size = 5, fontface = "bold")
  
  if (!is.null(group_col)) {
    zp <- add_group_labels(zp, sub_tree, sub_dat, group_col, built = built,
                           tip_x = max(node.depth.edgelength(sub_tree)),
                           offset_mult = 1.02, text_mult = 0.05)
  }
  
  n_tips <- Ntip(sub_tree)
  out_w  <- 30
  # +2in reserves room for the bottom margin above without shrinking the
  # per-tip row spacing that n_tips * 0.17 is tuned to give.
  out_h  <- max(16, n_tips * 0.22 + 3.5) + 2
  out     <- file.path(OUT_DIR, out_file)
  out_pdf <- file.path(OUT_DIR, sub("\\.png$", ".pdf", out_file))
  ggsave(out, zp, width = out_w, height = out_h, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(out_pdf, zp, width = out_w, height = out_h, dpi = 300, bg = "white", limitsize = FALSE,
         device = cairo_pdf)
  img <- image_trim(image_read(out), fuzz = 1)
  img <- image_border(img, "white", "40x40")
  image_write(img, out)
  trim_legend_gap(out)
  crop_pdf(out_pdf)
  message("Saved ", out, " and ", out_pdf, " (", n_tips, " tips, rectangular)")
}

draw_zoom_circular <- function(tips, title, out_file, group_col = NULL, branch.length = "none",
                               tiplab_size = 3.0, open_angle = 30, drop_rings = NULL) {
  # `title` is accepted but not drawn (no ggtitle()) - kept so call sites
  # stay self-documenting about which isolate group each file is.
  sub_tree <- keep.tip(tree, intersect(tips, tree$tip.label))
  sub_dat  <- dat %>% filter(assembly %in% sub_tree$tip.label) %>%
    mutate(across(any_of(c("Clade", "BAPS_L1", "Region", "CG_top")), droplevels))
  n_tips     <- Ntip(sub_tree)
  
  zp <- ggtree(sub_tree, layout = "fan", branch.length = branch.length, open.angle = open_angle, linewidth = 0.9, colour = "black") %<+% sub_dat +
    geom_tiplab(size = tiplab_size, align = TRUE, linetype = "dotted", linesize = 0.2) +
    theme(legend.title     = element_text(face = "bold", size = 24),
          legend.text      = element_text(size = 22),
          legend.key.size  = unit(0.8, "cm"),
          legend.spacing.y = unit(0.18, "cm"))
  
  # Add every ring, then locate each one's real rendered radius for its
  # label (same trick as the main circular figure).
  n_before <- length(zp$layers)
  # Scale ring width/spacing to this subtree's rendered radius (radius-fraction approach, as in the main figure).
  tree_maxx <- max(zp$data$x, na.rm = TRUE)
  specs <- zoom_ring_specs(drop_rings)
  zp <- add_zoom_rings(zp, tree_depth = tree_maxx, axis_labels = FALSE,
                       width = RING_WIDTH_FRAC * tree_maxx,
                       first_offset = ZOOM_CIRC_FIRST_GAP_FRAC / 2,
                       specs = specs)
  ring_layer <- n_before + seq_along(specs)
  ring_name  <- vapply(specs, function(rs) rs$name, character(1))
  
  built <- ggplot_build(zp)
  ring_radius <- vapply(ring_layer, function(i) mean(range(built$data[[i]]$x, na.rm = TRUE)), numeric(1))
  # Same gap fraction (12%) as the main circular figure's open-sector labels.
  gap_span <- n_tips / (1 - open_angle / 360) - n_tips
  label_y  <- n_tips + gap_span * 0.12
  zp <- zp + geom_text(data = data.frame(x = ring_radius, y = label_y, label = ring_name),
                       aes(x = x, y = y, label = label), inherit.aes = FALSE,
                       angle = 90, hjust = 0, vjust = 0.5, size = 5.5, fontface = "bold")
  
  if (!is.null(group_col)) {
    zp <- add_group_labels(zp, sub_tree, sub_dat, group_col, built = built,
                           tip_x = max(zp$data$x, na.rm = TRUE),
                           offset_mult = 1.3, text_mult = 0.2, circular = TRUE)
  }
  sz <- max(28, 18 + n_tips * 0.12)   # bigger canvas for larger subsets (106 tips -> ~31in)
  out     <- file.path(OUT_DIR, out_file)
  out_pdf <- file.path(OUT_DIR, sub("\\.png$", ".pdf", out_file))
  ggsave(out, zp, width = sz, height = sz, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(out_pdf, zp, width = sz, height = sz, dpi = 300, bg = "white", limitsize = FALSE,
         device = cairo_pdf)
  img <- image_trim(image_read(out), fuzz = 1)
  img <- image_border(img, "white", "40x40")
  image_write(img, out)
  tighten_gap(out)
  crop_pdf(out_pdf)
  message("Saved ", out, " and ", out_pdf, " (", n_tips, " tips, circular)")
}

hr_tips   <- dat$assembly[dat$Clonal_group %in% c("CG147", "CG258")]
conv_tips <- dat$assembly[dat$Pathotype == "Convergent"]

draw_zoom_rect(hr_tips, "High-risk clones: CG147 + CG258",
               "Fig_zoom_highrisk_CG147_CG258_rectangular.png", group_col = "Clonal_group")
draw_zoom_circular(hr_tips, "High-risk clones: CG147 + CG258",
                   "Fig_zoom_highrisk_CG147_CG258_circular.png", group_col = "Clonal_group")

# Every isolate in this subset is Convergent, so the Pathotype column carries no information.
draw_zoom_rect(conv_tips, "Convergent isolates", "Fig_zoom_convergent_rectangular.png",
               drop_rings = "Pathotype")
draw_zoom_circular(conv_tips, "Convergent isolates", "Fig_zoom_convergent_circular.png")