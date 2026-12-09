#!/usr/bin/env Rscript
################################################################################
# fig_INTACT_summary.R
# INTACT significant gene summary visualizations per GWAS trait:
#   Figure 1: Horizontal stacked bar per trait (MBP 6h, MBP 24h)
#             Categories: DEG + RxT / DEG + Response / RxT / Response / DEG / Other
#   Figure 2: UpSet plot per condition (INTACT, DEG, reGene set intersections)
#   Figure 3: POSTER — combined stacked bar for the 3 blood pressure traits
#             (SBP, DBP, PP), faceted by timepoint
#
# reGene sets used here: Response and RxT eGenes (mutually exclusive;
#   RxT genes removed from Response). Time eGenes are not included.
#
# Requires: source("00_config_and_load.R") already run in this session
#           eQTL_egenes_combined.txt, eQTL_RxT_egenes.txt
#           (produced by fig_eQTL_overview.R)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggpattern)
  library(dplyr)
  library(svglite)
  library(UpSetR)
  library(grid)
})

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

INTACT_BASE <- PATHS$intact_base
MBP_CONDITIONS <- c("MBP_T6", "MBP_T24")

INTACT_FDR_SIG <- 0.05

# GWAS traits — add/remove as needed
TRAITS <- c("DBP", "SBP", "PP", "CARDIoGRAM_C4D_CAD")

# Base eGene class and DEG colors
COL_DEG      <- OI$green     # DEG
COL_RESPONSE <- OI$blue      # Response eGene
COL_RXT      <- OI$purple    # RxT eGene
COL_OTHER    <- "#CCCCCC"    # neither

# 6 categories (Response and RxT mutually exclusive, DEG crosses with each):
#   DEG + RxT, DEG + Response, DEG, RxT, Response, Other
# DEG+eGene categories get the eGene color as fill and DEG green as stripes.
CAT_SPEC <- list(
  "DEG + RxT"      = list(fill = COL_RXT,      pat_fill = COL_DEG,      pat = "stripe"),
  "DEG + Response" = list(fill = COL_RESPONSE, pat_fill = COL_DEG,      pat = "stripe"),
  "RxT"            = list(fill = COL_RXT,      pat_fill = COL_RXT,      pat = "none"),
  "Response"       = list(fill = COL_RESPONSE, pat_fill = COL_RESPONSE, pat = "none"),
  "DEG"            = list(fill = COL_DEG,      pat_fill = COL_DEG,      pat = "none"),
  "Other"          = list(fill = COL_OTHER,    pat_fill = COL_OTHER,    pat = "none")
)

CAT_FILLS    <- setNames(sapply(CAT_SPEC, `[[`, "fill"),     names(CAT_SPEC))
CAT_PATFILLS <- setNames(sapply(CAT_SPEC, `[[`, "pat_fill"), names(CAT_SPEC))
CAT_PATTERNS <- setNames(sapply(CAT_SPEC, `[[`, "pat"),      names(CAT_SPEC))

# ══════════════════════════════════════════════════════════════════════════════
# 2. LOAD reGENE AND DEG SETS
# ══════════════════════════════════════════════════════════════════════════════

cat("Loading reGene classifications...\n")

# Response eGenes per timepoint (from fig_eQTL_overview.R output)
egenes_combined <- fread(file.path(FIG_DIR, "eQTL_egenes_combined.txt"))

# RxT eGenes (apply to both timepoints)
rxt_egenes <- fread(file.path(FIG_DIR, "eQTL_RxT_egenes.txt"))$gene_id

# eGene sets per condition. Response and RxT are mutually exclusive — if a gene
# is RxT it is excluded from Response regardless of timepoint classification.
response_sets_raw <- list(
  MBP_T6  = egenes_combined[timepoint == "T6"  & eqtl_class == "Response", gene_id],
  MBP_T24 = egenes_combined[timepoint == "T24" & eqtl_class == "Response", gene_id]
)
rxt_set <- rxt_egenes

response_sets <- list(
  MBP_T6  = setdiff(response_sets_raw$MBP_T6,  rxt_set),
  MBP_T24 = setdiff(response_sets_raw$MBP_T24, rxt_set)
)

cat(sprintf("  Response T6: %d | T24: %d\n",
            length(response_sets$MBP_T6), length(response_sets$MBP_T24)))
cat(sprintf("  RxT:          %d\n", length(rxt_set)))

# DEG sets per condition (clean Ensembl IDs)
cat("Loading DEGs...\n")
deg_sets <- list(
  MBP_T6  = unique(sub("\\..*", "",
    deg_mbp[Timepoint == "T6"  & adj.P.Val < FDR_THRESH, Gene])),
  MBP_T24 = unique(sub("\\..*", "",
    deg_mbp[Timepoint == "T24" & adj.P.Val < FDR_THRESH, Gene]))
)
cat(sprintf("  DEGs T6:  %d | T24: %d\n",
            length(deg_sets$MBP_T6), length(deg_sets$MBP_T24)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. HELPERS
# ══════════════════════════════════════════════════════════════════════════════

load_intact <- function(trait, cond) {
  f <- file.path(INTACT_BASE, paste0("intact_output_", trait),
                 trait, paste0(cond, "_intact.txt"))
  if (!file.exists(f)) {
    cat("  Missing:", f, "\n")
    return(NULL)
  }
  d <- fread(f)
  d[, Gene_clean := sub("\\..*", "", Gene)]
  d[, is_sig      := FDR_intact < INTACT_FDR_SIG]
  d[, is_DEG      := Gene_clean %in% deg_sets[[cond]]]
  d[, is_response := Gene_clean %in% response_sets[[cond]]]
  d[, is_rxt      := Gene_clean %in% rxt_set]

  # Response and RxT are mutually exclusive (RxT genes removed from Response).
  # Priority order: DEG+RxT > DEG+Response > DEG > RxT > Response > Other.
  d[, gene_cat := fcase(
    is_DEG  & is_rxt,                           "DEG + RxT",
    is_DEG  & is_response,                      "DEG + Response",
    is_DEG  & !is_rxt & !is_response,           "DEG",
    is_rxt,                                     "RxT",
    is_response,                                "Response",
    default = "Other"
  )]
  d[, condition := cond]
  d
}

# ══════════════════════════════════════════════════════════════════════════════
# 4. LOOP OVER TRAITS
# ══════════════════════════════════════════════════════════════════════════════

for (trait in TRAITS) {
  cat(sprintf("\n=== %s ===\n", trait))

  # Load INTACT results for both conditions
  intact_list <- lapply(MBP_CONDITIONS, function(cond) load_intact(trait, cond))
  intact_df   <- rbindlist(Filter(Negate(is.null), intact_list), fill = TRUE)

  if (nrow(intact_df) == 0) {
    cat("  No INTACT data for", trait, "— skipping\n"); next
  }

  intact_df[, condition := factor(condition, levels = MBP_CONDITIONS)]
  intact_df[, gene_cat := factor(gene_cat, levels = names(CAT_SPEC))]

  n_sig <- intact_df[is_sig == TRUE, .N, by = condition]
  cat("  Significant genes per condition:\n")
  print(n_sig)

  # ────────────────────────────────────────────────────────────────────────────
  # FIGURE 1: Horizontal stacked bar
  # ────────────────────────────────────────────────────────────────────────────

  bar_dt <- intact_df[is_sig == TRUE, .N, by = .(condition, gene_cat)]
  bar_dt[, condition_label := fcase(
    condition == "MBP_T6",  "MBP 6h",
    condition == "MBP_T24", "MBP 24h"
  )]
  # Reverse so MBP 6h appears on top in horizontal layout
  bar_dt[, condition_label := factor(condition_label,
                                      levels = c("MBP 24h", "MBP 6h"))]

  p_bar <- ggplot(bar_dt,
                  aes(y = condition_label, x = N,
                      fill = gene_cat, pattern = gene_cat,
                      pattern_fill = gene_cat)) +
    geom_col_pattern(
      colour           = "black",
      linewidth        = 0.3,
      width            = 0.6,
      pattern_colour   = NA,
      pattern_density  = 0.4,
      pattern_spacing  = 0.025,
      pattern_angle    = 45
    ) +
    geom_text(aes(label = N),
              position = position_stack(vjust = 0.5),
              size = 2.5, family = FONT_FAMILY, colour = "black",
              inherit.aes = TRUE) +
    scale_fill_manual(values = CAT_FILLS, name = "Category") +
    scale_pattern_manual(values = CAT_PATTERNS, name = "Category") +
    scale_pattern_fill_manual(values = CAT_PATFILLS, name = "Category") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "Number of INTACT significant genes", y = NULL) +
    NATURE_THEME +
    theme(
      legend.position = "right",
      axis.text.y     = element_text(size = FONT_SIZE_PT, face = "bold")
    )

  svglite(file.path(FIG_DIR, paste0("INTACT_barplot_", trait, ".svg")),
          width = 5.5, height = 2.5,
          system_fonts = list(sans = "Nimbus Sans"))
  print(p_bar)
  dev.off()
  cat("  Saved: INTACT_barplot_", trait, ".svg\n", sep = "")

  # ────────────────────────────────────────────────────────────────────────────
  # FIGURE 2: UpSet plot per condition
  # ────────────────────────────────────────────────────────────────────────────

  for (cond in MBP_CONDITIONS) {
    cond_label <- ifelse(cond == "MBP_T6", "6h", "24h")

    intact_sig_genes <- intact_df[condition == cond & is_sig == TRUE,
                                   unique(Gene_clean)]

    # Restrict all sets to INTACT significant genes
    sets_list <- list(
      INTACT   = intact_sig_genes,
      DEG      = intersect(deg_sets[[cond]],      intact_sig_genes),
      Response = intersect(response_sets[[cond]], intact_sig_genes),
      RxT      = intersect(rxt_set,               intact_sig_genes)
    )

    cat(sprintf("  UpSet %s (INTACT-restricted):  INTACT=%d | DEG=%d | Response=%d | RxT=%d\n",
                cond,
                length(sets_list$INTACT),
                length(sets_list$DEG),
                length(sets_list$Response),
                length(sets_list$RxT)))

    # Skip only INTACT/DEG empty; eGene sets can be empty for some conditions
    if (length(sets_list$INTACT) == 0 || length(sets_list$DEG) == 0) {
      cat("    INTACT or DEG empty, skipping upset for", cond, "\n")
      next
    }

    # Drop any empty sets to avoid UpSetR errors
    sets_list <- sets_list[sapply(sets_list, length) > 0]
    set_order <- intersect(c("INTACT", "DEG", "Response", "RxT"),
                           names(sets_list))

    # Custom intersection order: INTACT alone -> simple pairs -> DEG + eGene
    # Response and RxT are mutually exclusive by construction so there is no
    # INTACT + Response + RxT intersection.
    intersections_order <- list(
      list("INTACT"),
      list("INTACT", "DEG"),
      list("INTACT", "Response"),
      list("INTACT", "RxT"),
      list("INTACT", "DEG", "Response"),
      list("INTACT", "DEG", "RxT")
    )
    # Keep only intersections where all required sets exist
    intersections_order <- Filter(
      function(x) all(unlist(x) %in% names(sets_list)),
      intersections_order
    )

    svglite(file.path(FIG_DIR,
                      paste0("INTACT_upset_", trait, "_", cond, ".svg")),
            width = 7.5, height = 4.0,
            system_fonts = list(sans = "Nimbus Sans"))
    print(
      upset(
        fromList(sets_list),
        intersections = intersections_order,
        sets          = set_order,
        keep.order    = TRUE,
        main.bar.color = "black",
        sets.bar.color = c("INTACT"   = "#555555",
                           "DEG"      = OI$green,
                           "Response" = OI$blue,
                           "RxT"      = OI$purple)[set_order],
        matrix.color  = "black",
        shade.color   = "grey90",
        point.size    = 2.5,
        line.size     = 0.6,
        text.scale    = c(1.0, 1.0, 0.9, 0.9, 1.0, 1.0),
        mainbar.y.label = "Intersection size",
        sets.x.label    = "Set size"
      )
    )
    grid.text(paste0(trait, " \u2014 ", cond_label),
              x = 0.65, y = 0.95,
              gp = gpar(fontsize = 10, fontface = "bold",
                        fontfamily = FONT_FAMILY))
    dev.off()
    cat("  Saved: INTACT_upset_", trait, "_", cond, ".svg\n", sep = "")
  }

  # Save annotated table
  write.table(intact_df,
              file.path(FIG_DIR,
                        paste0("INTACT_annotated_", trait, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  cat("  Saved: INTACT_annotated_", trait, ".txt\n", sep = "")
}

# ══════════════════════════════════════════════════════════════════════════════
# 5. POSTER FIGURE — COMBINED BAR PLOT, 3 BLOOD PRESSURE TRAITS
#    Traits as rows, timepoints as side-by-side panels on a shared x-axis.
#    Segment order (left → right): eGenes, DEGs, reGenes, RxT eGenes,
#    RxT eGenes shared with DEGs.
#    No overall title (added on the poster). Every segment gets a count label
#    placed above the bar in the segment's colour; labels are repelled
#    horizontally so small adjacent sets don't overlap. Bar-end label gives
#    the total number of INTACT-prioritized genes.
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages(library(ggrepel))

cat("\n=== Poster: combined blood pressure bar plot ===\n")

# Top-to-bottom display order
BP_TRAITS <- c(SBP = "Systolic BP", DBP = "Diastolic BP", PP = "Pulse pressure")

POSTER_PT <- 16      # base text size in pt
POSTER_W  <- 14      # inches, including labels
POSTER_H  <- 6.5
BAR_W     <- 0.55    # bar thickness (leaves room for labels above each bar)

# Poster categories, in plotting order (left → right) and legend order.
# "DEG + Response" is omitted: no reGenes overlap DEGs for these traits
# (checked below — a warning is printed if that ever changes).
POSTER_CATS <- c("Other", "DEG", "Response", "RxT", "DEG + RxT")

CAT_LABELS_POSTER <- c(
  "Other"     = "eGenes",
  "DEG"       = "DEGs",
  "Response"  = "reGenes",
  "RxT"       = "RxT eGenes",
  "DEG + RxT" = "RxT eGenes shared with DEGs"
)

# Count label colour = segment fill colour (darker grey for eGenes so it reads)
CAT_LABEL_COL <- CAT_FILLS[POSTER_CATS]
CAT_LABEL_COL["Other"] <- "#7F7F7F"

# Gene-level INTACT-significant hits for a set of traits (both timepoints)
load_sig_genes <- function(trs) {
  rbindlist(lapply(trs, function(tr) {
    d <- rbindlist(Filter(Negate(is.null),
                          lapply(MBP_CONDITIONS, function(cond) load_intact(tr, cond))),
                   fill = TRUE)
    if (nrow(d) == 0) return(NULL)
    d[is_sig == TRUE, .(Gene_clean, condition, gene_cat,
                        is_DEG, is_response, is_rxt)][, trait := tr]
  }))
}

# Unique-gene summary across all traits and timepoints in a set.
# DEG and reGene counts are not mutually exclusive: a gene that is both is
# counted in each. DEG overlap is per condition (DEG at the INTACT timepoint).
print_unique_summary <- function(sig_dt, label) {
  if (is.null(sig_dt) || nrow(sig_dt) == 0) {
    cat("  No INTACT-significant genes for", label, "\n"); return(invisible(NULL))
  }
  cat(sprintf("\n  Unique genes across %s, 6h + 24h (INTACT FDR < %.2f):\n",
              label, INTACT_FDR_SIG))
  cat(sprintf("    INTACT-prioritized genes:               %d\n",
              sig_dt[, uniqueN(Gene_clean)]))
  cat(sprintf("    ...overlapping DEGs:                    %d\n",
              sig_dt[is_DEG == TRUE, uniqueN(Gene_clean)]))
  cat(sprintf("    ...overlapping reGenes (Response + RxT): %d\n",
              sig_dt[is_response == TRUE | is_rxt == TRUE, uniqueN(Gene_clean)]))
}

bp_sig <- load_sig_genes(names(BP_TRAITS))
print_unique_summary(bp_sig, paste(names(BP_TRAITS), collapse = "/"))
print_unique_summary(load_sig_genes(TRAITS), paste(TRAITS, collapse = "/"))

# Counts per trait × timepoint × category
bp_bar <- if (nrow(bp_sig) > 0) bp_sig[, .N, by = .(trait, condition, gene_cat)] else data.table()

if (nrow(bp_bar) == 0) {
  cat("  No INTACT data for blood pressure traits — skipping poster figure\n")
} else {

  bp_bar[, trait_label := factor(BP_TRAITS[trait], levels = rev(BP_TRAITS))]
  bp_bar[, timepoint_label := factor(
    fifelse(condition == "MBP_T6", "6 hours", "24 hours"),
    levels = c("6 hours", "24 hours"))]
  # Drop categories not shown on the poster (warn if any genes would be lost)
  n_dropped <- bp_bar[!gene_cat %in% POSTER_CATS, sum(N)]
  if (n_dropped > 0) {
    cat(sprintf("  WARNING: %d genes in categories not shown on the poster:\n",
                n_dropped))
    print(bp_bar[!gene_cat %in% POSTER_CATS])
  }
  bp_bar <- bp_bar[gene_cat %in% POSTER_CATS]
  bp_bar[, gene_cat := factor(gene_cat, levels = POSTER_CATS)]

  # Segment midpoints, matching position_stack(reverse = TRUE): first category
  # level starts at zero and categories run left → right in legend order
  setorder(bp_bar, timepoint_label, trait_label, gene_cat)
  bp_bar[, x_mid := cumsum(N) - N / 2, by = .(timepoint_label, trait_label)]
  bp_bar[, y_top := as.integer(trait_label) + BAR_W / 2]   # top edge of bar

  # Totals for bar-end labels
  bp_tot <- bp_bar[, .(N = sum(N)), by = .(trait_label, timepoint_label)]
  cat("  Totals:\n"); print(bp_tot[order(timepoint_label, trait_label)])

  leg <- guide_legend(nrow = 1)

  p_bp <- ggplot(bp_bar, aes(y = trait_label, x = N)) +
    geom_col_pattern(
      aes(fill = gene_cat, pattern = gene_cat, pattern_fill = gene_cat),
      position         = position_stack(reverse = TRUE),
      colour           = "black",
      linewidth        = 0.3,
      width            = BAR_W,
      pattern_colour   = NA,
      pattern_density  = 0.4,
      pattern_spacing  = 0.02,
      pattern_angle    = 45
    ) +
    # Per-segment counts above the bar, same colour as the segment
    geom_text_repel(
      aes(x = x_mid, y = y_top, label = N, colour = gene_cat),
      nudge_y            = 0.14,
      direction          = "x",
      size               = (POSTER_PT - 2) / .pt,
      fontface           = "bold",
      family             = FONT_FAMILY,
      box.padding        = 0.15,
      point.padding      = 0,
      min.segment.length = 0.2,
      segment.size       = 0.3,
      segment.colour     = "grey50",
      seed               = 42,
      show.legend        = FALSE
    ) +
    # Bar-end total
    geom_text(
      data = bp_tot, inherit.aes = FALSE,
      aes(y = trait_label, x = N, label = paste0("Total: ", N)),
      hjust = -0.1, size = (POSTER_PT - 1) / .pt,
      fontface = "bold", family = FONT_FAMILY, colour = "black"
    ) +
    facet_wrap(~ timepoint_label, nrow = 1) +
    scale_fill_manual(values = CAT_FILLS[POSTER_CATS], breaks = POSTER_CATS,
                      labels = CAT_LABELS_POSTER, name = NULL, drop = FALSE) +
    scale_pattern_manual(values = CAT_PATTERNS[POSTER_CATS], breaks = POSTER_CATS,
                         labels = CAT_LABELS_POSTER, name = NULL, drop = FALSE) +
    scale_pattern_fill_manual(values = CAT_PATFILLS[POSTER_CATS], breaks = POSTER_CATS,
                              labels = CAT_LABELS_POSTER, name = NULL, drop = FALSE) +
    scale_colour_manual(values = CAT_LABEL_COL, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
    guides(fill = leg, pattern = leg, pattern_fill = leg) +
    labs(x = "Number of INTACT-prioritized genes", y = NULL) +
    NATURE_THEME +
    theme(
      text                 = element_text(size = POSTER_PT, family = FONT_FAMILY),
      axis.title.x         = element_text(size = POSTER_PT, margin = margin(t = 6)),
      axis.text.x          = element_text(size = POSTER_PT - 2, colour = "black"),
      axis.text.y          = element_text(size = POSTER_PT, face = "bold", colour = "black"),
      axis.line            = element_line(linewidth = 0.5),
      axis.ticks           = element_line(linewidth = 0.5),
      strip.text           = element_text(size = POSTER_PT + 2, face = "bold"),
      strip.background     = element_blank(),
      panel.spacing.x      = unit(12, "mm"),
      legend.position      = "bottom",
      legend.text          = element_text(size = POSTER_PT - 2),
      legend.key.size      = unit(7, "mm"),
      legend.key.spacing.x = unit(6, "mm"),
      plot.margin          = margin(10, 15, 10, 10)
    )

  save_fig(p_bp, "INTACT_barplot_BP_traits_poster",
           width = POSTER_W, height = POSTER_H)

  # Counts table behind the figure
  bp_wide <- dcast(bp_bar, trait + condition ~ gene_cat,
                   value.var = "N", fill = 0, drop = FALSE)
  bp_wide[, total := rowSums(.SD), .SDcols = POSTER_CATS]
  fwrite(bp_wide, file.path(FIG_DIR, "INTACT_barplot_BP_traits_counts.txt"),
         sep = "\t")
  cat("  Saved: INTACT_barplot_BP_traits_counts.txt\n")
}

cat("\nDone: INTACT summary figures saved to", FIG_DIR, "\n")
