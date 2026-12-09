#!/usr/bin/env Rscript
################################################################################
# fig_RxT_temporal_DEG.R
#
# 1. FOREST PLOT — temporal-class enrichment among RxT eGenes
#    Universe: eGenes (any eQTL LFSR < 0.05 in mashr) that are DEGs at 6h or
#    24h (mashr LFSR < 0.05) with a temporal class, and tested for DE.
#    For each temporal class X, 2×2 Fisher test:
#                         class X DEG   other-class DEG
#      RxT eGene               a              b
#      non-RxT eGene           c              d
#    OR > 1: class X is over-represented among RxT eGene DEGs.
#    Other eGene groups can be added via FOREST_GROUPS (each vs all other eGenes).
#
# 2. SCATTERS — RxT eGenes, one lead RxT eQTL per gene (largest
#    |Δ6h − Δ24h| / SD, as in the forest/delta summaries), per timepoint:
#      a. eQTL PM (MBP condition) vs DEG log2FC (mashr) at the same timepoint
#      b. eQTL Δ (MBP − EtOH) vs DEG log2FC at the same timepoint
#    Each as: all RxT eGenes coloured by temporal class, then one figure per
#    temporal class. Shape: circle = DEG at that timepoint, triangle = not.
#
# Requires: source("00_config_and_load.R"), merged, eQTL_context_eQTLs.txt
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

LFSR_THRESH   <- 0.05
DELTA_THRESH  <- 0.3
FOREST_GROUPS <- c("RxT")        # e.g. c("RxT", "Response", "Response & Time")
EQTL_COND     <- "MBP"           # eQTL PM condition for scatter (a): "MBP" or "EtOH"
N_LABEL       <- 5

TC_LEVELS <- c("Sustained", "Transient", "Delayed", "Opposite")
COL_TEMP <- if (exists("COL_TEMPORAL") &&
                all(c("Sustained", "Transient", "Delayed", "Reversed") %in% names(COL_TEMPORAL))) {
  c(Sustained = COL_TEMPORAL[["Sustained"]], Transient = COL_TEMPORAL[["Transient"]],
    Delayed = COL_TEMPORAL[["Delayed"]], Opposite = COL_TEMPORAL[["Reversed"]])
} else c(Sustained = "#F0E442", Transient = "#D55E00", Delayed = "#0072B2", Opposite = "#CC79A7")
COL_TEMP <- c(COL_TEMP, "Not DEG" = "grey80")
COL_GROUP <- c(RxT = OI$vermil, Response = OI$blue, "Response & Time" = OI$green,
               Time = OI$purple)

OUT_DIR <- file.path(FIG_DIR, "RxT_temporal_DEG")
dir.create(OUT_DIR, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 0. GENE-LEVEL eQTL CONTEXT, eGene UNIVERSE, DEG CLASSES
# ══════════════════════════════════════════════════════════════════════════════

ctx <- fread(file.path(FIG_DIR, "eQTL_context_eQTLs.txt"))
ctx[, gene_clean := sub("\\..*", "", gene_id)]
L <- LFSR_THRESH
ctx[, is_response := ((lfsr_MBP_T6  < L | lfsr_EtOH_T6  < L) & abs(delta_T6)  >= DELTA_THRESH) |
                     ((lfsr_MBP_T24 < L | lfsr_EtOH_T24 < L) & abs(delta_T24) >= DELTA_THRESH)]
ctx[, is_time := ((lfsr_MBP_T6  < L | lfsr_MBP_T24  < L) & abs(time_MBP)  >= DELTA_THRESH) |
                 ((lfsr_EtOH_T6 < L | lfsr_EtOH_T24 < L) & abs(time_EtOH) >= DELTA_THRESH)]
gene_ctx <- ctx[, .(any_rxt = any(context == "RxT"), any_resp = any(is_response),
                    any_time = any(is_time)), by = gene_clean]
gene_ctx[, context := fcase(any_rxt, "RxT", any_resp & any_time, "Response & Time",
                            any_resp, "Response", any_time, "Time")]

if (!exists("lfsr_all")) lfsr_all <- readRDS(PATHS$mash_lfsr)
egenes <- unique(sub("\\..*", "", sub("_.*", "",
                 rownames(lfsr_all)[rowSums(as.matrix(lfsr_all) < L) > 0])))

deg <- merged[, .(gene_clean, pm_T6, pm_T24, lfsr_T6, lfsr_T24,
                  temporal_class = as.character(temporal_class))]
deg[, is_DEG := lfsr_T6 < L | lfsr_T24 < L]
deg[temporal_class == "Reversed", temporal_class := "Opposite"]
deg[, temporal_plot := fifelse(is_DEG & temporal_class %in% TC_LEVELS, temporal_class, "Not DEG")]

# ══════════════════════════════════════════════════════════════════════════════
# 1. FOREST PLOT
# ══════════════════════════════════════════════════════════════════════════════

uni <- deg[gene_clean %in% egenes & is_DEG == TRUE & temporal_class %in% TC_LEVELS]
cat(sprintf("Forest universe: %d eGene DEGs with a temporal class (of %d eGenes tested for DE)\n",
            nrow(uni), sum(egenes %in% merged$gene_clean)))

forest <- rbindlist(lapply(FOREST_GROUPS, function(g) {
  uni[, in_g := gene_clean %in% gene_ctx[context == g, gene_clean]]
  rbindlist(lapply(TC_LEVELS, function(cl) {
    a <- uni[in_g  & temporal_class == cl, .N]; b <- uni[in_g  & temporal_class != cl, .N]
    c0 <- uni[!in_g & temporal_class == cl, .N]; d <- uni[!in_g & temporal_class != cl, .N]
    ft <- fisher.test(matrix(c(a, b, c0, d), 2, byrow = TRUE))
    data.table(group = g, temporal_class = cl, a = a, b = b, c = c0, d = d,
               pct_group = 100 * a / (a + b), pct_other = 100 * c0 / (c0 + d),
               OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2],
               p = ft$p.value)
  }))
}))
forest[, p_adj := p.adjust(p, "BH")]
cat("\nTemporal-class enrichment (eGene DEGs):\n")
print(forest[, .(group, temporal_class, a, b, c, d,
                 pct_group = round(pct_group, 1), pct_other = round(pct_other, 1),
                 OR = round(OR, 2), CI_lo = round(CI_lo, 2), CI_hi = round(CI_hi, 2),
                 p = signif(p, 3), p_adj = signif(p_adj, 3))])
fwrite(forest, file.path(OUT_DIR, "RxT_temporal_enrichment_forest.txt"), sep = "\t")

# Plot (log2 OR axis; zero / infinite estimates clamped to the axis edge)
fp <- copy(forest)
x_lim <- c(1/16, 16)
clamp <- function(x) pmin(pmax(x, x_lim[1]), x_lim[2])
fp[, `:=`(OR_p = clamp(OR), lo_p = clamp(CI_lo), hi_p = clamp(CI_hi))]
fp[, temporal_class := factor(temporal_class, levels = rev(TC_LEVELS))]
fp[, label := sprintf("%d/%d (%.0f%%) vs %d/%d (%.0f%%)   q = %s",
                      a, a + b, pct_group, c, c + d, pct_other,
                      formatC(p_adj, format = "g", digits = 2))]
dodge <- position_dodge(width = 0.5)

p_forest <- ggplot(fp, aes(x = OR_p, y = temporal_class, colour = group)) +
  geom_vline(xintercept = 1, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo_p, xmax = hi_p), width = 0.2, linewidth = 0.5,
                orientation = "y", position = dodge) +
  geom_point(size = 2.4, position = dodge) +
  geom_text(aes(x = x_lim[2] * 1.3, label = label), hjust = 0, position = dodge,
            size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY, show.legend = FALSE) +
  scale_x_continuous(trans = "log2", limits = c(x_lim[1], x_lim[2] * 60),
                     breaks = c(1/16, 1/4, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16")) +
  scale_colour_manual(values = COL_GROUP[FOREST_GROUPS], name = NULL,
                      labels = paste(FOREST_GROUPS, "eGenes vs other eGenes")) +
  labs(x = "Odds ratio (Fisher, 95% CI)", y = "DEG temporal class",
       title = "Temporal class of DEGs: RxT eGenes vs other eGenes",
       caption = "Text: group class-X DEGs / group DEGs vs other eGene class-X DEGs / other eGene DEGs; q = BH") +
  coord_cartesian(clip = "off") +
  NATURE_THEME +
  theme(legend.position = if (length(FOREST_GROUPS) > 1) "top" else "none",
        plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
        plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40", hjust = 0),
        plot.margin = margin(5, 10, 5, 5))
save_fig(p_forest, "RxT_temporal_enrichment_forest", width = FIG_WIDTH,
         height = 1.6 + 0.35 * length(FOREST_GROUPS) * length(TC_LEVELS) / 2, dir = OUT_DIR)

# ── Simple version: first group only, black, log2 OR axis ────────────────────
#    Significant (unadjusted p < 0.05) rows get stars + p; others unlabelled.
#    OR / CI of 0 or ∞ are clamped to ±log2(16) = ±4 (axis edge).
fs <- fp[group == FOREST_GROUPS[1]]
fs[, `:=`(lor = log2(OR_p), lor_lo = log2(lo_p), lor_hi = log2(hi_p))]
fs[, stars := fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "")]
fs[, p_lab := fifelse(stars != "",
                      paste0(stars, "  p = ", formatC(p, format = "g", digits = 2)), "")]
lor_max <- log2(x_lim[2])

p_forest_simple <- ggplot(fs, aes(x = lor, y = temporal_class)) +
  geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lor_lo, xmax = lor_hi), width = 0.2, linewidth = 0.5,
                orientation = "y", colour = "black") +
  geom_point(size = 2.4, colour = "black") +
  geom_text(aes(x = lor_max + 0.4, label = p_lab), hjust = 0,
            size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
  scale_x_continuous(limits = c(-lor_max, lor_max + 3.2),
                     breaks = seq(-lor_max, lor_max, by = 2)) +
  labs(x = expression(log[2]~"odds ratio (95% CI)"), y = NULL,
       title = sprintf("%s eGenes vs other eGenes", FOREST_GROUPS[1])) +
  coord_cartesian(clip = "off") +
  NATURE_THEME +
  theme(plot.title  = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
        axis.text.y = element_text(size = FONT_SIZE_PT, colour = "black"),
        plot.margin = margin(5, 10, 5, 5))
save_fig(p_forest_simple, "RxT_temporal_enrichment_forest_simple",
         width = 3.5, height = 1.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 2. SCATTERS — lead RxT eQTL vs DEG log2FC, per timepoint
# ══════════════════════════════════════════════════════════════════════════════

rxt <- ctx[context == "RxT"]
rxt[, z_rxt := abs(rxt_diff) / sqrt(sd_MBP_T6^2 + sd_EtOH_T6^2 + sd_MBP_T24^2 + sd_EtOH_T24^2)]
rxt[, min_lfsr := pmin(lfsr_EtOH_T6, lfsr_MBP_T6, lfsr_EtOH_T24, lfsr_MBP_T24)]
setorder(rxt, gene_clean, -z_rxt, min_lfsr)
lead <- rxt[, .SD[1], by = gene_clean]
lead <- merge(lead, deg, by = "gene_clean")          # RxT eGenes tested for DE
lead[is.na(gene_name) | gene_name == "", gene_name := gene_clean]
cat(sprintf("\nRxT eGenes with DE results: %d (of %d)\n",
            nrow(lead), uniqueN(rxt$gene_clean)))

pm_col <- function(tp) paste0("pm_", EQTL_COND, "_", tp)
sc <- rbindlist(lapply(c("T6", "T24"), function(tp) lead[, .(
  gene_clean, gene_name, variant_id, temporal_plot,
  timepoint  = tp, tp_lab = fifelse(tp == "T6", "6h", "24h"),
  eqtl_pm    = get(pm_col(tp)),
  eqtl_delta = get(paste0("delta_", tp)),
  deg_lfc    = get(paste0("pm_", tp)),
  deg_at_tp  = get(paste0("lfsr_", tp)) < LFSR_THRESH)]))
sc[, tp_lab := factor(tp_lab, levels = c("6h", "24h"))]
sc[, temporal_plot := factor(temporal_plot, levels = names(COL_TEMP))]
sc[, deg_shape := factor(fifelse(deg_at_tp, "DEG at timepoint", "Not DEG at timepoint"),
                         levels = c("DEG at timepoint", "Not DEG at timepoint"))]

make_sc <- function(dt, xvar, xlab, title, label_top) {
  stat <- dt[, .(n = .N, rho = suppressWarnings(cor(get(xvar), deg_lfc, method = "spearman"))),
             by = tp_lab]
  stat[, facet := sprintf("%s (n = %d, \u03C1 = %.2f)", tp_lab, n, rho)]
  dt <- merge(dt, stat[, .(tp_lab, facet)], by = "tp_lab")
  dt[, facet := factor(facet, levels = stat[order(tp_lab), facet])]
  setorder(dt, -temporal_plot)                           # "Not DEG" first
  lab <- if (label_top) dt[order(-abs(deg_lfc))][, head(.SD, N_LABEL), by = facet] else dt[0]

  ggplot(dt, aes(x = .data[[xvar]], y = deg_lfc)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_point(aes(fill = temporal_plot, shape = deg_shape), size = 1.8,
               colour = "grey25", stroke = 0.2, alpha = 0.9) +
    geom_text_repel(data = lab, aes(label = gene_name), size = (FONT_SIZE_PT - 1) / .pt,
                    family = FONT_FAMILY, fontface = "italic", segment.size = 0.2,
                    min.segment.length = 0, max.overlaps = Inf, seed = 42) +
    facet_wrap(~ facet, nrow = 1) +
    scale_fill_manual(values = COL_TEMP, name = "DEG temporal class", drop = TRUE) +
    scale_shape_manual(values = c("DEG at timepoint" = 21, "Not DEG at timepoint" = 24),
                       name = NULL, drop = FALSE) +
    labs(x = xlab, y = expression("DEG "*log[2]*"FC (mashr), same timepoint"), title = title) +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.position = "right",
          legend.key.size = unit(FONT_SIZE_PT * 0.5, "pt")) +
    guides(fill  = guide_legend(override.aes = list(shape = 21, size = 2.5), order = 1),
           shape = guide_legend(override.aes = list(fill = "grey60", size = 2.5), order = 2))
}

X_SPECS <- list(
  eQTLpm    = list(var = "eqtl_pm",
                   lab = sprintf("Lead RxT eQTL effect, %s (mashr PM)", EQTL_COND)),
  eQTLdelta = list(var = "eqtl_delta",
                   lab = "Lead RxT eQTL \u0394 (MBP \u2212 EtOH PM)")
)

for (xs in names(X_SPECS)) {
  spec <- X_SPECS[[xs]]
  # All RxT eGenes
  save_fig(make_sc(copy(sc), spec$var, spec$lab,
                   sprintf("RxT eGenes (n = %d)", uniqueN(sc$gene_clean)), label_top = FALSE),
           sprintf("RxT_scatter_%s_vs_DEG_All", xs), width = FIG_WIDTH, height = 3, dir = OUT_DIR)
  # One figure per temporal class
  for (cl in TC_LEVELS) {
    d <- sc[temporal_plot == cl]
    if (nrow(d) == 0) { cat("  No", cl, "RxT eGenes\n"); next }
    save_fig(make_sc(copy(d), spec$var, spec$lab,
                     sprintf("RxT eGenes \u2014 %s DEGs (n = %d)", cl, uniqueN(d$gene_clean)),
                     label_top = TRUE),
             sprintf("RxT_scatter_%s_vs_DEG_%s", xs, cl), width = FIG_WIDTH, height = 3,
             dir = OUT_DIR)
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# 2b. SAME SCATTERS (All, Transient) COLOURED BY ALT ALLELE FREQUENCY
#     ALT AF of the lead RxT eQTL in HUVEC donors (tensorQTL `af`, = ALT AF —
#     verified in check_allele_harmonization.R). Taken from that check's output
#     if available; any missing variants are streamed from the tensorQTL file.
# ══════════════════════════════════════════════════════════════════════════════

AF_CLASSES <- c("All", "Transient")
TQTL_FILE  <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/tensor/combined_nominal/PC1-15/tensorqtl_nominal_PC1-15_combined.txt.gz"
af_file    <- file.path(FIG_DIR, "allele_harmonization", "check_A_tensorqtl_vs_vcf.txt")

lead_vars <- unique(sc$variant_id)
af_dt <- if (file.exists(af_file)) {
  fread(af_file)[variant_id %in% lead_vars, .(variant_id, alt_af = af_tqtl)]
} else data.table(variant_id = character(), alt_af = numeric())

missing_v <- setdiff(lead_vars, af_dt$variant_id)
if (length(missing_v) > 0) {
  cat(sprintf("Streaming tensorQTL af for %d lead variants...\n", length(missing_v)))
  hdr <- strsplit(system(sprintf("zcat %s | head -1", TQTL_FILE), intern = TRUE), "\t")[[1]]
  vl  <- tempfile(); writeLines(missing_v, vl)
  extra <- fread(cmd = sprintf(
    "zcat %s | awk -F'\\t' -v v=%d -v a=%d 'NR==FNR{k[$1];next} FNR>1 && ($v in k){print $v\"\\t\"$a}' %s -",
    TQTL_FILE, match("variant_id", hdr), match("af", hdr), vl),
    header = FALSE, col.names = c("variant_id", "alt_af"))
  af_dt <- rbind(af_dt, extra[, .(alt_af = mean(alt_af)), by = variant_id])
}
af_dt <- unique(af_dt, by = "variant_id")
sc <- merge(sc, af_dt, by = "variant_id", all.x = TRUE)
cat(sprintf("ALT AF available for %d / %d lead RxT eQTLs\n",
            uniqueN(sc[!is.na(alt_af), variant_id]), length(lead_vars)))

make_sc_af <- function(dt, xvar, xlab, title, label_top) {
  stat <- dt[, .(n = .N, rho = suppressWarnings(cor(get(xvar), deg_lfc, method = "spearman"))),
             by = tp_lab]
  stat[, facet := sprintf("%s (n = %d, \u03C1 = %.2f)", tp_lab, n, rho)]
  dt <- merge(dt, stat[, .(tp_lab, facet)], by = "tp_lab")
  dt[, facet := factor(facet, levels = stat[order(tp_lab), facet])]
  lab <- if (label_top) dt[order(-abs(deg_lfc))][, head(.SD, N_LABEL), by = facet] else dt[0]

  ggplot(dt, aes(x = .data[[xvar]], y = deg_lfc)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_point(aes(fill = alt_af, shape = deg_shape), size = 1.8,
               colour = "grey25", stroke = 0.2, alpha = 0.9) +
    geom_text_repel(data = lab, aes(label = gene_name), size = (FONT_SIZE_PT - 1) / .pt,
                    family = FONT_FAMILY, fontface = "italic", segment.size = 0.2,
                    min.segment.length = 0, max.overlaps = Inf, seed = 42) +
    facet_wrap(~ facet, nrow = 1) +
    scale_fill_viridis_c(option = "viridis", limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                         name = "ALT allele\nfrequency", na.value = "grey85") +
    scale_shape_manual(values = c("DEG at timepoint" = 21, "Not DEG at timepoint" = 24),
                       name = NULL, drop = FALSE) +
    labs(x = xlab, y = expression("DEG "*log[2]*"FC (mashr), same timepoint"), title = title) +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.position = "right",
          legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt")) +
    guides(fill  = guide_colourbar(order = 1, barheight = unit(20, "mm")),
           shape = guide_legend(override.aes = list(fill = "grey60", size = 2.5), order = 2))
}

for (xs in names(X_SPECS)) {
  spec <- X_SPECS[[xs]]
  for (cl in AF_CLASSES) {
    d <- if (cl == "All") copy(sc) else copy(sc[temporal_plot == cl])
    if (nrow(d) == 0) next
    ttl <- if (cl == "All") sprintf("RxT eGenes (n = %d)", uniqueN(d$gene_clean)) else
      sprintf("RxT eGenes \u2014 %s DEGs (n = %d)", cl, uniqueN(d$gene_clean))
    save_fig(make_sc_af(d, spec$var, spec$lab, ttl, label_top = cl != "All"),
             sprintf("RxT_scatter_%s_vs_DEG_%s_ALTAF", xs, cl),
             width = FIG_WIDTH, height = 3, dir = OUT_DIR)
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# 2c. eQTL Δ vs DEG Δ — change from 6h to 24h on both axes
#     x: rxt_diff = Δ6h − Δ24h       (eQTL MBP-response change, lead RxT eQTL)
#     y: z_lfc    = pm_T6 − pm_T24   (DEG log2FC change, mashr)
#     NOTE: z_lfc is a plain difference of posterior means, not a z-score.
# ══════════════════════════════════════════════════════════════════════════════

lead[, z_lfc := pm_T6 - pm_T24]

dd <- copy(lead)
dd[, temporal_plot := factor(temporal_plot, levels = names(COL_TEMP))]
setorder(dd, -temporal_plot)                               # "Not DEG" drawn first
rho_dd <- suppressWarnings(cor(dd$rxt_diff, dd$z_lfc, method = "spearman"))
lab_dd <- dd[temporal_plot != "Not DEG"][order(-abs(z_lfc))][1:min(.N, 8)]

p_dd <- ggplot(dd, aes(x = rxt_diff, y = z_lfc)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
  geom_point(aes(fill = temporal_plot), shape = 21, size = 1.9,
             colour = "grey25", stroke = 0.2, alpha = 0.9) +
  geom_text_repel(data = lab_dd, aes(label = gene_name), size = (FONT_SIZE_PT - 1) / .pt,
                  family = FONT_FAMILY, fontface = "italic", segment.size = 0.2,
                  min.segment.length = 0, max.overlaps = Inf, seed = 42) +
  scale_fill_manual(values = COL_TEMP, name = "DEG temporal class", drop = TRUE) +
  labs(x = "Lead RxT eQTL \u0394 change (\u03946h \u2212 \u039424h)",
       y = expression("DEG "*log[2]*"FC change (6h \u2212 24h)"),
       title = sprintf("RxT eGenes (n = %d, \u03C1 = %.2f)", nrow(dd), rho_dd)) +
  NATURE_THEME +
  theme(plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
        legend.position = "right",
        legend.key.size = unit(FONT_SIZE_PT * 0.5, "pt")) +
  guides(fill = guide_legend(override.aes = list(size = 2.5)))
save_fig(p_dd, "RxT_scatter_eQTLdeltachange_vs_DEGdelta", width = 4.2, height = 3, dir = OUT_DIR)

# ── Transient RxT DEGs only: blue points, gene counts per quadrant ───────────
tr <- lead[temporal_plot == "Transient"]
if (nrow(tr) > 0) {
  tr[, quadrant := fcase(rxt_diff > 0 & z_lfc > 0, "I",  rxt_diff < 0 & z_lfc > 0, "II",
                         rxt_diff < 0 & z_lfc < 0, "III", rxt_diff > 0 & z_lfc < 0, "IV")]
  qn <- merge(data.table(quadrant = c("I", "II", "III", "IV"),
                         x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
                         hjust = c(1.2, -0.2, -0.2, 1.2), vjust = c(1.5, 1.5, -0.6, -0.6)),
              tr[!is.na(quadrant), .N, by = quadrant], by = "quadrant", all.x = TRUE)
  qn[is.na(N), N := 0L]
  cat("\nTransient RxT DEGs per quadrant (x = eQTL Δ6h−Δ24h, y = DEG 6h−24h):\n")
  print(qn[, .(quadrant, N)])

  lab_tr <- if (nrow(tr) <= 15) tr else tr[order(-abs(z_lfc))][1:10]

  p_tr <- ggplot(tr, aes(x = rxt_diff, y = z_lfc)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_text(data = qn, aes(x = x, y = y, label = paste0("n = ", N),
                             hjust = hjust, vjust = vjust),
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, colour = "grey30",
              inherit.aes = FALSE) +
    geom_point(shape = 21, fill = OI$blue, colour = "grey20", stroke = 0.2, size = 2) +
    geom_text_repel(data = lab_tr, aes(label = gene_name), size = (FONT_SIZE_PT - 1) / .pt,
                    family = FONT_FAMILY, fontface = "italic", segment.size = 0.2,
                    min.segment.length = 0, max.overlaps = Inf, seed = 42) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = "Lead RxT eQTL \u0394 change (\u03946h \u2212 \u039424h)",
         y = expression("DEG "*log[2]*"FC change (6h \u2212 24h)"),
         title = sprintf("Transient RxT DEGs (n = %d)", nrow(tr))) +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"))
  save_fig(p_tr, "RxT_scatter_eQTLdeltachange_vs_DEGdelta_Transient",
           width = 3.4, height = 3, dir = OUT_DIR)
} else cat("\nNo Transient RxT DEGs\n")

# ── All RxT lead eQTLs: Δ6h vs Δ24h, Transient DEGs highlighted in blue ──────
all_lead <- rxt[, .SD[1], by = gene_clean]                 # rxt already sorted by lead score
all_lead <- merge(all_lead, deg[, .(gene_clean, temporal_plot)], by = "gene_clean", all.x = TRUE)
all_lead[is.na(gene_name) | gene_name == "", gene_name := gene_clean]
all_lead[, hl := fifelse(temporal_plot %in% "Transient", "Transient DEG", "Other")]
n_hl <- all_lead[hl == "Transient DEG", .N]
all_lead[, hl := factor(hl, levels = c("Other", "Transient DEG"),
                        labels = c(sprintf("Other RxT eGene (n = %d)", nrow(all_lead) - n_hl),
                                   sprintf("Transient DEG (n = %d)", n_hl)))]
setorder(all_lead, hl)                                     # blue drawn on top

lim_d <- max(abs(c(all_lead$delta_T6, all_lead$delta_T24))) * 1.05
p_d6d24 <- ggplot(all_lead, aes(x = delta_T6, y = delta_T24)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_point(aes(fill = hl), shape = 21, colour = "grey30", stroke = 0.2,
             size = 1.6, alpha = 0.9) +
  scale_fill_manual(values = setNames(c("grey80", OI$blue), levels(all_lead$hl)), name = NULL) +
  coord_equal(xlim = c(-lim_d, lim_d), ylim = c(-lim_d, lim_d)) +
  labs(x = "\u0394 eQTL effect at 6h (MBP \u2212 EtOH)",
       y = "\u0394 eQTL effect at 24h (MBP \u2212 EtOH)",
       title = sprintf("RxT eGenes, lead eQTL (n = %d)", nrow(all_lead))) +
  NATURE_THEME +
  theme(plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
        legend.position = "bottom",
        legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt")) +
  guides(fill = guide_legend(override.aes = list(size = 2.5)))
save_fig(p_d6d24, "RxT_lead_delta6_vs_delta24_TransientHighlight",
         width = 3.4, height = 3.6, dir = OUT_DIR)

fwrite(lead[, .(gene_clean, gene_name, variant_id, temporal_plot,
                delta_T6, delta_T24, rxt_diff, pm_T6, pm_T24, z_lfc, lfsr_T6, lfsr_T24)],
       file.path(OUT_DIR, "RxT_lead_eQTL_DEG_deltas.txt"), sep = "\t")

fwrite(sc, file.path(OUT_DIR, "RxT_lead_eQTL_vs_DEG_by_timepoint.txt"), sep = "\t")
cat("\nOutputs in:", OUT_DIR, "\n")
