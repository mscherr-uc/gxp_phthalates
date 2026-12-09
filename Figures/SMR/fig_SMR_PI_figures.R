#!/usr/bin/env Rscript
################################################################################
# fig_SMR_PI_figures.R
# SMR figures for the blood pressure traits (instrument selection unchanged).
#
#   1a  Unique SMR genes (SBP ∪ DBP ∪ PP) that are DEGs, by temporal category
#   1b  Unique SMR genes that are context eGenes, by RxT / Response
#   1c  Enrichment of SMR hits in each temporal category, per trait (forest)
#   1d  Enrichment of SMR hits in RxT / Response eGenes, per trait (forest)
#   2   MBP log2FC (x) vs TWAS z (y), DEGs only, coloured by temporal category
#   3   Context instruments (selection condition used only in the y calculation):
#         x = TWAS z × sign(log2FC)
#         y = risk-allele eQTL effect × sign(log2FC) × d   (d = +1 MBP, −1 Ctrl)
#       filled = DE at the instrument's timepoint
#   4   As 3, context DEGs at the instrument's timepoint only, coloured by
#       temporal category
#
# TWAS z: |z_GWAS| × sign(z_GWAS) × sign(β_sel), β_sel = eQTL effect in the
#   instrument's most significant condition (smallest LFSR; the SMR selection
#   condition). Exact GWAS instruments only for direction-based plots (2–4).
# log2FC (plot 2): DEGs only; if DE at both timepoints, the timepoint with the
#   larger |log2FC|. Plots 3–4 use the log2FC at the instrument's timepoint.
# SMR hit: SMR_ADJUST < 0.05. DEG: mashr LFSR < 0.05. Enrichment: Fisher,
#   background = all eGenes tested for that trait; unadjusted p.
#
# NOTE (plots 3–4): with the risk-allele y-axis, sign(x)·sign(y) = d, so
#   MBP-selected instruments fall in Groups 1/3 and Ctrl-selected in 2/4 by
#   construction. Y_MODE = "delta" uses Δ_risk = (β_MBP − β_Ctrl)·sign(z) at the
#   instrument's timepoint instead.
#
# Input: SMR_eGene_directionality_table.txt
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
OUT_DIR    <- file.path(FIG_DIR, "Response-SMR", "PI_figures")
SMR_ADJUST <- "bonferroni"      # "BH" or "bonferroni"
Y_MODE     <- "selected"        # "selected" (PI spec, risk-allele polarized) or "delta"
TRAITS     <- c("SBP", "DBP", "PP")
L          <- 0.05
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

TC_LEVELS <- c("Sustained", "Transient", "Delayed", "Opposite")
COL_TC  <- c("Sustained" = "#0072B2", "Transient" = "#E69F00", "Delayed" = "#009E73", "Opposite" = "#D55E00")
COL_CTX <- c("RxT" = "#CC79A7", "Response" = "#56B4E9")
SHAPE_TRAIT <- c(SBP = 21, DBP = 24, PP = 22)

bar_theme <- NATURE_THEME +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(colour = "black", face = "bold"),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        plot.title = element_text(size = FONT_SIZE_PT, face = "bold"))
box_theme <- NATURE_THEME +
  theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt"),
        plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40", hjust = 0))

# ══════════════════════════════════════════════════════════════════════════════
# DATA
# ══════════════════════════════════════════════════════════════════════════════

dt  <- fread(file.path(SMR_DIR, "SMR_eGene_directionality_table.txt"))
pre <- if (SMR_ADJUST == "BH") "smr_BH_" else "smr_bonf_"
dt[, ctx_class := fcase(egene_status == "RxT eGene", "RxT", egene_status == "Response eGene", "Response",
                        default = NA_character_)]
dt[!(temporal_class %in% TC_LEVELS), temporal_class := NA_character_]
dt[, is_DEG := is_DEG %in% TRUE]
for (cn in c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")) dt[selected_condition == cn, beta_sel := get(paste0("beta_", cn))]
dt[, sel_trt := fifelse(grepl("^MBP", selected_condition), "MBP-selected", "Ctrl-selected")]
dt[, sel_tp  := fifelse(grepl("T6$", selected_condition), "6h", "24h")]

# Per gene × trait
g <- rbindlist(lapply(TRAITS, function(tr) dt[!is.na(get(paste0("p_wald_", tr))), .(
  trait = tr, gene_clean, symbol, ctx_class, temporal_class, is_DEG, selected_condition, sel_trt, sel_tp,
  beta_sel, beta_EtOH_T6, beta_MBP_T6, beta_EtOH_T24, beta_MBP_T24,
  log2FC_6h, log2FC_24h, lfsr_DE_6h, lfsr_DE_24h,
  smr = get(paste0(pre, tr)) %in% TRUE, exact = get(paste0("gwas_status_", tr)) == "exact",
  z = get(paste0("gwas_z_", tr)))]))
g[, trait := factor(trait, levels = TRAITS)]
g[, z_twas := abs(z) * sign(z) * sign(beta_sel)]
hits <- g[smr == TRUE]
cat(sprintf("SMR hits (%s): %s | unique across traits: %d\n", SMR_ADJUST,
            paste(hits[, .N, by = trait][, sprintf("%s %d", trait, N)], collapse = ", "), uniqueN(hits$gene_clean)))

# ══════════════════════════════════════════════════════════════════════════════
# 0. TOTAL SMR HITS PER TRAIT (vertical): context / non-context × DEG / not DEG
#    Same segments and colours as the paper summary figure, bars turned upright.
# ══════════════════════════════════════════════════════════════════════════════

SEG0 <- c("Context eGene, DEG", "Context eGene, not DEG", "Non-context eGene, DEG", "Non-context eGene, not DEG")
COL_SEG0 <- c("Context eGene, DEG" = "#B5400B", "Context eGene, not DEG" = "#F4A97E",
              "Non-context eGene, DEG" = "#5B5B5B", "Non-context eGene, not DEG" = "#D4D4D4")
TXT_SEG0 <- c("Context eGene, DEG" = "#B5400B", "Context eGene, not DEG" = "#DE7A45",
              "Non-context eGene, DEG" = "white", "Non-context eGene, not DEG" = "black")
h0 <- copy(hits)[, segment := paste0(fifelse(!is.na(ctx_class), "Context eGene", "Non-context eGene"), ", ",
                                      fifelse(is_DEG, "DEG", "not DEG"))]
z0 <- merge(CJ(trait = factor(TRAITS, levels = TRAITS), segment = SEG0),
            h0[, .N, by = .(trait, segment)], by = c("trait", "segment"), all.x = TRUE)
z0[is.na(N), N := 0L]
z0[, segment := factor(segment, levels = SEG0)]
setorder(z0, trait, segment)
z0[, y_mid := cumsum(N) - N / 2, by = trait]
z0[, x_num := as.integer(trait)]
tot0 <- z0[, .(N = sum(N)), by = trait]
ymax0 <- max(tot0$N)
cat("\n0. SMR hits per trait:\n"); print(dcast(z0, trait ~ segment, value.var = "N")[, Total := rowSums(.SD), .SDcols = SEG0][])
fwrite(dcast(z0, trait ~ segment, value.var = "N"), file.path(OUT_DIR, "0_SMR_hits_per_trait.txt"), sep = "\t")

BAR_W0 <- 0.6
p0 <- ggplot(z0, aes(trait, N, fill = segment)) +
  geom_col(position = position_stack(reverse = TRUE), width = BAR_W0, colour = "white", linewidth = 0.35) +
  # non-context counts inside their segments
  geom_text(data = z0[grepl("^Non", segment) & N >= 0.06 * ymax0], aes(x = trait, y = y_mid, label = N, colour = segment),
            inherit.aes = FALSE, size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY) +
  # context counts beside their (thin) segments
  geom_text_repel(data = z0[grepl("^Context", segment) & N > 0],
                  aes(x = x_num + BAR_W0 / 2, y = y_mid, label = N, colour = segment), inherit.aes = FALSE,
                  nudge_x = 0.18, direction = "y", hjust = 0, size = (FONT_SIZE_PT - 0.5) / .pt,
                  family = FONT_FAMILY, fontface = "bold", box.padding = 0.08, point.padding = 0,
                  min.segment.length = 0, segment.size = 0.25, segment.colour = "grey50", seed = 1) +
  geom_text(data = tot0, aes(x = trait, y = N, label = N), inherit.aes = FALSE, vjust = -0.5,
            size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, fontface = "bold") +
  scale_fill_manual(values = COL_SEG0, name = NULL) +
  scale_colour_manual(values = TXT_SEG0, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = sprintf("SMR genes (%s < 0.05)", if (SMR_ADJUST == "BH") "FDR" else "Bonferroni p")) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  NATURE_THEME +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_text(colour = "black", face = "bold", size = FONT_SIZE_PT),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        legend.position = "bottom", legend.key.size = unit(FONT_SIZE_PT * 0.75, "pt"),
        legend.text = element_text(size = FONT_SIZE_PT - 0.5), legend.margin = margin(0, 0, 0, 0))
save_fig(p0, paste0("0_SMR_hits_per_trait_", SMR_ADJUST), width = 3.0, height = 3.2, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 1a / 1b. UNIQUE SMR GENES (any BP trait) BY CATEGORY
# ══════════════════════════════════════════════════════════════════════════════

u <- unique(hits[, .(gene_clean, temporal_class, is_DEG, ctx_class)])
a <- u[is_DEG == TRUE & !is.na(temporal_class), .N, by = temporal_class]
a <- merge(data.table(temporal_class = TC_LEVELS), a, all.x = TRUE)[is.na(N), N := 0L]
a[, temporal_class := factor(temporal_class, levels = rev(TC_LEVELS))]
b <- u[!is.na(ctx_class), .N, by = ctx_class]
b <- merge(data.table(ctx_class = names(COL_CTX)), b, all.x = TRUE)[is.na(N), N := 0L]
b[, ctx_class := factor(ctx_class, levels = rev(names(COL_CTX)))]
cat(sprintf("\nUnique SMR genes: %d | DEGs %d | context eGenes %d\n", nrow(u), u[is_DEG == TRUE, .N], u[!is.na(ctx_class), .N]))
print(a); print(b)
fwrite(rbind(a[, .(set = "DEG temporal class", category = temporal_class, n_unique_SMR_genes = N)],
             b[, .(set = "Context eGene", category = ctx_class, n_unique_SMR_genes = N)]),
       file.path(OUT_DIR, "1ab_unique_SMR_gene_counts.txt"), sep = "\t")

count_bar <- function(d, ycol, pal, title) {
  ggplot(d, aes(N, .data[[ycol]], fill = .data[[ycol]])) +
    geom_col(width = 0.65, colour = "black", linewidth = 0.25) +
    geom_text(aes(label = N), hjust = -0.25, size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    scale_fill_manual(values = pal, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = "SMR genes (unique across SBP, DBP, PP)", y = NULL, title = title) + bar_theme
}
p1a <- count_bar(a, "temporal_class", COL_TC, "SMR genes that are DEGs")
p1b <- count_bar(b, "ctx_class", COL_CTX, "SMR genes that are context eGenes")
save_fig(p1a, paste0("1a_SMR_genes_by_temporal_class_", SMR_ADJUST), width = 2.8, height = 1.6, dir = OUT_DIR)
save_fig(p1b, paste0("1b_SMR_genes_by_context_class_", SMR_ADJUST), width = 2.8, height = 1.1, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 1c / 1d. ENRICHMENT OF SMR HITS PER TRAIT (Fisher; background = tested eGenes)
# ══════════════════════════════════════════════════════════════════════════════

fisher_row <- function(x, y) {
  a1 <- sum(x & y); b1 <- sum(x & !y); c1 <- sum(!x & y); d1 <- sum(!x & !y)
  ft <- fisher.test(matrix(c(a1, b1, c1, d1), 2, byrow = TRUE))
  data.table(a = a1, b = b1, c = c1, d = d1, OR = unname(ft$estimate),
             lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value)
}
enr <- rbindlist(lapply(TRAITS, function(tr) {
  d <- g[trait == tr]
  rbind(rbindlist(lapply(TC_LEVELS, function(cl)
          cbind(data.table(trait = tr, set = "DEG temporal class", category = cl),
                fisher_row(d$temporal_class %in% cl, d$smr)))),
        rbindlist(lapply(names(COL_CTX), function(cl)
          cbind(data.table(trait = tr, set = "Context eGene", category = cl),
                fisher_row(d$ctx_class %in% cl, d$smr)))))
}))
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
enr[, report := sprintf("OR = %.2f (95%% CI %.2f\u2013%.2f), p = %s", OR, lo, hi, fmt_p(p))]
cat("\nEnrichment of SMR hits (category vs all other tested eGenes):\n")
print(enr[, .(trait, set, category, a, b, report)])
fwrite(enr, file.path(OUT_DIR, "1cd_enrichment_per_trait.txt"), sep = "\t")

LMAX <- 3
forest_trait <- function(d, levels_cat, title) {
  d <- copy(d)
  d[, `:=`(lor = pmin(pmax(log2(OR), -LMAX), LMAX), llo = pmin(pmax(log2(lo), -LMAX), LMAX),
           lhi = pmin(pmax(log2(hi), -LMAX), LMAX),
           stars = fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = ""),
           category = factor(category, levels = rev(levels_cat)), trait = factor(trait, levels = TRAITS))]
  dg <- position_dodge(width = 0.65)
  ggplot(d, aes(lor, category, shape = trait, group = trait)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
    geom_errorbar(aes(xmin = llo, xmax = lhi), width = 0.2, linewidth = 0.45, orientation = "y", position = dg) +
    geom_point(size = 2, fill = "white", position = dg) +
    geom_text(aes(x = LMAX + 0.2, label = stars), hjust = 0, position = dg,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    scale_shape_manual(values = SHAPE_TRAIT, name = NULL) +
    scale_x_continuous(limits = c(-LMAX, LMAX + 0.8), breaks = seq(-LMAX, LMAX, 1)) +
    labs(x = "\u2190 Depleted   log2 odds ratio of SMR hit (95% CI)   Enriched \u2192", y = NULL, title = title,
         caption = "Fisher's exact test vs all other tested eGenes; * p < 0.05, ** p < 0.01, *** p < 0.001 (unadjusted)") +
    coord_cartesian(clip = "off") + bar_theme +
    theme(legend.position = "top", plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
}
p1c <- forest_trait(enr[set == "DEG temporal class"], TC_LEVELS, "SMR hits among DEGs by temporal category")
p1d <- forest_trait(enr[set == "Context eGene"], names(COL_CTX), "SMR hits among context eGenes")
save_fig(p1c, paste0("1c_enrichment_temporal_class_", SMR_ADJUST), width = 3.6, height = 2.4, dir = OUT_DIR)
save_fig(p1d, paste0("1d_enrichment_context_class_", SMR_ADJUST), width = 3.6, height = 1.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 2. MBP log2FC vs TWAS z — DEGs only, coloured by temporal category
# ══════════════════════════════════════════════════════════════════════════════

d2 <- hits[exact == TRUE & is_DEG == TRUE & !is.na(temporal_class)]
d2[, `:=`(de6 = lfsr_DE_6h < L, de24 = lfsr_DE_24h < L)]
d2[, lfc_plot := fcase(de6 & de24, fifelse(abs(log2FC_6h) >= abs(log2FC_24h), log2FC_6h, log2FC_24h),
                       de6, log2FC_6h, de24, log2FC_24h)]
d2[, temporal_class := factor(temporal_class, levels = TC_LEVELS)]
t2 <- d2[, {
  ft <- fisher.test(table(factor(lfc_plot > 0, levels = c(TRUE, FALSE)), factor(z_twas > 0, levels = c(TRUE, FALSE))))
  k <- sum(sign(lfc_plot) == sign(z_twas))
  .(n = .N, concordant = k, discordant = .N - k, OR = unname(ft$estimate), lo = ft$conf.int[1],
    hi = ft$conf.int[2], p = ft$p.value)
}, by = trait][order(trait)]
t2[, report := sprintf("OR = %.2f (95%% CI %.2f\u2013%.2f), p = %s", OR, lo, hi, fmt_p(p))]
cat("\nPlot 2 — concordance of MBP log2FC with TWAS direction (DEGs):\n"); print(t2[, .(trait, n, concordant, discordant, report)])
fwrite(t2, file.path(OUT_DIR, "2_concordance_DEGs.txt"), sep = "\t")
fwrite(d2[, .(trait, symbol, temporal_class, lfc_plot, z_twas, selected_condition)],
       file.path(OUT_DIR, "2_points.txt"), sep = "\t")
p2 <- ggplot(d2, aes(lfc_plot, z_twas, fill = temporal_class)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_point(shape = 21, colour = "black", stroke = 0.2, size = 1.8, alpha = 0.9) +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_TC, name = "DEG temporal\ncategory", drop = FALSE) +
  labs(x = expression("MBP "*log[2]*"FC (larger-magnitude timepoint)"),
       y = "TWAS z (most significant condition)",
       caption = "SMR DEGs with exact instruments. Upper-right / lower-left: MBP shifts expression in the BP-raising direction.") +
  box_theme + theme(legend.position = "right") +
  guides(fill = guide_legend(override.aes = list(size = 2.5)))
save_fig(p2, paste0("2_lfc_vs_twas_DEGs_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 3 / 4. CONTEXT INSTRUMENTS BY SELECTION CONDITION
# ══════════════════════════════════════════════════════════════════════════════

d3 <- hits[exact == TRUE & !is.na(ctx_class)]
d3[, `:=`(lfc_tp = fifelse(sel_tp == "6h", log2FC_6h, log2FC_24h),
          de_tp  = fifelse(sel_tp == "6h", lfsr_DE_6h, lfsr_DE_24h) < L,
          dsel   = fifelse(sel_trt == "MBP-selected", 1, -1))]
d3 <- d3[!is.na(lfc_tp) & lfc_tp != 0]
d3[, delta_tp := fifelse(sel_tp == "6h", beta_MBP_T6 - beta_EtOH_T6, beta_MBP_T24 - beta_EtOH_T24)]
d3[, x := z_twas * sign(lfc_tp)]
d3[, y := if (Y_MODE == "delta") delta_tp * sign(z) * sign(lfc_tp)
          else beta_sel * sign(z) * sign(lfc_tp) * dsel]
d3[, group := fcase(x > 0 & y > 0, "Group 1", x > 0 & y < 0, "Group 2", x < 0 & y < 0, "Group 3", x < 0 & y > 0, "Group 4")]
d3[, `:=`(sel_trt = factor(sel_trt, levels = c("Ctrl-selected", "MBP-selected")),
          ctx_class = factor(ctx_class, levels = names(COL_CTX)),
          temporal_class = factor(temporal_class, levels = TC_LEVELS))]
cat(sprintf("\nPlot 3 — context instruments (%s y-axis): %d points\n", Y_MODE, nrow(d3)))
print(dcast(d3[, .N, by = .(trait, group)], trait ~ group, value.var = "N", fill = 0))
fwrite(d3[, .(trait, symbol, ctx_class, selected_condition, sel_trt, sel_tp, z, z_twas, beta_sel, delta_tp,
              lfc_tp, de_tp, temporal_class, x, y, group)], file.path(OUT_DIR, "34_context_points.txt"), sep = "\t")

quad_labs <- function(d, by) {
  e <- d[, .(xm = max(abs(x)) * 1.15, ym = max(abs(y)) * 1.15), by = by]
  e[, .(x = c(xm / 2, -xm / 2, -xm / 2, xm / 2), y = c(ym / 2, ym / 2, -ym / 2, -ym / 2),
        lab = c("Group 1", "Group 4", "Group 3", "Group 2")), by = by]
}
ylab3 <- if (Y_MODE == "delta") "Risk-allele reQTL effect (\u0394) \u00D7 sign(log2FC)" else
  "Risk-allele eQTL effect \u00D7 sign(log2FC) \u00D7 d"
cap3 <- paste0("x = TWAS z \u00D7 sign(log2FC at the instrument's timepoint). ",
               if (Y_MODE == "delta") "y uses \u0394 = \u03B2MBP \u2212 \u03B2Ctrl." else "d = +1 MBP-selected, \u22121 Ctrl-selected.")

# Colour: DEG (either timepoint) → its temporal category; not a DEG → grey.
# P3_DE_RULE = "instrument_tp" colours only genes DE at the instrument's timepoint.
P3_DE_RULE <- "any"                                                     # "any" or "instrument_tp"
COL_P3 <- c(COL_TC, "Not DE" = "grey70")
TXT_P3 <- c(COL_TC, "Not DE" = "grey55")
d3[, col_key := factor(fifelse(!is.na(temporal_class) & (P3_DE_RULE == "any" | de_tp),
                               as.character(temporal_class), "Not DE"), levels = names(COL_P3))]
setorder(d3, -col_key)                                                  # grey drawn first, DEGs on top
p3 <- ggplot(d3, aes(x, y)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_text(data = quad_labs(d3, "trait"), aes(x = x, y = y, label = lab), inherit.aes = FALSE,
            size = (FONT_SIZE_PT) / .pt, family = FONT_FAMILY, colour = "grey60") +
  geom_point(aes(fill = col_key), shape = 21, colour = "black", stroke = 0.3, size = 2.2) +
  geom_label_repel(aes(label = symbol, colour = col_key), fill = "white", size = (FONT_SIZE_PT - 1) / .pt,
                   family = FONT_FAMILY, label.size = 0.2, label.padding = unit(0.1, "lines"),
                   segment.size = 0.2, min.segment.length = 0, max.overlaps = Inf, seed = 42, show.legend = FALSE) +
  facet_wrap(~ trait, nrow = 1, scales = "free") +
  scale_fill_manual(values = COL_P3, name = "DEG temporal\ncategory", drop = FALSE) +
  scale_colour_manual(values = TXT_P3, guide = "none") +
  labs(x = "TWAS z \u00D7 sign(MBP log2FC)", y = ylab3,
       caption = paste0(cap3, "\nColoured by DEG temporal category; grey: not a DEG.")) +
  box_theme + theme(legend.position = "right") + guides(fill = guide_legend(override.aes = list(size = 2.5)))
save_fig(p3, paste0("3_context_", Y_MODE, "_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

d4 <- d3[de_tp == TRUE & !is.na(temporal_class)]
if (nrow(d4)) {
  p4 <- ggplot(d4, aes(x, y)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_text(data = quad_labs(d4, "trait"), aes(x = x, y = y, label = lab), inherit.aes = FALSE,
              size = (FONT_SIZE_PT) / .pt, family = FONT_FAMILY, colour = "grey60") +
    geom_point(aes(fill = temporal_class), shape = 21, colour = "black", stroke = 0.3, size = 2.3) +
    geom_label_repel(aes(label = symbol, colour = temporal_class), fill = "white", size = (FONT_SIZE_PT - 1) / .pt,
                     family = FONT_FAMILY, label.size = 0.2, label.padding = unit(0.1, "lines"),
                     segment.size = 0.2, min.segment.length = 0, max.overlaps = Inf, seed = 42, show.legend = FALSE) +
    facet_wrap(~ trait, nrow = 1, scales = "free") +
    scale_fill_manual(values = COL_TC, name = "DEG temporal\ncategory", drop = FALSE) +
    scale_colour_manual(values = COL_TC, guide = "none") +
    labs(x = "TWAS z \u00D7 sign(MBP log2FC)", y = ylab3,
         caption = paste0(cap3, "\nContext eGenes that are DE at the instrument's timepoint.")) +
    box_theme + theme(legend.position = "right") + guides(fill = guide_legend(override.aes = list(size = 2.5)))
  save_fig(p4, paste0("4_context_DEGs_", Y_MODE, "_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)
} else cat("Plot 4: no context instruments that are DE at the instrument's timepoint\n")

cat("\nOutputs in:", OUT_DIR, "\n")
