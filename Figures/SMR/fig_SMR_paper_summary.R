#!/usr/bin/env Rscript
################################################################################
# fig_SMR_paper_summary.R
# Paper figure — SMR with LFSR-selected instruments (Response-SMR), all traits.
#   (a) SMR genes per trait, split by context eGene (RxT + Response) and DEG
#       status. Hue = context vs non-context; darker shade = DEG.
#       Blood pressure and thrombosis/CAD are drawn as two stacked panels with
#       independent x-axes (hit counts differ ~30-fold).
#   (b) Odds of being an SMR hit for context eGenes and for DEGs, per trait
#       (Fisher 2×2; background = all eGenes tested for that trait; stars =
#       unadjusted p). ORs / CIs of 0 or ∞ are drawn at the axis limit.
#
# SMR hit: Wald p adjusted within trait (SMR_ADJUST) < 0.05.
# Context eGene: RxT or Response eGene. DEG (mashr): LFSR < 0.05 at 6h or 24h.
#
# Requires: source("00_config_and_load.R"), merged
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(ggrepel) })
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
RESULTS    <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")
OUT_DIR    <- file.path(FIG_DIR, "Response-SMR", "paper")
SMR_ADJUST <- "BH"          # "BH" or "bonferroni"
SIG        <- 0.05
LFSR_SIG   <- 0.05
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Trait names in the results → display labels, in plotting order, by group
TRAIT_GROUPS <- list(
  "Blood pressure"   = c(SBP = "SBP", DBP = "DBP", PP = "PP"),
  "Thrombosis & CAD" = c(VTE = "VTE (Cell Genomics)", thrombosis = "VTE (Science)",
                         DVT = "DVT (Science)", CAD = "CAD"))
TRAIT_LABEL <- unlist(unname(TRAIT_GROUPS))
TRAIT_GROUP <- setNames(rep(names(TRAIT_GROUPS), lengths(TRAIT_GROUPS)), names(TRAIT_LABEL))
ADJ_LAB     <- if (SMR_ADJUST == "BH") "FDR" else "Bonferroni p"

SEG_LEVELS <- c("Context eGene, DEG", "Context eGene, not DEG",
                "Non-context eGene, DEG", "Non-context eGene, not DEG")
COL_SEG <- c("Context eGene, DEG" = "#B5400B", "Context eGene, not DEG" = "#F4A97E",
             "Non-context eGene, DEG" = "#5B5B5B", "Non-context eGene, not DEG" = "#D4D4D4")
TXT_SEG <- c("Non-context eGene, DEG" = "white", "Non-context eGene, not DEG" = "black")
LAB_CTX <- c("Context eGene, DEG" = "#B5400B", "Context eGene, not DEG" = "#DE7A45")
COL_FEAT <- c("Context eGenes" = "#D55E00", "DEGs" = "#4A4A4A")

clean_theme <- NATURE_THEME +
  theme(axis.line.y  = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y  = element_text(colour = "black", face = "bold", size = FONT_SIZE_PT),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        legend.text  = element_text(size = FONT_SIZE_PT - 0.5),
        plot.title   = element_text(size = FONT_SIZE_PT, face = "bold"),
        plot.margin  = margin(4, 8, 4, 4))

# ── One row per gene × trait ─────────────────────────────────────────────────
mr <- fread(RESULTS)
g  <- unique(mr[condition == selected_condition & !is.na(p_wald),
                .(trait, gene_id, sel_category, p_wald)], by = c("trait", "gene_id"))
missing_traits <- setdiff(names(TRAIT_LABEL), unique(g$trait))
if (length(missing_traits)) cat("Not in results (skipped):", paste(missing_traits, collapse = ", "), "\n")
g <- g[trait %in% names(TRAIT_LABEL)]
g[, gene_clean := sub("\\..*", "", gene_id)]
g[, smr := p.adjust(p_wald, SMR_ADJUST) < SIG, by = trait]
deg_genes <- merged[(lfsr_T6 < LFSR_SIG) | (lfsr_T24 < LFSR_SIG), unique(gene_clean)]
g[, is_DEG := gene_clean %in% deg_genes]
g[, is_ctx := sel_category %in% c("RxT eGene", "Response eGene")]
TRAITS <- intersect(names(TRAIT_LABEL), unique(g$trait))

# ══════════════════════════════════════════════════════════════════════════════
# (a) SMR genes per trait
# ══════════════════════════════════════════════════════════════════════════════

hits <- g[smr == TRUE]
hits[, segment := paste0(fifelse(is_ctx, "Context eGene", "Non-context eGene"), ", ",
                         fifelse(is_DEG, "DEG", "not DEG"))]
a <- merge(CJ(trait = TRAITS, segment = SEG_LEVELS),
           hits[, .N, by = .(trait, segment)], by = c("trait", "segment"), all.x = TRUE)
a[is.na(N), N := 0L]
a[, `:=`(segment = factor(segment, levels = SEG_LEVELS), group = TRAIT_GROUP[trait])]

tab_a <- dcast(a, trait ~ segment, value.var = "N")[, Total := rowSums(.SD), .SDcols = SEG_LEVELS][
  order(match(trait, TRAITS))]
cat(sprintf("(a) SMR genes (Wald %s < %.2f):\n", ADJ_LAB, SIG)); print(tab_a)
fwrite(tab_a, file.path(OUT_DIR, paste0("SMR_genes_by_trait_context_DEG_allTraits_", SMR_ADJUST, ".txt")), sep = "\t")
for (grp in names(TRAIT_GROUPS)) {
  u <- hits[trait %in% names(TRAIT_GROUPS[[grp]]), .(is_DEG = is_DEG[1], is_ctx = is_ctx[1]), by = gene_clean]
  cat(sprintf("%s — unique across traits: %d SMR genes | %d DEGs | %d context eGenes | %d context DEGs\n",
              grp, nrow(u), u[is_DEG == TRUE, .N], u[is_ctx == TRUE, .N], u[is_ctx & is_DEG, .N]))
}

BAR_W <- 0.6
make_a <- function(grp) {
  d <- copy(a[group == grp])
  lv <- rev(intersect(names(TRAIT_GROUPS[[grp]]), d$trait))
  d[, trait := factor(trait, levels = lv)]
  setorder(d, trait, segment)
  d[, x_mid := cumsum(N) - N / 2, by = trait]
  d[, y_num := as.integer(trait)]
  tot <- d[, .(N = sum(N)), by = trait]
  x_max <- max(tot$N, 1)
  d_in  <- d[!grepl("^Context", segment) & N >= 0.06 * x_max]
  d_ctx <- d[grepl("^Context", segment) & N > 0]
  ggplot(d, aes(x = N, y = trait, fill = segment)) +
    geom_col(position = position_stack(reverse = TRUE), width = BAR_W, colour = "white", linewidth = 0.35) +
    geom_text(data = d_in, aes(x = x_mid, y = trait, label = N, colour = segment), inherit.aes = FALSE,
              size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY) +
    geom_text_repel(data = d_ctx, aes(x = x_mid, y = y_num + BAR_W / 2, label = N, colour = segment),
                    inherit.aes = FALSE, nudge_y = 0.17, direction = "x",
                    size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY, fontface = "bold",
                    box.padding = 0.12, point.padding = 0, min.segment.length = 0,
                    segment.size = 0.25, segment.colour = "grey50", seed = 1) +
    geom_text(data = tot, aes(x = N, y = trait, label = N), inherit.aes = FALSE, hjust = -0.25,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, fontface = "bold") +
    scale_y_discrete(labels = TRAIT_LABEL) +
    scale_fill_manual(values = COL_SEG, name = NULL, drop = FALSE) +
    scale_colour_manual(values = c(TXT_SEG, LAB_CTX), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = NULL, title = grp) +
    clean_theme
}
groups_present <- names(TRAIT_GROUPS)[sapply(TRAIT_GROUPS, function(x) any(names(x) %in% TRAITS))]
p_a <- wrap_plots(lapply(groups_present, make_a), ncol = 1,
                  heights = sapply(groups_present, function(gg) sum(names(TRAIT_GROUPS[[gg]]) %in% TRAITS))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.key.size = unit(FONT_SIZE_PT * 0.75, "pt"))
p_a <- p_a & guides(fill = guide_legend(ncol = 2, byrow = TRUE))
p_a[[length(groups_present)]] <- p_a[[length(groups_present)]] +
  labs(x = sprintf("SMR genes (%s < %.2f)", ADJ_LAB, SIG))

# ══════════════════════════════════════════════════════════════════════════════
# (b) Odds of an SMR hit: context eGenes and DEGs
# ══════════════════════════════════════════════════════════════════════════════

fisher_row <- function(x, y) {
  a1 <- sum(x & y); b1 <- sum(x & !y); c1 <- sum(!x & y); d1 <- sum(!x & !y)
  ft <- fisher.test(matrix(c(a1, b1, c1, d1), 2, byrow = TRUE))
  data.table(a = a1, b = b1, c = c1, d = d1,
             pct_hit_in_group = 100 * a1 / (a1 + b1), pct_hit_other = 100 * c1 / (c1 + d1),
             OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2], p = ft$p.value)
}
b <- rbindlist(lapply(TRAITS, function(tr) {
  d <- g[trait == tr]
  rbind(cbind(data.table(trait = tr, feature = "Context eGenes"), fisher_row(d$is_ctx, d$smr)),
        cbind(data.table(trait = tr, feature = "DEGs"),           fisher_row(d$is_DEG, d$smr)))
}))
cat("\n(b) Odds of an SMR hit (Fisher, unadjusted p):\n")
print(b[, .(trait, feature, a, b, c, d, pct_hit_in_group = round(pct_hit_in_group, 2),
            pct_hit_other = round(pct_hit_other, 2), OR = round(OR, 2),
            CI_lo = round(CI_lo, 2), CI_hi = round(CI_hi, 2), p = signif(p, 3))])
fwrite(b, file.path(OUT_DIR, paste0("SMR_enrichment_context_DEG_allTraits_", SMR_ADJUST, ".txt")), sep = "\t")

X_LIM <- c(1/8, 8)
clamp <- function(x) pmin(pmax(x, X_LIM[1]), X_LIM[2])
bp <- copy(b)
bp[, `:=`(OR_p = clamp(OR), lo_p = clamp(CI_lo), hi_p = clamp(CI_hi),
          capped = OR <= X_LIM[1] | OR >= X_LIM[2] | !is.finite(OR))]
bp[, trait := factor(trait, levels = rev(TRAITS))]
bp[, feature := factor(feature, levels = names(COL_FEAT))]
bp[, stars := fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "")]
n_bp <- sum(names(TRAIT_GROUPS[["Blood pressure"]]) %in% TRAITS)

p_b <- ggplot(bp, aes(x = OR_p, y = trait, colour = feature)) +
  { if (n_bp > 0 && n_bp < length(TRAITS))
      geom_hline(yintercept = length(TRAITS) - n_bp + 0.5, linewidth = 0.25, colour = "grey80") } +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey55") +
  geom_errorbar(aes(xmin = lo_p, xmax = hi_p), width = 0.2, linewidth = 0.5, orientation = "y") +
  geom_point(aes(shape = capped), size = 2.1, fill = "white") +
  geom_text(aes(x = X_LIM[2] * 1.08, label = stars), hjust = 0, vjust = 0.75, colour = "grey15",
            size = (FONT_SIZE_PT + 1) / .pt, family = FONT_FAMILY) +
  facet_grid(feature ~ ., switch = "y") +
  scale_colour_manual(values = COL_FEAT, guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  scale_y_discrete(labels = TRAIT_LABEL) +
  scale_x_continuous(trans = "log2", breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8),
                     labels = c("1/8", "1/4", "1/2", "1", "2", "4", "8"),
                     limits = c(X_LIM[1], X_LIM[2] * 1.6)) +
  labs(x = "Odds ratio of SMR hit (95% CI)", y = NULL,
       caption = "* p < 0.05, ** p < 0.01, *** p < 0.001 (Fisher, unadjusted); open points at axis limit") +
  coord_cartesian(clip = "off") +
  clean_theme +
  theme(strip.placement = "outside", strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = FONT_SIZE_PT, colour = "black"),
        axis.text.y = element_text(face = "plain", size = FONT_SIZE_PT - 0.5),
        panel.spacing.y = unit(3, "mm"),
        plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))

# ── Assemble and save ────────────────────────────────────────────────────────
fig <- (wrap_elements(full = p_a) | p_b) + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PANEL_LABEL, face = "bold", family = FONT_FAMILY))
H <- 1.4 + 0.32 * length(TRAITS)
save_fig(fig, paste0("SMR_paper_summary_allTraits_", SMR_ADJUST), width = FIG_WIDTH, height = H, dir = OUT_DIR)
save_fig(p_a, paste0("SMR_paper_a_genes_allTraits_", SMR_ADJUST), width = 3.8, height = H, dir = OUT_DIR)
save_fig(p_b, paste0("SMR_paper_b_odds_allTraits_", SMR_ADJUST), width = 3.6, height = H, dir = OUT_DIR)
