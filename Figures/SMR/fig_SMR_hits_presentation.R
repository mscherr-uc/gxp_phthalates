#!/usr/bin/env Rscript
################################################################################
# fig_SMR_hits_presentation.R
# Presentation figure: SMR hits per BP trait, horizontal stacked bars.
#   Segments (left → right):
#     Non-context eGenes  — Other eGenes, not DEG
#     Non-context DEGs    — Other eGenes, DEG
#     Context eGenes      — RxT + Response eGenes (DEG or not)
# Prints the number of unique DEG and context SMR hits across all 3 traits.
#
# SMR hit: Wald p adjusted within trait (SMR_ADJUST) < 0.05.
# DEG (mashr): LFSR < 0.05 at 6h or 24h.
# Requires: source("00_config_and_load.R"), merged
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
SMR_ADJUST <- "BH"            # or "bonferroni"
SIG        <- 0.05
LFSR_SIG   <- 0.05
TRAITS     <- c(SBP = "Systolic BP", DBP = "Diastolic BP", PP = "Pulse pressure")
TEXT_PT    <- 16              # presentation text size
FIG_W      <- 10
FIG_H      <- 3.8

SEG_LEVELS <- c("Non-context eGene", "Non-context DEG", "Context eGene (RxT + Response)")
COL_SEG    <- c("Non-context eGene" = "grey75",
                "Non-context DEG"   = OI$green,
                "Context eGene (RxT + Response)" = OI$vermil)
TEXT_COL   <- c("Non-context eGene" = "black", "Non-context DEG" = "white",
                "Context eGene (RxT + Response)" = "white")

# ── SMR hits (one row per gene × trait) ──────────────────────────────────────
RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")   # all traits (BP + thrombosis/CAD)
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
mr <- fread(RES_FILE)
g  <- unique(mr[condition == selected_condition & !is.na(p_wald),
                .(trait, gene_id, sel_category, p_wald)])
g[, gene_clean := sub("\\..*", "", gene_id)]
g[, smr := p.adjust(p_wald, SMR_ADJUST) < SIG, by = trait]
deg_genes <- merged[(lfsr_T6 < LFSR_SIG) | (lfsr_T24 < LFSR_SIG), unique(gene_clean)]
g[, is_DEG := gene_clean %in% deg_genes]
g[, is_ctx := sel_category %in% c("RxT eGene", "Response eGene")]
g[, segment := fcase(is_ctx, SEG_LEVELS[3], is_DEG, SEG_LEVELS[2], default = SEG_LEVELS[1])]
hits <- g[smr == TRUE]

# ── Counts per trait × segment ───────────────────────────────────────────────
bar <- hits[, .N, by = .(trait, segment)]
bar <- merge(CJ(trait = names(TRAITS), segment = SEG_LEVELS), bar,
             by = c("trait", "segment"), all.x = TRUE)
bar[is.na(N), N := 0L]
bar[, segment := factor(segment, levels = SEG_LEVELS)]
bar[, trait_lab := factor(TRAITS[trait], levels = rev(TRAITS))]
tot <- bar[, .(N = sum(N)), by = trait_lab]

cat(sprintf("SMR hits (Wald %s < %.2f) per trait:\n", SMR_ADJUST, SIG))
print(dcast(bar, trait ~ segment, value.var = "N")[, Total := rowSums(.SD), .SDcols = SEG_LEVELS][])

# ── Unique genes across all 3 traits ─────────────────────────────────────────
u <- hits[, .(is_DEG = is_DEG[1], is_ctx = is_ctx[1]), by = gene_clean]
cat("\nUnique SMR-hit genes across SBP, DBP and PP:\n")
cat(sprintf("  All SMR hits:            %d\n", nrow(u)))
cat(sprintf("  DEGs (any category):     %d\n", u[is_DEG == TRUE, .N]))
cat(sprintf("    Non-context DEGs:      %d\n", u[is_DEG == TRUE & is_ctx == FALSE, .N]))
cat(sprintf("    Context DEGs:          %d\n", u[is_DEG == TRUE & is_ctx == TRUE, .N]))
cat(sprintf("  Context eGenes:          %d\n", u[is_ctx == TRUE, .N]))

# ── Plot ─────────────────────────────────────────────────────────────────────
x_max <- max(tot$N)
p <- ggplot(bar, aes(x = N, y = trait_lab, fill = segment)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.65,
           colour = "black", linewidth = 0.4) +
  geom_text(aes(label = ifelse(N >= 0.04 * x_max, N, ""), colour = segment),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            size = (TEXT_PT - 2) / .pt, fontface = "bold", family = FONT_FAMILY,
            show.legend = FALSE) +
  geom_text(data = tot, aes(x = N, y = trait_lab, label = N), inherit.aes = FALSE,
            hjust = -0.25, size = TEXT_PT / .pt, fontface = "bold", family = FONT_FAMILY) +
  scale_fill_manual(values = COL_SEG, name = NULL) +
  scale_colour_manual(values = TEXT_COL, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = sprintf("SMR hits (Wald %s < %.2f)",
                   if (SMR_ADJUST == "BH") "FDR" else "Bonferroni p", SIG), y = NULL) +
  NATURE_THEME +
  theme(text            = element_text(size = TEXT_PT, family = FONT_FAMILY),
        axis.text.y     = element_text(size = TEXT_PT, face = "bold", colour = "black"),
        axis.text.x     = element_text(size = TEXT_PT - 2, colour = "black"),
        axis.title.x    = element_text(size = TEXT_PT, margin = margin(t = 6)),
        axis.line       = element_line(linewidth = 0.5),
        axis.ticks      = element_line(linewidth = 0.5),
        legend.position = "bottom",
        legend.text     = element_text(size = TEXT_PT - 2),
        legend.key.size = unit(TEXT_PT * 0.8, "pt"),
        plot.margin     = margin(10, 20, 10, 10))

save_fig(p, paste0("SMR_hits_presentation_", SMR_ADJUST), width = FIG_W, height = FIG_H,
         dir = file.path(FIG_DIR, "Response-SMR"))
