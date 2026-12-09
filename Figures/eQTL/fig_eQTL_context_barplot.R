################################################################################
# fig_eQTL_context_barplot.R
# Horizontal bar plot of eQTL and eGene counts per context category
# (log10 x-axis). Category = fill colour; eQTLs = solid, eGenes = striped.
#
# Categories are mutually exclusive, priority RxT first (same as the gene-level
# priority in the classification block):
#   RxT             — RxT eQTL / eGene
#   Response & Time — response AND time, not RxT
#   Response        — response only (either timepoint)
#   Time            — time only (either treatment)
# eQTLs are classified per variant–gene pair; eGenes per gene set, so an eGene
# is "Response & Time" if it has a response eQTL and a time eQTL (these can be
# different variants).
#
# Requires: the eQTL classification block already run in this session
#           (resp, time_qtls, time_genes, rxt_qtls, rxt_genes, gene_class_dt)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggpattern)
})

TEXT_PT <- FONT_SIZE_PT   # set to ~16 for the poster version
BAR_W   <- 0.8

# Category colours (from TITLE_COL). Time is not in the supplied palette —
# placeholder purple, change as needed.
COL_CONTEXT <- c(
  "Time"            = "#8E7CC3",
  "Response"        = "#4A7FB5",
  "Response & Time" = "#5EA664",
  "RxT"             = "#C46B6B"
)
CONTEXT_ORDER <- names(COL_CONTEXT)   # top → bottom

# ══════════════════════════════════════════════════════════════════════════════
# 1. MUTUALLY EXCLUSIVE CONTEXT CATEGORIES
# ══════════════════════════════════════════════════════════════════════════════

response_qtls  <- union(resp$T6$response_qtls,  resp$T24$response_qtls)
response_genes <- union(resp$T6$response_genes, resp$T24$response_genes)

classify_context <- function(ids, resp_set, time_set, rxt_set) {
  in_r <- ids %in% resp_set
  in_t <- ids %in% time_set
  in_x <- ids %in% rxt_set
  fcase(in_x,         "RxT",
        in_r & in_t,  "Response & Time",
        in_r,         "Response",
        in_t,         "Time",
        default = NA_character_)
}

qtl_ids  <- unique(c(response_qtls,  time_qtls,  rxt_qtls))
gene_ids <- unique(c(response_genes, time_genes, rxt_genes))

ctx_dt <- rbind(
  data.table(level   = "eQTLs",
             context = classify_context(qtl_ids, response_qtls, time_qtls, rxt_qtls)),
  data.table(level   = "eGenes",
             context = classify_context(gene_ids, response_genes, time_genes, rxt_genes))
)
ctx_counts <- ctx_dt[!is.na(context), .N, by = .(level, context)]

# Fill in any empty categories so both bars are always drawn/labelled
ctx_counts <- merge(CJ(level = c("eQTLs", "eGenes"), context = CONTEXT_ORDER),
                    ctx_counts, by = c("level", "context"), all.x = TRUE)
ctx_counts[is.na(N), N := 0L]

cat("\nContext category counts:\n")
print(dcast(ctx_counts, context ~ level, value.var = "N")[
  match(CONTEXT_ORDER, context)])

# Sanity check against the gene-level classes from the classification block
cat(sprintf("\nCheck vs gene_class_dt — RxT: %d vs %d | Response/Time: %d vs %d\n",
            ctx_counts[level == "eGenes" & context == "RxT", N],
            gene_class_dt[eqtl_class == "RxT", .N],
            ctx_counts[level == "eGenes" & context != "RxT", sum(N)],
            gene_class_dt[eqtl_class == "Response/Time", .N]))

# ══════════════════════════════════════════════════════════════════════════════
# 2. PLOT
# ══════════════════════════════════════════════════════════════════════════════

plot_dt <- ctx_counts[N > 0]   # zero can't be drawn on a log axis
plot_dt[, context := factor(context, levels = rev(CONTEXT_ORDER))]
# With horizontal dodging the first level sits lower: eQTLs above, eGenes below
plot_dt[, level := factor(level, levels = c("eGenes", "eQTLs"))]

dodge <- position_dodge(width = BAR_W)

p_ctx <- ggplot(plot_dt, aes(x = N, y = context, group = level)) +
  geom_col_pattern(
    aes(fill = context, pattern = level),
    position        = dodge,
    width           = BAR_W * 0.95,
    colour          = "black",
    linewidth       = 0.3,
    pattern_fill    = "white",
    pattern_colour  = NA,
    pattern_density = 0.35,
    pattern_spacing = 0.02,
    pattern_angle   = 45
  ) +
  geom_text(
    aes(label = format(N, big.mark = ",")),
    position = dodge, hjust = -0.15,
    size = (TEXT_PT - 1) / .pt, family = FONT_FAMILY
  ) +
  scale_fill_manual(values = COL_CONTEXT, guide = "none") +
  scale_pattern_manual(
    values = c(eQTLs = "none", eGenes = "stripe"),
    breaks = c("eQTLs", "eGenes"), name = NULL
  ) +
  scale_x_log10(
    limits = c(1, NA),
    breaks = 10^(0:7),
    labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE),
    expand = expansion(mult = c(0, 0.12))
  ) +
  annotation_logticks(sides = "b", linewidth = 0.3,
                      short = unit(0.5, "mm"), mid = unit(1, "mm"),
                      long = unit(1.5, "mm")) +
  guides(pattern = guide_legend(
    override.aes = list(fill = "grey70", pattern_fill = "white"))) +
  labs(x = "Count (log scale)", y = NULL) +
  NATURE_THEME +
  theme(
    text            = element_text(size = TEXT_PT, family = FONT_FAMILY),
    axis.text.x     = element_text(size = TEXT_PT - 1, colour = "black"),
    axis.text.y     = element_text(size = TEXT_PT, face = "bold",
                                   colour = COL_CONTEXT[levels(plot_dt$context)]),
    legend.position = "top",
    legend.text     = element_text(size = TEXT_PT - 1),
    legend.key.size = unit(TEXT_PT * 0.6, "pt")
  )

save_fig(p_ctx, "eQTL_context_barplot", width = 4, height = 2.8)

fwrite(dcast(ctx_counts, context ~ level, value.var = "N"),
       file.path(FIG_DIR, "eQTL_context_counts.txt"), sep = "\t")
cat("Saved: eQTL_context_counts.txt\n")
