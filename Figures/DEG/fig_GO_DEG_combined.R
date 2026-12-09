#!/usr/bin/env Rscript
################################################################################
# fig_GO_DEG_combined.R
# One combined GO BP dot plot: rows = terms, columns = the 8 DEG gene sets
# (temporal class × Up/Down), from the rrvgo-reduced term list.
#
#   Dot size   = gene count
#   Dot colour = −log10 adjusted p (one scale for all sets)
#   Number     = fold enrichment, printed beside each dot
#   Black ring = term was selected (rrvgo top term) in that set
#
# Term SELECTION vs plotted DATA:
#   Selection — rrvgo-reduced results (GO_BP_all_rrvgo.txt): the top TOP_N
#     representative terms per gene set (p.adjust < 0.05). rrvgo only removes
#     redundant terms; it does not recompute any statistic.
#     If the file has a `parent` column, only parent terms (ID == parent) count.
#   Data — full GO results (GO_BP_all.txt): every selected term is plotted in
#     EVERY gene set where it appears, even if rrvgo dropped it there as
#     redundant — but only where p.adjust < 0.05. Empty = not significant.
#   SELECT_METHOD = "simplify_global" instead pools the significant terms of
#     ALL 8 gene sets and removes redundancy once across them, using the same
#     rule as clusterProfiler::simplify (Wang semantic similarity > SIM_CUTOFF;
#     keep the term with the smallest adj. p, here the best across sets). The
#     top TOP_N surviving terms per set are then selected.
# Rows are grouped by the first gene set where each term was selected.
#
# Requires: source("00_config_and_load.R")
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

SELECT_METHOD <- "rrvgo"             # "rrvgo" or "simplify_global"
SIM_CUTOFF    <- 0.7                 # simplify_global: semantic-similarity cutoff (Wang)
SELECT_PATH <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/figures/GO_BP_all_rrvgo.txt"  # rrvgo selection
DATA_PATH   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/figures/GO_BP_all.txt"        # plotted values
TOP_N      <- 6
PADJ_MAX   <- 0.05
WRAP_W     <- 50
SHOW_FE    <- TRUE      # print fold enrichment beside each dot
COL_CAP    <- 10        # colour scale capped at −log10 adj. p = 10 (shown as "≥10")

TC_LEVELS  <- c("Sustained", "Transient", "Delayed", "Opposite")
DIR_LEVELS <- c("Up", "Down")

# Parse gene set (temporal class × direction) from `source`
add_set <- function(x) {
  x[, set := sub("_GO_BP.*$", "", source)]
  x[, temporal := sub("_.*$", "", set)]
  x[temporal == "Reversed", temporal := "Opposite"]
  x[, direction := fcase(grepl("_up$", set, ignore.case = TRUE), "Up",
                         grepl("_down$", set, ignore.case = TRUE), "Down")]
  x <- x[temporal %in% TC_LEVELS & !is.na(direction)]
  x[, set_lab := paste(temporal, direction)]
  x
}
SET_LEVELS <- as.vector(t(outer(TC_LEVELS, DIR_LEVELS, paste)))

go_all <- add_set(fread(DATA_PATH))

if (SELECT_METHOD == "rrvgo") {
  # ── Selection: rrvgo representative terms ──────────────────────────────────
  rr <- fread(SELECT_PATH)
  cat("rrvgo file columns:", paste(names(rr), collapse = ", "), "\n")
  if (!"ID" %in% names(rr) && "go" %in% names(rr)) setnames(rr, "go", "ID")
  if ("parent" %in% names(rr)) {
    n0 <- nrow(rr); rr <- rr[ID == parent]
    cat(sprintf("Kept rrvgo parent terms: %d of %d rows\n", nrow(rr), n0))
  }
  pool <- add_set(rr)[p.adjust < PADJ_MAX]

} else if (SELECT_METHOD == "simplify_global") {
  # ── Selection: simplify across ALL gene sets at once ───────────────────────
  suppressPackageStartupMessages({ library(GOSemSim); library(org.Hs.eg.db) })
  sig_all <- go_all[p.adjust < PADJ_MAX]
  best <- sig_all[, .(best_padj = min(p.adjust)), by = ID][order(best_padj)]
  cat(sprintf("Significant terms pooled across sets: %d unique GO IDs\n", nrow(best)))
  sem <- godata(annoDb = "org.Hs.eg.db", ont = "BP", computeIC = FALSE)
  sim <- termSim(best$ID, best$ID, semData = sem, method = "Wang")
  sim[is.na(sim)] <- 0
  # Greedy, as in simplify(): walk from most to least significant; drop any
  # term too similar to one already kept
  keep <- character(0)
  for (id in best$ID) {
    if (length(keep) == 0 || max(sim[id, keep]) <= SIM_CUTOFF) keep <- c(keep, id)
  }
  cat(sprintf("After global simplify (Wang > %.2f): %d representative terms\n",
              SIM_CUTOFF, length(keep)))
  pool <- sig_all[ID %in% keep]
} else stop("Unknown SELECT_METHOD")

top <- pool[order(p.adjust)][, head(.SD, TOP_N), by = set_lab]
cat(sprintf("Selected (%s) terms per set:\n", SELECT_METHOD))
print(top[, .N, by = set_lab][order(match(set_lab, SET_LEVELS))])

# ── Data: full GO results for the selected terms, in every set ──────────────
d  <- go_all[ID %in% top$ID & p.adjust < PADJ_MAX]          # only significant cells are plotted
added <- d[!paste(ID, set_lab) %in% top[, paste(ID, set_lab)]]
cat(sprintf("Plotted cells (adj. p < %.2f): %d (%d selected + %d filled in from full GO results)\n",
            PADJ_MAX, nrow(d), nrow(d) - nrow(added), nrow(added)))

# Row order: block by the first set (in SET_LEVELS order) where the term is a
# top term, then by adjusted p within the block; first block at the top
wrap <- function(x) vapply(x, function(s) paste(strwrap(s, WRAP_W), collapse = "\n"), character(1))
home <- top[, .(home = min(match(set_lab, SET_LEVELS)), best = min(p.adjust)), by = .(ID, Description)]
setorder(home, -home, -best)
d <- merge(d[, !"Description"], home[, .(ID, Description)], by = "ID")   # one label per GO ID
d[, term := factor(wrap(Description), levels = unique(wrap(home$Description)))]
d[, selected := paste(ID, set_lab) %in% top[, paste(ID, set_lab)]]
d[, temporal  := factor(temporal, levels = TC_LEVELS)]
d[, direction := factor(direction, levels = DIR_LEVELS)]
d[, sig := p.adjust < PADJ_MAX]
d[, nlog_padj := -log10(p.adjust)]

short_sets <- top[, .N, by = set_lab][N < TOP_N][order(match(set_lab, SET_LEVELS)), set_lab]
short_note <- if (length(short_sets))
  sprintf("\n%s: fewer than %d significant non-redundant terms.",
          paste(short_sets, collapse = ", "), TOP_N) else ""

p <- ggplot(d, aes(x = direction, y = term)) +
  geom_point(aes(size = Count, fill = nlog_padj, colour = selected),
             shape = 21, stroke = 0.45) +
  { if (SHOW_FE) geom_text(aes(label = sprintf("%.1f", FoldEnrichment)),
                           nudge_x = 0.32, hjust = 0, size = (FONT_SIZE_PT - 2) / .pt,
                           family = FONT_FAMILY, colour = "grey25") } +
  facet_grid(. ~ temporal, scales = "free_x", space = "free_x") +
  scale_fill_viridis_c(option = "plasma", end = 0.9, direction = -1,
                       limits = c(min(d$nlog_padj), COL_CAP), oob = scales::squish,
                       breaks = pretty(c(min(d$nlog_padj), COL_CAP), n = 4),
                       labels = function(b) ifelse(b >= COL_CAP, paste0("\u2265", COL_CAP), b),
                       name = expression(-log[10]~"adj. p")) +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "transparent"), guide = "none") +
  scale_size_continuous(range = c(0.8, 3.5), name = "Genes") +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(x = NULL, y = NULL,
       caption = paste0("Black outline: term selected (", SELECT_METHOD, ") in that set. ",
                        if (SHOW_FE) "Numbers: fold enrichment. " else "",
                        "Only adj. p < 0.05 shown; empty = not significant.",
                        short_note)) +
  NATURE_THEME +
  theme(strip.background   = element_blank(),
        strip.text         = element_text(size = FONT_SIZE_PT, face = "bold"),
        axis.text.x        = element_text(size = FONT_SIZE_PT - 0.5, colour = "black"),
        axis.text.y        = element_text(size = FONT_SIZE_PT - 1, lineheight = 0.85, colour = "black"),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        panel.spacing.x    = unit(1.5, "mm"),
        panel.border       = element_rect(colour = "grey70", fill = NA, linewidth = 0.3),
        plot.caption       = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"),
        legend.position    = "right",
        legend.key.size    = unit(FONT_SIZE_PT * 0.6, "pt")) +
  guides(fill = guide_colourbar(order = 1, barheight = unit(28, "mm"), barwidth = unit(3, "mm")),
         size = guide_legend(order = 2))

n_terms <- uniqueN(d$term)
save_fig(p, paste0("GO_BP_DEG_temporal_combined_", SELECT_METHOD),
         width = FIG_WIDTH, height = 1 + 0.16 * n_terms)
cat(sprintf("Plotted %d unique terms\n", n_terms))

fwrite(d[order(term, match(set_lab, SET_LEVELS)),
         .(term = Description, set_lab, ID, selected_in_set = selected, Count,
           FoldEnrichment, p.adjust, sig, geneID)],
       file.path(FIG_DIR, paste0("GO_BP_DEG_temporal_combined_terms_", SELECT_METHOD, ".txt")), sep = "\t")
