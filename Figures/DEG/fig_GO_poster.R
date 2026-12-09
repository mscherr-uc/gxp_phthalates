#!/usr/bin/env Rscript
################################################################################
# fig_GO_poster.R
# Poster figure: selected GO BP terms per temporal category.
#   Rows:    Sustained, Transient, Delayed, Opposite (= Reversed)
#   Columns: category label | Upregulated | Downregulated
#   Each cell: 2 selected terms — dot colour = -log10(adjusted p),
#              dot size = gene count, term name beside the dot.
#   Colour and size scales are shared across every cell.
#
# Requires: source("00_config_and_load.R") already run in this session
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

GO_FILE <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/figures/GO_BP_all.txt"

# Selected terms per category × direction. Use GO IDs or exact Description
# text (either works). Order within each vector = top-to-bottom order.
SELECTED <- list(
  Sustained = list(
    Up   = c("GO:0000727",   # double-strand break repair via break-induced replication
             "GO:0140053"),  # mitochondrial gene expression
    Down = c("GO:0045785",   # positive regulation of cell adhesion
             "GO:0022604")), # regulation of cell morphogenesis
  Transient = list(
    Up   = c("GO:0006397",   # mRNA processing
             "GO:0044770"),  # cell cycle phase transition
    Down = c("GO:0001525",   # angiogenesis
             "GO:0035924")), # cellular response to VEGF stimulus
  Delayed = list(
    Up   = c("GO:0006091",   # generation of precursor metabolites and energy
             "GO:0033108"),  # mitochondrial respiratory chain complex assembly
    Down = c("GO:0001525",   # angiogenesis
             "GO:0030335")), # positive regulation of cell migration
  Reversed = list(
    Up   = c("GO:0036503",   # ERAD pathway
             "GO:0040029"),  # epigenetic regulation of gene expression
    Down = c("GO:0002181",   # cytoplasmic translation
             "GO:0042775"))  # mitochondrial ATP synthesis coupled electron transport
)

P_COL <- "p.adjust"   # switch to "pvalue" for nominal p

CAT_ORDER   <- c("Sustained", "Transient", "Delayed", "Reversed")
CAT_DISPLAY <- c(Sustained = "Sustained", Transient = "Transient",
                 Delayed = "Delayed", Reversed = "Opposite")
DIR_DISPLAY <- c(Up = "Upregulated", Down = "Downregulated")

POSTER_PT <- 16     # base text size (pt)
WRAP_W    <- 38     # characters per line for term names
GO_W      <- 12     # inches
GO_H      <- 8

# ══════════════════════════════════════════════════════════════════════════════
# 2. LOAD AND PARSE
# ══════════════════════════════════════════════════════════════════════════════

go <- fread(GO_FILE)

# source = e.g. "Delayed_Down_GO_BP.txt" → category + direction
go[, src := sub("_GO_BP.*$", "", source)]
go[, category  := sub("_.*$", "", src)]
go[, direction := fcase(grepl("_up$",   src, ignore.case = TRUE), "Up",
                        grepl("_down$", src, ignore.case = TRUE), "Down")]
go[, p_val := get(P_COL)]

cat("Terms per category × direction in file:\n")
print(dcast(go[, .N, by = .(category, direction)],
            category ~ direction, value.var = "N", fill = 0))

# ══════════════════════════════════════════════════════════════════════════════
# 3. PICK SELECTED TERMS
# ══════════════════════════════════════════════════════════════════════════════

sel_list <- list()
for (cat_name in CAT_ORDER) {
  for (dir in c("Up", "Down")) {
    terms <- SELECTED[[cat_name]][[dir]]
    pool  <- go[category == cat_name & direction == dir]
    for (k in seq_along(terms)) {
      hit <- pool[ID == terms[k] | Description == terms[k]]
      if (nrow(hit) == 0) {
        cat(sprintf("  NOT FOUND: %s / %s — '%s'\n", cat_name, dir, terms[k]))
        next
      }
      sel_list[[length(sel_list) + 1]] <- hit[1][, rank := k]
    }
    # Help with picking: show top candidates for any cell that is incomplete
    n_found <- sum(sapply(terms, function(t) any(pool$ID == t | pool$Description == t)))
    if (n_found < length(terms) && nrow(pool) > 0) {
      cat(sprintf("    Top terms available for %s / %s:\n", cat_name, dir))
      print(pool[order(p_val)][1:min(8, .N),
                 .(ID, Description, Count, p_val = signif(p_val, 2))])
    }
  }
}

sel <- rbindlist(sel_list)
if (nrow(sel) == 0) stop("No selected terms found — fill in SELECTED")

sel[, category  := factor(category,  levels = CAT_ORDER, labels = CAT_DISPLAY[CAT_ORDER])]
sel[, direction := factor(direction, levels = c("Up", "Down"),
                          labels = DIR_DISPLAY[c("Up", "Down")])]
sel[, neglog10p := -log10(p_val)]
sel[, term_wrapped := vapply(Description, function(s)
                               paste(strwrap(s, width = WRAP_W), collapse = "\n"),
                             character(1))]

cat("\nSelected terms:\n")
print(sel[order(category, direction, rank),
          .(category, direction, ID, Description, Count, p_val = signif(p_val, 2))])

# ══════════════════════════════════════════════════════════════════════════════
# 4. PLOT — table-style grid: category strips on the left, Up | Down columns
# ══════════════════════════════════════════════════════════════════════════════

N_PER_CELL <- max(lengths(unlist(SELECTED, recursive = FALSE)))

p_go <- ggplot(sel, aes(y = -rank)) +
  geom_point(aes(x = 0, size = Count, colour = neglog10p)) +
  geom_text(aes(x = 0.09, label = term_wrapped),
            hjust = 0, vjust = 0.5, lineheight = 0.9,
            size = (POSTER_PT - 2) / .pt, family = FONT_FAMILY) +
  facet_grid(category ~ direction, switch = "y", drop = FALSE) +
  scale_colour_viridis_c(option = "plasma", end = 0.9, direction = -1,
                         name = expression(-log[10]~"adj. p"),
                         limits = range(sel$neglog10p)) +
  scale_size_continuous(range = c(3, 11), limits = range(sel$Count),
                        name = "Gene count") +
  scale_x_continuous(limits = c(-0.06, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-N_PER_CELL - 0.6, -0.4), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  guides(colour = guide_colourbar(order = 1, barheight = unit(35, "mm"),
                                  barwidth = unit(5, "mm")),
         size   = guide_legend(order = 2)) +
  theme_void(base_family = FONT_FAMILY, base_size = POSTER_PT) +
  theme(
    strip.text.x       = element_text(size = POSTER_PT + 2, face = "bold",
                                      margin = margin(b = 6)),
    strip.text.y.left  = element_text(size = POSTER_PT + 1, face = "bold",
                                      angle = 0, hjust = 1,
                                      margin = margin(r = 8)),
    strip.placement    = "outside",
    panel.border       = element_rect(colour = "grey75", fill = NA, linewidth = 0.5),
    panel.spacing      = unit(2, "mm"),
    legend.position    = "right",
    legend.title       = element_text(size = POSTER_PT - 1),
    legend.text        = element_text(size = POSTER_PT - 3),
    legend.spacing.y   = unit(8, "mm"),
    plot.margin        = margin(10, 10, 10, 10)
  )

save_fig(p_go, "GO_BP_poster_selected", width = GO_W, height = GO_H)

fwrite(sel[order(category, direction, rank),
           .(category, direction, rank, ID, Description, Count,
             FoldEnrichment, pvalue, p.adjust, geneID)],
       file.path(FIG_DIR, "GO_BP_poster_selected_terms.txt"), sep = "\t")
cat("Saved: GO_BP_poster_selected_terms.txt\n")
