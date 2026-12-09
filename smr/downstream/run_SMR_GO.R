#!/usr/bin/env Rscript
################################################################################
# run_SMR_GO.R
# GO Biological Process enrichment of SMR hit subsets, for both SMR-calling
# corrections (BH FDR and Bonferroni, each at 0.05).
#
# Gene sets (per trait, and pooled across traits as unique genes):
#   DEG SMR hits      — SMR hits that are DEGs (mashr LFSR < 0.05 at 6h or 24h)
#   Context SMR hits  — SMR hits that are RxT or Response eGenes
# Universe: eGenes tested in SMR for that trait (pooled: tested in any trait)
#   — the genes that could have been SMR hits.
# enrichGO (org.Hs.eg.db, ENSEMBL keys), BP, gene-set size 10–500.
# GO terms are reported with BH-adjusted p (standard for GO); terms with
# p.adjust < 0.05 are plotted. Unadjusted p is kept in the tables.
#
# Requires: source("00_config_and_load.R"), merged; clusterProfiler, org.Hs.eg.db
################################################################################

suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
  library(clusterProfiler); library(org.Hs.eg.db)
})
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
METHODS    <- c(BH = "BH", Bonferroni = "bonferroni")
SIG        <- 0.05
LFSR_SIG   <- 0.05
TRAITS     <- c("SBP", "DBP", "PP")
GO_PADJ    <- 0.05
MIN_GENES  <- 5          # skip a gene set smaller than this
TOP_N      <- 8          # terms per trait in the dot plot

OUT_DIR <- file.path(FIG_DIR, "Response-SMR", "GO")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── One row per gene × trait ─────────────────────────────────────────────────
RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")   # all traits (BP + thrombosis/CAD)
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
mr <- fread(RES_FILE)
g  <- unique(mr[condition == selected_condition & !is.na(p_wald),
                .(trait, gene_id, sel_category, p_wald)])
g[, gene_clean := sub("\\..*", "", gene_id)]
deg_genes <- merged[(lfsr_T6 < LFSR_SIG) | (lfsr_T24 < LFSR_SIG), unique(gene_clean)]
g[, is_DEG := gene_clean %in% deg_genes]
g[, is_ctx := sel_category %in% c("RxT eGene", "Response eGene")]

run_go <- function(genes, universe) {
  if (length(genes) < MIN_GENES) return(NULL)
  ego <- tryCatch(enrichGO(gene = genes, universe = universe, OrgDb = org.Hs.eg.db,
                           keyType = "ENSEMBL", ont = "BP", pAdjustMethod = "BH",
                           pvalueCutoff = 1, qvalueCutoff = 1,
                           minGSSize = 10, maxGSSize = 500, readable = TRUE),
                  error = function(e) NULL)
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  as.data.table(as.data.frame(ego))
}

# ── Run all combinations ─────────────────────────────────────────────────────
all_go <- list(); sizes <- list()
for (mname in names(METHODS)) {
  g[, smr := p.adjust(p_wald, METHODS[[mname]]) < SIG, by = trait]

  for (tr in c(TRAITS, "All traits")) {
    d <- if (tr == "All traits") {
      g[, .(smr = any(smr), is_DEG = is_DEG[1], is_ctx = is_ctx[1]), by = gene_clean]
    } else g[trait == tr]
    universe <- unique(d$gene_clean)

    SETS <- list("DEG SMR hits"     = d[smr & is_DEG, unique(gene_clean)],
                 "Context SMR hits" = d[smr & is_ctx, unique(gene_clean)])
    for (st in names(SETS)) {
      sizes[[length(sizes) + 1]] <- data.table(method = mname, trait = tr, set = st,
                                               n_genes = length(SETS[[st]]),
                                               n_universe = length(universe))
      cat(sprintf("  %-10s %-10s %-16s n = %4d ... ", mname, tr, st, length(SETS[[st]])))
      res <- run_go(SETS[[st]], universe)
      if (is.null(res)) { cat("no result\n"); next }
      cat(sprintf("%d terms at p.adjust < %.2f\n", res[p.adjust < GO_PADJ, .N], GO_PADJ))
      all_go[[length(all_go) + 1]] <- res[, `:=`(method = mname, trait = tr, set = st)]
    }
  }
}

size_tab <- rbindlist(sizes)
cat("\nGene-set sizes:\n"); print(dcast(size_tab, method + set ~ trait, value.var = "n_genes"))
fwrite(size_tab, file.path(OUT_DIR, "SMR_GO_gene_set_sizes.txt"), sep = "\t")

if (length(all_go) == 0) stop("No GO results for any gene set")
go <- rbindlist(all_go, fill = TRUE)
setcolorder(go, c("method", "trait", "set"))
fwrite(go, file.path(OUT_DIR, "SMR_GO_BP_all.txt"), sep = "\t")
fwrite(go[p.adjust < GO_PADJ], file.path(OUT_DIR, "SMR_GO_BP_significant.txt"), sep = "\t")
cat("\nSignificant terms (p.adjust < 0.05):\n")
print(dcast(go[p.adjust < GO_PADJ, .N, by = .(method, set, trait)],
            method + set ~ trait, value.var = "N", fill = 0))

# ── Dot plots: one per method × set; columns = trait; top terms per trait ────
for (mname in names(METHODS)) for (st in c("DEG SMR hits", "Context SMR hits")) {
  d <- go[method == mname & set == st & p.adjust < GO_PADJ]
  if (nrow(d) == 0) { cat(sprintf("  No significant terms: %s / %s\n", mname, st)); next }
  top_terms <- unique(d[order(p.adjust)][, head(.SD, TOP_N), by = trait]$Description)
  d <- go[method == mname & set == st & Description %in% top_terms]
  d[, trait := factor(trait, levels = c(TRAITS, "All traits"))]
  ord <- d[, .(best = min(p.adjust)), by = Description][order(-best)]$Description
  d[, Description := factor(Description, levels = ord)]
  d[, sig := p.adjust < GO_PADJ]

  p <- ggplot(d, aes(x = trait, y = Description)) +
    geom_point(aes(size = Count, colour = -log10(p.adjust), alpha = sig)) +
    scale_colour_viridis_c(option = "plasma", end = 0.9, direction = -1,
                           name = expression(-log[10]~"adj. p")) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.25), guide = "none") +
    scale_size_continuous(range = c(1.5, 5), name = "Genes") +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL,
         title = sprintf("GO BP: %s (SMR hits by %s < 0.05)", st, mname),
         caption = sprintf("Top %d terms per trait; faded = p.adjust \u2265 0.05", TOP_N)) +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT + 0.5, face = "bold"),
          plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"),
          axis.text.y = element_text(size = FONT_SIZE_PT - 0.5),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))
  save_fig(p, sprintf("SMR_GO_BP_%s_%s", gsub(" ", "", st), mname),
           width = FIG_WIDTH, height = 1.5 + 0.17 * length(top_terms), dir = OUT_DIR)
}

cat("\nOutputs in:", OUT_DIR, "\n")
