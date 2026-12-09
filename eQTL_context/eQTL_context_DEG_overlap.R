#!/usr/bin/env Rscript
################################################################################
# eQTL_context_DEG_overlap.R
# Overlap between context eGenes and DEGs at any timepoint (6h or 24h).
#
# eGene context (gene level, mutually exclusive — same rule as the context bar
# plot): RxT > Response & Time > Response > Time.
# DEG: mashr LFSR < 0.05 at 6h or 24h (set DEG_SOURCE <- "limma" to use
#      limma adj.P.Val < FDR_THRESH from deg_mbp instead).
# Universe for enrichment: genes tested for BOTH eQTLs (in mashr) and DE
#      (in merged). Fisher test: category vs all other universe genes.
#
# Requires: source("00_config_and_load.R"), merged, eQTL_context_eQTLs.txt
################################################################################

suppressPackageStartupMessages(library(data.table))

LFSR_THRESH  <- 0.05
DELTA_THRESH <- 0.3
DEG_SOURCE   <- "mashr"     # or "limma"

# ── eGene contexts from the saved context eQTLs ──────────────────────────────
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

# ── DEGs at any timepoint ────────────────────────────────────────────────────
deg_any <- if (DEG_SOURCE == "mashr") {
  merged[lfsr_T6 < LFSR_THRESH | lfsr_T24 < LFSR_THRESH, unique(gene_clean)]
} else {
  unique(sub("\\..*", "", deg_mbp[adj.P.Val < FDR_THRESH, Gene]))
}

# ── Universe: genes tested for eQTLs (mashr) and DE (merged) ─────────────────
if (!exists("pm_all")) pm_all <- readRDS(PATHS$mash_pm)
eqtl_tested <- unique(sub("\\..*", "", sub("_.*", "", rownames(pm_all))))
universe    <- intersect(eqtl_tested, merged$gene_clean)
gene_ctx    <- gene_ctx[gene_clean %in% universe]
deg_u       <- intersect(deg_any, universe)
cat(sprintf("Universe: %d genes | DEGs (any timepoint, %s): %d (%.1f%%)\n",
            length(universe), DEG_SOURCE, length(deg_u),
            100 * length(deg_u) / length(universe)))

overlap_row <- function(label, genes) {
  genes <- unique(genes)
  k <- sum(genes %in% deg_u); n <- length(genes)
  other <- setdiff(universe, genes)
  tab <- matrix(c(k, n - k, sum(other %in% deg_u), sum(!other %in% deg_u)), 2,
                byrow = TRUE)
  ft <- fisher.test(tab)
  data.table(category = label, n_eGenes = n, n_DEG = k,
             pct_DEG = round(100 * k / n, 1),
             baseline_pct_DEG = round(100 * length(deg_u) / length(universe), 1),
             fisher_OR = round(unname(ft$estimate), 2),
             fisher_p  = signif(ft$p.value, 3))
}

CATS <- c("Time", "Response", "Response & Time", "RxT")
res <- rbindlist(c(
  lapply(CATS, function(cc) overlap_row(cc, gene_ctx[context == cc, gene_clean])),
  list(overlap_row("Response + Response & Time + RxT (union)",
                   gene_ctx[context %in% c("Response", "Response & Time", "RxT"), gene_clean]),
       overlap_row("All context eGenes", gene_ctx$gene_clean))
))

cat("\nContext eGenes overlapping DEGs at any timepoint:\n")
print(res)
fwrite(res, file.path(FIG_DIR, "eQTL_context_DEG_overlap.txt"), sep = "\t")
cat("Saved: eQTL_context_DEG_overlap.txt\n")

################################################################################
# Temporal-class enrichment among DEGs that are reGenes
#   Within DEGs (any timepoint, in the universe) that have a temporal class:
#   for each reGene group × temporal class, Fisher test of
#     [in group vs other DEGs] × [this class vs other classes].
#   OR > 1: the class is over-represented among that group's DEGs.
#   BH adjustment across all group × class tests.
################################################################################

deg_tc <- merged[gene_clean %in% deg_u,
                 .(gene_clean, temporal_class = as.character(temporal_class))]
deg_tc[temporal_class == "Reversed", temporal_class := "Opposite"]
deg_tc <- deg_tc[temporal_class %in% c("Sustained", "Transient", "Delayed", "Opposite")]
TC <- c("Sustained", "Transient", "Delayed", "Opposite")
cat(sprintf("\nDEGs with a temporal class: %d\n", nrow(deg_tc)))

GROUPS <- list(
  "Response"        = gene_ctx[context == "Response",        gene_clean],
  "Response & Time" = gene_ctx[context == "Response & Time", gene_clean],
  "RxT"             = gene_ctx[context == "RxT",             gene_clean],
  "Union (Response + R&T + RxT)" =
    gene_ctx[context %in% c("Response", "Response & Time", "RxT"), gene_clean]
)

tc_res <- rbindlist(lapply(names(GROUPS), function(g) {
  deg_tc[, in_group := gene_clean %in% GROUPS[[g]]]
  n_g <- deg_tc[in_group == TRUE, .N]; n_o <- deg_tc[in_group == FALSE, .N]
  rbindlist(lapply(TC, function(cl) {
    a <- deg_tc[in_group == TRUE  & temporal_class == cl, .N]
    b <- deg_tc[in_group == FALSE & temporal_class == cl, .N]
    ft <- fisher.test(matrix(c(a, n_g - a, b, n_o - b), 2, byrow = TRUE))
    data.table(group = g, temporal_class = cl,
               n_group_DEGs = n_g, n_class_in_group = a,
               pct_in_group = round(100 * a / n_g, 1),
               pct_other_DEGs = round(100 * b / n_o, 1),
               fisher_OR = round(unname(ft$estimate), 2),
               fisher_p  = ft$p.value)
  }))
}))
tc_res[, fisher_padj := signif(p.adjust(fisher_p, "BH"), 3)]
tc_res[, fisher_p := signif(fisher_p, 3)]

cat("\nTemporal-class enrichment among reGene DEGs (vs all other DEGs):\n")
print(tc_res)
fwrite(tc_res, file.path(FIG_DIR, "reGene_DEG_temporal_enrichment.txt"), sep = "\t")
cat("Saved: reGene_DEG_temporal_enrichment.txt\n")
