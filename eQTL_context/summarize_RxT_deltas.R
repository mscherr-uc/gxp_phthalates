#!/usr/bin/env Rscript
################################################################################
# summarize_RxT_deltas.R
# eGene-level summary of response effects (Δ = MBP − EtOH mashr PM) at 6h and
# 24h for RxT eGenes. Each gene is represented by ONE lead RxT eQTL, chosen
# the same way as in the INTACT forest plots:
#   lead = RxT eQTL with the largest |Δ6h − Δ24h| / SD(Δ6h − Δ24h),
#          ties broken by the smallest LFSR across the 4 conditions.
#
# Interaction pattern of the lead eQTL (|Δ| ≥ 0.3 = "response present"):
#   Sign flip      — response at both timepoints, opposite signs
#   6h only        — response at 6h, |Δ24h| < 0.3
#   24h only       — response at 24h, |Δ6h| < 0.3
#   Same sign      — response at both, same sign (RxT via magnitude change)
#   Neither ≥ 0.3  — both |Δ| < 0.3 but opposite signs with |Δ6h − Δ24h| > 0.5
#
# Requires: source("00_config_and_load.R"); eQTL_context_eQTLs.txt
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

DELTA_THRESH <- 0.3

rxt <- fread(file.path(FIG_DIR, "eQTL_context_eQTLs.txt"))[context == "RxT"]
rxt[, gene_clean := sub("\\..*", "", gene_id)]

# ── One lead RxT eQTL per gene ───────────────────────────────────────────────
rxt[, z_rxt := abs(rxt_diff) / sqrt(sd_MBP_T6^2 + sd_EtOH_T6^2 +
                                    sd_MBP_T24^2 + sd_EtOH_T24^2)]
rxt[, min_lfsr := pmin(lfsr_EtOH_T6, lfsr_MBP_T6, lfsr_EtOH_T24, lfsr_MBP_T24)]
setorder(rxt, gene_clean, -z_rxt, min_lfsr)
n_eqtl <- rxt[, .N, by = gene_clean]
gene <- rxt[, .SD[1], by = gene_clean]
gene <- merge(gene, n_eqtl[, .(gene_clean, n_RxT_eQTLs = N)], by = "gene_clean")
gene[is.na(gene_name) | gene_name == "", gene_name := gene_clean]
cat(sprintf("RxT eGenes: %d (from %d RxT eQTLs; median %d per gene)\n",
            nrow(gene), nrow(rxt), as.integer(median(gene$n_RxT_eQTLs))))

# ── Distribution of Δ at each timepoint (lead eQTLs) ─────────────────────────
dist <- rbindlist(lapply(c("delta_T6", "delta_T24"), function(v) {
  x <- gene[[v]]
  data.table(timepoint = fifelse(v == "delta_T6", "6h", "24h"),
             n_eGenes = length(x), mean = mean(x), median = median(x),
             q25 = quantile(x, 0.25), q75 = quantile(x, 0.75),
             mean_abs = mean(abs(x)), pct_positive = 100 * mean(x > 0),
             pct_abs_ge_thresh = 100 * mean(abs(x) >= DELTA_THRESH))
}))
dist[, (names(dist)[-(1:2)]) := lapply(.SD, round, 3), .SDcols = names(dist)[-(1:2)]]
cat("\nΔ (MBP − EtOH) across RxT eGenes (lead eQTL):\n"); print(dist)

# ── Interaction patterns ─────────────────────────────────────────────────────
gene[, `:=`(r6 = abs(delta_T6) >= DELTA_THRESH, r24 = abs(delta_T24) >= DELTA_THRESH)]
gene[, pattern := fcase(
  r6 & r24 & sign(delta_T6) != sign(delta_T24), "Sign flip",
  r6 & !r24,                                    "6h only",
  !r6 & r24,                                    "24h only",
  r6 & r24,                                     "Same sign",
  default =                                     "Neither \u2265 0.3")]
gene[, larger_at := fifelse(abs(delta_T6) > abs(delta_T24), "6h", "24h")]

pat <- gene[, .(n_eGenes = .N,
                median_delta_6h  = round(median(delta_T6), 3),
                median_delta_24h = round(median(delta_T24), 3)), by = pattern]
pat[, pct_eGenes := round(100 * n_eGenes / sum(n_eGenes), 1)]
setorder(pat, -n_eGenes)
cat("\nInteraction patterns (eGene level):\n"); print(pat)
cat(sprintf("\n|Δ| larger at 6h: %d eGenes (%.1f%%) | larger at 24h: %d (%.1f%%)\n",
            gene[larger_at == "6h", .N],  100 * gene[, mean(larger_at == "6h")],
            gene[larger_at == "24h", .N], 100 * gene[, mean(larger_at == "24h")]))

cat("\nSign of Δ6h (rows) × sign of Δ24h (cols), eGenes:\n")
print(table(`Δ6h`  = fifelse(gene$delta_T6  > 0, "+", "\u2212"),
            `Δ24h` = fifelse(gene$delta_T24 > 0, "+", "\u2212")))

# ── Save ─────────────────────────────────────────────────────────────────────
fwrite(dist, file.path(FIG_DIR, "RxT_eGene_delta_distribution.txt"), sep = "\t")
fwrite(pat,  file.path(FIG_DIR, "RxT_eGene_delta_patterns.txt"), sep = "\t")
fwrite(gene[order(pattern, -z_rxt),
            .(gene_clean, gene_name, lead_variant = variant_id, n_RxT_eQTLs,
              delta_T6 = round(delta_T6, 3), delta_T24 = round(delta_T24, 3),
              rxt_diff = round(rxt_diff, 3), z_rxt = round(z_rxt, 2),
              pattern, larger_at)],
       file.path(FIG_DIR, "RxT_eGene_deltas.txt"), sep = "\t")

# ── Scatter: Δ6h vs Δ24h, one point per eGene ────────────────────────────────
COL_PAT <- c("Sign flip" = OI$vermil, "6h only" = OI$blue, "24h only" = OI$skyblue,
             "Same sign" = OI$orange, "Neither \u2265 0.3" = "grey60")
lim <- max(abs(c(gene$delta_T6, gene$delta_T24))) * 1.05
p <- ggplot(gene, aes(delta_T6, delta_T24, colour = pattern)) +
  annotate("rect", xmin = -DELTA_THRESH, xmax = DELTA_THRESH,
           ymin = -DELTA_THRESH, ymax = DELTA_THRESH, fill = "grey93") +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1, alpha = 0.8) +
  scale_colour_manual(values = COL_PAT, name = NULL) +
  coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(x = "\u0394 eQTL effect at 6h (MBP \u2212 EtOH)",
       y = "\u0394 eQTL effect at 24h (MBP \u2212 EtOH)",
       title = sprintf("RxT eGenes, lead eQTL (n = %d)", nrow(gene))) +
  NATURE_THEME + theme(legend.position = "right")
save_fig(p, "RxT_eGene_delta_6h_vs_24h", width = 3.8, height = 3)
