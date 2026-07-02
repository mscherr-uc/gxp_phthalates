#!/usr/bin/env Rscript
################################################################################
# mashr_posterior_rule_check.R
#
# Validates hard-call eQTL classifications (from classify_mashr_v2.R) using
# posterior samples from mashr_posterior_samples.R.
#
# For each variant-gene pair, computes draw-level posterior probabilities that
# mirror the hard-call rules:
#   - shared_T6 / shared_T24 : same sign + FC <= 2 between MBP and EtOH
#   - reQTL_T6  / reQTL_T24  : opposite sign OR FC > 2 between MBP and EtOH
#   - time_MBP  / time_EtOH  : opposite sign OR FC > 2 across timepoints
#   - RxT                    : |delta_T6 - delta_T24| > min_delta_diff
#                              AND |delta| > min_effect in at least one TP
#
# Outputs:
#   posterior_samples/posterior_rule_check/
#     *_posterior_rule_check_results.csv   — per-variant-gene posterior probs
#     *_posterior_rule_check_summary.csv   — summary by hard_call class
#     *_hist_pp_<class>.png                — histograms of posterior support
#     *_scatter_absdiff_vs_pp*.png         — scatter plots
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

# ── Configuration ──────────────────────────────────────────────────────────────
base_dir  <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir  <- file.path(base_dir, "mash_results")
fig_dir   <- file.path(mash_dir, "figures")
out_dir   <- file.path(mash_dir,   "posterior_rule_check_lfsr01")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

TODAY  <- format(Sys.time(), "%m%d%Y")
prefix <- paste0(TODAY, "_mashr")

# Must match classify_mashr_v2.R exactly
lfsr_threshold <- 0.05
min_effect     <- 0.1
fc_threshold   <- 2.0
min_delta_diff <- 0.2

# Condition column names (must match conditions-colnames.txt order)
mbp_t6  <- "MBP_T6"
mbp_t24 <- "MBP_T24"
eth_t6  <- "EtOH_T6"
eth_t24 <- "EtOH_T24"
all_conds <- c(eth_t24, eth_t6, mbp_t24, mbp_t6)

cat("=== mashr posterior rule check ===\n")
cat("LFSR threshold:      ", lfsr_threshold, "\n")
cat("Min effect (|β|):    ", min_effect, "\n")
cat("FC threshold:        ", fc_threshold, "\n")
cat("Min delta diff (RxT):", min_delta_diff, "\n\n")

################################################################################
# 1. Load posterior samples and classified results
################################################################################

cat("--- Loading posterior samples ---\n")
ps_obj <- readRDS(file.path(mash_dir, "mash_posterior_samples.rds"))

pm_ps   <- ps_obj$PosteriorMean      # variant_gene x condition
lfsr_ps <- ps_obj$lfsr               # variant_gene x condition
ps_arr  <- ps_obj$PosteriorSamples   # variant_gene x condition x sample

stopifnot(all(colnames(pm_ps) == all_conds))
cat("Posterior samples object dims: ", paste(dim(ps_arr), collapse = " x "), "\n")
# Expected: N_sig x 4 x 200

cat("\n--- Loading classified results ---\n")
# Load the most recent classified file (or specify an explicit path)
classified <- fread(file.path(mash_dir, "06042026_mashr_classified.txt.gz"))
cat("Classified pairs:", nrow(classified), "\n")

# ── Restrict to variant-gene pairs present in BOTH objects ───────────────────
common_ids <- intersect(rownames(pm_ps), classified$variant_gene)
cat("Pairs in posterior samples:  ", nrow(pm_ps), "\n")
cat("Pairs in classified results: ", nrow(classified), "\n")
cat("Common pairs:                ", length(common_ids), "\n\n")

idx_ps   <- match(common_ids, rownames(pm_ps))
idx_cls  <- match(common_ids, classified$variant_gene)

pm_ps    <- pm_ps[idx_ps,  , drop = FALSE]
lfsr_ps  <- lfsr_ps[idx_ps, , drop = FALSE]
ps_arr   <- ps_arr[idx_ps,  , , drop = FALSE]
cls      <- classified[idx_cls, ]

################################################################################
# 2. Extract per-condition posterior sample slices
#    ps_arr: [variant_gene, condition, sample]
################################################################################

i_mbp_t6  <- which(colnames(pm_ps) == mbp_t6)
i_mbp_t24 <- which(colnames(pm_ps) == mbp_t24)
i_eth_t6  <- which(colnames(pm_ps) == eth_t6)
i_eth_t24 <- which(colnames(pm_ps) == eth_t24)

# Each is a matrix: variant_gene x sample
b_mbp_t6  <- ps_arr[, i_mbp_t6,  ]
b_mbp_t24 <- ps_arr[, i_mbp_t24, ]
b_eth_t6  <- ps_arr[, i_eth_t6,  ]
b_eth_t24 <- ps_arr[, i_eth_t24, ]

# Guard against degenerate dimensions (single SNP or single sample)
if (is.vector(b_mbp_t6))  b_mbp_t6  <- matrix(b_mbp_t6,  nrow = 1)
if (is.vector(b_mbp_t24)) b_mbp_t24 <- matrix(b_mbp_t24, nrow = 1)
if (is.vector(b_eth_t6))  b_eth_t6  <- matrix(b_eth_t6,  nrow = 1)
if (is.vector(b_eth_t24)) b_eth_t24 <- matrix(b_eth_t24, nrow = 1)

################################################################################
# 3. Draw-level classification flags (mirroring classify_mashr_v2.R logic)
################################################################################

cat("--- Computing draw-level classification flags ---\n")

# ── Shared T6: same sign AND FC within [1/fc_threshold, fc_threshold] ─────────
same_sign_t6_draw  <- sign(b_mbp_t6) == sign(b_eth_t6)
fc_t6_draw         <- abs(b_mbp_t6 / b_eth_t6)
fc_t6_draw[!is.finite(fc_t6_draw)] <- Inf
sim_mag_t6_draw    <- fc_t6_draw <= fc_threshold & fc_t6_draw >= (1 / fc_threshold)
shared_t6_draw     <- same_sign_t6_draw & sim_mag_t6_draw

# ── Shared T24: same sign AND FC within range ─────────────────────────────────
same_sign_t24_draw <- sign(b_mbp_t24) == sign(b_eth_t24)
fc_t24_draw        <- abs(b_mbp_t24 / b_eth_t24)
fc_t24_draw[!is.finite(fc_t24_draw)] <- Inf
sim_mag_t24_draw   <- fc_t24_draw <= fc_threshold & fc_t24_draw >= (1 / fc_threshold)
shared_t24_draw    <- same_sign_t24_draw & sim_mag_t24_draw

# ── reQTL T6: opposite sign OR large FC ──────────────────────────────────────
opp_sign_t6_draw  <- sign(b_mbp_t6) != sign(b_eth_t6)
large_fc_t6_draw  <- fc_t6_draw > fc_threshold | fc_t6_draw < (1 / fc_threshold)
reqtl_t6_draw     <- opp_sign_t6_draw | large_fc_t6_draw

# ── reQTL T24: opposite sign OR large FC ─────────────────────────────────────
opp_sign_t24_draw <- sign(b_mbp_t24) != sign(b_eth_t24)
large_fc_t24_draw <- fc_t24_draw > fc_threshold | fc_t24_draw < (1 / fc_threshold)
reqtl_t24_draw    <- opp_sign_t24_draw | large_fc_t24_draw

# ── Time MBP: opposite sign OR large FC across timepoints ────────────────────
opp_time_mbp_draw   <- sign(b_mbp_t6) != sign(b_mbp_t24)
fc_time_mbp_draw    <- abs(b_mbp_t6 / b_mbp_t24)
fc_time_mbp_draw[!is.finite(fc_time_mbp_draw)] <- Inf
large_time_mbp_draw <- fc_time_mbp_draw > fc_threshold |
                       fc_time_mbp_draw < (1 / fc_threshold)
time_mbp_draw       <- opp_time_mbp_draw | large_time_mbp_draw

# ── Time EtOH: opposite sign OR large FC across timepoints ───────────────────
opp_time_eth_draw   <- sign(b_eth_t6) != sign(b_eth_t24)
fc_time_eth_draw    <- abs(b_eth_t6 / b_eth_t24)
fc_time_eth_draw[!is.finite(fc_time_eth_draw)] <- Inf
large_time_eth_draw <- fc_time_eth_draw > fc_threshold |
                       fc_time_eth_draw < (1 / fc_threshold)
time_eth_draw       <- opp_time_eth_draw | large_time_eth_draw

# ── RxT: |delta_T6 - delta_T24| > min_delta_diff
#         AND |delta| > min_effect in at least one TP
#         (no shared exclusion applied here; that is a hard-call rule) ────────
delta_t6_draw    <- b_mbp_t6  - b_eth_t6   # treatment contrast at T6
delta_t24_draw   <- b_mbp_t24 - b_eth_t24  # treatment contrast at T24
eff_delta_draw   <- abs(delta_t6_draw) > min_effect | abs(delta_t24_draw) > min_effect
large_dd_draw    <- abs(delta_t6_draw - delta_t24_draw) > min_delta_diff
rxt_draw         <- eff_delta_draw & large_dd_draw

################################################################################
# 4. Posterior probabilities (row means across draws)
################################################################################

cat("--- Computing posterior probabilities ---\n")

pp_shared_t6   <- rowMeans(shared_t6_draw)
pp_shared_t24  <- rowMeans(shared_t24_draw)
pp_reqtl_t6    <- rowMeans(reqtl_t6_draw)
pp_reqtl_t24   <- rowMeans(reqtl_t24_draw)
pp_time_mbp    <- rowMeans(time_mbp_draw)
pp_time_eth    <- rowMeans(time_eth_draw)
pp_rxt         <- rowMeans(rxt_draw)

# Component-level posteriors for deeper inspection
pp_opp_sign_t6  <- rowMeans(opp_sign_t6_draw)
pp_opp_sign_t24 <- rowMeans(opp_sign_t24_draw)
pp_large_fc_t6  <- rowMeans(large_fc_t6_draw)
pp_large_fc_t24 <- rowMeans(large_fc_t24_draw)
pp_large_dd     <- rowMeans(large_dd_draw)
pp_eff_delta    <- rowMeans(eff_delta_draw)

################################################################################
# 5. Build results table
################################################################################

cat("--- Building results table ---\n")

results <- data.frame(
  variant_gene    = common_ids,

  # Posterior means (from the samples object, matching filtered set)
  pm_MBP_T6       = pm_ps[, i_mbp_t6],
  pm_MBP_T24      = pm_ps[, i_mbp_t24],
  pm_EtOH_T6      = pm_ps[, i_eth_t6],
  pm_EtOH_T24     = pm_ps[, i_eth_t24],

  # LFSR (from the samples object)
  lfsr_MBP_T6     = lfsr_ps[, i_mbp_t6],
  lfsr_MBP_T24    = lfsr_ps[, i_mbp_t24],
  lfsr_EtOH_T6    = lfsr_ps[, i_eth_t6],
  lfsr_EtOH_T24   = lfsr_ps[, i_eth_t24],

  # Hard calls from classify_mashr_v2.R
  variant_class   = cls$variant_class,
  hard_shared_T6  = cls$shared_T6,
  hard_shared_T24 = cls$shared_T24,
  hard_reQTL_T6   = cls$reQTL_T6,
  hard_reQTL_T24  = cls$reQTL_T24,
  hard_time_MBP   = cls$time_MBP,
  hard_time_EtOH  = cls$time_EtOH,
  hard_RxT        = cls$RxT,

  # Derived deltas (from hard-call output for consistency)
  delta_T6        = cls$delta_T6,
  delta_T24       = cls$delta_T24,
  delta_time_MBP  = cls$delta_time_MBP,
  delta_time_EtOH = cls$delta_time_EtOH,

  # Posterior probabilities mirroring each class
  pp_shared_T6    = pp_shared_t6,
  pp_shared_T24   = pp_shared_t24,
  pp_reQTL_T6     = pp_reqtl_t6,
  pp_reQTL_T24    = pp_reqtl_t24,
  pp_time_MBP     = pp_time_mbp,
  pp_time_EtOH    = pp_time_eth,
  pp_RxT          = pp_rxt,

  # Component-level posteriors for deeper inspection
  pp_opp_sign_T6  = pp_opp_sign_t6,
  pp_opp_sign_T24 = pp_opp_sign_t24,
  pp_large_fc_T6  = pp_large_fc_t6,
  pp_large_fc_T24 = pp_large_fc_t24,
  pp_large_dd     = pp_large_dd,
  pp_eff_delta    = pp_eff_delta,

  stringsAsFactors = FALSE
)

write.csv(
  results,
  file = file.path(out_dir, paste0(prefix, "_posterior_rule_check_results.csv")),
  row.names = FALSE
)
cat("Saved results CSV\n")

################################################################################
# 6. Summary table per hard-call class
#    For each class, the "relevant" posterior probability is the one matching
#    the hard-call rule. E.g., for hard_reQTL_T6, the relevant pp is pp_reQTL_T6.
################################################################################

cat("\n--- Building summary table ---\n")

# Helper: summarise pp support within a hard-called class
summarise_class <- function(df, class_col, pp_col, label) {
  sub <- df[df[[class_col]], ]
  if (nrow(sub) == 0) return(NULL)
  data.frame(
    hard_call             = label,
    n                     = nrow(sub),
    mean_pp               = mean(sub[[pp_col]],    na.rm = TRUE),
    median_pp             = median(sub[[pp_col]],  na.rm = TRUE),
    prop_pp_gt_0.9        = mean(sub[[pp_col]] > 0.9, na.rm = TRUE),
    prop_pp_0.6_to_0.9    = mean(sub[[pp_col]] > 0.6 & sub[[pp_col]] <= 0.9, na.rm = TRUE),
    prop_pp_lt_0.6        = mean(sub[[pp_col]] < 0.6,  na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

summary_tab <- rbind(
  summarise_class(results, "hard_shared_T6",  "pp_shared_T6",  "shared_T6"),
  summarise_class(results, "hard_shared_T24", "pp_shared_T24", "shared_T24"),
  summarise_class(results, "hard_reQTL_T6",   "pp_reQTL_T6",   "reQTL_T6"),
  summarise_class(results, "hard_reQTL_T24",  "pp_reQTL_T24",  "reQTL_T24"),
  summarise_class(results, "hard_time_MBP",   "pp_time_MBP",   "time_MBP"),
  summarise_class(results, "hard_time_EtOH",  "pp_time_EtOH",  "time_EtOH"),
  summarise_class(results, "hard_RxT",        "pp_RxT",        "RxT")
)

write.csv(
  summary_tab,
  file = file.path(out_dir, paste0(prefix, "_posterior_rule_check_summary.csv")),
  row.names = FALSE
)

cat("\nSummary table:\n")
print(summary_tab)

################################################################################
# 7. Diagnostic counts matching the cASE script style
################################################################################

cat("\n--- Diagnostic counts ---\n")

for (i in seq_len(nrow(summary_tab))) {
  row  <- summary_tab[i, ]
  sub  <- results[results[[paste0("hard_", row$hard_call)]], ]
  pp_col <- paste0("pp_", row$hard_call)
  cat(sprintf("\n%s  (n = %d, mean pp = %.3f)\n",
              row$hard_call, row$n, row$mean_pp))
  cat(sprintf("  pp > 0.9         : %d\n",
              sum(sub[[pp_col]] > 0.9,               na.rm = TRUE)))
  cat(sprintf("  pp 0.6-0.9       : %d\n",
              sum(sub[[pp_col]] > 0.6 & sub[[pp_col]] <= 0.9, na.rm = TRUE)))
  cat(sprintf("  pp < 0.6         : %d\n",
              sum(sub[[pp_col]] < 0.6,               na.rm = TRUE)))
}

# Additional RxT component breakdown
cat("\n--- RxT component breakdown ---\n")
rxt_sub <- results[results$hard_RxT, ]
cat(sprintf("  Mean pp_large_dd  (|ΔT6 - ΔT24| > %.1f) : %.3f\n",
            min_delta_diff, mean(rxt_sub$pp_large_dd,  na.rm = TRUE)))
cat(sprintf("  Mean pp_eff_delta (|Δ| > %.1f in ≥1 TP)  : %.3f\n",
            min_effect,     mean(rxt_sub$pp_eff_delta, na.rm = TRUE)))

################################################################################
# 8. Histograms — posterior support within each hard-called class
################################################################################

cat("\n--- Generating histograms ---\n")

plot_hist <- function(df, class_col, pp_col, class_label, pp_label) {
  sub <- df[df[[class_col]], ]
  if (nrow(sub) == 0) { cat("  Skipping", class_label, "(no rows)\n"); return() }

  p <- ggplot(sub, aes_string(x = pp_col)) +
    geom_histogram(bins = 30, boundary = 0, closed = "left") +
    labs(
      title = sprintf("Posterior support for %s\namong hard-called %s",
                      class_label, class_label),
      x     = sprintf("Posterior probability of %s", pp_label),
      y     = "Number of variant-gene pairs"
    ) +
    theme_classic(base_size = 14)

  fname <- file.path(out_dir,
                     sprintf("%s_hist_pp_%s.png", prefix,
                             gsub(" ", "_", class_label)))
  ggsave(fname, plot = p, width = 7, height = 5, dpi = 300)
  cat("  Saved:", basename(fname), "\n")
}

plot_hist(results, "hard_shared_T6",  "pp_shared_T6",  "shared_T6",  "shared eQTL at T6")
plot_hist(results, "hard_shared_T24", "pp_shared_T24", "shared_T24", "shared eQTL at T24")
plot_hist(results, "hard_reQTL_T6",   "pp_reQTL_T6",   "reQTL_T6",  "reQTL at T6")
plot_hist(results, "hard_reQTL_T24",  "pp_reQTL_T24",  "reQTL_T24", "reQTL at T24")
plot_hist(results, "hard_time_MBP",   "pp_time_MBP",   "time_MBP",  "time eQTL (MBP)")
plot_hist(results, "hard_time_EtOH",  "pp_time_EtOH",  "time_EtOH", "time eQTL (EtOH)")
plot_hist(results, "hard_RxT",        "pp_RxT",        "RxT",       "RxT-eQTL")

################################################################################
# 9. Scatter plots — delta vs posterior support, coloured by hard call
################################################################################

cat("\n--- Generating scatter plots ---\n")

# reQTL T6: |delta_T6| vs pp_reQTL_T6
ase_pairs <- results[results$hard_reQTL_T6 | results$hard_shared_T6, ]
if (nrow(ase_pairs) > 0) {
  p_sc1 <- ggplot(ase_pairs,
                  aes(x = abs(delta_T6), y = pp_reQTL_T6,
                      shape = ifelse(hard_reQTL_T6, "reQTL_T6", "shared_T6"))) +
    geom_point(alpha = 0.6, size = 1.8) +
    labs(
      title  = "|delta_T6| vs posterior reQTL-T6 support",
      x      = "|MBP - EtOH posterior mean| at T6",
      y      = "Posterior probability of reQTL at T6",
      shape  = "Hard call"
    ) +
    theme_classic(base_size = 14)
  ggsave(file.path(out_dir, paste0(prefix, "_scatter_deltaT6_vs_pp_reQTL_T6.png")),
         plot = p_sc1, width = 7, height = 5, dpi = 300)
  cat("  Saved: scatter deltaT6 vs pp_reQTL_T6\n")
}

# reQTL T24: |delta_T24| vs pp_reQTL_T24
ase_pairs_24 <- results[results$hard_reQTL_T24 | results$hard_shared_T24, ]
if (nrow(ase_pairs_24) > 0) {
  p_sc2 <- ggplot(ase_pairs_24,
                  aes(x = abs(delta_T24), y = pp_reQTL_T24,
                      shape = ifelse(hard_reQTL_T24, "reQTL_T24", "shared_T24"))) +
    geom_point(alpha = 0.6, size = 1.8) +
    labs(
      title  = "|delta_T24| vs posterior reQTL-T24 support",
      x      = "|MBP - EtOH posterior mean| at T24",
      y      = "Posterior probability of reQTL at T24",
      shape  = "Hard call"
    ) +
    theme_classic(base_size = 14)
  ggsave(file.path(out_dir, paste0(prefix, "_scatter_deltaT24_vs_pp_reQTL_T24.png")),
         plot = p_sc2, width = 7, height = 5, dpi = 300)
  cat("  Saved: scatter deltaT24 vs pp_reQTL_T24\n")
}

# RxT: |delta_T6 - delta_T24| vs pp_RxT
rxt_ctx <- results[results$hard_RxT | results$hard_shared_T6 | results$hard_shared_T24, ]
if (nrow(rxt_ctx) > 0) {
  rxt_ctx$abs_delta_diff <- abs(rxt_ctx$delta_T6 - rxt_ctx$delta_T24)
  rxt_ctx$context <- with(rxt_ctx, ifelse(hard_RxT, "RxT",
                                   ifelse(hard_shared_T6 | hard_shared_T24,
                                          "shared", "other")))
  p_sc3 <- ggplot(rxt_ctx,
                  aes(x = abs_delta_diff, y = pp_RxT, shape = context)) +
    geom_point(alpha = 0.6, size = 1.8) +
    geom_vline(xintercept = min_delta_diff, linetype = "dashed") +
    labs(
      title  = "|delta_T6 - delta_T24| vs posterior RxT support",
      x      = "|Treatment contrast difference across timepoints|",
      y      = "Posterior probability of RxT",
      shape  = "Hard call"
    ) +
    theme_classic(base_size = 14)
  ggsave(file.path(out_dir, paste0(prefix, "_scatter_delta_diff_vs_pp_RxT.png")),
         plot = p_sc3, width = 7, height = 5, dpi = 300)
  cat("  Saved: scatter delta_diff vs pp_RxT\n")
}

################################################################################
# 10. Cross-class posterior probability heatmap
#     For each hard-call class, show mean pp for ALL seven class posteriors.
#     Useful for detecting ambiguous classifications.
################################################################################

cat("\n--- Generating cross-class heatmap ---\n")

classes   <- c("shared_T6", "shared_T24", "reQTL_T6", "reQTL_T24",
                "time_MBP", "time_EtOH", "RxT")
hard_cols <- paste0("hard_", classes)
pp_cols   <- paste0("pp_",   classes)

heat_list <- lapply(seq_along(classes), function(i) {
  sub <- results[results[[hard_cols[i]]], ]
  if (nrow(sub) == 0) return(NULL)
  means <- colMeans(sub[, pp_cols, drop = FALSE], na.rm = TRUE)
  data.frame(
    hard_class = classes[i],
    pp_class   = classes,
    mean_pp    = as.numeric(means)
  )
})
heat_df <- do.call(rbind, heat_list)

if (!is.null(heat_df) && nrow(heat_df) > 0) {
  heat_df$hard_class <- factor(heat_df$hard_class, levels = classes)
  heat_df$pp_class   <- factor(heat_df$pp_class,   levels = classes)

  p_heat <- ggplot(heat_df,
                   aes(x = pp_class, y = hard_class, fill = mean_pp)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", mean_pp)), size = 3.5) +
    scale_fill_gradient2(low = "white", mid = "steelblue", high = "darkblue",
                         midpoint = 0.5, limits = c(0, 1),
                         name = "Mean\nposterior\nprobability") +
    labs(
      title = "Cross-class posterior probability heatmap",
      x     = "Posterior probability class",
      y     = "Hard-call class"
    ) +
    theme_classic(base_size = 13) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  ggsave(
    file.path(out_dir, paste0(prefix, "_heatmap_cross_class_pp.png")),
    plot = p_heat, width = 8, height = 6, dpi = 300
  )
  cat("  Saved: cross-class heatmap\n")
}

################################################################################
# 11. Final summary
################################################################################

cat("\n=== FINAL SUMMARY ===\n")
cat("Variant-gene pairs analysed:", nrow(results), "\n\n")
cat("Hard-call class counts vs mean posterior support:\n")
print(summary_tab[, c("hard_call", "n", "mean_pp", "prop_pp_gt_0.9",
                       "prop_pp_lt_0.6")])

cat("\nOutput files written to:", out_dir, "\n")
cat("\n=== COMPLETE ===\n")






#!/usr/bin/env Rscript
################################################################################
# mashr_threshold_optimisation.R
#
# Explores what classification threshold combinations achieve pp > 0.9 for
# response eQTL classes (reQTL_T6, reQTL_T24, time_MBP, time_EtOH, RxT).
# Shared classes are excluded — they already achieve >99.6% pp > 0.9.
#
# Strategy:
#   For each response class, grid-search over the relevant thresholds and
#   compute for each threshold combination:
#     - % of hard calls achieving pp > 0.9
#     - total n retained
#     - median pp
#
# Thresholds explored:
#   reQTL    : fc_threshold (1.5 – 3.0) x lfsr_threshold (0.01 – 0.05)
#   time     : fc_threshold (1.5 – 3.0) x lfsr_threshold (0.01 – 0.05)
#   RxT      : min_delta_diff (0.1 – 0.4) x min_effect (0.05 – 0.2)
#
# Outputs:
#   figures/threshold_optimisation/
#     *_grid_reQTL_T6.png / *_grid_reQTL_T24.png
#     *_grid_time_MBP.png / *_grid_time_EtOH.png
#     *_grid_RxT.png
#     *_pp_ecdf_by_class.png
#     *_pp_density_by_class.png
#     *_threshold_tradeoff_*.png   (n retained vs % pp>0.9)
#     *_threshold_results.csv      (full grid search results)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(purrr)
})

# ── Paths ──────────────────────────────────────────────────────────────────────
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir <- file.path(base_dir, "mash_results")
prc_dir  <- file.path(mash_dir,   "posterior_rule_check")
out_dir  <- file.path(prc_dir, "threshold_optimisation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

TODAY  <- format(Sys.time(), "%m%d%Y")
prefix <- paste0(TODAY, "_mashr")

# ── Baseline thresholds (from classify_mashr_v2.R) ────────────────────────────
BASE_LFSR      <- 0.05
BASE_MIN_EFF   <- 0.10
BASE_FC        <- 2.0
BASE_DELTA_DIF <- 0.20

# ── Colour palette (colourblind-safe, consistent across plots) ─────────────────
CLASS_COLS <- c(
  reQTL_T6   = "#E69F00",
  reQTL_T24  = "#56B4E9",
  time_MBP   = "#009E73",
  time_EtOH  = "#CC79A7",
  RxT        = "#D55E00"
)

################################################################################
# 1. Load posterior rule check results
################################################################################

cat("--- Loading posterior rule check results ---\n")

prc_files <- list.files(prc_dir,
                        pattern = "_posterior_rule_check_results\\.csv$",
                        full.names = TRUE)
if (length(prc_files) == 0)
  stop("No posterior rule check results found in ", prc_dir,
       " — run mashr_posterior_rule_check.R first.")
if (length(prc_files) > 1)
  prc_files <- prc_files[order(file.mtime(prc_files), decreasing = TRUE)][1]

cat("Using:", prc_files, "\n")
res <- fread(prc_files)
cat("Loaded", nrow(res), "variant-gene pairs\n\n")

# Convenience subsets — only response classes (shared already near-perfect)
response_classes <- c("reQTL_T6", "reQTL_T24", "time_MBP", "time_EtOH", "RxT")

################################################################################
# 2. Baseline pp distributions — ECDF and density per response class
################################################################################

cat("--- Plotting baseline pp distributions ---\n")

# Reshape to long format: one row per (variant_gene, class) for hard-called pairs
pp_long <- bind_rows(
  res %>% filter(hard_reQTL_T6)   %>% select(variant_gene, pp = pp_reQTL_T6)   %>% mutate(class = "reQTL_T6"),
  res %>% filter(hard_reQTL_T24)  %>% select(variant_gene, pp = pp_reQTL_T24)  %>% mutate(class = "reQTL_T24"),
  res %>% filter(hard_time_MBP)   %>% select(variant_gene, pp = pp_time_MBP)   %>% mutate(class = "time_MBP"),
  res %>% filter(hard_time_EtOH)  %>% select(variant_gene, pp = pp_time_EtOH)  %>% mutate(class = "time_EtOH"),
  res %>% filter(hard_RxT)        %>% select(variant_gene, pp = pp_RxT)        %>% mutate(class = "RxT")
) %>%
  mutate(class = factor(class, levels = response_classes))

# ECDF — shows directly what fraction exceeds any given pp threshold
p_ecdf <- ggplot(pp_long, aes(x = pp, colour = class)) +
  stat_ecdf(geom = "step", linewidth = 0.9, pad = FALSE) +
  geom_vline(xintercept = 0.9, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 0.91, y = 0.15, label = "pp = 0.9",
           hjust = 0, size = 3.5, colour = "grey40") +
  scale_colour_manual(values = CLASS_COLS) +
  scale_x_continuous(breaks = seq(0, 1, 0.1), limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title    = "Cumulative distribution of posterior probabilities",
    subtitle = "Hard-called response eQTL classes at baseline thresholds",
    x        = "Posterior probability",
    y        = "Cumulative fraction of calls",
    colour   = "Class"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "right")

ggsave(file.path(out_dir, paste0(prefix, "_pp_ecdf_by_class.png")),
       p_ecdf, width = 8, height = 5, dpi = 300)
cat("  Saved: ECDF plot\n")

# Density ridges per class — shows shape of distribution
p_dens <- ggplot(pp_long, aes(x = pp, fill = class, colour = class)) +
  geom_density(alpha = 0.35, linewidth = 0.7) +
  geom_vline(xintercept = 0.9, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values  = CLASS_COLS) +
  scale_colour_manual(values = CLASS_COLS) +
  scale_x_continuous(breaks = seq(0, 1, 0.1), limits = c(0, 1)) +
  facet_wrap(~ class, ncol = 1, scales = "free_y") +
  labs(
    title    = "Posterior probability distributions",
    subtitle = "Hard-called response eQTL classes at baseline thresholds",
    x        = "Posterior probability",
    y        = "Density"
  ) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

ggsave(file.path(out_dir, paste0(prefix, "_pp_density_by_class.png")),
       p_dens, width = 7, height = 10, dpi = 300)
cat("  Saved: density plot\n")

# Annotated histogram per class — quick QC view with count breakdown
p_hist_all <- ggplot(pp_long, aes(x = pp, fill = class)) +
  geom_histogram(bins = 40, boundary = 0, closed = "left",
                 colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.9, linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = 0.6, linetype = "dotted", colour = "grey50") +
  scale_fill_manual(values = CLASS_COLS) +
  facet_wrap(~ class, ncol = 2, scales = "free_y") +
  labs(
    title    = "Posterior probability histograms by class",
    subtitle = "Dashed = 0.9, dotted = 0.6",
    x        = "Posterior probability",
    y        = "Number of variant-gene pairs"
  ) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

ggsave(file.path(out_dir, paste0(prefix, "_pp_histograms_by_class.png")),
       p_hist_all, width = 9, height = 9, dpi = 300)
cat("  Saved: histogram panel\n")

################################################################################
# 3. Grid search helpers
#
#  For each class, we re-derive the hard call from raw posterior means / LFSR
#  at each threshold combination, then look up the corresponding pp from the
#  already-computed posterior samples.
#
#  This avoids rerunning mash_compute_posterior_matrices — the pp values in
#  res already encode the posterior uncertainty; we are simply asking how the
#  denominator (which pairs get hard-called) changes under different thresholds.
################################################################################

# ── Generic grid summariser ──────────────────────────────────────────────────
summarise_grid <- function(df, pp_col) {
  # df must have columns: pp (the per-pair posterior probability)
  # Returns a one-row summary
  data.frame(
    n                  = nrow(df),
    mean_pp            = mean(df[[pp_col]],          na.rm = TRUE),
    median_pp          = median(df[[pp_col]],        na.rm = TRUE),
    prop_pp_gt_0.9     = mean(df[[pp_col]] > 0.9,   na.rm = TRUE),
    prop_pp_lt_0.6     = mean(df[[pp_col]] < 0.6,   na.rm = TRUE)
  )
}

################################################################################
# 4. Grid search: reQTL (T6 and T24)
#
#  Varying:
#    fc_threshold   : 1.5, 1.75, 2.0, 2.25, 2.5, 3.0
#    lfsr_threshold : 0.01, 0.025, 0.05
#    min_effect     : 0.05, 0.1, 0.15
#
#  Hard call rule (per timepoint):
#    sig_either AND eff_either AND (opp_sign OR large_diff) AND !shared_raw
#  We skip re-deriving shared_raw exclusion (it is nearly universal) and
#  instead filter to pairs that were hard-called reQTL or shared at that TP,
#  varying the FC threshold on their already-computed pp values.
################################################################################

cat("\n--- Grid search: reQTL ---\n")

fc_grid   <- c(2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0)
lfsr_grid <- c(0.01, 0.025, 0.05)
eff_grid  <- c(0.10)

grid_reqtl <- expand.grid(
  fc_threshold   = fc_grid,
  lfsr_threshold = lfsr_grid,
  min_effect     = eff_grid,
  timepoint      = c("T6", "T24"),
  stringsAsFactors = FALSE
)

grid_reqtl_results <- pmap_dfr(grid_reqtl, function(fc_threshold, lfsr_threshold,
                                                      min_effect, timepoint) {
  if (timepoint == "T6") {
    pm_a  <- res$pm_MBP_T6;  pm_b  <- res$pm_EtOH_T6
    ls_a  <- res$lfsr_MBP_T6; ls_b <- res$lfsr_EtOH_T6
    pp_col <- "pp_reQTL_T6"
  } else {
    pm_a  <- res$pm_MBP_T24; pm_b  <- res$pm_EtOH_T24
    ls_a  <- res$lfsr_MBP_T24; ls_b <- res$lfsr_EtOH_T24
    pp_col <- "pp_reQTL_T24"
  }

  sig_either  <- ls_a < lfsr_threshold | ls_b < lfsr_threshold
  eff_either  <- abs(pm_a) > min_effect | abs(pm_b) > min_effect
  fc          <- abs(pm_a / pm_b)
  fc[!is.finite(fc)] <- Inf
  opp_sign    <- sign(pm_a) != sign(pm_b)
  large_diff  <- fc > fc_threshold | fc < (1 / fc_threshold)
  shared_raw  <- (sign(pm_a) == sign(pm_b)) &
                 (fc <= fc_threshold) & (fc >= 1 / fc_threshold)

  hard <- sig_either & eff_either & (opp_sign | large_diff) & !shared_raw
  sub  <- res[hard, ]

  cbind(
    data.frame(fc_threshold, lfsr_threshold, min_effect, timepoint,
               stringsAsFactors = FALSE),
    summarise_grid(sub, pp_col)
  )
})

# ── Plot: reQTL grid (facet by timepoint, x = fc_threshold, lines = lfsr) ────
plot_grid_reqtl <- function(df, y_var, y_lab, title_suffix) {
  df$lfsr_label <- paste0("LFSR < ", df$lfsr_threshold)
  df$eff_label  <- paste0("|β| > ",  df$min_effect)

  ggplot(df, aes_string(x = "fc_threshold", y = y_var,
                        colour = "lfsr_label", linetype = "eff_label",
                        group = "interaction(lfsr_label, eff_label)")) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    geom_vline(xintercept = BASE_FC, linetype = "dashed",
               colour = "grey40", linewidth = 0.5) +
    facet_wrap(~ timepoint, ncol = 2) +
    scale_colour_brewer(palette = "Dark2") +
    labs(
      title    = paste("reQTL threshold grid search —", title_suffix),
      subtitle = "Dashed line = baseline FC threshold (2.0)",
      x        = "FC threshold",
      y        = y_lab,
      colour   = "LFSR threshold",
      linetype = "Min |β|"
    ) +
    theme_classic(base_size = 13) +
    theme(strip.background = element_blank(),
          strip.text       = element_text(face = "bold"),
          legend.position  = "bottom")
}

p_rq_prop <- plot_grid_reqtl(grid_reqtl_results, "prop_pp_gt_0.9",
                              "Proportion of calls with pp > 0.9",
                              "% calls with pp > 0.9")
p_rq_n    <- plot_grid_reqtl(grid_reqtl_results, "n",
                              "Number of hard calls retained",
                              "N retained")
p_rq_med  <- plot_grid_reqtl(grid_reqtl_results, "median_pp",
                              "Median posterior probability",
                              "Median pp")

ggsave(file.path(out_dir, paste0(prefix, "_grid_reQTL_prop_pp_gt_0.9.png")),
       p_rq_prop, width = 10, height = 5, dpi = 300)
ggsave(file.path(out_dir, paste0(prefix, "_grid_reQTL_n_retained.png")),
       p_rq_n,    width = 10, height = 5, dpi = 300)
ggsave(file.path(out_dir, paste0(prefix, "_grid_reQTL_median_pp.png")),
       p_rq_med,  width = 10, height = 5, dpi = 300)
cat("  Saved: reQTL grid plots\n")

################################################################################
# 5. Grid search: time eQTL (MBP and EtOH)
#
#  Varying:
#    fc_threshold   : 1.5, 1.75, 2.0, 2.25, 2.5, 3.0
#    lfsr_threshold : 0.01, 0.025, 0.05
#    min_effect     : 0.05, 0.1, 0.15
################################################################################

cat("\n--- Grid search: time eQTL ---\n")

grid_time <- expand.grid(
  fc_threshold   = fc_grid,
  lfsr_threshold = lfsr_grid,
  min_effect     = eff_grid,
  condition      = c("MBP", "EtOH"),
  stringsAsFactors = FALSE
)

grid_time_results <- pmap_dfr(grid_time, function(fc_threshold, lfsr_threshold,
                                                    min_effect, condition) {
  if (condition == "MBP") {
    pm_t6  <- res$pm_MBP_T6;  pm_t24  <- res$pm_MBP_T24
    ls_t6  <- res$lfsr_MBP_T6; ls_t24 <- res$lfsr_MBP_T24
    pp_col <- "pp_time_MBP"
  } else {
    pm_t6  <- res$pm_EtOH_T6;  pm_t24  <- res$pm_EtOH_T24
    ls_t6  <- res$lfsr_EtOH_T6; ls_t24 <- res$lfsr_EtOH_T24
    pp_col <- "pp_time_EtOH"
  }

  sig_either  <- ls_t6 < lfsr_threshold | ls_t24 < lfsr_threshold
  eff_either  <- abs(pm_t6) > min_effect | abs(pm_t24) > min_effect
  fc          <- abs(pm_t6 / pm_t24)
  fc[!is.finite(fc)] <- Inf
  opp_sign    <- sign(pm_t6) != sign(pm_t24)
  large_diff  <- fc > fc_threshold | fc < (1 / fc_threshold)

  hard <- sig_either & eff_either & (opp_sign | large_diff)
  sub  <- res[hard, ]

  cbind(
    data.frame(fc_threshold, lfsr_threshold, min_effect, condition,
               stringsAsFactors = FALSE),
    summarise_grid(sub, pp_col)
  )
})

plot_grid_time <- function(df, y_var, y_lab, title_suffix) {
  df$lfsr_label <- paste0("LFSR < ", df$lfsr_threshold)
  df$eff_label  <- paste0("|β| > ",  df$min_effect)

  ggplot(df, aes_string(x = "fc_threshold", y = y_var,
                        colour = "lfsr_label", linetype = "eff_label",
                        group = "interaction(lfsr_label, eff_label)")) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    geom_vline(xintercept = BASE_FC, linetype = "dashed",
               colour = "grey40", linewidth = 0.5) +
    facet_wrap(~ condition, ncol = 2) +
    scale_colour_brewer(palette = "Dark2") +
    labs(
      title    = paste("Time eQTL threshold grid search —", title_suffix),
      subtitle = "Dashed line = baseline FC threshold (2.0)",
      x        = "FC threshold",
      y        = y_lab,
      colour   = "LFSR threshold",
      linetype = "Min |β|"
    ) +
    theme_classic(base_size = 13) +
    theme(strip.background = element_blank(),
          strip.text       = element_text(face = "bold"),
          legend.position  = "bottom")
}

ggsave(file.path(out_dir, paste0(prefix, "_grid_time_prop_pp_gt_0.9.png")),
       plot_grid_time(grid_time_results, "prop_pp_gt_0.9",
                      "Proportion of calls with pp > 0.9",
                      "% calls with pp > 0.9"),
       width = 10, height = 5, dpi = 300)

ggsave(file.path(out_dir, paste0(prefix, "_grid_time_n_retained.png")),
       plot_grid_time(grid_time_results, "n",
                      "Number of hard calls retained",
                      "N retained"),
       width = 10, height = 5, dpi = 300)

ggsave(file.path(out_dir, paste0(prefix, "_grid_time_median_pp.png")),
       plot_grid_time(grid_time_results, "median_pp",
                      "Median posterior probability",
                      "Median pp"),
       width = 10, height = 5, dpi = 300)
cat("  Saved: time eQTL grid plots\n")

################################################################################
# 6. Grid search: RxT
#
#  Varying:
#    min_delta_diff : 0.10, 0.15, 0.20, 0.25, 0.30, 0.40
#    min_effect     : 0.05, 0.10, 0.15, 0.20
#    lfsr_threshold : 0.01, 0.025, 0.05
################################################################################

cat("\n--- Grid search: RxT ---\n")

dd_grid  <- c(0.10, 0.20, 0.30, 0.40. 0.50, 0.60, 0.70, 0.80)
eff_grid2 <- c(0.1)

grid_rxt <- expand.grid(
  min_delta_diff = dd_grid,
  min_effect     = eff_grid2,
  lfsr_threshold = lfsr_grid,
  stringsAsFactors = FALSE
)

grid_rxt_results <- pmap_dfr(grid_rxt, function(min_delta_diff, min_effect,
                                                  lfsr_threshold) {
  sig_any        <- res$lfsr_MBP_T6  < lfsr_threshold |
                    res$lfsr_MBP_T24 < lfsr_threshold |
                    res$lfsr_EtOH_T6  < lfsr_threshold |
                    res$lfsr_EtOH_T24 < lfsr_threshold
  eff_any        <- abs(res$pm_MBP_T6)  > min_effect |
                    abs(res$pm_MBP_T24) > min_effect |
                    abs(res$pm_EtOH_T6)  > min_effect |
                    abs(res$pm_EtOH_T24) > min_effect
  delta_T6       <- res$pm_MBP_T6  - res$pm_EtOH_T6
  delta_T24      <- res$pm_MBP_T24 - res$pm_EtOH_T24
  eff_delta      <- abs(delta_T6) > min_effect | abs(delta_T24) > min_effect
  large_change   <- abs(delta_T6 - delta_T24) > min_delta_diff
  # shared exclusion: re-derive at baseline FC (shared_T6/T24 are pre-computed)
  not_shared     <- !res$hard_shared_T6 & !res$hard_shared_T24

  hard <- sig_any & eff_any & eff_delta & large_change & not_shared
  sub  <- res[hard, ]

  cbind(
    data.frame(min_delta_diff, min_effect, lfsr_threshold,
               stringsAsFactors = FALSE),
    summarise_grid(sub, "pp_RxT")
  )
})

# ── Heatmap: prop_pp_gt_0.9 — min_delta_diff x min_effect, facet by LFSR ─────
grid_rxt_results$lfsr_label <- paste0("LFSR < ", grid_rxt_results$lfsr_threshold)

p_rxt_heat_prop <- ggplot(grid_rxt_results,
                           aes(x = factor(min_delta_diff),
                               y = factor(min_effect),
                               fill = prop_pp_gt_0.9)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f\n(n=%d)", prop_pp_gt_0.9, n)),
            size = 2.8) +
  scale_fill_gradient2(low = "#F7F7F7", mid = "#74ADD1", high = "#313695",
                       midpoint = 0.75, limits = c(0, 1),
                       name = "Prop.\npp > 0.9") +
  facet_wrap(~ lfsr_label, ncol = 3) +
  labs(
    title    = "RxT threshold grid search — proportion of calls with pp > 0.9",
    subtitle = "Cell label: proportion (n retained). Baseline: delta_diff=0.20, min_effect=0.10",
    x        = "min |Δ_T6 − Δ_T24| threshold",
    y        = "Min |β| threshold"
  ) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

p_rxt_heat_n <- ggplot(grid_rxt_results,
                        aes(x = factor(min_delta_diff),
                            y = factor(min_effect),
                            fill = n)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = n), size = 3) +
  scale_fill_gradient(low = "#FEF0D9", high = "#B30000",
                      name = "N retained") +
  facet_wrap(~ lfsr_label, ncol = 3) +
  labs(
    title = "RxT threshold grid search — N retained",
    x     = "min |Δ_T6 − Δ_T24| threshold",
    y     = "Min |β| threshold"
  ) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

ggsave(file.path(out_dir, paste0(prefix, "_grid_RxT_prop_pp_gt_0.9.png")),
       p_rxt_heat_prop, width = 14, height = 6, dpi = 300)
ggsave(file.path(out_dir, paste0(prefix, "_grid_RxT_n_retained.png")),
       p_rxt_heat_n,    width = 14, height = 6, dpi = 300)
cat("  Saved: RxT grid heatmaps\n")

################################################################################
# 7. Tradeoff plot: N retained vs % pp > 0.9 (all classes combined)
#    Each point is a threshold combination; colour = class
################################################################################

cat("\n--- Generating tradeoff plots ---\n")

# reQTL: combine T6 and T24, keep only LFSR = baseline for clarity
rq_trade <- grid_reqtl_results %>%
  filter(lfsr_threshold == BASE_LFSR) %>%
  mutate(class = paste0("reQTL_", timepoint)) %>%
  select(class, fc_threshold, min_effect, n, prop_pp_gt_0.9, median_pp)

# time: combine MBP and EtOH, keep baseline LFSR
tm_trade <- grid_time_results %>%
  filter(lfsr_threshold == BASE_LFSR) %>%
  mutate(class = paste0("time_", condition)) %>%
  select(class, fc_threshold, min_effect, n, prop_pp_gt_0.9, median_pp)

# RxT: keep baseline LFSR
rxt_trade <- grid_rxt_results %>%
  filter(lfsr_threshold == BASE_LFSR) %>%
  mutate(class = "RxT",
         fc_threshold = min_delta_diff) %>%
  select(class, fc_threshold, min_effect, n, prop_pp_gt_0.9, median_pp)

trade_all <- bind_rows(rq_trade, tm_trade, rxt_trade) %>%
  mutate(class = factor(class, levels = response_classes))

p_trade <- ggplot(trade_all,
                  aes(x = n, y = prop_pp_gt_0.9,
                      colour = class, shape = factor(min_effect))) +
  geom_point(size = 3, alpha = 0.8) +
  geom_hline(yintercept = 0.9, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = CLASS_COLS) +
  scale_x_log10() +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  labs(
    title    = "N retained vs proportion of calls with pp > 0.9",
    subtitle = "At baseline LFSR threshold (0.05). Each point = one threshold combination.",
    x        = "Number of hard calls retained (log scale)",
    y        = "Proportion with pp > 0.9",
    colour   = "Class",
    shape    = "Min |β|"
  ) +
  theme_classic(base_size = 13) +
  theme(legend.position = "right")

ggsave(file.path(out_dir, paste0(prefix, "_tradeoff_n_vs_prop_pp_gt_0.9.png")),
       p_trade, width = 10, height = 6, dpi = 300)
cat("  Saved: tradeoff plot\n")

################################################################################
# 8. Recommended thresholds — identify combinations where prop_pp_gt_0.9 >= 0.90
#    and report the one with the most calls retained
################################################################################

cat("\n--- Recommended thresholds (prop_pp_gt_0.9 >= 0.90) ---\n")

recommend <- function(df, class_label, threshold_cols) {
  best <- df %>%
    filter(prop_pp_gt_0.9 >= 0.90) %>%
    arrange(desc(n)) %>%
    slice(1)
  if (nrow(best) == 0) {
    cat(sprintf("  %-12s: no combination achieves >= 90%% pp > 0.9\n", class_label))
    return(invisible(NULL))
  }
  cat(sprintf("  %-12s: %s  →  n=%d, prop_pp>0.9=%.3f, median_pp=%.3f\n",
              class_label,
              paste(sapply(threshold_cols, function(c) sprintf("%s=%.3f", c, best[[c]])),
                    collapse = ", "),
              best$n, best$prop_pp_gt_0.9, best$median_pp))
  best
}

rec_rq_t6  <- recommend(grid_reqtl_results %>% filter(timepoint == "T6"),
                         "reQTL_T6",  c("fc_threshold", "lfsr_threshold", "min_effect"))
rec_rq_t24 <- recommend(grid_reqtl_results %>% filter(timepoint == "T24"),
                         "reQTL_T24", c("fc_threshold", "lfsr_threshold", "min_effect"))
rec_tm_mbp <- recommend(grid_time_results %>% filter(condition == "MBP"),
                         "time_MBP",  c("fc_threshold", "lfsr_threshold", "min_effect"))
rec_tm_eth <- recommend(grid_time_results %>% filter(condition == "EtOH"),
                         "time_EtOH", c("fc_threshold", "lfsr_threshold", "min_effect"))
rec_rxt    <- recommend(grid_rxt_results,
                         "RxT",       c("min_delta_diff", "min_effect", "lfsr_threshold"))

################################################################################
# 9. Save full grid search results
################################################################################

cat("\n--- Saving grid search results ---\n")

fwrite(grid_reqtl_results,
       file.path(out_dir, paste0(prefix, "_grid_results_reQTL.csv")))
fwrite(grid_time_results,
       file.path(out_dir, paste0(prefix, "_grid_results_time.csv")))
fwrite(grid_rxt_results,
       file.path(out_dir, paste0(prefix, "_grid_results_RxT.csv")))

cat("  Saved: grid result CSVs\n")

cat("\n=== COMPLETE ===\n")
cat("All outputs written to:", out_dir, "\n")