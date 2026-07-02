#!/usr/bin/env Rscript
################################################################################
# classify_mashr_v2.R
# Classifies all mashr variant-gene pairs into:
#   Variant level: shared_T6, shared_T24, reQTL_T6, reQTL_T24,
#                  time_MBP, time_EtOH, RxT
#   eGene level:   shared, response, time, RxT (non-exclusive except shared)
#
# Mutual exclusivity rules:
#   Variant: Shared_T6 excl. reQTL_T6, all Time, RxT (same logic for T24)
#            reQTL and Time are NOT mutually exclusive
#            RxT excl. Shared (any timepoint)
#   eGene:   Shared excl. all others (priority: response/time/RxT > shared)
#            Response, Time, RxT can co-occur freely
#
# Output: one .txt.gz file with all variant-gene pairs and classification columns
################################################################################

library(data.table)
library(dplyr)

# ── Configuration ──────────────────────────────────────────────────────────────
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir <- file.path(base_dir, "mash_results")
out_dir  <- file.path(mash_dir, "figures")

setwd(mash_dir)

# Thresholds
lfsr_threshold <- 0.05
min_effect     <- 0.1
fc_threshold   <- 2.0
min_delta_diff <- 0.2   # minimum absolute difference between delta_T6 and delta_T24

TODAY <- format(Sys.time(), "%m%d%Y")

cat("\n=== mashr classification v2 ===\n")
cat("LFSR threshold:     ", lfsr_threshold, "\n")
cat("Min effect (|β|):   ", min_effect, "\n")
cat("FC threshold:       ", fc_threshold, "\n")

################################################################################
# 1. Load mashr results
################################################################################

cat("\n--- Loading mashr results ---\n")

cols <- fread("conditions-colnames.txt", header = FALSE)$V1
cat("Conditions:", paste(cols, collapse = ", "), "\n")

cat("Loading LFSR...\n")
lfsr_all <- fread("mash_lfsr_combined.txt.gz")
lfsr_all <- as.data.frame(lfsr_all)
rownames(lfsr_all) <- lfsr_all$variant_gene
lfsr_all <- lfsr_all[, -1]
colnames(lfsr_all) <- cols

cat("Loading posterior means...\n")
mean_all <- fread("mash_posterior_mean_combined.txt.gz")
mean_all <- as.data.frame(mean_all)
rownames(mean_all) <- mean_all$variant_gene
mean_all <- mean_all[, -1]
colnames(mean_all) <- cols

cat("Loading posterior SDs...\n")
sd_all <- fread("mash_posterior_SD_combined.txt.gz")
sd_all <- as.data.frame(sd_all)
rownames(sd_all) <- sd_all$variant_gene
sd_all <- sd_all[, -1]
colnames(sd_all) <- cols

cat("Loaded", nrow(lfsr_all), "variant-gene pairs\n")

# Condition column names
mbp_t6  <- "MBP_T6"
mbp_t24 <- "MBP_T24"
eth_t6  <- "EtOH_T6"
eth_t24 <- "EtOH_T24"

################################################################################
# 2. Compute derived deltas
################################################################################

cat("\n--- Computing deltas ---\n")

delta_T6        <- mean_all[[mbp_t6]]  - mean_all[[eth_t6]]   # MBP - EtOH at T6
delta_T24       <- mean_all[[mbp_t24]] - mean_all[[eth_t24]]  # MBP - EtOH at T24
delta_time_MBP  <- mean_all[[mbp_t24]] - mean_all[[mbp_t6]]   # MBP T24 - T6
delta_time_EtOH <- mean_all[[eth_t24]] - mean_all[[eth_t6]]   # EtOH T24 - T6

# Delta-delta FC for RxT: how much does the treatment contrast change over time?
delta_delta_fc <- abs(delta_T6 / delta_T24)
delta_delta_fc[!is.finite(delta_delta_fc)] <- Inf

################################################################################
# 3. Significance and effect flags
################################################################################

cat("\n--- Computing significance flags ---\n")

sig_mbp_t6  <- lfsr_all[[mbp_t6]]  < lfsr_threshold
sig_mbp_t24 <- lfsr_all[[mbp_t24]] < lfsr_threshold
sig_eth_t6  <- lfsr_all[[eth_t6]]  < lfsr_threshold
sig_eth_t24 <- lfsr_all[[eth_t24]] < lfsr_threshold

eff_mbp_t6  <- abs(mean_all[[mbp_t6]])  > min_effect
eff_mbp_t24 <- abs(mean_all[[mbp_t24]]) > min_effect
eff_eth_t6  <- abs(mean_all[[eth_t6]])  > min_effect
eff_eth_t24 <- abs(mean_all[[eth_t24]]) > min_effect

################################################################################
# 4. Shared eQTL (per timepoint)
#    sig in either MBP or EtOH at that timepoint
#    |β| > 0.1 in either
#    same sign AND FC < 2 between MBP and EtOH
################################################################################

cat("\n--- Classifying shared eQTLs ---\n")

# T6
sig_either_t6  <- sig_mbp_t6  | sig_eth_t6
eff_either_t6  <- eff_mbp_t6  | eff_eth_t6
same_sign_t6   <- (mean_all[[mbp_t6]] > 0 & mean_all[[eth_t6]] > 0) |
                  (mean_all[[mbp_t6]] < 0 & mean_all[[eth_t6]] < 0)
fc_t6          <- abs(mean_all[[mbp_t6]] / mean_all[[eth_t6]])
fc_t6[!is.finite(fc_t6)] <- Inf
sim_mag_t6     <- fc_t6 <= fc_threshold & fc_t6 >= (1 / fc_threshold)

shared_T6_raw  <- sig_either_t6 & eff_either_t6 & same_sign_t6 & sim_mag_t6

# T24
sig_either_t24 <- sig_mbp_t24 | sig_eth_t24
eff_either_t24 <- eff_mbp_t24 | eff_eth_t24
same_sign_t24  <- (mean_all[[mbp_t24]] > 0 & mean_all[[eth_t24]] > 0) |
                  (mean_all[[mbp_t24]] < 0 & mean_all[[eth_t24]] < 0)
fc_t24         <- abs(mean_all[[mbp_t24]] / mean_all[[eth_t24]])
fc_t24[!is.finite(fc_t24)] <- Inf
sim_mag_t24    <- fc_t24 <= fc_threshold & fc_t24 >= (1 / fc_threshold)

shared_T24_raw <- sig_either_t24 & eff_either_t24 & same_sign_t24 & sim_mag_t24

cat("Shared eQTL T6 (raw):  ", sum(shared_T6_raw), "\n")
cat("Shared eQTL T24 (raw): ", sum(shared_T24_raw), "\n")

################################################################################
# 5. reQTL (per timepoint)
#    sig in either MBP or EtOH at that timepoint
#    |β| > 0.1 in either
#    opposite sign OR FC > 2
#    NOT shared at that same timepoint
################################################################################

cat("\n--- Classifying reQTLs ---\n")

# T6
opp_sign_t6   <- sign(mean_all[[mbp_t6]]) != sign(mean_all[[eth_t6]])
large_diff_t6 <- fc_t6 > fc_threshold | fc_t6 < (1 / fc_threshold)
reQTL_T6      <- sig_either_t6 & eff_either_t6 &
                 (opp_sign_t6 | large_diff_t6) & !shared_T6_raw

# T24
opp_sign_t24   <- sign(mean_all[[mbp_t24]]) != sign(mean_all[[eth_t24]])
large_diff_t24 <- fc_t24 > fc_threshold | fc_t24 < (1 / fc_threshold)
reQTL_T24      <- sig_either_t24 & eff_either_t24 &
                  (opp_sign_t24 | large_diff_t24) & !shared_T24_raw

cat("reQTL T6:  ", sum(reQTL_T6), "\n")
cat("reQTL T24: ", sum(reQTL_T24), "\n")

################################################################################
# 6. Time eQTL (per condition: MBP and EtOH independently)
#    sig in either T6 or T24 within condition
#    |β| > 0.1 in either T6 or T24 within condition
#    opposite sign OR FC > 2 between T6 and T24 within condition
#    NOT shared at either timepoint
################################################################################

cat("\n--- Classifying time eQTLs ---\n")

# MBP
sig_either_mbp  <- sig_mbp_t6  | sig_mbp_t24
eff_either_mbp  <- eff_mbp_t6  | eff_mbp_t24
opp_time_mbp    <- sign(mean_all[[mbp_t6]]) != sign(mean_all[[mbp_t24]])
fc_time_mbp     <- abs(mean_all[[mbp_t6]] / mean_all[[mbp_t24]])
fc_time_mbp[!is.finite(fc_time_mbp)] <- Inf
large_time_mbp  <- fc_time_mbp > fc_threshold | fc_time_mbp < (1 / fc_threshold)
not_shared_mbp  <- !shared_T6_raw & !shared_T24_raw

time_MBP <- sig_either_mbp & eff_either_mbp &
            (opp_time_mbp | large_time_mbp) & not_shared_mbp

# EtOH
sig_either_eth  <- sig_eth_t6  | sig_eth_t24
eff_either_eth  <- eff_eth_t6  | eff_eth_t24
opp_time_eth    <- sign(mean_all[[eth_t6]]) != sign(mean_all[[eth_t24]])
fc_time_eth     <- abs(mean_all[[eth_t6]] / mean_all[[eth_t24]])
fc_time_eth[!is.finite(fc_time_eth)] <- Inf
large_time_eth  <- fc_time_eth > fc_threshold | fc_time_eth < (1 / fc_threshold)
not_shared_eth  <- !shared_T6_raw & !shared_T24_raw

time_EtOH <- sig_either_eth & eff_either_eth &
             (opp_time_eth | large_time_eth) & not_shared_eth

cat("Time eQTL MBP:  ", sum(time_MBP), "\n")
cat("Time eQTL EtOH: ", sum(time_EtOH), "\n")

################################################################################
# 7. RxT-eQTL
#    LFSR < 0.05 AND |β| > 0.1 in ANY of the 4 contexts
#    At least one meaningful treatment contrast:
#      |delta_T6| > 0.1 OR |delta_T24| > 0.1
#    Absolute difference between treatment contrasts across timepoints:
#      |delta_T6 - delta_T24| > 0.2
#    NOT shared at either timepoint
################################################################################

cat("\n--- Classifying RxT-eQTLs ---\n")

sig_any          <- sig_mbp_t6 | sig_mbp_t24 | sig_eth_t6 | sig_eth_t24
eff_any          <- eff_mbp_t6 | eff_mbp_t24 | eff_eth_t6 | eff_eth_t24
eff_delta_either <- abs(delta_T6) > min_effect | abs(delta_T24) > min_effect
large_change     <- abs(delta_T6 - delta_T24) > min_delta_diff
not_shared       <- !shared_T6_raw & !shared_T24_raw

RxT <- sig_any & eff_any & eff_delta_either & large_change & not_shared

cat("RxT-eQTL:", sum(RxT), "\n")

# Verify the problematic variant is now excluded
problem_var <- "ENSG00000176788_5:16688775:G:A"
if (problem_var %in% rownames(lfsr_all)) {
  idx <- which(rownames(lfsr_all) == problem_var)
  cat("Verification — ENSG00000176788_5:16688775:G:A:\n")
  cat("  delta_T6:  ", round(delta_T6[idx], 6), "\n")
  cat("  delta_T24: ", round(delta_T24[idx], 6), "\n")
  cat("  delta_diff:", round(abs(delta_T6[idx] - delta_T24[idx]), 6), "\n")
  cat("  RxT:       ", RxT[idx], "\n")
}

################################################################################
# 8. Apply mutual exclusivity to shared classes
#    Shared_T6 is invalidated if variant is also reQTL_T6, any time, or RxT
#    Shared_T24 is invalidated if variant is also reQTL_T24, any time, or RxT
################################################################################

cat("\n--- Applying mutual exclusivity to shared classes ---\n")

shared_T6  <- shared_T6_raw  & !reQTL_T6 & !time_MBP & !time_EtOH & !RxT
shared_T24 <- shared_T24_raw & !reQTL_T24 & !time_MBP & !time_EtOH & !RxT

cat("Shared eQTL T6 (final):  ", sum(shared_T6), "\n")
cat("Shared eQTL T24 (final): ", sum(shared_T24), "\n")

################################################################################
# 9. Build variant_class string (comma-separated)
################################################################################

cat("\n--- Building variant_class string ---\n")

variant_class <- apply(
  data.frame(
    shared_T6  = shared_T6,
    shared_T24 = shared_T24,
    reQTL_T6   = reQTL_T6,
    reQTL_T24  = reQTL_T24,
    time_MBP   = time_MBP,
    time_EtOH  = time_EtOH,
    RxT        = RxT
  ),
  1,
  function(x) {
    labels <- c("shared_T6", "shared_T24", "reQTL_T6", "reQTL_T24",
                "time_MBP", "time_EtOH", "RxT")
    hits <- labels[as.logical(x)]
    if (length(hits) == 0) "none" else paste(hits, collapse = ", ")
  }
)

cat("Classification counts:\n")
print(table(variant_class)[order(-table(variant_class))][1:20])

################################################################################
# 10. eGene-level classification
#     Roll up per gene using any() across all variant-gene pairs
#     Priority: response/time/RxT always overrides shared
################################################################################

cat("\n--- Computing eGene classifications ---\n")

gene_ids <- sapply(strsplit(rownames(lfsr_all), "_"), function(x) x[1])

gene_flags <- data.frame(
  gene       = gene_ids,
  shared_T6  = shared_T6,
  shared_T24 = shared_T24,
  reQTL_T6   = reQTL_T6,
  reQTL_T24  = reQTL_T24,
  time_MBP   = time_MBP,
  time_EtOH  = time_EtOH,
  RxT        = RxT
) %>%
  group_by(gene) %>%
  summarise(
    any_shared_T6  = any(shared_T6),
    any_shared_T24 = any(shared_T24),
    any_reQTL_T6   = any(reQTL_T6),
    any_reQTL_T24  = any(reQTL_T24),
    any_time_MBP   = any(time_MBP),
    any_time_EtOH  = any(time_EtOH),
    any_RxT        = any(RxT),
    .groups = "drop"
  ) %>%
  mutate(
    has_response = any_reQTL_T6  | any_reQTL_T24,
    has_time     = any_time_MBP  | any_time_EtOH,
    has_RxT      = any_RxT,
    has_any_nonshared = has_response | has_time | has_RxT,

    # Shared eGene: only if no response, time, or RxT variants at all
    is_shared_egene   = !has_any_nonshared & (any_shared_T6 | any_shared_T24),
    is_response_egene = has_response,
    is_time_egene     = has_time,
    is_RxT_egene      = has_RxT,

    # eGene class string (comma-separated, all applicable labels)
    egene_class = apply(
      data.frame(
        shared   = is_shared_egene,
        response = is_response_egene,
        time     = is_time_egene,
        RxT      = is_RxT_egene
      ),
      1,
      function(x) {
        labels <- c("shared", "response", "time", "RxT")
        hits   <- labels[as.logical(x)]
        if (length(hits) == 0) "unclassified" else paste(hits, collapse = ", ")
      }
    )
  )

cat("\neGene classification summary:\n")
print(table(gene_flags$egene_class)[order(-table(gene_flags$egene_class))])

cat("\nKey counts:\n")
cat("  Shared eGenes:   ", sum(gene_flags$is_shared_egene),   "\n")
cat("  Response eGenes: ", sum(gene_flags$is_response_egene), "\n")
cat("  Time eGenes:     ", sum(gene_flags$is_time_egene),     "\n")
cat("  RxT-eGenes:      ", sum(gene_flags$is_RxT_egene),      "\n")
cat("  Unclassified:    ",
    sum(gene_flags$egene_class == "unclassified"), "\n")

################################################################################
# 11. Filter to classified pairs and assemble output
################################################################################

cat("\n--- Assembling output ---\n")

any_classified <- shared_T6 | shared_T24 | reQTL_T6 | reQTL_T24 |
                  time_MBP  | time_EtOH  | RxT

cat("Total pairs with at least one classification:",
    sum(any_classified), "\n")

# Join eGene flags back to variant rows
vg_ids    <- rownames(lfsr_all)[any_classified]
gene_ids_filtered <- sapply(strsplit(vg_ids, "_"), function(x) x[1])

egene_join <- gene_flags %>%
  select(gene, egene_class, is_shared_egene, is_response_egene,
         is_time_egene, is_RxT_egene)

out <- data.frame(
  variant_gene = vg_ids,
  gene         = gene_ids_filtered,

  # Raw posterior means
  mean_MBP_T6  = mean_all[[mbp_t6]][any_classified],
  mean_EtOH_T6 = mean_all[[eth_t6]][any_classified],
  mean_MBP_T24 = mean_all[[mbp_t24]][any_classified],
  mean_EtOH_T24= mean_all[[eth_t24]][any_classified],

  # LFSR
  lfsr_MBP_T6  = lfsr_all[[mbp_t6]][any_classified],
  lfsr_EtOH_T6 = lfsr_all[[eth_t6]][any_classified],
  lfsr_MBP_T24 = lfsr_all[[mbp_t24]][any_classified],
  lfsr_EtOH_T24= lfsr_all[[eth_t24]][any_classified],

  # Posterior SDs
  sd_MBP_T6    = sd_all[[mbp_t6]][any_classified],
  sd_EtOH_T6   = sd_all[[eth_t6]][any_classified],
  sd_MBP_T24   = sd_all[[mbp_t24]][any_classified],
  sd_EtOH_T24  = sd_all[[eth_t24]][any_classified],

  # Derived deltas
  delta_T6        = delta_T6[any_classified],
  delta_T24       = delta_T24[any_classified],
  delta_time_MBP  = delta_time_MBP[any_classified],
  delta_time_EtOH = delta_time_EtOH[any_classified],
  delta_delta_fc  = delta_delta_fc[any_classified],

  # Variant-level boolean classifications
  shared_T6  = shared_T6[any_classified],
  shared_T24 = shared_T24[any_classified],
  reQTL_T6   = reQTL_T6[any_classified],
  reQTL_T24  = reQTL_T24[any_classified],
  time_MBP   = time_MBP[any_classified],
  time_EtOH  = time_EtOH[any_classified],
  RxT        = RxT[any_classified],

  # Variant-level class string
  variant_class = variant_class[any_classified],

  stringsAsFactors = FALSE
) %>%
  left_join(egene_join, by = "gene")

cat("Output data frame:", nrow(out), "rows x", ncol(out), "columns\n")

# ── Diagnose unclassified genes ───────────────────────────────────────────────
cat("\n--- Diagnosing unclassified eGenes ---\n")

# Get variant-gene IDs belonging to unclassified genes
unclassified_genes <- gene_flags %>%
  filter(egene_class == "unclassified") %>%
  pull(gene)

# Pull their variant rows from the FULL data (before any_classified filter)
# using the gene_ids vector computed earlier
unclassified_variants <- data.frame(
  gene          = gene_ids,
  mean_MBP_T6   = mean_all[[mbp_t6]],
  mean_EtOH_T6  = mean_all[[eth_t6]],
  mean_MBP_T24  = mean_all[[mbp_t24]],
  mean_EtOH_T24 = mean_all[[eth_t24]],
  lfsr_MBP_T6   = lfsr_all[[mbp_t6]],
  lfsr_EtOH_T6  = lfsr_all[[eth_t6]],
  lfsr_MBP_T24  = lfsr_all[[mbp_t24]],
  lfsr_EtOH_T24 = lfsr_all[[eth_t24]]
) %>%
  filter(gene %in% unclassified_genes)

unclassified_diag <- unclassified_variants %>%
  summarise(
    n_pairs         = n(),
    pct_sig_lfsr    = mean(lfsr_MBP_T6  < lfsr_threshold |
                           lfsr_EtOH_T6 < lfsr_threshold |
                           lfsr_MBP_T24  < lfsr_threshold |
                           lfsr_EtOH_T24 < lfsr_threshold),
    pct_pass_effect = mean(abs(mean_MBP_T6)  > min_effect |
                           abs(mean_EtOH_T6) > min_effect |
                           abs(mean_MBP_T24)  > min_effect |
                           abs(mean_EtOH_T24) > min_effect),
    pct_pass_both   = mean((lfsr_MBP_T6  < lfsr_threshold |
                            lfsr_EtOH_T6 < lfsr_threshold |
                            lfsr_MBP_T24  < lfsr_threshold |
                            lfsr_EtOH_T24 < lfsr_threshold) &
                           (abs(mean_MBP_T6)  > min_effect |
                            abs(mean_EtOH_T6) > min_effect |
                            abs(mean_MBP_T24)  > min_effect |
                            abs(mean_EtOH_T24) > min_effect))
  )

cat("  Unclassified genes:             ", length(unclassified_genes), "\n")
cat("  Unclassified variant-gene pairs:", unclassified_diag$n_pairs, "\n")
cat("  % passing LFSR gate:            ",
    round(unclassified_diag$pct_sig_lfsr * 100, 1), "%\n")
cat("  % passing effect size gate:     ",
    round(unclassified_diag$pct_pass_effect * 100, 1), "%\n")
cat("  % passing BOTH gates:           ",
    round(unclassified_diag$pct_pass_both * 100, 1), "%\n")
cat("  (pairs passing both gates but unclassified likely fail FC thresholds)\n")
################################################################################
# 12. Save output
################################################################################

cat("\n--- Saving output ---\n")

out_file <- file.path(out_dir,
                      paste0(TODAY, "_mashr_classified.txt.gz"))
fwrite(out, out_file, sep = "\t", quote = FALSE)
cat("Saved:", out_file, "\n")

################################################################################
# 13. Save eGene summary separately
################################################################################

egene_file <- file.path(out_dir,
                        paste0(TODAY, "_mashr_egene_classifications.txt.gz"))
fwrite(gene_flags, egene_file, sep = "\t", quote = FALSE)
cat("Saved:", egene_file, "\n")

################################################################################
# 14. Summary
################################################################################

cat("\n=== SUMMARY ===\n")
cat("Total variant-gene pairs tested:", nrow(lfsr_all), "\n")
cat("Total classified pairs:         ", nrow(out), "\n")

cat("\nRxT classification thresholds:\n")
cat("  Min effect (any context):    |β| > ", min_effect, "\n")
cat("  Min delta (either TP):       |Δ| > ", min_effect, "\n")
cat("  Min delta difference:        |Δ_T6 - Δ_T24| > ", min_delta_diff, "\n")

cat("\nVariant-level counts:\n")
cat("  Shared eQTL T6:  ", sum(shared_T6),  "\n")
cat("  Shared eQTL T24: ", sum(shared_T24), "\n")
cat("  reQTL T6:        ", sum(reQTL_T6),   "\n")
cat("  reQTL T24:       ", sum(reQTL_T24),  "\n")
cat("  Time eQTL MBP:   ", sum(time_MBP),   "\n")
cat("  Time eQTL EtOH:  ", sum(time_EtOH),  "\n")
cat("  RxT-eQTL:        ", sum(RxT),        "\n")

cat("\neGene-level counts:\n")
cat("  Shared eGenes:   ", sum(gene_flags$is_shared_egene),   "\n")
cat("  Response eGenes: ", sum(gene_flags$is_response_egene), "\n")
cat("  Time eGenes:     ", sum(gene_flags$is_time_egene),     "\n")
cat("  RxT-eGenes:      ", sum(gene_flags$is_RxT_egene),      "\n")

cat("\n=== OUTPUT FILES ===\n")
cat(out_file,    "— all classified variant-gene pairs\n")
cat(egene_file,  "— eGene-level classification summary\n")

cat("\n=== COMPLETE ===\n")



#!/usr/bin/env Rscript
################################################################################
# visualize_mashr_v2.R
# Visualizations for mashr v2 classifications:
#   Plot 1:  Upset plot — variant level (top-level classes)
#   Plot 2:  Upset plot — eGene level
#   Plot 3:  reQTL delta-delta scatter (T6 vs T24)
#   Plot 4:  Time eQTL temporal trajectory (MBP and EtOH panels)
#   Plot 5:  eGene profile stacked bar (grouped by n classes)
#   Plot 6:  Co-occurrence heatmap — eGene level (4 non-shared classes)
#   Plot 7:  RxT-eQTL: delta_T6 vs delta_T24 colored by sign/magnitude
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(scales)
  library(ComplexUpset)
  library(ggnewscale)
  library(grid)
  library(gridExtra)
  library(patchwork)
})

# ── Configuration ──────────────────────────────────────────────────────────────
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir <- file.path(base_dir, "mash_results", "ASHG")
out_dir  <- file.path(mash_dir, "plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

PNG_DPI <- 300
TODAY   <- format(Sys.time(), "%m%d%Y")

# ── Class definitions ──────────────────────────────────────────────────────────
top_classes <- c("shared_T6", "shared_T24",
                 "reQTL_T6",  "reQTL_T24",
                 "time_MBP",  "time_EtOH",
                 "RxT")

rt_classes <- c("reQTL_T6", "reQTL_T24", "time_MBP", "time_EtOH", "RxT")

class_labels <- c(
  "shared_T6"  = "Shared T6",
  "shared_T24" = "Shared T24",
  "reQTL_T6"   = "reQTL T6",
  "reQTL_T24"  = "reQTL T24",
  "time_MBP"   = "Time eQTL MBP",
  "time_EtOH"  = "Time eQTL EtOH",
  "RxT"        = "RxT-eQTL"
)

short_labels <- c(
  "shared_T6"  = "Sh.T6",
  "shared_T24" = "Sh.T24",
  "reQTL_T6"   = "re.T6",
  "reQTL_T24"  = "re.T24",
  "time_MBP"   = "Time.MBP",
  "time_EtOH"  = "Time.EtOH",
  "RxT"        = "RxT"
)

class_colors <- c(
  "shared_T6"  = "#2166AC",
  "shared_T24" = "#92C5DE",
  "reQTL_T6"   = "#B2182B",
  "reQTL_T24"  = "#F4A582",
  "time_MBP"   = "#1B7837",
  "time_EtOH"  = "#A6D96A",
  "RxT"        = "#762A83"
)

# ── Shared theme ───────────────────────────────────────────────────────────────
theme_mashr <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 2,
                                   margin = margin(b = 3)),
      plot.subtitle = element_text(color = "grey40", size = base_size - 1,
                                   margin = margin(b = 8)),
      plot.caption  = element_text(color = "grey55", size = base_size - 3,
                                   hjust = 0, margin = margin(t = 6)),
      axis.line     = element_line(color = "grey30", linewidth = 0.5),
      axis.ticks    = element_line(color = "grey50"),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1, color = "grey20"),
      panel.grid.major = element_line(color = "grey93", linetype = "dashed",
                                      linewidth = 0.4),
      panel.grid.minor = element_blank(),
      legend.title  = element_text(size = base_size - 2, face = "bold"),
      legend.text   = element_text(size = base_size - 3),
      legend.key.size = unit(0.45, "cm"),
      plot.margin   = margin(12, 14, 10, 12)
    )
}

################################################################################
# Load data
################################################################################

cat("\n=== Loading classified pairs ===\n")

dat   <- fread("/rs/rs_grp_gxp/RNAseq_analysis/phthalates/mash_results/06042026_mashr_classified.txt.gz", data.table = FALSE)
egene <- fread("/rs/rs_grp_gxp/RNAseq_analysis/phthalates/mash_results/06042026_mashr_egene_classifications.txt.gz", data.table = FALSE)

for (col in top_classes) dat[[col]] <- as.logical(dat[[col]])
egene$is_shared_egene   <- as.logical(egene$is_shared_egene)
egene$is_response_egene <- as.logical(egene$is_response_egene)
egene$is_time_egene     <- as.logical(egene$is_time_egene)
egene$is_RxT_egene      <- as.logical(egene$is_RxT_egene)

cat("Loaded", nrow(dat), "classified variant-gene pairs\n")
cat("Loaded", nrow(egene), "eGenes\n")

################################################################################
# Pseudo-log sqrt transformer for upset plots
################################################################################

make_sqrt_trans <- function(max_val) {
  raw_breaks <- pretty(c(0, sqrt(max_val)), n = 8)
  raw_breaks <- unique(round(raw_breaks^2))
  raw_breaks <- raw_breaks[raw_breaks >= 0 & raw_breaks <= max_val * 1.05]
  trans_new(
    name      = "sqrt_clean",
    transform = sqrt,
    inverse   = function(x) x^2,
    breaks    = function(x) raw_breaks,
    format    = label_comma()
  )
}

################################################################################
# Plot 1: Upset — variant level
################################################################################

cat("\n=== Plot 1: Upset variant level ===\n")

dat_upset <- dat %>% select(variant_gene, all_of(top_classes)) %>%
  as.data.frame()

colnames(dat_upset)[colnames(dat_upset) %in% names(class_labels)] <-
  class_labels[colnames(dat_upset)[colnames(dat_upset) %in% names(class_labels)]]
plot_classes_v <- class_labels[top_classes]

max_isect_v <- max(colSums(dat_upset[, plot_classes_v], na.rm = TRUE))
sqrt_v      <- make_sqrt_trans(max_isect_v)

p1 <- upset(
  dat_upset,
  intersect = plot_classes_v,
  base_annotations = list(
    "Intersection size" = (
      intersection_size(counts = TRUE,
                        mapping = aes(fill = "bar"),
                        text = list(size = 2.6, vjust = -0.4,
                                    check_overlap = FALSE)) +
        scale_fill_manual(values = c("bar" = "#2C3E50"), guide = "none") +
        scale_y_continuous(trans = sqrt_v,
                           expand = expansion(mult = c(0, 0.18)),
                           name = "Intersection size  (√ scale)") +
        theme(axis.title.y = element_text(size = 9),
              axis.text.y  = element_text(size = 8),
              panel.grid.major.y = element_line(color = "grey90",
                                                linetype = "dashed"))
    )
  ),
  set_sizes = (
    upset_set_size(geom = geom_bar(fill = "#2C3E50", width = 0.65)) +
      scale_x_continuous(trans = make_sqrt_trans(max_isect_v),
                         name = "Set size  (√ scale)") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
            axis.title.x = element_text(size = 8))
  ),
  matrix = intersection_matrix(
    geom = geom_point(size = 3), segment = geom_segment(linewidth = 0.8),
    outline_color = list(active = "#2C3E50", inactive = "grey80")
  ),
  themes = upset_modify_themes(list(
    "intersections_matrix" = theme(text = element_text(size = 9),
                                   axis.text = element_text(size = 9,
                                                            color = "grey20"))
  )),
  sort_sets = "descending", sort_intersections = "descending",
  width_ratio = 0.18, min_size = 1, name = ""
) +
  labs(title    = "eQTL Classification Overlap — Variant Level",
       subtitle = paste0("All top-level classes  |  n = ",
                         format(nrow(dat), big.mark = ","),
                         " classified variant-gene pairs"),
       caption  = "Y-axis on square-root scale.") +
  theme(plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(color = "grey40", size = 10),
        plot.caption  = element_text(color = "grey55", size = 8, hjust = 0),
        plot.margin   = margin(12, 12, 10, 12))

ggsave(file.path(out_dir, paste0(TODAY, "_upset_variant.png")),
       p1, width = 16, height = 10, dpi = PNG_DPI)
cat("  Saved: upset_variant.png\n")

################################################################################
# Plot 2: Upset — eGene level
################################################################################

cat("\n=== Plot 2: Upset eGene level ===\n")

egene_upset <- egene %>%
  select(gene,
         shared_T6  = any_shared_T6,
         shared_T24 = any_shared_T24,
         reQTL_T6   = any_reQTL_T6,
         reQTL_T24  = any_reQTL_T24,
         time_MBP   = any_time_MBP,
         time_EtOH  = any_time_EtOH,
         RxT        = any_RxT) %>%
  as.data.frame()

colnames(egene_upset)[colnames(egene_upset) %in% names(class_labels)] <-
  class_labels[colnames(egene_upset)[colnames(egene_upset) %in% names(class_labels)]]

max_isect_e <- max(colSums(egene_upset[, plot_classes_v], na.rm = TRUE))

p2 <- upset(
  egene_upset,
  intersect = plot_classes_v,
  base_annotations = list(
    "Intersection size" = (
      intersection_size(counts = TRUE,
                        mapping = aes(fill = "bar"),
                        text = list(size = 2.6, vjust = -0.4,
                                    check_overlap = FALSE)) +
        scale_fill_manual(values = c("bar" = "#2C3E50"), guide = "none") +
        scale_y_continuous(trans = make_sqrt_trans(max_isect_e),
                           expand = expansion(mult = c(0, 0.18)),
                           name = "Intersection size  (√ scale)") +
        theme(axis.title.y = element_text(size = 9),
              axis.text.y  = element_text(size = 8),
              panel.grid.major.y = element_line(color = "grey90",
                                                linetype = "dashed"))
    )
  ),
  set_sizes = (
    upset_set_size(geom = geom_bar(fill = "#2C3E50", width = 0.65)) +
      scale_x_continuous(trans = make_sqrt_trans(max_isect_e),
                         name = "Set size  (√ scale)") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
            axis.title.x = element_text(size = 8))
  ),
  matrix = intersection_matrix(
    geom = geom_point(size = 3), segment = geom_segment(linewidth = 0.8),
    outline_color = list(active = "#2C3E50", inactive = "grey80")
  ),
  themes = upset_modify_themes(list(
    "intersections_matrix" = theme(text = element_text(size = 9),
                                   axis.text = element_text(size = 9,
                                                            color = "grey20"))
  )),
  sort_sets = "descending", sort_intersections = "descending",
  width_ratio = 0.18, min_size = 1, name = ""
) +
  labs(title    = "eQTL Classification Overlap — eGene Level",
       subtitle = paste0("All top-level classes  |  n = ",
                         format(nrow(egene), big.mark = ","), " eGenes"),
       caption  = "Y-axis on square-root scale. A gene is counted in a class if any of its variants belong to that class.") +
  theme(plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(color = "grey40", size = 10),
        plot.caption  = element_text(color = "grey55", size = 8, hjust = 0),
        plot.margin   = margin(12, 12, 10, 12))

ggsave(file.path(out_dir, paste0(TODAY, "_upset_egene.png")),
       p2, width = 16, height = 10, dpi = PNG_DPI)
cat("  Saved: upset_egene.png\n")

################################################################################
# Plot 3: reQTL delta-delta
################################################################################

cat("\n=== Plot 3: reQTL delta-delta ===\n")

reQTL_dat <- dat %>%
  filter(reQTL_T6 | reQTL_T24) %>%
  mutate(
    subclass = case_when(
      reQTL_T6 & reQTL_T24 &
        sign(delta_T6) == sign(delta_T24) &
        abs(delta_T6 / delta_T24) <= 2 &
        abs(delta_T6 / delta_T24) >= 0.5  ~ "Both — Concordant",
      reQTL_T6 & reQTL_T24                ~ "Both — Discordant",
      reQTL_T6  & !reQTL_T24             ~ "T6 only",
      !reQTL_T6 & reQTL_T24              ~ "T24 only"
    ),
    subclass = factor(subclass, levels = c(
      "T6 only", "T24 only", "Both — Concordant", "Both — Discordant"
    ))
  )

sub_colors <- c(
  "T6 only"           = "#B2182B",
  "T24 only"          = "#2166AC",
  "Both — Concordant" = "#1B7837",
  "Both — Discordant" = "#E6AB02"
)

sc_counts  <- reQTL_dat %>% count(subclass)
sc_legend  <- setNames(
  paste0(sc_counts$subclass, "  (n=", format(sc_counts$n, big.mark = ","), ")"),
  sc_counts$subclass
)

lim <- quantile(c(abs(reQTL_dat$delta_T6), abs(reQTL_dat$delta_T24)),
                0.995, na.rm = TRUE)

p3 <- ggplot(reQTL_dat, aes(x = delta_T6, y = delta_T24)) +
  geom_hex(bins = 70, aes(fill = after_stat(log10(count + 1))), color = NA) +
  scale_fill_gradientn(
    colors = c("#F0F0F0", "#BDBDBD", "#737373", "#252525"),
    name   = "Density\nlog₁₀(n+1)",
    guide  = guide_colorbar(barwidth = 0.7, barheight = 5)
  ) +
  new_scale_fill() +
  geom_point(
    data   = reQTL_dat,
    aes(fill = subclass),
    shape  = 21, size = 1.6, alpha = 0.75, stroke = 0.15, color = "white"
  ) +
  scale_fill_manual(values = sub_colors, labels = sc_legend,
                    name = "reQTL subclass") +
  geom_hline(yintercept = 0, color = "grey25", linewidth = 0.5) +
  geom_vline(xintercept = 0, color = "grey25", linewidth = 0.5) +
  annotate("segment", x = -lim, xend = lim, y = -lim, yend = lim,
           color = "grey45", linewidth = 0.45, linetype = "dashed") +
  annotate("text", x = lim * 0.95, y = lim * 0.95,
           label = "FC = 1", size = 2.8, color = "grey40",
           hjust = 1, vjust = -0.3, fontface = "italic") +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(
    title    = "reQTL Δ Effect Size: T6 vs T24",
    subtitle = paste0("Δ = MBP − EtOH per timepoint  |  n = ",
                      format(nrow(reQTL_dat), big.mark = ","), " reQTL pairs"),
    caption  = "Hexbin density (grey) = all reQTL pairs. Colored points = classified subsets.",
    x = "Δ Effect Size at T6  (MBP − EtOH)",
    y = "Δ Effect Size at T24  (MBP − EtOH)"
  ) +
  theme_mashr() +
  theme(aspect.ratio = 1, legend.position = "right")

ggsave(file.path(out_dir, paste0(TODAY, "_reQTL_delta_delta.png")),
       p3, width = 10, height = 9, dpi = PNG_DPI)
cat("  Saved: reQTL_delta_delta.png\n")

################################################################################
# Plot 4: Time eQTL temporal trajectory (MBP and EtOH panels)
################################################################################

cat("\n=== Plot 4: Time eQTL trajectory ===\n")

time_dat <- dat %>%
  filter(time_MBP | time_EtOH) %>%
  mutate(
    time_subclass = case_when(
      time_MBP & time_EtOH &
        sign(delta_time_MBP) == sign(delta_time_EtOH) &
        abs(delta_time_MBP / delta_time_EtOH) <= 2 &
        abs(delta_time_MBP / delta_time_EtOH) >= 0.5 ~ "Both — Concordant",
      time_MBP & time_EtOH                            ~ "Both — Discordant",
      time_MBP  & !time_EtOH                          ~ "MBP only",
      !time_MBP & time_EtOH                           ~ "EtOH only"
    ),
    time_subclass = factor(time_subclass, levels = c(
      "MBP only", "EtOH only", "Both — Concordant", "Both — Discordant"
    ))
  )

time_colors <- c(
  "MBP only"          = "#B2182B",
  "EtOH only"         = "#2166AC",
  "Both — Concordant" = "#1B7837",
  "Both — Discordant" = "#E6AB02"
)

tc_counts <- time_dat %>% count(time_subclass)
tc_legend <- setNames(
  paste0(tc_counts$time_subclass,
         "  (n=", format(tc_counts$n, big.mark = ","), ")"),
  tc_counts$time_subclass
)

make_time_panel <- function(df, x_col, y_col, condition) {
  lim <- quantile(c(abs(df[[x_col]]), abs(df[[y_col]])), 0.995, na.rm = TRUE)
  ggplot(df, aes_string(x = x_col, y = y_col)) +
    geom_hex(bins = 70, aes(fill = after_stat(log10(count + 1))), color = NA) +
    scale_fill_gradientn(
      colors = c("#F0F0F0", "#BDBDBD", "#737373", "#252525"),
      name = "Density\nlog₁₀(n+1)",
      guide = guide_colorbar(barwidth = 0.6, barheight = 4)
    ) +
    new_scale_fill() +
    geom_point(aes(fill = time_subclass),
               shape = 21, size = 1.6, alpha = 0.75,
               stroke = 0.15, color = "white") +
    scale_fill_manual(values = time_colors, labels = tc_legend,
                      name = "Time eQTL subclass") +
    geom_hline(yintercept = 0, color = "grey25", linewidth = 0.5) +
    geom_vline(xintercept = 0, color = "grey25", linewidth = 0.5) +
    annotate("segment", x = -lim, xend = lim, y = -lim, yend = lim,
             color = "grey45", linewidth = 0.45, linetype = "dashed") +
    coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(title    = condition,
         subtitle = paste0("n = ", format(nrow(df), big.mark = ","), " pairs"),
         x        = paste0("Effect Size at T6  (", condition, ")"),
         y        = paste0("Effect Size at T24  (", condition, ")")) +
    theme_mashr(base_size = 11) +
    theme(aspect.ratio = 1, legend.position = "right")
}

p4_mbp <- make_time_panel(time_dat %>% filter(time_MBP),
                          "mean_MBP_T6", "mean_MBP_T24", "MBP")
p4_eth <- make_time_panel(time_dat %>% filter(time_EtOH),
                          "mean_EtOH_T6", "mean_EtOH_T24", "EtOH")

p4 <- arrangeGrob(p4_mbp, p4_eth, ncol = 2,
  top    = textGrob("Temporal Trajectory of Time eQTL Effect Sizes",
                    gp = gpar(fontsize = 14, fontface = "bold")),
  bottom = textGrob(
    "Hexbin density (grey) = all Time eQTL pairs per condition. Colored = classified subsets.",
    gp = gpar(fontsize = 8, col = "grey50"), hjust = 0, x = 0.02))

ggsave(file.path(out_dir, paste0(TODAY, "_time_eQTL_trajectory.png")),
       p4, width = 18, height = 9, dpi = PNG_DPI)
cat("  Saved: time_eQTL_trajectory.png\n")

################################################################################
# Plot 5: eGene profile stacked bar
################################################################################

cat("\n=== Plot 5: eGene profile stacked bar ===\n")

# Non-shared eGenes only
nonshared_egenes <- egene %>%
  filter(is_response_egene | is_time_egene | is_RxT_egene) %>%
  rename(reQTL_T6  = any_reQTL_T6,
         reQTL_T24 = any_reQTL_T24,
         time_MBP  = any_time_MBP,
         time_EtOH = any_time_EtOH,
         RxT       = any_RxT)

plot5_classes <- c("reQTL_T6", "reQTL_T24", "time_MBP", "time_EtOH", "RxT")
plot5_colors  <- class_colors[plot5_classes]

# Build profiles (response/time/RxT only)
profile_dat <- nonshared_egenes %>%
  mutate(
    profile_short = apply(across(all_of(plot5_classes)), 1, function(x) {
      cls <- plot5_classes[as.logical(x)]
      if (length(cls) == 0) "none"
      else paste(short_labels[cls], collapse = " + ")
    }),
    n_rt_classes = rowSums(across(all_of(plot5_classes)))
  )

profile_summary <- profile_dat %>%
  group_by(profile_short, n_rt_classes) %>%
  summarise(n_genes = n(), .groups = "drop") %>%
  arrange(n_rt_classes, desc(n_genes)) %>%
  mutate(bar_index    = row_number(),
         profile_short = factor(profile_short, levels = profile_short))

# Section headers
section_headers <- profile_summary %>%
  group_by(n_rt_classes) %>%
  summarise(total_genes = sum(n_genes),
            first_index = min(bar_index),
            last_index  = max(bar_index),
            mid_index   = (min(bar_index) + max(bar_index)) / 2,
            .groups = "drop") %>%
  mutate(header_label = paste0(n_rt_classes,
                                ifelse(n_rt_classes == 1, " class\n", " classes\n"),
                                format(total_genes, big.mark = ","), " genes"))

divider_x <- section_headers %>%
  arrange(n_rt_classes) %>%
  mutate(divider = (last_index + lead(first_index)) / 2) %>%
  filter(!is.na(divider)) %>%
  pull(divider)

# Long format — equal slice per class
profile_long <- profile_summary %>%
  left_join(
    nonshared_egenes %>%
      mutate(profile_short = profile_dat$profile_short) %>%
      group_by(profile_short) %>%
      summarise(across(all_of(plot5_classes), any), .groups = "drop"),
    by = "profile_short"
  ) %>%
  pivot_longer(cols = all_of(plot5_classes),
               names_to = "class", values_to = "in_profile") %>%
  filter(in_profile) %>%
  mutate(class       = factor(class, levels = plot5_classes),
         genes_slice = n_genes / n_rt_classes)

# Legend
class_gene_totals <- nonshared_egenes %>%
  summarise(across(all_of(plot5_classes), sum)) %>%
  pivot_longer(everything(), names_to = "class", values_to = "n")
legend_labels_5 <- setNames(
  paste0(class_labels[class_gene_totals$class], "\n(",
         format(class_gene_totals$n, big.mark = ","), " eGenes)"),
  class_gene_totals$class
)

header_y <- max(profile_summary$n_genes) * 1.1

p5 <- ggplot() +
  geom_vline(xintercept = divider_x, color = "grey60",
             linewidth = 0.5, linetype = "dashed") +
  geom_col(data = profile_long,
           aes(x = as.integer(profile_short), y = genes_slice, fill = class),
           width = 0.78, color = "white", linewidth = 0.25) +
  geom_text(data = profile_summary,
            aes(x = bar_index, y = n_genes,
                label = paste0(format(n_genes, big.mark = ","), "\ngenes")),
            vjust = -0.15, size = 2.0, lineheight = 0.85, color = "grey25") +
  geom_text(data = section_headers,
            aes(x = mid_index, y = header_y, label = header_label),
            size = 3.2, fontface = "bold", color = "grey15", lineheight = 0.88) +
  scale_fill_manual(values = plot5_colors, labels = legend_labels_5,
                    name = "Classification") +
  scale_x_continuous(breaks = profile_summary$bar_index,
                     labels = as.character(profile_summary$profile_short),
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(labels = label_comma(),
                     expand = expansion(mult = c(0, 0.28))) +
  labs(
    title    = "Response, Time, and RxT eGene Composition Profiles",
    subtitle = paste0(
      "Grouped by number of classes, ordered by gene count within group  |  ",
      format(nrow(nonshared_egenes), big.mark = ","),
      " non-shared eGenes  |  ", nrow(profile_summary), " unique profiles"
    ),
    caption  = "Bar height = number of eGenes. Colors show class composition. Shared eGenes excluded.",
    x = "Class combination profile",
    y = "Number of eGenes"
  ) +
  theme_mashr(base_size = 10) +
  theme(
    axis.text.x        = element_text(angle = 50, hjust = 1, vjust = 1,
                                      size = 7, lineheight = 0.82),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey93", linetype = "dashed"),
    legend.position    = "right",
    legend.text        = element_text(size = 8, lineheight = 0.9),
    legend.title       = element_text(size = 9, face = "bold")
  )

ggsave(file.path(out_dir, paste0(TODAY, "_egene_profiles.png")),
       p5,
       width  = max(12, nrow(profile_summary) * 0.42 + 5),
       height = 10, dpi = PNG_DPI)
cat("  Saved: egene_profiles.png\n")

################################################################################
# Plot 6: Co-occurrence heatmap — eGene level (5 non-shared classes)
################################################################################

cat("\n=== Plot 6: Co-occurrence heatmap ===\n")

hm_classes <- c("reQTL_T6", "reQTL_T24", "time_MBP", "time_EtOH", "RxT")
hm_labels  <- class_labels[hm_classes]

# Build matrix
comat <- matrix(0L, nrow = 5, ncol = 5,
                dimnames = list(hm_classes, hm_classes))
hm_dat <- nonshared_egenes
for (i in seq_along(hm_classes))
  for (j in seq_along(hm_classes))
    comat[i, j] <- sum(hm_dat[[hm_classes[i]]] & hm_dat[[hm_classes[j]]],
                       na.rm = TRUE)

y_levels <- rev(hm_labels)
x_levels <- hm_labels

comat_long <- as.data.frame(comat) %>%
  tibble::rownames_to_column("row_class") %>%
  pivot_longer(-row_class, names_to = "col_class", values_to = "n") %>%
  mutate(
    is_diagonal  = row_class == col_class,
    row_label    = factor(hm_labels[row_class], levels = y_levels),
    col_label    = factor(hm_labels[col_class], levels = x_levels),
    display_text = format(n, big.mark = ",", trim = TRUE),
    text_color   = ifelse(n > max(n) * 0.45, "white", "grey20"),
    text_face    = ifelse(is_diagonal, "bold", "plain"),
    text_size    = ifelse(is_diagonal, 3.8, 3.2)
  )

diag_dat <- comat_long %>% filter(is_diagonal)
n_max    <- max(comat_long$n)

# Separator: reQTL (1-2) | Time (3-4) | RxT (5)
sep_pos <- c(2.5, 4.5)

p6 <- ggplot(comat_long, aes(x = col_label, y = row_label)) +
  geom_tile(aes(fill = n), color = "white", linewidth = 0.8) +
  scale_fill_gradientn(
    colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B", "#3D0057"),
    limits = c(0, n_max), name = "eGene count", labels = label_comma(),
    guide  = guide_colorbar(barwidth = 0.8, barheight = 7,
                             title.hjust = 0, ticks.colour = "grey40")
  ) +
  geom_tile(data = diag_dat, aes(x = col_label, y = row_label),
            fill = NA, color = "white", linewidth = 2.2) +
  geom_text(aes(label = display_text, color = text_color,
                fontface = text_face, size = text_size)) +
  scale_color_identity() +
  scale_size_identity() +
  geom_vline(xintercept = sep_pos, color = "grey20",
             linewidth = 0.8, linetype = "dashed") +
  geom_hline(yintercept = sep_pos, color = "grey20",
             linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = 1.5, y = 5.85, label = "Response eGene",
           size = 3.4, fontface = "bold", color = "grey15") +
  annotate("text", x = 3.5, y = 5.85, label = "Time eQTL eGene",
           size = 3.4, fontface = "bold", color = "grey15") +
  annotate("text", x = 5,   y = 5.85, label = "RxT",
           size = 3.4, fontface = "bold", color = "grey15") +
  scale_x_discrete(position = "bottom",
                   expand = expansion(add = c(0.5, 0.5))) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.95))) +
  labs(
    title    = "Class Co-occurrence Among Non-Shared eGenes",
    subtitle = paste0("n = ", format(nrow(nonshared_egenes), big.mark = ","),
                      " eGenes  |  diagonal = total eGenes with that class  |  ",
                      "off-diagonal = eGenes with both classes"),
    caption  = "Single sequential color scale. Diagonal cells marked with bold border and text.\nShared eGenes excluded entirely.",
    x = NULL, y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 13,
                                    margin = margin(b = 3)),
    plot.subtitle    = element_text(color = "grey40", size = 9,
                                    margin = margin(b = 8)),
    plot.caption     = element_text(color = "grey55", size = 8,
                                    hjust = 0, margin = margin(t = 8)),
    axis.text.x      = element_text(angle = 35, hjust = 1, vjust = 1,
                                    size = 11, color = "grey15"),
    axis.text.y      = element_text(size = 11, color = "grey15", hjust = 1),
    axis.line        = element_blank(),
    axis.ticks       = element_blank(),
    panel.border     = element_blank(),
    legend.position  = "right",
    legend.title     = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8),
    plot.margin      = margin(12, 14, 10, 14)
  )

ggsave(file.path(out_dir, paste0(TODAY, "_cooccurrence_heatmap.png")),
       p6, width = 10, height = 8.5, dpi = PNG_DPI)
cat("  Saved: cooccurrence_heatmap.png\n")

################################################################################
# Plot 7: RxT-eQTL — delta_T6 vs delta_T24
################################################################################

cat("\n=== Plot 7: RxT-eQTL scatter ===\n")

rxt_dat <- dat %>%
  filter(RxT) %>%
  mutate(
    also_reQTL = reQTL_T6 | reQTL_T24,
    also_time  = time_MBP | time_EtOH,
    rxt_subclass = case_when(
      also_reQTL & also_time ~ "reQTL + Time",
      also_reQTL             ~ "reQTL only",
      also_time              ~ "Time only",
      TRUE                   ~ "RxT only"
    ),
    rxt_subclass = factor(rxt_subclass, levels = c(
      "RxT only", "reQTL only", "Time only", "reQTL + Time"
    ))
  )

rxt_colors <- c(
  "RxT only"     = "#762A83",
  "reQTL only"   = "#B2182B",
  "Time only"    = "#1B7837",
  "reQTL + Time" = "#E6AB02"
)

rxt_counts <- rxt_dat %>% count(rxt_subclass)
rxt_legend <- setNames(
  paste0(rxt_counts$rxt_subclass,
         "  (n=", format(rxt_counts$n, big.mark = ","), ")"),
  rxt_counts$rxt_subclass
)

lim_rxt <- quantile(c(abs(rxt_dat$delta_T6), abs(rxt_dat$delta_T24)),
                    0.995, na.rm = TRUE)

p7 <- ggplot(rxt_dat, aes(x = delta_T6, y = delta_T24)) +
  geom_hex(bins = 60, aes(fill = after_stat(log10(count + 1))), color = NA) +
  scale_fill_gradientn(
    colors = c("#F0F0F0", "#BDBDBD", "#737373", "#252525"),
    name   = "Density\nlog₁₀(n+1)",
    guide  = guide_colorbar(barwidth = 0.7, barheight = 5)
  ) +
  new_scale_fill() +
  geom_point(aes(fill = rxt_subclass),
             shape = 21, size = 1.6, alpha = 0.75,
             stroke = 0.15, color = "white") +
  scale_fill_manual(values = rxt_colors, labels = rxt_legend,
                    name = "RxT subclass\n(co-classification)") +
  geom_hline(yintercept = 0, color = "grey25", linewidth = 0.5) +
  geom_vline(xintercept = 0, color = "grey25", linewidth = 0.5) +
  annotate("segment", x = -lim_rxt, xend = lim_rxt,
           y = -lim_rxt, yend = lim_rxt,
           color = "grey45", linewidth = 0.45, linetype = "dashed") +
  annotate("text", x = lim_rxt * 0.95, y = lim_rxt * 0.95,
           label = "FC = 1", size = 2.8, color = "grey40",
           hjust = 1, vjust = -0.3, fontface = "italic") +
  coord_cartesian(xlim = c(-lim_rxt, lim_rxt),
                  ylim = c(-lim_rxt, lim_rxt)) +
  labs(
    title    = "RxT-eQTL: Treatment Contrast at T6 vs T24",
    subtitle = paste0("Δ = MBP − EtOH per timepoint  |  n = ",
                      format(nrow(rxt_dat), big.mark = ","),
                      " RxT-eQTL pairs"),
    caption  = paste0(
      "Color shows co-classification with reQTL and/or Time eQTL classes.\n",
      "Hexbin density (grey) = all RxT pairs."
    ),
    x = "Δ Effect Size at T6  (MBP − EtOH)",
    y = "Δ Effect Size at T24  (MBP − EtOH)"
  ) +
  theme_mashr() +
  theme(aspect.ratio = 1, legend.position = "right")

ggsave(file.path(out_dir, paste0(TODAY, "_RxT_scatter.png")),
       p7, width = 10, height = 9, dpi = PNG_DPI)
cat("  Saved: RxT_scatter.png\n")

################################################################################
# Summary
################################################################################

cat("\n=== SUMMARY ===\n")
cat("Output directory:", out_dir, "\n\n")
cat("Files saved:\n")
cat("  ", TODAY, "_upset_variant.png\n")
cat("  ", TODAY, "_upset_egene.png\n")
cat("  ", TODAY, "_reQTL_delta_delta.png\n")
cat("  ", TODAY, "_time_eQTL_trajectory.png\n")
cat("  ", TODAY, "_egene_profiles.png\n")
cat("  ", TODAY, "_cooccurrence_heatmap.png\n")
cat("  ", TODAY, "_RxT_scatter.png\n")

cat("\n=== COMPLETE ===\n")