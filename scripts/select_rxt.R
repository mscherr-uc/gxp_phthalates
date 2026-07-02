#!/usr/bin/env Rscript
################################################################################
# select_RxT_top_variants.R
# Selects the most interesting RxT-eQTLs from each interaction profile
# for forest plot visualization
#
# Selection criteria (combined ranking score):
#   1. delta_diff         — magnitude of treatment contrast change over time
#   2. max |β|            — largest absolute effect in any context
#   3. min LFSR           — most statistically confident in any context
#
# Rules:
#   - One variant per gene (lead variant by ranking score)
#   - Top 10 genes per interaction profile
#   - Must already be classified as RxT-eQTL (no additional filters)
#   - Interaction profiles assigned by priority hierarchy:
#       sign reversal > near-zero (T6 or T24) > magnitude change
#
# Output:
#   - Tab-separated file: gene_id  variant_id (no header)
#   - Summary table with all metadata for review
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

# ── Configuration ──────────────────────────────────────────────────────────────
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir <- file.path(base_dir, "mash_results/ASHG")
out_dir  <- file.path(mash_dir, "forest_plot")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

min_effect     <- 0.1
min_delta_diff <- 0.2
top_n          <- 10
TODAY          <- format(Sys.time(), "%m%d%Y")

################################################################################
# Load data
################################################################################

cat("\n=== Loading classified pairs ===\n")

class_file <- tail(sort(list.files(mash_dir,
  pattern = "_mashr_classified.txt.gz",
  full.names = TRUE)), 1)
cat("File:", basename(class_file), "\n")

dat <- fread(class_file, data.table = FALSE)

for (col in c("shared_T6", "shared_T24", "reQTL_T6", "reQTL_T24",
              "time_MBP", "time_EtOH", "RxT")) {
  dat[[col]] <- as.logical(dat[[col]])
}

# After loading dat, add delta_diff back
dat <- dat %>%
  mutate(delta_diff = abs(delta_T6 - delta_T24))

cat("Loaded", nrow(dat), "classified variant-gene pairs\n")

# Filter to RxT variants only
rxt_dat <- dat %>% filter(RxT == TRUE)
cat("RxT-eQTLs:", nrow(rxt_dat), "\n")
cat("RxT-eGenes:", length(unique(rxt_dat$gene)), "\n")

################################################################################
# Assign interaction profile per variant
# Priority: sign reversal > near-zero at T6/T24 > magnitude change
################################################################################

cat("\n=== Assigning interaction profiles ===\n")

rxt_dat <- rxt_dat %>%
  mutate(
    # Pattern flags
    pat_reversal  = abs(delta_T6) >= min_effect &
                    abs(delta_T24) >= min_effect &
                    sign(delta_T6) != sign(delta_T24),
    pat_near0_T24 = abs(delta_T6)  >= min_effect &
                    abs(delta_T24) <  min_effect,
    pat_near0_T6  = abs(delta_T6)  <  min_effect &
                    abs(delta_T24) >= min_effect,
    pat_same_dir  = abs(delta_T6)  >= min_effect &
                    abs(delta_T24) >= min_effect &
                    sign(delta_T6) == sign(delta_T24) &
                    abs(delta_T6 - delta_T24) > min_delta_diff,

    # Priority-based single profile assignment
    interaction_profile = case_when(
      pat_reversal             ~ "sign reversal",
      pat_near0_T24            ~ "near-zero at T24",
      pat_near0_T6             ~ "near-zero at T6",
      pat_same_dir             ~ "same direction, magnitude change",
      TRUE                     ~ "unclassified"
    )
  )

cat("\nProfile counts:\n")
print(table(rxt_dat$interaction_profile))

################################################################################
# Compute ranking score per variant
# Score = normalized sum of:
#   (1) delta_diff            — how much the contrast changes
#   (2) max absolute effect   — strength of the signal
#   (3) -min LFSR             — statistical confidence
# Each component normalized 0-1 across all RxT variants then summed
################################################################################

cat("\n=== Computing ranking scores ===\n")

rxt_scored <- rxt_dat %>%
  filter(interaction_profile != "unclassified") %>%
  mutate(
    max_abs_effect = pmax(abs(mean_MBP_T6), abs(mean_EtOH_T6),
                          abs(mean_MBP_T24), abs(mean_EtOH_T24),
                          na.rm = TRUE),
    min_lfsr       = pmin(lfsr_MBP_T6, lfsr_EtOH_T6,
                          lfsr_MBP_T24, lfsr_EtOH_T24,
                          na.rm = TRUE)
  ) %>%
  # Normalize each component 0-1 across all RxT variants
  mutate(
    score_delta  = (delta_diff       - min(delta_diff,       na.rm = TRUE)) /
                   (max(delta_diff,       na.rm = TRUE) -
                    min(delta_diff,       na.rm = TRUE)),
    score_effect = (max_abs_effect   - min(max_abs_effect,   na.rm = TRUE)) /
                   (max(max_abs_effect,   na.rm = TRUE) -
                    min(max_abs_effect,   na.rm = TRUE)),
    score_lfsr   = 1 - (min_lfsr    - min(min_lfsr,         na.rm = TRUE)) /
                   (max(min_lfsr,         na.rm = TRUE) -
                    min(min_lfsr,         na.rm = TRUE)),
    # Combined score: equal weight to all three components
    rank_score   = score_delta + score_effect + score_lfsr
  )

################################################################################
# Select lead variant per gene (best rank_score)
# Then select top 10 genes per profile
################################################################################

cat("\n=== Selecting top variants ===\n")

#top_variants <- rxt_scored %>%
#  # Lead variant per gene: highest rank_score
#  group_by(gene, interaction_profile) %>%
#  slice_max(order_by = rank_score, n = 1, with_ties = FALSE) %>%
#  ungroup() %>%
#  # Top 10 genes per profile
#  group_by(interaction_profile) %>%
#  slice_max(order_by = rank_score, n = top_n, with_ties = FALSE) %>%
#  ungroup() %>%
#  arrange(interaction_profile, desc(rank_score)) %>%
#  mutate(
#    # Split variant_gene into gene_id and variant_id for output
#    gene_id    = gene,
#    variant_id = sub("^ENSG[0-9]+_", "", variant_gene)
#  )

# Set seed for reproducibility
set.seed(42)

top_variants <- rxt_scored %>%
  # Lead variant per gene: highest rank_score
  group_by(gene, interaction_profile) %>%
  slice_max(order_by = rank_score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  # Randomly sample 5 genes per profile
  group_by(interaction_profile) %>%
  slice_sample(n = 5) %>%
  ungroup() %>%
  arrange(interaction_profile, gene) %>%
  mutate(
    gene_id    = gene,
    variant_id = sub("^ENSG[0-9]+_", "", variant_gene)
  )

cat("Total selected variants:", nrow(top_variants), "\n")
cat("\nPer profile:\n")
print(table(top_variants$interaction_profile))

################################################################################
# Print summary for review
################################################################################

cat("\n=== Selected variants summary ===\n")
top_variants %>%
  select(interaction_profile, gene_id, variant_id,
         mean_MBP_T6, mean_EtOH_T6, mean_MBP_T24, mean_EtOH_T24,
         lfsr_MBP_T6, lfsr_EtOH_T6, lfsr_MBP_T24, lfsr_EtOH_T24,
         delta_T6, delta_T24, delta_diff, rank_score) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = 100)

################################################################################
# Save output files
################################################################################

cat("\n=== Saving output files ===\n")

# 1. Forest plot input file: gene_id  variant_id (no header, tab-separated)
forest_input <- top_variants %>%
  select(gene_id, variant_id)

forest_file <- file.path(out_dir,
  paste0(TODAY, "_RxT_top_variants_forest_input_random.txt"))
write.table(forest_input, forest_file,
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
cat("Saved:", basename(forest_file), "\n")

# 2. Full metadata table for review
meta_file <- file.path(out_dir,
  paste0(TODAY, "_RxT_top_variants_metadata_random.txt"))
write.table(
  top_variants %>%
    select(interaction_profile, gene_id, variant_id,
           mean_MBP_T6, mean_EtOH_T6, mean_MBP_T24, mean_EtOH_T24,
           lfsr_MBP_T6, lfsr_EtOH_T6, lfsr_MBP_T24, lfsr_EtOH_T24,
           delta_T6, delta_T24, delta_diff, rank_score,
           reQTL_T6, reQTL_T24, time_MBP, time_EtOH, variant_class),
  meta_file,
  sep = "\t", quote = FALSE, row.names = FALSE
)
cat("Saved:", basename(meta_file), "\n")

################################################################################
# Summary
################################################################################

cat("\n=== SUMMARY ===\n")
cat("Top", top_n, "RxT-eQTLs per interaction profile\n")
cat("Total variants selected:", nrow(top_variants), "\n")
cat("Total unique genes:     ", length(unique(top_variants$gene_id)), "\n")
cat("\nRanking score components (equal weight):\n")
cat("  1. delta_diff       — magnitude of treatment contrast change\n")
cat("  2. max |β|          — largest absolute effect in any context\n")
cat("  3. min LFSR         — statistical confidence in any context\n")
cat("\nOutput directory:", out_dir, "\n")
cat("  Forest plot input:  ", basename(forest_file), "\n")
cat("  Full metadata:      ", basename(meta_file), "\n")

cat("\n=== COMPLETE ===\n")