#!/usr/bin/env Rscript
################################################################################
# select_top_reQTLs.R
# Select top reQTLs per timepoint by:
#   1. Smallest LFSR (most significant)
#   2. Largest absolute effect size (MBP)
#   3. Largest absolute change in effect size (MBP - EtOH)
# Output: tab-separated gene_id / variant_id file for tensorQTL
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

# ── Configuration ─────────────────────────────────────────────────────────────
base_dir   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir   <- file.path(base_dir, "mash_results")
output_dir <- file.path(mash_dir)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

today          <- format(Sys.time(), "%m%d%Y")
timepoints     <- c(6, 24)
lfsr_threshold <- 0.05
fc_threshold   <- 2
min_effect     <- 0.1
N              <- 5   # top N per criterion

# ── Load mashr output ─────────────────────────────────────────────────────────
cat("\n=== Loading mashr results ===\n")
setwd(mash_dir)

load_mash_mat <- function(file, cols) {
  dt <- fread(file)
  df <- as.data.frame(dt)
  rownames(df) <- df[[1]]
  df <- df[, -1]
  colnames(df) <- cols
  df
}

cols     <- fread("conditions-colnames.txt", header = FALSE)$V1
lfsr_all <- load_mash_mat("mash_lfsr_combined.txt.gz",           cols)
mean_all <- load_mash_mat("mash_posterior_mean_combined.txt.gz", cols)

cat("Loaded", nrow(lfsr_all), "variant-gene pairs\n")

# ── Process each timepoint ────────────────────────────────────────────────────
for (tp in timepoints) {

  tx  <- paste0("MBP_T",  tp)
  ctl <- paste0("EtOH_T", tp)

  cat("\n=== Timepoint T", tp, "===\n")

  lfsr <- lfsr_all[, c(tx, ctl)]
  mu   <- mean_all[, c(tx, ctl)]

  # ── Identify reQTLs (same logic as classify script) ──────────────────────
  sig_either <- lfsr[[tx]] < lfsr_threshold | lfsr[[ctl]] < lfsr_threshold
  same_sign  <- (mu[[tx]] >= min_effect  & mu[[ctl]] >= min_effect) |
                (mu[[tx]] <= -min_effect & mu[[ctl]] <= -min_effect)
  fc         <- abs(mu[[tx]] / mu[[ctl]])
  fc[!is.finite(fc)] <- 1
  sim_mag    <- fc <= fc_threshold & fc >= 1/fc_threshold

  is_shared   <- sig_either & same_sign & sim_mag
  is_response <- sig_either &
                 (abs(mu[[tx]]) > min_effect | abs(mu[[ctl]]) > min_effect) &
                 (sign(mu[[tx]]) != sign(mu[[ctl]]) |
                  fc > fc_threshold | fc < 1/fc_threshold) &
                 !is_shared

  response_ids <- rownames(lfsr)[is_response]
  cat("Total reQTLs:", length(response_ids), "\n")

  if (length(response_ids) == 0) {
    cat("No reQTLs found for T", tp, "— skipping\n")
    next
  }

  # ── Build reQTL data frame ────────────────────────────────────────────────
  # variant_gene format: ENSGXXXXXXX_chr:pos:ref:alt
  # Split on first underscore to get gene_id; remainder is variant_id
  split_ids <- strsplit(response_ids, "_")
  gene_ids  <- sapply(split_ids, `[`, 1)
  var_ids   <- sapply(split_ids, function(x) paste(x[-1], collapse = "_"))

  reqtl_df <- data.frame(
    variant_gene    = response_ids,
    gene_id         = gene_ids,
    variant_id      = var_ids,
    lfsr_tx         = lfsr[response_ids, tx],
    lfsr_ctl        = lfsr[response_ids, ctl],
    effect_tx       = mu[response_ids, tx],
    effect_ctl      = mu[response_ids, ctl],
    min_lfsr        = pmin(lfsr[response_ids, tx], lfsr[response_ids, ctl]),
    abs_effect_tx   = abs(mu[response_ids, tx]),
    abs_delta       = abs(mu[response_ids, tx] - mu[response_ids, ctl]),
    stringsAsFactors = FALSE
  )

  # ── Select top N by each criterion ───────────────────────────────────────
  top_lfsr   <- reqtl_df %>% slice_min(order_by = min_lfsr,      n = N, with_ties = FALSE) %>%
    mutate(criterion = "smallest_lfsr")

  top_effect <- reqtl_df %>% slice_max(order_by = abs_effect_tx, n = N, with_ties = FALSE) %>%
    mutate(criterion = "largest_abs_effect")

  top_delta  <- reqtl_df %>% slice_max(order_by = abs_delta,     n = N, with_ties = FALSE) %>%
    mutate(criterion = "largest_abs_delta")

  top_all <- bind_rows(top_lfsr, top_effect, top_delta) %>%
    distinct(variant_gene, .keep_all = TRUE)   # deduplicate if same reQTL appears in multiple criteria

  cat(sprintf("  Top LFSR: %d | Top effect: %d | Top delta: %d | Unique: %d\n",
              nrow(top_lfsr), nrow(top_effect), nrow(top_delta), nrow(top_all)))

  # ── Save full annotated table ─────────────────────────────────────────────
  full_file <- file.path(output_dir,
                         paste0(today, "_MBP_T", tp, "_top_reQTLs_annotated.txt"))
  write.table(
    top_all %>% select(criterion, gene_id, variant_id,
                       lfsr_tx, lfsr_ctl, effect_tx, effect_ctl,
                       abs_effect_tx, abs_delta),
    full_file, sep = "\t", quote = FALSE, row.names = FALSE
  )
  cat("Saved annotated table:", basename(full_file), "\n")

  # ── Save tensorQTL-format file (gene_id  variant_id, no header) ──────────
  tensor_file <- file.path(output_dir,
                           paste0(today, "_MBP_T", tp, "_top_reQTLs_tensorqtl.txt"))
  write.table(
    top_all %>% select(gene_id, variant_id),
    tensor_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )
  cat("Saved tensorQTL file:", basename(tensor_file), "\n")
}

cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")