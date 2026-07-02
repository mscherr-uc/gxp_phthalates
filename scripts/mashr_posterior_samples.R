#!/usr/bin/env Rscript
################################################################################
# mashr_posterior_samples.R
# Compute posterior samples from fitted mashr model, filtered to
# eQTLs with lfsr < 0.05 AND |effect| > 0.1 in at least one condition
#
# Output:
#   mash_results/posterior_samples/mash_posterior_samples.rds
################################################################################
suppressPackageStartupMessages({
  library(ashr)
  library(mashr)
  library(RhpcBLASctl)
  library(data.table)
})

cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
if (is.na(cores) || cores < 1) cores <- 1
blas_set_num_threads(1)
cat("Cores:", cores, "\n")

base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir <- file.path(base_dir, "mash_results")
out_dir  <- file.path(mash_dir, "posterior_samples")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

N_SAMPLES  <- 200
LFSR_THRESH   <- 0.05
EFFECT_THRESH <- 0.1

###############################################################################
# Load fitted model + combined posterior outputs
###############################################################################

cat("Loading mash-model-fit.Rd...\n")
load(file.path(mash_dir, "mash-model-fit.Rd"))
# Loads: data, data.random, m, Vhat

cat("Loading combined posterior mean and lfsr...\n")
pm   <- fread(file.path(mash_dir, "mash_posterior_mean_combined.txt.gz"))
lfsr <- fread(file.path(mash_dir, "mash_lfsr_combined.txt.gz"))

# First column is variant_gene ID
ids      <- pm$variant_gene
pm_mat   <- as.matrix(pm[,   -1])
lfsr_mat <- as.matrix(lfsr[, -1])
rownames(pm_mat)   <- ids
rownames(lfsr_mat) <- ids

###############################################################################
# Filter to significant eQTLs
###############################################################################

cat("\nApplying filters:\n")
cat("  lfsr <", LFSR_THRESH, "in at least one condition\n")
cat("  |effect| >", EFFECT_THRESH, "in at least one condition\n")

sig_lfsr   <- rowSums(lfsr_mat < LFSR_THRESH)   > 0
sig_effect <- rowSums(abs(pm_mat) > EFFECT_THRESH) > 0
keep       <- sig_lfsr & sig_effect

cat("Total eQTLs:     ", nrow(pm_mat), "\n")
cat("Passing filters: ", sum(keep), "\n")

sig_ids <- ids[keep]

# Subset the full data object to matching rows
all_ids  <- rownames(data$Bhat)
row_idx  <- match(sig_ids, all_ids)
missing  <- sum(is.na(row_idx))
if (missing > 0) cat("Warning:", missing, "IDs not found in data$Bhat — dropping\n")
row_idx  <- row_idx[!is.na(row_idx)]

cat("Subsetting data to", length(row_idx), "rows...\n")
data.sig <- mash_set_data(
  data$Bhat[row_idx, ],
  data$Shat[row_idx, ],
  V = Vhat
)

###############################################################################
# Compute posterior matrices + samples on filtered set
###############################################################################

cat("\nComputing posterior matrices with", N_SAMPLES, "posterior samples...\n")
cat("Start:", format(Sys.time()), "\n")

result <- mash_compute_posterior_matrices(
  g                 = m,
  data              = data.sig,
  algorithm.version = "R",
  posterior_samples = N_SAMPLES
)

cat("End:", format(Sys.time()), "\n")
cat("PosteriorMean dim:    ", dim(result$PosteriorMean), "\n")
cat("lfsr dim:             ", dim(result$lfsr), "\n")
cat("PosteriorSamples dim: ", dim(result$PosteriorSamples), "\n")

# Attach row IDs for traceability
rownames(result$PosteriorMean)    <- sig_ids[!is.na(match(sig_ids, all_ids))]
rownames(result$lfsr)             <- sig_ids[!is.na(match(sig_ids, all_ids))]
dimnames(result$PosteriorSamples)[[1]] <- sig_ids[!is.na(match(sig_ids, all_ids))]

saveRDS(result, file.path(out_dir, "mash_posterior_samples.rds"))
cat("Saved: mash_posterior_samples.rds\n")
cat("\n=== COMPLETE ===\n")