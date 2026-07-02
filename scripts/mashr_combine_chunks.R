#!/usr/bin/env Rscript
################################################################################
# mashr_combine_chunks.R
# Combine chunked mashr output files
################################################################################

library(data.table)

# Get pair and timepoint from command line
args <- commandArgs(trailingOnly = TRUE)
#if (length(args) != 3) {
#  stop("Usage: Rscript mashr_combine_chunks.R PAIR TIMEPOINT NCHUNKS
#       PAIR: BPA_H2O or MBP_EtOH
#       TIMEPOINT: 6 or 24
#       NCHUNKS: number of chunks")
#}

#pair_name <- args[1]
#timepoint <- args[2]
#nchunks <- as.integer(args[3])
nchunks <- as.integer(args[1])

# Configuration
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
work_dir <- file.path(base_dir, "mash_results")
#, paste0(pair_name, "_T", timepoint))
setwd(work_dir)

#cat("Combining chunks for", pair_name, "T", timepoint, "\n")
cat("Working directory:", work_dir, "\n")

# Output types to combine
output_types <- c("lfsr", "posterior_mean", "posterior_SD", "lfdr", "NegativeProb")

for (out_type in output_types) {
  cat("\nCombining", out_type, "...\n")
  
  # List all chunk files
  chunk_files <- paste0("output/", out_type, "/all_chunk", 1:nchunks, ".txt")
  
  # Check which files exist
  exist <- file.exists(chunk_files)
  missing <- sum(!exist)
  
  if (missing > 0) {
    cat("  Warning:", missing, "chunks missing\n")
    chunk_files <- chunk_files[exist]
  }
  
  if (length(chunk_files) == 0) {
    cat("  ERROR: No chunk files found for", out_type, "\n")
    next
  }
  
  cat("  Reading", length(chunk_files), "files...\n")
  
  # Read all chunks
  chunks <- lapply(chunk_files, function(f) {
    fread(f, sep = "\t", header = FALSE)
  })
  
  # Combine
  combined <- rbindlist(chunks)
  
  # Set column names (first column is variant_gene ID)
  conditions <- fread("conditions-colnames.txt", header = FALSE)$V1
  setnames(combined, c("variant_gene", conditions))
  
  # Write combined file
  output_file <- paste0("mash_", out_type, "_combined.txt.gz")
  fwrite(combined, output_file, sep = "\t", quote = FALSE, compress = "gzip")
  
  cat("  Saved:", output_file, "\n")
  cat("  Rows:", nrow(combined), "\n")
}

# ── Posterior samples (3-D .rds chunks) ──────────────────────────────────────

samples_dir <- "output/posterior_samples"

if (dir.exists(samples_dir)) {
  cat("\nCombining posterior_samples...\n")
  
  chunk_files <- paste0(samples_dir, "/all_chunk", 1:nchunks, ".rds")
  exist       <- file.exists(chunk_files)
  missing     <- sum(!exist)
  
  if (missing > 0) cat("  Warning:", missing, "chunks missing\n")
  chunk_files <- chunk_files[exist]
  
  if (length(chunk_files) == 0) {
    cat("  ERROR: No posterior sample chunk files found\n")
  } else {
    cat("  Reading", length(chunk_files), "files...\n")
    
    # Each chunk is a 3-D array: variants x conditions x samples
    chunks      <- lapply(chunk_files, readRDS)
    combined_3d <- abind::abind(chunks, along = 1)
    
    cat("  Combined dim:", dim(combined_3d), "\n")  # total_variants x conditions x N_SAMPLES
    
    saveRDS(combined_3d, "mash_posterior_samples_combined.rds")
    cat("  Saved: mash_posterior_samples_combined.rds\n")
  }
} else {
  cat("\nNo posterior_samples directory found, skipping.\n")
}

cat("\n=== Combining complete ===\n")
cat("Combined files in:", work_dir, "\n")