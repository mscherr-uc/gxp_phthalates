#!/usr/bin/env Rscript
################################################################################
# mashr_compute_posterior_chunks.R
# Compute posterior matrices in chunks
################################################################################

library(ashr)
library(mashr)
library(data.table)
library(dplyr)
library(doParallel)

cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
if (is.na(cores)) cores <- 1

registerDoParallel(cores = cores)
library(RhpcBLASctl)
blas_set_num_threads(cores)

# Get chunk info from command line
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript mashr_compute_posterior_chunks.R CHUNK NCHUNKS")
}

chunk <- as.numeric(args[1])
nchunks <- as.numeric(args[2])

cat("Starting mashr for chunk", chunk, "of", nchunks, "\n")

# Create output directories
dir.create("output/lfsr", recursive = TRUE, showWarnings = FALSE)
dir.create("output/posterior_mean", recursive = TRUE, showWarnings = FALSE)
dir.create("output/posterior_SD", recursive = TRUE, showWarnings = FALSE)
dir.create("output/lfdr", recursive = TRUE, showWarnings = FALSE)
dir.create("output/NegativeProb", recursive = TRUE, showWarnings = FALSE)

# Load the mashr prefit model
load("mash-model-fit.Rd")

# Subset the data to the current chunk
chunk.size <- round(nrow(data$Bhat) / nchunks)

if (chunk == nchunks) {
  subset <- ((chunk - 1) * chunk.size + 1):nrow(data$Bhat)
} else {
  subset <- ((chunk - 1) * chunk.size + 1):(chunk * chunk.size)
}

cat("Processing rows", min(subset), "to", max(subset), "\n")

# Subset the data
data.chunk <- mash_set_data(data$Bhat[subset, ], data$Shat[subset, ], V = Vhat)

# Compute posterior matrices
cat("Computing posteriors...\n")
cat("Start time:", format(Sys.time()), "\n")

m.chunk <- mash_compute_posterior_matrices(g = m, data = data.chunk)

cat("End time:", format(Sys.time()), "\n")

# Save results
write.table(m.chunk$lfsr, 
            paste0("output/lfsr/all_chunk", chunk, ".txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = FALSE)

write.table(m.chunk$PosteriorMean,
            paste0("output/posterior_mean/all_chunk", chunk, ".txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = FALSE)

write.table(m.chunk$PosteriorSD,
            paste0("output/posterior_SD/all_chunk", chunk, ".txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = FALSE)

write.table(m.chunk$lfdr,
            paste0("output/lfdr/all_chunk", chunk, ".txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = FALSE)

write.table(m.chunk$NegativeProb,
            paste0("output/NegativeProb/all_chunk", chunk, ".txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = FALSE)

cat("Chunk", chunk, "complete\n")