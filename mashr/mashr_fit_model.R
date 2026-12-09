#!/usr/bin/env Rscript
################################################################################
# mashr_fit_model.R
# Fit mashr model on treatment pair
################################################################################

library(ashr)
library(mashr)
library(data.table)
library(dplyr)
library(doParallel)
library(RhpcBLASctl)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript mashr_fit_model.R <cores>")

cores <- as.integer(args[1])
registerDoParallel(cores = cores)
blas_set_num_threads(1)

# Configuration
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
work_dir <- file.path(base_dir, "mash_results")
dir.create(file.path(work_dir, "input"), recursive = TRUE, showWarnings = FALSE)
setwd(work_dir)

cat("Working directory:", work_dir, "\n")
cat("Using", cores, "cores\n")

################################################################################
# 1. Read input files
################################################################################

cat("\n=== Loading input data ===\n")

slopes  <- fread("input/slope.txt.gz",   sep = "\t", header = TRUE)
SEs     <- fread("input/SE.txt.gz",      sep = "\t", header = TRUE)
pvalues <- fread("input/pvalue.txt.gz",  sep = "\t", header = TRUE)

# Set uniqID as rownames and remove ID column
to_matrix <- function(dt) {
  df <- as.data.frame(dt)
  rownames(df) <- df$uniqID
  df[, -1]
}

slopes  <- to_matrix(slopes)
SEs     <- to_matrix(SEs)
pvalues <- to_matrix(pvalues)

cat("Loaded", nrow(slopes), "variant-gene pairs across", ncol(slopes), "conditions\n")
cat("Conditions:", paste(colnames(slopes), collapse = ", "), "\n")

# Save raw input
save(slopes, SEs, pvalues, file = "mashr_input.Rd")

################################################################################
# 2. Clean data
################################################################################

cat("\n=== Cleaning data ===\n")

# Remove rows where any SE is non-finite
keep <- rowSums(!is.finite(as.matrix(SEs))) == 0
SEs     <- SEs[keep, ]
slopes  <- slopes[rownames(SEs), ]
pvalues <- pvalues[rownames(SEs), ]

stopifnot(sum(rowSums(is.na(as.matrix(slopes)))  > 0) == 0)
stopifnot(sum(rowSums(is.na(as.matrix(pvalues))) > 0) == 0)
stopifnot(identical(rownames(slopes), rownames(SEs)))
stopifnot(identical(rownames(slopes), rownames(pvalues)))

cat("After cleaning:", nrow(slopes), "variant-gene pairs\n")

write.table(rownames(pvalues), "rownames_mash.txt",
            row.names = FALSE, col.names = FALSE, quote = FALSE)

################################################################################
# 3. Sample for covariance estimation
################################################################################

cat("\n=== Sampling for covariance estimation ===\n")

set.seed(12)
n_sample <- min(200000, nrow(slopes))
sset     <- sample(1:nrow(slopes), n_sample)
cat("Sampled", n_sample, "tests\n")

data.temp <- mash_set_data(as.matrix(slopes[sset, ]), as.matrix(SEs[sset, ]))

cat("Estimating null correlation...\n")
Vhat <- estimate_null_correlation_simple(data.temp)
print(Vhat)
rm(data.temp)

# Full and random mash data objects
data        <- mash_set_data(as.matrix(slopes),         as.matrix(SEs),         V = Vhat)
data.random <- mash_set_data(as.matrix(slopes[sset, ]), as.matrix(SEs[sset, ]), V = Vhat)

################################################################################
# 4. Set up covariance matrices
################################################################################

cat("\n=== Setting up covariance matrices ===\n")

cat("Identifying strong signals...\n")
m.1by1 <- mash_1by1(data)
strong  <- get_significant_results(m.1by1, 0.05)
cat("Strong signals:", length(strong), "\n")

cat("Computing PCA covariances...\n")
U.pca <- cov_pca(data, 3, subset = strong)
print(names(U.pca))

cat("Running extreme deconvolution...\n")
U.ed <- cov_ed(data, U.pca, subset = strong)

cat("Computing canonical covariances...\n")
U.c <- cov_canonical(data.random)

save(data, U.c, U.ed, Vhat, file = "mashr-fit-model_objects.Rd")

################################################################################
# 5. Fit the model
################################################################################

cat("\n=== Fitting mash model ===\n")
cat("Start time:", format(Sys.time()), "\n")

m <- mash(data.random, c(U.c, U.ed), outputlevel = 1)

cat("End time:", format(Sys.time()), "\n")

save(data, data.random, m, Vhat, file = "mash-model-fit.Rd")

write.table(colnames(pvalues), "conditions-colnames.txt",
            sep = "\n", col.names = FALSE, row.names = FALSE, quote = FALSE)

cat("\n=== Model fitting complete ===\n")