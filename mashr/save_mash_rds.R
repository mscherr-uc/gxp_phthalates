#!/usr/bin/env Rscript
################################################################################
# save_mash_rds.R
# Convert mashr output txt.gz files to RDS for faster loading
################################################################################

library(data.table)

mash_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/mash_results"
setwd(mash_dir)

cols <- fread("conditions-colnames.txt", header = FALSE)$V1

load_mash_mat <- function(file) {
  cat("Loading:", file, "\n")
  dt <- fread(file)
  df <- as.data.frame(dt)
  rownames(df) <- df[[1]]
  df <- df[, -1]
  colnames(df) <- cols
  df
}

files <- list(
  mash_posterior_mean = "mash_posterior_mean_combined.txt.gz",
  mash_posterior_SD   = "mash_posterior_SD_combined.txt.gz",
  mash_lfsr           = "mash_lfsr_combined.txt.gz"
)

for (name in names(files)) {
  mat     <- load_mash_mat(files[[name]])
  rds_out <- file.path(mash_dir, paste0(name, "_combined.rds"))
  saveRDS(mat, rds_out)
  cat("Saved:", basename(rds_out), "\n\n")
}

cat("=== COMPLETE ===\n")