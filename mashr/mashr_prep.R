#!/usr/bin/env Rscript
################################################################################
# mashr_prep.R
# Generate mashr input from tensorQTL cis_nominal results for all conditions
################################################################################

library(data.table)

# Configuration
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
nominal_dir <- file.path(base_dir, "tensor/combined_nominal", "PC1-15")
output_base <- file.path(base_dir, "mash_results")
dir.create(file.path(output_base, "input"), recursive = TRUE, showWarnings = FALSE)

# Read nominal data n
cat("Loading nominal data...\n")
nominal_file <- file.path(nominal_dir, paste0("tensorqtl_nominal_PC1-15_combined.txt.gz"))
m <- fread(nominal_file, sep = "\t")

cat("Loaded", nrow(m), "variant-gene pairs \n")


# Add unique SNP-gene identifier
m$uniqID <- paste0(m$phenotype_id, "_", m$variant_id)
  
# Prepare output data frames
slope <- dcast(m, uniqID ~ condition, value.var = "slope")
SE    <- dcast(m, uniqID ~ condition, value.var = "slope_se")
pvals <- dcast(m, uniqID ~ condition, value.var = "pval_nominal")
  
  # Write files
fwrite(slope, file.path(output_base, "input", "slope.txt"), 
    sep = "\t", col.names = TRUE, quote = FALSE)
fwrite(SE, file.path(output_base, "input", "SE.txt"), 
    sep = "\t", col.names = TRUE, quote = FALSE)
fwrite(pvals, file.path(output_base, "input", "pvalue.txt"), 
    sep = "\t", col.names = TRUE, quote = FALSE)
  
cat("Files written\n")

# Gzip all files
cat("\nCompressing files...\n")
system(paste0("gzip ", file.path(output_base, "input"), "/*txt"))

cat("\n=== Prep complete ===\n")
cat("Output directory:", output_base, "\n")