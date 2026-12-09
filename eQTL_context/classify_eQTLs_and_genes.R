#!/usr/bin/env Rscript
################################################################################
# classify_eQTLs_and_genes.R
# Complete classification of eQTLs and genes from mashr and tensorQTL
# No visualizations - just classifications and gene lists
################################################################################

library(data.table)
library(dplyr)

# Configuration
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
tensor_dir <- file.path(base_dir, "tensor_cis")
mash_dir <- file.path(base_dir, "mash_results")
timepoints <- list(6, 24)
pair_name <- "MBP_EtOH"

setwd(mash_dir)

################################################################################
# 1. Load mashr results
################################################################################

cat("\n=== Loading mashr results ===\n")

# Load lfsr
lfsr_all <- fread("mash_lfsr_combined.txt.gz")
cols <- fread("conditions-colnames.txt", header = FALSE)$V1

lfsr_all <- as.data.frame(lfsr_all)
rownames(lfsr_all) <- lfsr_all$variant_gene
lfsr_all <- lfsr_all[, -1]
colnames(lfsr_all) <- cols

# Load posterior means
mean_all <- fread("mash_posterior_mean_combined.txt.gz")
mean_all <- as.data.frame(mean_all)
rownames(mean_all) <- mean_all$variant_gene
mean_all <- mean_all[, -1]
colnames(mean_all) <- cols

# Load posterior SDs
sd_all <- fread("mash_posterior_SD_combined.txt.gz")
sd_all <- as.data.frame(sd_all)
rownames(sd_all) <- sd_all$variant_gene
sd_all <- sd_all[, -1]
colnames(sd_all) <- cols

cat("Loaded", nrow(lfsr_all), "variant-gene pairs\n")


for (tp in timepoints) {
tensor_treatment <- paste0("MBP_T", tp)
tensor_control <- paste0("EtOH_T", tp)
title <- paste0("MBP_T", tp)

################################################################################
# 2. Classify eQTLs (shared vs response)
################################################################################

# Subset for this pair
lfsr_pair <- lfsr_all[, c(tensor_treatment, tensor_control)]
mean_pair <- mean_all[, c(tensor_treatment, tensor_control)]
sd_pair <- sd_all[, c(tensor_treatment, tensor_control)]

cat("\n=== Classifying eQTLs ===\n")

# Parameters
lfsr_threshold <- 0.05
fc_threshold <- 2
min_effect <- 0.1

# Significant in either condition
sig_either <- (lfsr_pair[[tensor_treatment]] < lfsr_threshold) | 
              (lfsr_pair[[tensor_control]] < lfsr_threshold)

# Same sign
same_sign <- (mean_pair[[tensor_treatment]] >= min_effect & mean_pair[[tensor_control]] >= min_effect) | 
             (mean_pair[[tensor_treatment]] <= -min_effect & mean_pair[[tensor_control]] <= -min_effect)

# Fold change
fc <- abs(mean_pair[[tensor_treatment]] / mean_pair[[tensor_control]])
fc[is.infinite(fc) | is.na(fc)] <- 1
similar_magnitude <- (fc <= fc_threshold) & (fc >= 1/fc_threshold)

# Shared eQTLs
is_shared <- sig_either & same_sign & similar_magnitude
shared_eqtls <- rownames(lfsr_pair)[is_shared]

# Response eQTLs
min_effect_either <- (abs(mean_pair[[tensor_treatment]]) > min_effect) | 
                     (abs(mean_pair[[tensor_control]]) > min_effect)
opposite_direction <- sign(mean_pair[[tensor_treatment]]) != sign(mean_pair[[tensor_control]])
magnitude_differs <- (fc > fc_threshold) | (fc < 1/fc_threshold)

is_response <- sig_either & min_effect_either & (opposite_direction | magnitude_differs)
response_eqtls <- setdiff(rownames(lfsr_pair)[is_response], shared_eqtls)

cat("Shared eQTLs:", length(shared_eqtls), "\n")
cat("Response eQTLs:", length(response_eqtls), "\n")

################################################################################
# 3. Extract genes from eQTLs
################################################################################

cat("\n=== Extracting gene sets ===\n")

# Function to extract genes
extract_genes <- function(variant_gene_ids) {
  unique(sapply(strsplit(variant_gene_ids, "_"), function(x) x[1]))
}

# Genes with shared eQTLs
shared_genes <- extract_genes(shared_eqtls)

# Genes with response eQTLs (reGenes)
regenes <- extract_genes(response_eqtls)

# Purely shared genes (no response eQTLs)
purely_shared_genes <- setdiff(shared_genes, regenes)

cat("Purely shared genes:", length(purely_shared_genes), "\n")
cat("Response genes (reGenes):", length(regenes), "\n")
cat("Mixed genes (both types):", length(intersect(shared_genes, regenes)), "\n")

################################################################################
# 4. Get eGenes from tensorQTL (qval < 0.1)
################################################################################

cat("\n=== TensorQTL eGenes (qval < 0.1) ===\n")

treatment_cis <- fread(file.path(tensor_dir, "PC1-15", 
                                 paste0(tensor_treatment, "_cis.cis_qtl.txt.gz")))
control_cis <- fread(file.path(tensor_dir, "PC1-15", 
                               paste0(tensor_control, "_cis.cis_qtl.txt.gz")))

egenes_tensor_treatment <- treatment_cis %>% filter(qval < 0.1) %>% pull(phenotype_id)
egenes_tensor_control <- control_cis %>% filter(qval < 0.1) %>% pull(phenotype_id)
egenes_tensor <- unique(c(egenes_tensor_treatment, egenes_tensor_control))

cat("  Treatment:", length(egenes_tensor_treatment), "\n")
cat("  Control:", length(egenes_tensor_control), "\n")
cat("  Total:", length(egenes_tensor), "\n")

################################################################################
# 5. Get eGenes from mashr (≥1 SNP with lfsr < 0.05)
################################################################################

cat("\n=== Mashr eGenes (≥1 SNP with lfsr < 0.05) ===\n")

sig_treatment <- lfsr_pair[[tensor_treatment]] < lfsr_threshold
sig_control <- lfsr_pair[[tensor_control]] < lfsr_threshold

egenes_mashr_treatment <- unique(sapply(strsplit(rownames(lfsr_pair)[sig_treatment], "_"), 
                                        function(x) x[1]))
egenes_mashr_control <- unique(sapply(strsplit(rownames(lfsr_pair)[sig_control], "_"), 
                                      function(x) x[1]))
egenes_mashr <- unique(c(egenes_mashr_treatment, egenes_mashr_control))

cat("  Treatment:", length(egenes_mashr_treatment), "\n")
cat("  Control:", length(egenes_mashr_control), "\n")
cat("  Total:", length(egenes_mashr), "\n")

################################################################################
# 6. Combined eGene definition (union)
################################################################################

cat("\n=== Combined eGenes (union) ===\n")

egenes_all <- unique(c(#egenes_tensor, 
                        egenes_mashr))
cat("  TensorQTL only:", length(setdiff(egenes_tensor, egenes_mashr)), "\n")
cat("  Mashr only:", length(setdiff(egenes_mashr, egenes_tensor)), "\n")
cat("  Both:", length(intersect(egenes_tensor, egenes_mashr)), "\n")
cat("  Total:", length(egenes_all), "\n")

# Verify reGenes
cat("\nVerification:\n")
cat("  reGenes in tensorQTL eGenes:", sum(regenes %in% egenes_tensor), "\n")
cat("  reGenes in mashr eGenes:", sum(regenes %in% egenes_mashr), "\n")
cat("  reGenes in combined eGenes:", sum(regenes %in% egenes_all), "\n")

################################################################################
# 7. Save eQTL classification
################################################################################

cat("\n=== Saving eQTL classifications ===\n")

all_eqtls <- c(shared_eqtls, response_eqtls)

eqtl_data <- data.frame(
  variant_gene = all_eqtls,
  lfsr_treatment = lfsr_pair[all_eqtls, tensor_treatment],
  lfsr_control = lfsr_pair[all_eqtls, tensor_control],
  effect_treatment = mean_pair[all_eqtls, tensor_treatment],
  effect_control = mean_pair[all_eqtls, tensor_control],
  sd_treatment = sd_pair[all_eqtls, tensor_treatment],
  sd_control = sd_pair[all_eqtls, tensor_control],
  classification = c(rep("Shared", length(shared_eqtls)),
                     rep("Response", length(response_eqtls))),
  effect_ratio = c(mean_pair[shared_eqtls, tensor_treatment] / mean_pair[shared_eqtls, tensor_control],
                   mean_pair[response_eqtls, tensor_treatment] / mean_pair[response_eqtls, tensor_control])
)

eqtl_data$effect_ratio[is.infinite(eqtl_data$effect_ratio)] <- NA

eqtl_file <- paste0(title, "_eQTL_classification.txt")
fwrite(eqtl_data, eqtl_file, sep = "\t", quote = FALSE)
cat("Saved:", eqtl_file, "\n")

################################################################################
# 8. Save gene classifications
################################################################################

cat("\n=== Saving gene classifications ===\n")

# Classify each gene
all_genes <- unique(c(purely_shared_genes, regenes))

gene_class <- sapply(all_genes, function(gene) {
  if (gene %in% regenes) "Response" else "Shared"
})

gene_data <- data.frame(
  gene = all_genes,
  classification = gene_class
)

gene_file <- paste0(title, "_gene_classification.txt")
fwrite(gene_data, gene_file, sep = "\t", quote = FALSE)
cat("Saved:", gene_file, "\n")

################################################################################
# 9. Save eGene sets (by condition for tensorQTL and mashr separately)
################################################################################

cat("\n=== Saving eGene sets ===\n")

# TensorQTL eGenes (total)
fwrite(data.frame(gene = egenes_tensor), 
       paste0(title, "_tensorQTL_eGenes.txt"),
       sep = "\t", quote = FALSE)

# TensorQTL eGenes (by condition)
fwrite(data.frame(gene = egenes_tensor_treatment),
       paste0(title, "_tensorQTL_eGenes_treatment.txt"),
       sep = "\t", quote = FALSE)

fwrite(data.frame(gene = egenes_tensor_control),
       paste0(title, "_tensorQTL_eGenes_control.txt"),
       sep = "\t", quote = FALSE)

# Mashr eGenes (total)
fwrite(data.frame(gene = egenes_mashr),
       paste0(title, "_mashr_eGenes.txt"),
       sep = "\t", quote = FALSE)

# Mashr eGenes (by condition)
fwrite(data.frame(gene = egenes_mashr_treatment),
       paste0(title, "_mashr_eGenes_treatment.txt"),
       sep = "\t", quote = FALSE)

fwrite(data.frame(gene = egenes_mashr_control),
       paste0(title, "_mashr_eGenes_control.txt"),
       sep = "\t", quote = FALSE)

# Combined eGenes (union)
fwrite(data.frame(gene = egenes_all),
       paste0(title, "_combined_eGenes.txt"),
       sep = "\t", quote = FALSE)

# Purely shared genes
fwrite(data.frame(gene = purely_shared_genes),
       paste0(title, "_shared_genes.txt"),
       sep = "\t", quote = FALSE)

# Response genes (reGenes)
fwrite(data.frame(gene = regenes),
       paste0(title, "_reGenes.txt"),
       sep = "\t", quote = FALSE)

cat("Saved eGene/reGene sets\n")

################################################################################
# 10. Summary
################################################################################

cat("\n=== SUMMARY ===\n")
cat("eQTLs:\n")
cat("  Shared:", length(shared_eqtls), "\n")
cat("  Response:", length(response_eqtls), "\n")
cat("\nGenes:\n")
cat("  Purely shared:", length(purely_shared_genes), "\n")
cat("  Response (reGenes):", length(regenes), "\n")
cat("  Mixed:", length(intersect(shared_genes, regenes)), "\n")
cat("\neGenes:\n")
cat("  TensorQTL (qval<0.1):", length(egenes_tensor), "\n")
cat("  Mashr (≥1 SNP lfsr<0.05):", length(egenes_mashr), "\n")
cat("  Combined (union):", length(egenes_all), "\n")

cat("\n=== OUTPUT FILES ===\n")
cat(paste0(title, "_eQTL_classification.txt"), "- All eQTLs with classifications\n")
cat(paste0(title, "_gene_classification.txt"), "- Gene classifications (Shared/Response)\n")
cat(paste0(title, "_tensorQTL_eGenes.txt"), "- TensorQTL eGenes (qval<0.1)\n")
cat(paste0(title, "_tensorQTL_eGenes_treatment.txt"), "- TensorQTL eGenes treatment\n")
cat(paste0(title, "_tensorQTL_eGenes_control.txt"), "- TensorQTL eGenes control\n")
cat(paste0(title, "_mashr_eGenes.txt"), "- Mashr eGenes (lfsr<0.05)\n")
cat(paste0(title, "_mashr_eGenes_treatment.txt"), "- Mashr eGenes treatment\n")
cat(paste0(title, "_mashr_eGenes_control.txt"), "- Mashr eGenes control\n")
cat(paste0(title, "_combined_eGenes.txt"), "- Union of both (use for GO)\n")
cat(paste0(title, "_shared_genes.txt"), "- Purely shared genes\n")
cat(paste0(title, "_reGenes.txt"), "- Response genes\n")
}
cat("\n=== COMPLETE ===\n")