#!/usr/bin/env Rscript
################################################################################
# prep_imputed_gwas_for_SMR.R
# Convert an old-pipeline "impute_gwas" file (id_b38 = cohort chr:pos:REF:ALT,
# zscore, pval; no alleles/beta/SE) into <TRAIT>_source_hg38.txt.gz for
# run_SMR_lfsr_selection.R.
#
#   1. Removes the old nearest-SNP proxies (IDs listed in the imputed chunk
#      files) so the SMR script can label exact / imputed itself.
#   2. Writes id_b38 = chr:pos:EFFECT:OTHER using the declared ORIENTATION:
#        "REF" → z refers to the cohort REF allele (as produced by the BP 1b
#                 logic) → id = chr:pos:REF:ALT
#        "ALT" → z refers to ALT → id = chr:pos:ALT:REF
#      The SMR script then orients everything to ALT as for the other traits.
#   No raw beta/SE file exists, so MR uses z only (Wald test unaffected;
#   b_SMR will be NA).
#
# ORIENTATION must be verified first (see check at the bottom of this header).
################################################################################

suppressPackageStartupMessages(library(data.table))

TRAIT       <- "CAD"
IMPUTE_FILE <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas_imputefile/CARDIoGRAM_C4D_CAD_impute_gwas.txt.gz"
CHUNK_DIR   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas/imputed_chunks"   # old CAD proxies
GWAS_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas"
ORIENTATION <- NA_character_   # set to "REF" or "ALT" after the orientation check

if (is.na(ORIENTATION)) stop("Set ORIENTATION to 'REF' or 'ALT' after verifying it (see header).")

g <- fread(IMPUTE_FILE)
cat(sprintf("Imputed file: %d rows | columns: %s\n", nrow(g), paste(names(g), collapse = ", ")))

# 1. Drop old proxies
fs <- list.files(CHUNK_DIR, pattern = "_imputed\\.txt\\.gz$", full.names = TRUE)
if (length(fs)) {
  prox <- unique(rbindlist(lapply(fs, fread, select = "id_b38"))$id_b38)
  n0 <- nrow(g); g <- g[!id_b38 %in% prox]
  cat(sprintf("Removed %d old nearest-SNP proxies; %d directly matched SNPs remain\n", n0 - nrow(g), nrow(g)))
} else {
  cat("WARNING: no chunk files found in CHUNK_DIR — old proxies cannot be removed\n")
}

# 2. Source file with explicit effect / other allele
g[, c("chr", "pos", "ref", "alt") := tstrsplit(id_b38, ":", fixed = TRUE)]
src <- g[, .(id_b38 = if (ORIENTATION == "REF") paste(chr, pos, ref, alt, sep = ":")
                      else paste(chr, pos, alt, ref, sep = ":"),
             chr, pos = as.integer(pos), zscore, pval)]
out <- file.path(GWAS_DIR, paste0(TRAIT, "_source_hg38.txt.gz"))
fwrite(unique(src, by = "id_b38"), out, sep = "\t")
cat("Saved:", out, "\n")
cat(sprintf("Add  %s = NA  to STUDIES in run_SMR_lfsr_selection.R (no raw beta/SE file)\n", TRAIT))

################################################################################
# ORIENTATION CHECK — run before setting ORIENTATION
# Compare the imputed-file z with the original CAD source at directly matched
# SNPs whose alleles are known. The old impute script read the gambit VCF as:
#   id = chr:pos:V4:V3,  zscore = V7
# so first confirm what V3/V4 are (effect / other allele) from the header:
#   zcat /wsu/home/groups/piquelab/gtex_v8/gtex_gwas/CARDIoGRAM_C4D_CAD.gambit.vcf.gz | grep -m3 -v '^##'
# Then, in R:
#   src0 <- fread(cmd = "zcat <gambit.vcf.gz> | grep -v '^##'", header = FALSE)
#   # with EA / OA identified from the header:
#   src0[, key := paste(sub('^chr','',V1), V2)]
#   g[, key := paste(chr, pos)]
#   m <- merge(g, src0, by = 'key')
#   # z_imp per REF if sign(zscore) == sign(z_src) where EA == REF, etc.
################################################################################
