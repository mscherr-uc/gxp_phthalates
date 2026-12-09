#!/usr/bin/env Rscript
################################################################################
# prep_gwas_for_SMR.R
# Prepare a new GWAS so run_SMR_lfsr_selection.R can use it unchanged.
#
# The SMR script needs two files per trait in GWAS_DIR:
#   1. <ACC>.tsv.gz              raw summary stats, GWAS-SSF column names:
#        chromosome, base_pair_location, effect_allele, other_allele,
#        beta, standard_error, effect_allele_frequency, p_value
#   2. <TRAIT>_source_hg38.txt.gz   built here:
#        id_b38 = chr:pos_hg38:EFFECT:OTHER   (no "chr" prefix)
#        zscore = beta / standard_error       (per EFFECT allele — do NOT flip)
#        pval
# Allele orientation to the cohort ALT allele happens inside the SMR script.
#
# Usage: edit CONFIG, run, then add TRAIT = "ACC" to STUDIES in
#        run_SMR_lfsr_selection.R (and TRAITS in the downstream scripts).
################################################################################

suppressPackageStartupMessages(library(data.table))

# ── CONFIG ───────────────────────────────────────────────────────────────────
TRAIT    <- "HTN"                       # short trait label used in file names
ACC      <- "GCST9XXXXXXX"              # GWAS Catalog accession
RAW_FILE <- "/path/to/downloaded/GCST9XXXXXXX.tsv.gz"
BUILD    <- "hg19"                      # "hg19" or "hg38" — check the study's metadata
GWAS_DIR <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas"
CHAIN    <- "/nfs/rprdata/Anthony/FUNGEI/Genetics_Resub/Torus_CAD/hg19ToHg38.over.chain.gz"
LIFTOVER <- "liftOver"                  # full path if not on R's PATH (module load ucscbrowser)

# Map the file's column names to GWAS-SSF names if they differ (old = new)
RENAME <- c()   # e.g. c(CHR = "chromosome", BP = "base_pair_location", A1 = "effect_allele",
                #        A2 = "other_allele", BETA = "beta", SE = "standard_error",
                #        EAF = "effect_allele_frequency", P = "p_value")

# ── Read and standardize ─────────────────────────────────────────────────────
g <- fread(RAW_FILE)
if (length(RENAME)) setnames(g, names(RENAME), unname(RENAME), skip_absent = TRUE)

# ── Diagnostics: what is actually in the file? ───────────────────────────────
cat("Columns:", paste(names(g), collapse = ", "), "\n")
na_pct <- sapply(g, function(x) round(100 * mean(is.na(x) | x %in% c("", "NA", "NaN")), 1))
cat("% missing per column:\n"); print(na_pct)
num <- function(x) suppressWarnings(as.numeric(x))

# p-value: accept p_value or neg_log_10_p_value
if (!"p_value" %in% names(g) && "neg_log_10_p_value" %in% names(g)) {
  cat("Using p_value = 10^-neg_log_10_p_value\n")
  g[, p_value := 10^(-num(neg_log_10_p_value))]
}
if ("p_value" %in% names(g)) g[, p_value := num(p_value)]

# beta: fill from log(odds_ratio) wherever beta is absent or missing
if (!"beta" %in% names(g)) g[, beta := NA_real_]
g[, beta := num(beta)]
if ("odds_ratio" %in% names(g)) {
  n_fill <- g[is.na(beta) & !is.na(num(odds_ratio)) & num(odds_ratio) > 0, .N]
  if (n_fill) cat(sprintf("Filling %d missing beta values with log(odds_ratio)\n", n_fill))
  g[is.na(beta) & !is.na(num(odds_ratio)) & num(odds_ratio) > 0, beta := log(num(odds_ratio))]
}

# standard error: fill from 95% CI, then from beta and p, wherever missing
if (!"standard_error" %in% names(g)) g[, standard_error := NA_real_]
g[, standard_error := num(standard_error)]
if (all(c("ci_lower", "ci_upper") %in% names(g))) {
  n_fill <- g[is.na(standard_error) & num(ci_lower) > 0 & num(ci_upper) > 0, .N]
  if (n_fill) cat(sprintf("Filling %d missing SE values from the OR 95%% CI\n", n_fill))
  g[is.na(standard_error) & num(ci_lower) > 0 & num(ci_upper) > 0,
    standard_error := (log(num(ci_upper)) - log(num(ci_lower))) / (2 * qnorm(0.975))]
}
if ("p_value" %in% names(g)) {
  n_fill <- g[is.na(standard_error) & !is.na(beta) & p_value > 0 & p_value < 1, .N]
  if (n_fill) cat(sprintf("Filling %d missing SE values from beta and p-value\n", n_fill))
  g[is.na(standard_error) & !is.na(beta) & p_value > 0 & p_value < 1,
    standard_error := abs(beta) / qnorm(p_value / 2, lower.tail = FALSE)]
}

need <- c("chromosome", "base_pair_location", "effect_allele", "other_allele",
          "beta", "standard_error", "p_value")
miss <- setdiff(need, names(g))
if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "),
                       " — set RENAME. Columns are: ", paste(names(g), collapse = ", "))
if (!"effect_allele_frequency" %in% names(g)) {
  cat("No effect_allele_frequency column — adding NA (frequency QC will be skipped)\n")
  g[, effect_allele_frequency := NA_real_]
}
g[, chromosome := sub("^chr", "", as.character(chromosome))]
cat(sprintf("QC: %d rows | non-autosomal %d | beta missing %d | SE missing/≤0 %d\n", nrow(g),
            g[!chromosome %in% as.character(1:22), .N], g[is.na(beta), .N],
            g[is.na(standard_error) | standard_error <= 0, .N]))
g <- g[chromosome %in% as.character(1:22) & !is.na(beta) & !is.na(standard_error) & standard_error > 0]
if (nrow(g) == 0) stop("No variants left after QC — check the diagnostics above (column names / RENAME)")
g[, `:=`(effect_allele = toupper(effect_allele), other_allele = toupper(other_allele))]
cat(sprintf("Variants after basic QC: %d\n", nrow(g)))

# Save the standardized raw file under the name the SMR script expects
fwrite(g[, .(chromosome, base_pair_location, effect_allele, other_allele, beta,
             standard_error, effect_allele_frequency, p_value)],
       file.path(GWAS_DIR, paste0(ACC, ".tsv.gz")), sep = "\t")

# ── hg38 positions ───────────────────────────────────────────────────────────
g[, row_idx := .I]
if (BUILD == "hg19") {
  b19 <- tempfile(fileext = ".bed"); b38 <- tempfile(fileext = ".bed"); un <- tempfile()
  fwrite(g[, .(paste0("chr", chromosome), base_pair_location - 1L, base_pair_location, row_idx)],
         b19, sep = "\t", col.names = FALSE)
  if (system(sprintf("%s %s %s %s %s", LIFTOVER, b19, CHAIN, b38, un)) != 0) stop("liftOver failed")
  l <- fread(b38, header = FALSE, col.names = c("c38", "s38", "pos38", "row_idx"))
  l[, c38 := sub("^chr", "", c38)]
  g <- merge(g, l[c38 %in% as.character(1:22)], by = "row_idx")
  g <- g[c38 == chromosome]                       # drop variants lifted to another chromosome
  cat(sprintf("Lifted to hg38: %d variants\n", nrow(g)))
} else {
  g[, pos38 := base_pair_location]
}

# ── Source file used by the SMR script ───────────────────────────────────────
src <- g[, .(id_b38 = paste(chromosome, pos38, effect_allele, other_allele, sep = ":"),
             chr = chromosome, pos = pos38,
             zscore = beta / standard_error,      # per effect allele, as published
             pval = p_value)]
src <- unique(src, by = "id_b38")
out <- file.path(GWAS_DIR, paste0(TRAIT, "_source_hg38.txt.gz"))
fwrite(src, out, sep = "\t")
cat("Saved:", out, sprintf("(%d variants)\n", nrow(src)))
cat(sprintf("Now add  %s = \"%s\"  to STUDIES in run_SMR_lfsr_selection.R\n", TRAIT, ACC))
