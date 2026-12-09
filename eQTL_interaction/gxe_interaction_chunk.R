#!/usr/bin/env Rscript
################################################################################
# gxe_interaction_chunk.R
# Run genotype x treatment interaction models per chunk.
#
# Model:
#   expression ~ dosage * condition + SV1..SV15 + genoPC1..genoPC3
#
# The dosage:condition interaction term tests whether the eQTL effect
# differs between MBP and EtOH (reQTL test).
#
# SNP selection strategy passed as argument:
#   "daps"   — top DAP-S PIP SNP per gene
#   "tensor" — top eVariant per gene from tensorQTL permutation output
#
# Usage:
#   Rscript gxe_interaction_chunk.R <STRATEGY> <TIMEPOINT> <CHUNK> <NCHUNKS>
#   e.g. Rscript gxe_interaction_chunk.R daps 6 1 50
################################################################################

suppressPackageStartupMessages({
  library(data.table)
})

###############################################################################
# Parse arguments
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4)
  stop("Usage: Rscript gxe_interaction_chunk.R <daps|tensor> <6|24> <chunk> <nchunks>")

STRATEGY <- args[1]
TP       <- as.integer(args[2])
CHUNK    <- as.integer(args[3])
NCHUNKS  <- as.integer(args[4])

if (!STRATEGY %in% c("daps","tensor")) stop("STRATEGY must be 'daps' or 'tensor'")
if (!TP %in% c(6, 24))                 stop("TIMEPOINT must be 6 or 24")

TX_COND  <- paste0("MBP_T",  TP)
CTL_COND <- paste0("EtOH_T", TP)

cat(sprintf("Strategy: %s | Timepoint: T%d | Chunk: %d/%d\n",
            STRATEGY, TP, CHUNK, NCHUNKS))
cat("Treatment:", TX_COND, "| Control:", CTL_COND, "\n\n")

###############################################################################
# CONFIG
###############################################################################

base_dir    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
alt_dir     <- file.path(base_dir, "ALT_ANALYSIS")
sv_dir      <- file.path(alt_dir, "SVs")
tensor_dir  <- file.path(base_dir, "ALT_ANALYSIS/tensor_cis/PC1-15")
daps_dir    <- file.path(base_dir, "INTACT/daps_output/open_chromatin")
vcf_file    <- file.path(base_dir,
               "starter_files/GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.vcf.gz")
geno_pc_file <- file.path(base_dir,
               "starter_files/genotype_pcs_tensorqtl.txt")
output_dir  <- file.path(base_dir, "GxE_interaction",
                          paste0(STRATEGY, "_T", TP), "chunks")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

N_SVS      <- 15
N_GENO_PCS <- 3
FDR_THRESH <- 0.10
QVAL_THRESH <- 0.10   # tensorQTL eGene threshold

###############################################################################
# SNP selection
###############################################################################

cat("=== SNP selection ===\n")

if (STRATEGY == "daps") {

  cat("Loading DAP-S PIPs...\n")
  pip_all <- rbindlist(lapply(c(TX_COND, CTL_COND), function(cond) {
    f <- file.path(daps_dir, paste0(cond, "_daps_pips.txt.gz"))
    x <- fread(f, header = TRUE)
    setnames(x, c("gene","SC_ID","SNP_ID","PIP"))
    x[, condition := cond]
    x
  }))

  # Top PIP credible-set SNP per gene across both conditions
  top_snps <- pip_all[!is.na(SC_ID) & SC_ID != "",
                       .(top_PIP = max(PIP),
                         variant_id = SNP_ID[which.max(PIP)]),
                       by = gene]
  top_snps[, gene := sub("\\..*", "", gene)]

  # eGene filter: gene must be an eGene in tensorQTL (qval < QVAL_THRESH)
  cis_tx  <- fread(file.path(tensor_dir, paste0(TX_COND,  "_cis.cis_qtl.txt.gz")))
  cis_ctl <- fread(file.path(tensor_dir, paste0(CTL_COND, "_cis.cis_qtl.txt.gz")))
  cis_tx[,  gene := sub("\\..*", "", phenotype_id)]
  cis_ctl[, gene := sub("\\..*", "", phenotype_id)]
  egenes <- unique(c(
    cis_tx[qval  < QVAL_THRESH, gene],
    cis_ctl[qval < QVAL_THRESH, gene]
  ))
  top_snps <- top_snps[gene %in% egenes]
  cat("DAP-S: eGenes:", length(egenes), "| testable pairs:", nrow(top_snps), "\n")

} else {

  cat("Loading tensorQTL permutation results...\n")
  cis_tx  <- fread(file.path(tensor_dir, paste0(TX_COND,  "_cis.cis_qtl.txt.gz")))
  cis_ctl <- fread(file.path(tensor_dir, paste0(CTL_COND, "_cis.cis_qtl.txt.gz")))
  cis_tx[,  gene := sub("\\..*", "", phenotype_id)]
  cis_ctl[, gene := sub("\\..*", "", phenotype_id)]

  # eGenes: significant in either condition
  egenes_tx  <- cis_tx[qval  < QVAL_THRESH, gene]
  egenes_ctl <- cis_ctl[qval < QVAL_THRESH, gene]
  egenes     <- unique(c(egenes_tx, egenes_ctl))

  # Combine and pick best SNP per gene (lowest pval_beta across both conditions)
  cis_both <- rbindlist(list(cis_tx, cis_ctl), fill = TRUE)
  top_snps <- cis_both[gene %in% egenes][,
    .SD[which.min(pval_beta)], by = gene][,
    .(gene, variant_id, slope, pval_beta, qval)]

  cat("TensorQTL: eGenes:", length(egenes), "| testable pairs:", nrow(top_snps), "\n")
}

cat("\n")

###############################################################################
# Subset to chunk
###############################################################################

chunk_size  <- ceiling(nrow(top_snps) / NCHUNKS)
idx_start   <- (CHUNK - 1) * chunk_size + 1
idx_end     <- min(CHUNK * chunk_size, nrow(top_snps))
top_snps_chunk <- top_snps[idx_start:idx_end]

cat(sprintf("Chunk %d/%d: rows %d-%d (%d pairs)\n",
            CHUNK, NCHUNKS, idx_start, idx_end, nrow(top_snps_chunk)))

###############################################################################
# Load covariates (SV + genotype PCs) — once per chunk
###############################################################################

cat("\n=== Loading covariates ===\n")

load_sv <- function(cond) {
  f <- file.path(sv_dir, paste0("SV_", cond, ".txt"))
  d <- fread(f, header = TRUE, data.table = FALSE)
  rownames(d) <- d[[1]]; d <- d[, -1, drop = FALSE]
  d <- d[seq_len(min(N_SVS, nrow(d))), , drop = FALSE]
  # Return samples x SVs (transposed)
  t_d <- as.data.frame(t(d))
  colnames(t_d) <- paste0("SV", seq_len(ncol(t_d)))
  t_d$sample_id <- rownames(t_d)
  t_d
}

sv_tx  <- load_sv(paste0("MBP_T",  TP, "_T", TP))
sv_ctl <- load_sv(paste0("EtOH_T", TP, "_T", TP))
cat("SVs loaded — treatment:", nrow(sv_tx),
    "samples | control:", nrow(sv_ctl), "samples\n")

# Genotype PCs
geno_pcs_raw <- fread(geno_pc_file, header = TRUE, data.table = FALSE)
rownames(geno_pcs_raw) <- geno_pcs_raw[[1]]
geno_pcs_raw <- geno_pcs_raw[, -1, drop = FALSE]
geno_pcs_t   <- as.data.frame(t(geno_pcs_raw[seq_len(N_GENO_PCS), , drop = FALSE]))
colnames(geno_pcs_t) <- paste0("genoPC", seq_len(ncol(geno_pcs_t)))
geno_pcs_t$sample_id <- rownames(geno_pcs_t)
cat("Genotype PCs loaded:", nrow(geno_pcs_t), "samples\n")

###############################################################################
# Load expression BED files — once per chunk
# Format: #chr start end gene_id LP-001 LP-002 ...
###############################################################################

cat("\n=== Loading expression data ===\n")

load_bed <- function(cond) {
  f <- file.path(alt_dir, paste0("GxP-eQTL_", cond, "_int.bed.gz"))
  d <- fread(f, header = TRUE, data.table = FALSE)
  rownames(d) <- sub("\\..*", "", d[[4]])   # gene_id column, strip version
  d <- d[, -(1:4), drop = FALSE]           # keep only sample columns
  d
}

expr_tx  <- load_bed(TX_COND)
expr_ctl <- load_bed(CTL_COND)
cat("Expression loaded — treatment:", nrow(expr_tx), "genes",
    ncol(expr_tx), "samples\n")
cat("Expression loaded — control:  ", nrow(expr_ctl), "genes",
    ncol(expr_ctl), "samples\n")

###############################################################################
# Read genotypes for all SNPs in chunk at once (bcftools -R)
###############################################################################

cat("\n=== Fetching genotypes ===\n")

snp_ids <- unique(top_snps_chunk$variant_id)

# Get VCF sample list
vcf_samps <- system(sprintf("bcftools query -l %s", vcf_file), intern = TRUE)
cat("VCF samples:", length(vcf_samps), "\n")

# Write region file — unique path avoids collision between concurrent jobs
region_file <- file.path(tempdir(),
                          paste0("regions_", CHUNK, "_", Sys.getpid(), ".bed"))
region_df <- do.call(rbind, strsplit(snp_ids, ":"))
write.table(
  data.frame(chr   = region_df[, 1],
             start = as.integer(region_df[, 2]) - 1L,
             end   = region_df[, 2],
             stringsAsFactors = FALSE),
  region_file, sep = "\t", quote = FALSE,
  row.names = FALSE, col.names = FALSE
)

tmp_vcf <- file.path(tempdir(),
                      paste0("geno_", CHUNK, "_", Sys.getpid(), ".vcf.gz"))

geno_cache <- NULL
t_fetch <- system.time({
  ret <- system(sprintf("bcftools view -R %s %s -Oz -o %s",
                        region_file, vcf_file, tmp_vcf))
  unlink(region_file)

  if (ret == 0 && file.exists(tmp_vcf) && file.info(tmp_vcf)$size > 0) {
    vcf_info <- system(
      sprintf("bcftools query -f '%%CHROM\t%%POS\t%%REF\t%%ALT\t[%%GT\t]\n' %s", tmp_vcf),
      intern = TRUE)
    unlink(tmp_vcf)

    if (length(vcf_info) > 0) {
      vcf_mat    <- do.call(rbind, strsplit(vcf_info, "\t"))
      snp_labels <- paste(vcf_mat[,1], vcf_mat[,2], vcf_mat[,3], vcf_mat[,4], sep=":")
      gt_mat     <- vcf_mat[, 5:ncol(vcf_mat), drop = FALSE]
      colnames(gt_mat) <- vcf_samps[seq_len(ncol(gt_mat))]
      dosage_mat <- apply(gt_mat, 2, function(x) {
        x <- sub("\\|", "/", x)
        sapply(strsplit(x, "/"), function(g) {
          g <- suppressWarnings(as.integer(g))
          if (any(is.na(g))) NA_real_ else sum(g)
        })
      })
      rownames(dosage_mat) <- snp_labels
      geno_cache <- dosage_mat
    }
  } else {
    if (file.exists(tmp_vcf)) unlink(tmp_vcf)
    cat("ERROR: bcftools failed — check that bcftools module is loaded\n")
  }
})

if (!is.null(geno_cache)) {
  cat(sprintf("Genotypes fetched: %d SNPs x %d samples in %.1f sec\n",
              nrow(geno_cache), ncol(geno_cache), t_fetch["elapsed"]))
} else {
  cat("ERROR: No genotypes retrieved — chunk will produce no results\n")
}

###############################################################################
# SV column names (may differ between conditions — use shared set)
###############################################################################

sv_cols_tx  <- grep("^SV[0-9]+$", colnames(sv_tx),  value = TRUE)
sv_cols_ctl <- grep("^SV[0-9]+$", colnames(sv_ctl), value = TRUE)
# Use the intersection so formula is consistent
sv_cols_shared <- intersect(sv_cols_tx, sv_cols_ctl)

model_covariates <- c("dosage", "condition",
                      paste0("dosage:condition"),
                      sv_cols_shared,
                      paste0("genoPC", seq_len(N_GENO_PCS)))

formula_str <- paste0(
  "expression ~ dosage * condition + ",
  paste(sv_cols_shared, collapse = " + "), " + ",
  paste(paste0("genoPC", seq_len(N_GENO_PCS)), collapse = " + ")
)
cat("Model formula:", formula_str, "\n\n")
model_formula <- as.formula(formula_str)

###############################################################################
# Run models
###############################################################################

cat("=== Running models ===\n")

results_list <- vector("list", nrow(top_snps_chunk))

for (i in seq_len(nrow(top_snps_chunk))) {

  if (i %% 100 == 0)
    cat(sprintf("  %d / %d\n", i, nrow(top_snps_chunk)))

  gene_id    <- top_snps_chunk$gene[i]
  variant_id <- top_snps_chunk$variant_id[i]

  # Check gene exists in both expression matrices
  if (!gene_id %in% rownames(expr_tx) ||
      !gene_id %in% rownames(expr_ctl)) next

  # Check SNP in genotype cache
  if (is.null(geno_cache) || !variant_id %in% rownames(geno_cache)) next

  dosage_vec <- geno_cache[variant_id, ]
  if (var(dosage_vec, na.rm = TRUE) == 0) next

  # Get expression for each condition
  expr_tx_vec  <- as.numeric(expr_tx[gene_id,  ])
  expr_ctl_vec <- as.numeric(expr_ctl[gene_id, ])

  names(expr_tx_vec)  <- colnames(expr_tx)
  names(expr_ctl_vec) <- colnames(expr_ctl)

  # Build per-condition data frames then stack
  make_df <- function(expr_vec, sv_df, cond_label) {
    samps <- intersect(names(expr_vec), sv_df$sample_id)
    samps <- intersect(samps, names(dosage_vec))
    samps <- intersect(samps, geno_pcs_t$sample_id)
    if (length(samps) < 10) return(NULL)

    df <- data.frame(
      sample_id  = samps,
      expression = expr_vec[samps],
      dosage     = dosage_vec[samps],
      condition  = cond_label,
      stringsAsFactors = FALSE
    )
    df <- merge(df, sv_df[, c("sample_id", sv_cols_shared), drop=FALSE],
                by = "sample_id", all.x = TRUE)
    df <- merge(df, geno_pcs_t, by = "sample_id", all.x = TRUE)
    df
  }

  df_tx  <- make_df(expr_tx_vec,  sv_tx,  "treatment")
  df_ctl <- make_df(expr_ctl_vec, sv_ctl, "control")
  if (is.null(df_tx) || is.null(df_ctl)) next

  df <- rbind(df_tx, df_ctl)
  df <- df[complete.cases(df), ]
  if (nrow(df) < 20) next

  df$condition <- factor(df$condition, levels = c("control","treatment"))

  tryCatch({
    fit  <- lm(model_formula, data = df)
    cf   <- summary(fit)$coefficients

    int_term <- "dosage:conditiontreatment"
    if (!int_term %in% rownames(cf)) next

    results_list[[i]] <- data.frame(
      gene             = gene_id,
      variant_id       = variant_id,
      n_samples        = nrow(df),
      dosage_effect    = cf["dosage",                 "Estimate"],
      dosage_pval      = cf["dosage",                 "Pr(>|t|)"],
      condition_effect = cf["conditiontreatment",     "Estimate"],
      condition_pval   = cf["conditiontreatment",     "Pr(>|t|)"],
      interaction_effect = cf[int_term,               "Estimate"],
      interaction_se     = cf[int_term,               "Std. Error"],
      interaction_t      = cf[int_term,               "t value"],
      interaction_pval   = cf[int_term,               "Pr(>|t|)"],
      r_squared          = summary(fit)$r.squared,
      stringsAsFactors   = FALSE
    )
  }, error = function(e) NULL)
}

results <- rbindlist(results_list, fill = TRUE)
cat(sprintf("Models complete: %d / %d succeeded\n", nrow(results), nrow(top_snps_chunk)))

###############################################################################
# Save chunk
###############################################################################

out_file <- file.path(output_dir,
                      sprintf("chunk%03d_of_%03d.txt.gz", CHUNK, NCHUNKS))
fwrite(results, out_file, sep = "\t", quote = FALSE)
cat("Saved:", basename(out_file), "\n")
cat("\n=== Chunk", CHUNK, "complete ===\n")