#!/usr/bin/env Rscript
################################################################################
# prep_gambit_gwas_for_SMR.R
# Prepare a GAMBIT / GTEx-GWAS style summary-statistics file (VCF-like, with
# '##' metadata and a '#CHROM ...' header) for run_SMR_lfsr_selection.R.
#
# Writes:
#   <TRAIT>_source_hg38.txt.gz   id_b38 = chr:pos:EFFECT:OTHER, zscore (per
#                                EFFECT allele), pval
#   <TRAIT>.tsv.gz               standardized raw file (only if beta & SE exist)
# Then add  TRAIT = "<TRAIT>"  (raw file present) or  TRAIT = NA  (z only)
# to STUDIES in run_SMR_lfsr_selection.R.
#
# Column roles are auto-detected from the header; override in COLS if needed.
# EFFECT_ALLELE_COL must be the allele the z-score refers to — confirm from the
# file's '##' metadata before running.
################################################################################

suppressPackageStartupMessages(library(data.table))

TRAIT    <- "CAD"
IN_FILE  <- "/wsu/home/groups/piquelab/gtex_v8/gtex_gwas/CARDIoGRAM_C4D_CAD.gambit.vcf.gz"
GWAS_DIR <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas"
BUILD    <- "hg38"          # GTEx v8 GWAS collection is GRCh38 — confirm from metadata
DROP_IMPUTED <- TRUE        # drop rows flagged as imputed, if such a column exists

# Optional manual overrides (header names, case-insensitive), e.g.
# COLS <- list(chr = "#CHROM", pos = "POS", effect = "ALT", other = "REF", z = "ZSCORE")
COLS <- list()

# Headerless GAMBIT files: column positions. CARDIoGRAM gambit layout:
#   V1 chr | V2 pos | V3 ALT | V4 REF | V5 id | V6 N | V7 z | V8 annotation
# effect = the allele the z refers to (V3 = ALT, pending the 9p21 check)
HEADERLESS <- TRUE
COL_IDX    <- list(chr = 1, pos = 2, effect = 3, other = 4, z = 7)

# ── Read data ────────────────────────────────────────────────────────────────
if (HEADERLESS) {
  g <- fread(cmd = sprintf("zcat %s | grep -v '^#'", IN_FILE), header = FALSE)
  cat(sprintf("Read %d rows, %d columns (headerless)\n", nrow(g), ncol(g)))
  print(head(g, 3))
  cc <- lapply(COL_IDX, function(i) paste0("V", i))
  cc[c("p", "beta", "se", "imp")] <- NA_character_
  cat("Column roles:\n"); print(unlist(cc))
} else {
  hdr_line <- system(sprintf("zcat %s | grep -m1 -v '^##'", IN_FILE), intern = TRUE)
  hdr <- strsplit(hdr_line, "\t")[[1]]
  cat("Header:", paste(hdr, collapse = " | "), "\n")
  g <- fread(cmd = sprintf("zcat %s | grep -v '^##'", IN_FILE), header = TRUE)
  setnames(g, hdr[seq_len(ncol(g))])
  pick <- function(role, cands) {
    if (!is.null(COLS[[role]])) return(names(g)[tolower(names(g)) == tolower(COLS[[role]])][1])
    hit <- names(g)[tolower(names(g)) %in% tolower(cands)]
    if (length(hit)) hit[1] else NA_character_
  }
  cc <- list(
    chr    = pick("chr",    c("#chrom", "chrom", "#chr", "chr", "chromosome")),
    pos    = pick("pos",    c("pos", "position", "bp", "base_pair_location")),
    effect = pick("effect", c("effect_allele", "alt", "a1", "ea")),
    other  = pick("other",  c("non_effect_allele", "other_allele", "ref", "a2", "nea")),
    z      = pick("z",      c("zscore", "z", "z_score")),
    p      = pick("p",      c("pvalue", "p", "pval", "p_value")),
    beta   = pick("beta",   c("beta", "effect_size", "b")),
    se     = pick("se",     c("se", "standard_error", "stderr")),
    imp    = pick("imp",    c("imputation_status", "imputed", "is_imputed")))
  cat("Column roles:\n"); print(unlist(cc))
}
if (any(is.na(unlist(cc[c("chr", "pos", "effect", "other")]))))
  stop("Could not identify chr / pos / alleles — set COLS / COL_IDX")
if (is.na(cc$z) && (is.na(cc$beta) || is.na(cc$se))) stop("Need a z-score or beta + SE column")

# 9p21 orientation check (rs4977574; G expected to be the CAD risk allele)
chk <- g[sub("^chr", "", as.character(get(cc$chr))) == "9" &
         as.integer(get(cc$pos)) >= 22098570 & as.integer(get(cc$pos)) <= 22098580]
if (nrow(chk)) {
  cat("\n9p21 check (rs4977574 region): effect allele and z\n")
  print(chk[, .(pos = get(cc$pos), effect = get(cc$effect), other = get(cc$other), z = get(cc$z))])
  cat("  If z > 0 when effect = G (or z < 0 when effect = A), z refers to the effect column.\n\n")
}

if (DROP_IMPUTED && !is.na(cc$imp)) {
  cat("Imputation flag values:\n"); print(table(g[[cc$imp]], useNA = "ifany"))
  g <- g[tolower(as.character(get(cc$imp))) %in% c("original", "measured", "0", "false", "typed")]
  cat(sprintf("Kept %d measured (non-imputed) variants\n", nrow(g)))
}

d <- data.table(chr    = sub("^chr", "", as.character(g[[cc$chr]])),
                pos    = as.integer(g[[cc$pos]]),
                ea     = toupper(g[[cc$effect]]),
                oa     = toupper(g[[cc$other]]),
                beta   = if (!is.na(cc$beta)) suppressWarnings(as.numeric(g[[cc$beta]])) else NA_real_,
                se     = if (!is.na(cc$se))   suppressWarnings(as.numeric(g[[cc$se]]))   else NA_real_,
                zscore = if (!is.na(cc$z))    suppressWarnings(as.numeric(g[[cc$z]]))    else NA_real_,
                pval   = if (!is.na(cc$p))    suppressWarnings(as.numeric(g[[cc$p]]))    else NA_real_)
# Where beta and SE exist, use z = beta/SE so the SMR script can match the raw
# file back to the source file (it keys on round(beta/SE, 5))
d[!is.na(beta) & !is.na(se) & se > 0, zscore := beta / se]
d[is.na(pval) & !is.na(zscore), pval := 2 * pnorm(-abs(zscore))]
d <- d[chr %in% as.character(1:22) & !is.na(pos) & !is.na(zscore) & nchar(ea) == 1 & nchar(oa) == 1]
cat(sprintf("Variants after QC (autosomal SNVs with z): %d\n", nrow(d)))
if (BUILD != "hg38") stop("Input is not hg38 — lift over positions first (see prep_gwas_for_SMR.R)")

# ── Write outputs ────────────────────────────────────────────────────────────
src <- unique(d[, .(id_b38 = paste(chr, pos, ea, oa, sep = ":"), chr, pos, zscore, pval)], by = "id_b38")
fwrite(src, file.path(GWAS_DIR, paste0(TRAIT, "_source_hg38.txt.gz")), sep = "\t")
cat("Saved:", paste0(TRAIT, "_source_hg38.txt.gz"), sprintf("(%d variants)\n", nrow(src)))

if (d[, any(!is.na(beta) & !is.na(se))]) {
  raw <- d[!is.na(beta) & !is.na(se), .(chromosome = chr, base_pair_location = pos,
                                        effect_allele = ea, other_allele = oa, beta,
                                        standard_error = se, effect_allele_frequency = NA_real_,
                                        p_value = pval)]
  fwrite(raw, file.path(GWAS_DIR, paste0(TRAIT, ".tsv.gz")), sep = "\t")
  cat(sprintf("Saved %s.tsv.gz → add  %s = \"%s\"  to STUDIES\n", TRAIT, TRAIT, TRAIT))
} else {
  cat(sprintf("No beta/SE in input → add  %s = NA  to STUDIES (z only)\n", TRAIT))
}
