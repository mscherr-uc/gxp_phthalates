#!/usr/bin/env Rscript
################################################################################
# check_allele_harmonization.R
# Allele / frequency / effect-direction checks for the BP INTACT pipeline:
#   raw GWAS Catalog files (GCST90310294-6, hg19)  →  1b / 1c / 2_impute / 3_combine
#   →  <trait>_impute_gwas.txt.gz  →  TORUS / fastENLOC / SMR-TWAS
# against HUVEC genotypes (VCF, chr:pos:REF:ALT) and tensorQTL nominal output.
#
#   A. eQTL effect allele   — tensorQTL `af` vs ALT frequency from the VCF
#   B. Raw GWAS coding      — is effect_allele our REF or ALT? minor-allele coded?
#                             EAF (for our ALT) vs our ALT AF; palindromic SNPs
#   C. Pipeline GWAS z sign — final impute_gwas z vs raw z re-expressed per ALT,
#                             split into directly matched vs nearest-SNP imputed
#   D. TWAS zscore_gwas     — vs final GWAS z and vs ALT-oriented z
#   E. Build                — direct chr:pos:allele match rate after the 1c liftOver
#
# Requires: source("00_config_and_load.R"); zcat + awk; outputs of 1c (source_hg38)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

BASE      <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
GWAS_DIR  <- file.path(BASE, "INTACT", "gwas")
FINAL_DIR <- file.path(BASE, "INTACT", "gwas_imputefile")
VCF_FILE  <- file.path(BASE, "starter_files",
                       "GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.vcf.gz")
SNPLIST   <- file.path(BASE, "starter_files",
                       "GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.snplist")
TQTL_FILE <- file.path(BASE, "tensor", "combined_nominal", "PC1-15",
                       "tensorqtl_nominal_PC1-15_combined.txt.gz")
INTACT_BASE <- PATHS$intact_base

STUDIES <- c(SBP = "GCST90310294", DBP = "GCST90310295", PP = "GCST90310296")
TWAS_CONDS <- c("MBP_T6", "MBP_T24")
N_RANDOM   <- 100000   # random cohort SNPs added for genome-wide statistics

OUT_DIR <- file.path(FIG_DIR, "allele_harmonization")
dir.create(OUT_DIR, showWarnings = FALSE)
# No external binaries are called (R here runs inside a container where host
# builds of bcftools / liftOver fail to load). ALT AF is computed with awk on
# the VCF; hg38 positions come from your existing <trait>_source_hg38 files.

COMP <- c(A = "T", T = "A", C = "G", G = "C")
split_id <- function(dt, col = "variant_id") {
  dt[, c("chr", "pos", "ref", "alt") := tstrsplit(get(col), ":", fixed = TRUE)]
  dt[, pos := as.integer(pos)]
  dt
}

# ══════════════════════════════════════════════════════════════════════════════
# 2. VARIANT SET: context eQTLs + TWAS instruments + random cohort SNPs
# ══════════════════════════════════════════════════════════════════════════════

ctx_vars <- unique(fread(file.path(FIG_DIR, "eQTL_context_eQTLs.txt"))$variant_id)

twas_all <- rbindlist(lapply(names(STUDIES), function(tr) rbindlist(lapply(TWAS_CONDS, function(cn) {
  f <- file.path(INTACT_BASE, paste0("SMR_", tr), "2_summary_twas", cn,
                 paste0(tr, "_", cn, "_twas.txt"))
  if (file.exists(f)) fread(f, fill = TRUE)[, `:=`(trait = tr, cond = cn)]
}), fill = TRUE)), fill = TRUE)
cat("TWAS columns:", paste(names(twas_all), collapse = ", "), "\n")
twas_var_col <- intersect(c("SNP_ID", "variant_id", "top_variant", "lead_variant", "SNP",
                            "snp", "variant", "id_b38"), names(twas_all))[1]
twas_vars <- if (!is.na(twas_var_col)) unique(as.character(twas_all[[twas_var_col]])) else character(0)
twas_vars <- twas_vars[grepl("^[0-9XY]+:[0-9]+:[ACGT]+:[ACGT]+$", twas_vars)]
cat(sprintf("TWAS instrument variants (chr:pos:ref:alt): %d%s\n", length(twas_vars),
            if (length(twas_vars) == 0) "  — check D will be skipped" else ""))

set.seed(1)
cohort <- fread(SNPLIST, header = FALSE)$V1
rand_vars <- sample(cohort, min(N_RANDOM, length(cohort)))

vars <- data.table(variant_id = unique(c(ctx_vars, twas_vars, rand_vars)))
vars[, set := fcase(variant_id %in% twas_vars, "TWAS instrument",
                    variant_id %in% ctx_vars,  "context eQTL",
                    default = "random")]
vars <- split_id(vars)
cat(sprintf("Variants checked: %d\n", nrow(vars)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. OUR ALT AF (VCF) AND tensorQTL af
# ══════════════════════════════════════════════════════════════════════════════

cat("\nComputing ALT AF from VCF (one awk pass over the file)...\n")
keys <- tempfile(); writeLines(unique(vars[, paste(chr, pos, sep = ":")]), keys)
awk_prog <- tempfile(fileext = ".awk")
writeLines(c(
  'BEGIN { FS = "\t"; OFS = "\t" }',
  'NR == FNR { k[$1]; next }',
  '/^#/ { next }',
  '{ key = $1 ":" $2; if (!(key in k)) next',
  '  alt = 0; an = 0',
  '  for (i = 10; i <= NF; i++) {',
  '    split($i, f, ":"); n = split(f[1], a, "[|/]")',
  '    for (j = 1; j <= n; j++) { if (a[j] == "1") { alt++; an++ } else if (a[j] == "0") an++ }',
  '  }',
  '  print $1 ":" $2 ":" $4 ":" $5, (an > 0 ? alt / an : "NA"), an }'
), awk_prog)
vcf_af <- fread(cmd = sprintf("zcat %s | awk -f %s %s -", VCF_FILE, awk_prog, keys),
                header = FALSE, col.names = c("variant_id", "af_vcf", "an"),
                na.strings = "NA")
vars <- merge(vars, unique(vcf_af, by = "variant_id"), by = "variant_id", all.x = TRUE)
vars[, maf_vcf := pmin(af_vcf, 1 - af_vcf)]
vars[, palindromic := paste0(ref, alt) %in% c("AT", "TA", "CG", "GC")]
cat(sprintf("  AF found for %d / %d (≈%d donors)\n", vars[!is.na(af_vcf), .N],
            nrow(vars), round(median(vars$an, na.rm = TRUE) / 2)))

cat("Extracting tensorQTL af for these variants (streams the nominal file)...\n")
hdr <- strsplit(system(sprintf("zcat %s | head -1", TQTL_FILE), intern = TRUE), "\t")[[1]]
vc <- match("variant_id", hdr); ac <- match("af", hdr)
if (is.na(vc) || is.na(ac)) stop("tensorQTL file lacks variant_id/af columns: ",
                                 paste(hdr, collapse = ", "))
vlist <- tempfile(); writeLines(vars$variant_id, vlist)
tq <- fread(cmd = sprintf(
  "zcat %s | awk -F'\\t' -v v=%d -v a=%d 'NR==FNR{k[$1];next} FNR>1 && ($v in k){print $v\"\\t\"$a}' %s -",
  TQTL_FILE, vc, ac, vlist), header = FALSE, col.names = c("variant_id", "af_tqtl"))
tq <- tq[, .(af_tqtl = mean(af_tqtl)), by = variant_id]   # af can vary slightly by condition
vars <- merge(vars, tq, by = "variant_id", all.x = TRUE)

# ── Check A ───────────────────────────────────────────────────────────────────
cat("\n=== A. eQTL effect allele (tensorQTL) ===\n")
a <- vars[!is.na(af_tqtl) & !is.na(af_vcf)]
resA <- a[, .(n = .N,
              cor_with_ALT_AF   = cor(af_tqtl, af_vcf),
              cor_with_MINOR_AF = cor(af_tqtl, maf_vcf),
              pct_af_gt_0.5     = 100 * mean(af_tqtl > 0.5),
              pct_within_0.02_of_ALT = 100 * mean(abs(af_tqtl - af_vcf) < 0.02))]
print(resA)
verdictA <- if (resA$pct_within_0.02_of_ALT > 95 && resA$pct_af_gt_0.5 > 1) {
  "tensorQTL/mashr effects are per ALT allele (as in chr:pos:REF:ALT IDs)"
} else if (resA$pct_af_gt_0.5 < 0.1 && resA$cor_with_MINOR_AF > 0.99) {
  "tensorQTL/mashr effects are per MINOR allele — NOT the ALT in the ID"
} else "UNCLEAR — inspect check_A table"
cat("  VERDICT A:", verdictA, "\n")
fwrite(a, file.path(OUT_DIR, "check_A_tensorqtl_vs_vcf.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# 4. RAW GWAS (lifted to hg38, keeping EA / OA / EAF) — checks B, C, E
# ══════════════════════════════════════════════════════════════════════════════

# hg38 positions without liftOver: <trait>_source_hg38.txt.gz (from 1c) has
# id_b38 = chr:pos_hg38:EA:OA and zscore = beta/se from the same raw rows, so
# raw rows are matched back on chromosome + EA + OA + z (rounded) to recover
# hg38 position alongside effect_allele_frequency.
lift_raw <- function(tr, acc) {
  cache <- file.path(OUT_DIR, paste0(tr, "_raw_hg38_subset.txt.gz"))
  if (file.exists(cache)) return(fread(cache, colClasses = c(chr = "character")))

  src <- fread(file.path(GWAS_DIR, paste0(tr, "_source_hg38.txt.gz")),
               select = c("id_b38", "zscore"))
  src[, c("chr", "pos", "ea", "oa") := tstrsplit(id_b38, ":", fixed = TRUE)]
  src[, pos := as.integer(pos)]
  src <- src[paste(chr, pos) %in% vars[, paste(chr, pos)]]
  src[, key := paste(chr, toupper(ea), toupper(oa), round(zscore, 5))]

  g <- fread(file.path(GWAS_DIR, paste0(acc, ".tsv.gz")))
  cat(sprintf("  %s raw columns: %s\n", tr, paste(names(g), collapse = ", ")))
  g[, `:=`(chr = as.character(chromosome),
           ea = toupper(effect_allele), oa = toupper(other_allele),
           z_raw = beta / standard_error)]
  g[, key := paste(chr, ea, oa, round(z_raw, 5))]
  g <- g[key %in% src$key]

  # Drop keys that are not unique on either side (ambiguous matches)
  src <- src[!(key %in% src[duplicated(key), key])]
  g   <- g[!(key %in% g[duplicated(key), key])]

  out <- merge(src[, .(key, chr, pos)], g, by = c("key", "chr"))
  keep <- intersect(c("chr", "pos", "ea", "oa", "effect_allele_frequency",
                      "beta", "standard_error", "z_raw"), names(out))
  out <- out[, ..keep]
  if ("effect_allele_frequency" %in% names(out))
    setnames(out, "effect_allele_frequency", "eaf")
  cat(sprintf("  %s: %d raw GWAS rows placed on hg38 via source file\n", tr, nrow(out)))
  fwrite(out, cache, sep = "\t")
  out
}

# Imputed (nearest-SNP proxy) variants per trait
imputed_ids <- function(tr) {
  fs <- list.files(file.path(GWAS_DIR, paste0(tr, "_imputed_chunks")),
                   pattern = "_imputed\\.txt\\.gz$", full.names = TRUE)
  if (length(fs) == 0) return(character(0))
  unique(rbindlist(lapply(fs, fread, select = "id_b38"))$id_b38)
}

res_all <- list(); summ_all <- list()

for (tr in names(STUDIES)) {
  cat(sprintf("\n=== %s (%s) ===\n", tr, STUDIES[[tr]]))
  raw <- lift_raw(tr, STUDIES[[tr]])

  m <- merge(vars, raw, by = c("chr", "pos"), allow.cartesian = TRUE)
  m[, align := fcase(ea == alt & oa == ref, "EA = ALT",
                     ea == ref & oa == alt, "EA = REF",
                     ea == COMP[alt] & oa == COMP[ref], "strand: EA = ALT",
                     ea == COMP[ref] & oa == COMP[alt], "strand: EA = REF",
                     default = "mismatch")]
  m[, rk := match(align, c("EA = ALT", "EA = REF", "strand: EA = ALT",
                           "strand: EA = REF", "mismatch"))]
  setorder(m, variant_id, rk); m <- m[, .SD[1], by = variant_id][, rk := NULL]
  m[, to_alt := fcase(align %in% c("EA = ALT", "strand: EA = ALT"),  1,
                      align %in% c("EA = REF", "strand: EA = REF"), -1)]
  m[, z_alt := z_raw * to_alt]
  if ("eaf" %in% names(m)) m[, eaf_alt := fifelse(to_alt == 1, eaf, 1 - eaf)]

  # ── E. build / match rate ──
  n_direct <- m[align %in% c("EA = ALT", "EA = REF"), .N]
  cat(sprintf("E. Direct allele matches (hg38, from 1c liftOver): %d / %d random cohort SNPs (%.1f%%)\n",
              m[set == "random" & align %in% c("EA = ALT", "EA = REF"), .N],
              vars[set == "random", .N],
              100 * m[set == "random" & align %in% c("EA = ALT", "EA = REF"), .N] /
                vars[set == "random", .N]))

  # ── B. raw coding ──
  cat("B. Raw GWAS effect allele vs our alleles:\n"); print(m[, .N, by = align][order(-N)])
  if ("eaf" %in% names(m)) {
    cat(sprintf("   EAF ≤ 0.5 for %.1f%% (≈100%% would mean minor-allele coding)\n",
                100 * m[, mean(eaf <= 0.5, na.rm = TRUE)]))
    cat(sprintf("   cor(EAF for our ALT, our ALT AF) = %.3f (non-palindromic) | palindromic = %.3f\n",
                m[palindromic == FALSE & !is.na(eaf_alt), cor(eaf_alt, af_vcf, use = "complete.obs")],
                m[palindromic == TRUE  & !is.na(eaf_alt), cor(eaf_alt, af_vcf, use = "complete.obs")]))
    cat(sprintf("   Palindromic with |EAF_alt − AF| > 0.3 (possible strand flip): %d\n",
                m[palindromic == TRUE & abs(eaf_alt - af_vcf) > 0.3, .N]))
  }

  # ── C. sign of the z that the pipeline actually used ──
  fin <- fread(file.path(FINAL_DIR, paste0(tr, "_impute_gwas.txt.gz")),
               select = c("id_b38", "zscore"))
  fin <- fin[id_b38 %in% vars$variant_id]
  setnames(fin, c("variant_id", "z_final"))
  imp <- imputed_ids(tr)
  fin[, source := fifelse(variant_id %in% imp, "imputed (nearest SNP)", "direct match")]
  m <- merge(m, fin, by = "variant_id", all.x = TRUE)

  resC <- m[!is.na(z_final) & !is.na(z_alt) & palindromic == FALSE,
            .(n = .N,
              pct_final_same_sign_as_ALT_z = round(100 * mean(sign(z_final) == sign(z_alt)), 1),
              cor_final_vs_ALT_z = round(cor(z_final, z_alt), 3)),
            by = source]
  cat("C. Final pipeline z vs raw z expressed per ALT:\n"); print(resC)
  cat(sprintf("   Final file rows that are imputed proxies: %d of %d checked\n",
              fin[source != "direct match", .N], nrow(fin)))

  m[, trait := tr]
  res_all[[tr]] <- m
  summ_all[[tr]] <- cbind(data.table(trait = tr), resC)
}

harm <- rbindlist(res_all, fill = TRUE)
fwrite(harm, file.path(OUT_DIR, "gwas_vs_eqtl_alleles.txt"), sep = "\t")
fwrite(rbindlist(summ_all, fill = TRUE), file.path(OUT_DIR, "check_C_summary.txt"), sep = "\t")

if ("eaf_alt" %in% names(harm)) {
  p_af <- ggplot(harm[set == "random" & !is.na(eaf_alt) & !is.na(af_vcf)],
                 aes(af_vcf, eaf_alt, colour = palindromic)) +
    geom_abline(linewidth = 0.3, linetype = "dashed") +
    geom_point(size = 0.3, alpha = 0.3) +
    facet_wrap(~ trait, nrow = 1) + coord_equal() +
    scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = OI$vermil),
                        labels = c("non-palindromic", "A/T or C/G"), name = NULL) +
    labs(x = "ALT allele frequency (HUVEC donors)",
         y = "GWAS frequency of the same allele") +
    NATURE_THEME + theme(legend.position = "bottom", strip.background = element_blank())
  save_fig(p_af, "allele_freq_gwas_vs_huvec", width = FIG_WIDTH, height = 3, dir = OUT_DIR)
}

# ══════════════════════════════════════════════════════════════════════════════
# 5. CHECK D — zscore_gwas IN THE TWAS FILES
# ══════════════════════════════════════════════════════════════════════════════

cat("\n=== D. TWAS zscore_gwas ===\n")
if (length(twas_vars) > 0) {
  tw <- unique(twas_all[, .(trait, cond, variant_id = as.character(get(twas_var_col)),
                            zscore_gwas)])
  d <- merge(tw, harm[, .(trait, variant_id, z_final, z_alt, source, palindromic)],
             by = c("trait", "variant_id"))
  resD <- d[palindromic == FALSE & !is.na(z_alt),
            .(n = .N,
              pct_equal_final_z  = round(100 * mean(abs(zscore_gwas - z_final) < 1e-3, na.rm = TRUE), 1),
              pct_same_sign_ALT_z = round(100 * mean(sign(zscore_gwas) == sign(z_alt)), 1)),
            by = .(trait, source)]
  print(resD)
  fwrite(d, file.path(OUT_DIR, "check_D_twas_z.txt"), sep = "\t")
} else cat("  Skipped — TWAS files have no chr:pos:ref:alt instrument column\n")

cat("\n────────────────────────────────────────────────────────────────────\n")
cat("How to read C/D:\n",
    " direct match, ~0% same sign as ALT z  → pipeline z is per REF allele\n",
    " direct match, ~100% same sign        → pipeline z is per ALT allele\n",
    " imputed, ~50%                         → proxy z sign is arbitrary for that SNP\n",
    "Combine with A: TWAS direction = sign(z) × sign(eQTL) is only correct if both\n",
    "refer to the SAME allele.\n")
cat("Outputs in:", OUT_DIR, "\n")
