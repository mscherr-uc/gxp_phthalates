#!/usr/bin/env Rscript
################################################################################
# run_SMR_lfsr_selection.R
# SMR with instruments chosen by mashr LFSR (no fine-mapping), one SNP per eGene.
#
# ── INSTRUMENT SELECTION ─────────────────────────────────────────────────────
# eGene = gene with ≥1 eQTL with LFSR < 0.05 in any of the 4 conditions.
# eQTL contexts use the same rules as the context classification:
#   Response: |MBP − EtOH| ≥ 0.3 at a timepoint where the eQTL is significant
#   Time:     |T24 − T6|  ≥ 0.3 within a treatment where it is significant
#   RxT:      |Δ6h − Δ24h| > 0.5, significant, not shared at either timepoint
# Selection category (priority) and candidate eQTLs:
#   RxT eGene       (any RxT eQTL)                 → RxT eQTLs only
#   Response eGene  (any response eQTL, not RxT)   → response eQTLs only
#                   (includes Response & Time eGenes)
#   Other eGene     (no response / RxT eQTL)       → all eQTLs with LFSR < 0.05
# Within candidates: smallest LFSR across the 4 conditions; ties (e.g. LFSR = 0
# in several) broken by the largest |PM/SD|. `selected_condition` = the
# condition that gave that minimum (ties → largest |PM/SD|).
#
# ── GWAS ─────────────────────────────────────────────────────────────────────
# GWAS effects are harmonized here directly to the ALT allele from the raw
# GWAS Catalog files (via the hg38 <trait>_source_hg38 files), NOT from the
# REF-oriented impute_gwas files. Nearest-SNP proxies are never used.
# Selection uses eQTL results only (REQUIRE_GWAS_ALL_TRAITS = FALSE), so every
# eGene is tested with the same SNP for SBP, DBP and PP. For each trait the
# selected SNP's GWAS effect is either
#   exact   — SNP present with matching alleles; effect oriented to ALT
#   imputed — nearest GWAS SNP within ±10 kb (same rule as 2_impute.R); the
#             proxy's z is used as reported (per its effect allele), so its sign
#             relative to the selected SNP's ALT is NOT guaranteed
#   missing — no GWAS SNP within ±10 kb (not tested for that trait)
# Status, proxy ID and distance are recorded per trait in every output.
#
# ── MR ───────────────────────────────────────────────────────────────────────
# Per gene × trait × condition (eQTL effect from each of the 4 conditions,
# same SNP):  b_xy = b_GWAS / b_eQTL
#   SMR test (Zhu et al. 2016): T = z_GWAS² z_eQTL² / (z_GWAS² + z_eQTL²) ~ χ²₁
#     z_SMR = sign(b_xy)·√T,  se_SMR = |b_xy| / √T
#   Also: first-order Wald ratio z = z_GWAS · sign(b_eQTL) (p = GWAS p)
# BH FDR within each trait × condition. eQTL effect = mashr PM, SE = mashr SD.
# HEIDI is not run (one SNP per gene, no LD reference).
#
# Requires: source("00_config_and_load.R")
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

BASE     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
GWAS_DIR <- file.path(BASE, "INTACT", "gwas")
OUT_DIR  <- file.path(BASE, "INTACT", "Response-SMR")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Trait = GWAS Catalog accession of the standardized raw file <ACC>.tsv.gz in GWAS_DIR
# (used only for beta / SE / EAF). NA = no raw file: z-only (Wald unaffected).
STUDIES <- c(SBP     = "GCST90310294", DBP     = "GCST90310295", PP      = "GCST90310296",
             VTE_CG  = "GCST90399745",   # VTE, Cell Genomics
             DVT_SCI = "GCST90480220",   # DVT, Science
             VTE_SCI = "GCST90480221",   # VTE, Science
             CAD     = NA)               # CARDIoGRAMplusC4D (gambit file); set to "CAD" if a raw beta/SE file is written
CONDS   <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")

LFSR_THRESH  <- 0.05
DELTA_THRESH <- 0.3
RXT_THRESH   <- 0.5
FDR_SIG      <- 0.05
REQUIRE_GWAS_ALL_TRAITS <- FALSE   # FALSE = select on eQTL only; every eGene tested
IMPUTE_WINDOW <- 1e4               # nearest-SNP imputation window (bp), as in 2_impute.R

CAT_LEVELS <- c("RxT eGene", "Response eGene", "Other eGene")
COL_CAT    <- c("RxT eGene" = OI$vermil, "Response eGene" = OI$blue, "Other eGene" = "grey60")
CTX_LEVELS <- c("RxT", "Response & Time", "Response", "Time", "Significant (no context)")

# ══════════════════════════════════════════════════════════════════════════════
# 2. MASHR — classify every eQTL
# ══════════════════════════════════════════════════════════════════════════════

cat("Loading mashr...\n")
lf <- as.matrix(readRDS(PATHS$mash_lfsr))[, CONDS]
pm <- as.matrix(readRDS(PATHS$mash_pm))[rownames(lf), CONDS]
sdm <- as.matrix(readRDS(PATHS$mash_sd))[rownames(lf), CONDS]

dt <- data.table(variant_gene = rownames(lf))
for (cn in CONDS) {
  set(dt, j = paste0("pm_", cn),   value = unname(pm[, cn]))
  set(dt, j = paste0("sd_", cn),   value = unname(sdm[, cn]))
  set(dt, j = paste0("lfsr_", cn), value = unname(lf[, cn]))
}
rm(lf, pm, sdm); invisible(gc())

dt[, min_lfsr := pmin(lfsr_EtOH_T6, lfsr_MBP_T6, lfsr_EtOH_T24, lfsr_MBP_T24)]
dt <- dt[min_lfsr < LFSR_THRESH]                         # significant eQTLs only
dt[, gene_id    := sub("_.*", "", variant_gene)]
dt[, variant_id := sub("^[^_]+_", "", variant_gene)]

L <- LFSR_THRESH
dt[, `:=`(delta_T6  = pm_MBP_T6  - pm_EtOH_T6,
          delta_T24 = pm_MBP_T24 - pm_EtOH_T24,
          time_MBP  = pm_MBP_T24 - pm_MBP_T6,
          time_EtOH = pm_EtOH_T24 - pm_EtOH_T6)]
dt[, `:=`(sig_T6  = lfsr_MBP_T6  < L | lfsr_EtOH_T6  < L,
          sig_T24 = lfsr_MBP_T24 < L | lfsr_EtOH_T24 < L)]
dt[, is_response := (sig_T6  & abs(delta_T6)  >= DELTA_THRESH) |
                    (sig_T24 & abs(delta_T24) >= DELTA_THRESH)]
dt[, is_time := ((lfsr_MBP_T6  < L | lfsr_MBP_T24  < L) & abs(time_MBP)  >= DELTA_THRESH) |
                ((lfsr_EtOH_T6 < L | lfsr_EtOH_T24 < L) & abs(time_EtOH) >= DELTA_THRESH)]
dt[, not_shared := !(sig_T6  & abs(delta_T6)  < DELTA_THRESH) &
                   !(sig_T24 & abs(delta_T24) < DELTA_THRESH)]
dt[, is_rxt := not_shared & abs(delta_T6 - delta_T24) > RXT_THRESH]
dt[, snp_context := fcase(is_rxt, "RxT", is_response & is_time, "Response & Time",
                          is_response, "Response", is_time, "Time",
                          default = "Significant (no context)")]

dt[, `:=`(g_rxt = any(is_rxt), g_resp = any(is_response)), by = gene_id]
dt[, sel_category := fcase(g_rxt, "RxT eGene", g_resp, "Response eGene", default = "Other eGene")]
dt[, candidate := fcase(sel_category == "RxT eGene",      is_rxt,
                        sel_category == "Response eGene", is_response,
                        default = TRUE)]

egene_cat <- unique(dt[, .(gene_id, sel_category)])
cat("eGenes per selection category (before GWAS filter):\n")
print(egene_cat[, .N, by = sel_category])

cand <- dt[candidate == TRUE]
cand[, c("chr", "pos", "ref", "alt") := tstrsplit(variant_id, ":", fixed = TRUE)]
cand[, pos := as.integer(pos)]

# ══════════════════════════════════════════════════════════════════════════════
# 3. GWAS — harmonize to ALT for all candidate SNPs
# ══════════════════════════════════════════════════════════════════════════════

cand_vars <- unique(cand[, .(variant_id, chr, pos, ref, alt)])
cand_pos  <- unique(cand_vars[, paste(chr, pos)])

harmonize_gwas <- function(tr, acc) {
  cat(sprintf("  Harmonizing %s...\n", tr))
  src <- fread(file.path(GWAS_DIR, paste0(tr, "_source_hg38.txt.gz")),
               select = c("id_b38", "zscore", "pval"))
  src[, c("chr", "pos", "ea", "oa") := tstrsplit(id_b38, ":", fixed = TRUE)]
  src[, pos := as.integer(pos)]
  src <- src[paste(chr, pos) %in% cand_pos]
  src[, `:=`(ea = toupper(ea), oa = toupper(oa))]

  m <- merge(cand_vars, src[, .(chr, pos, ea, oa, zscore, pval)], by = c("chr", "pos"),
             allow.cartesian = TRUE)
  m[, to_alt := fcase(ea == alt & oa == ref, 1, ea == ref & oa == alt, -1)]
  m <- m[!is.na(to_alt)]
  m <- unique(m, by = "variant_id")

  # beta / se / EAF from the raw file (matched on chr + EA + OA + z)
  raw_file <- if (is.na(acc)) NA_character_ else file.path(GWAS_DIR, paste0(acc, ".tsv.gz"))
  if (is.na(raw_file) || !file.exists(raw_file)) {
    cat("    no raw beta/SE file — z only\n")
    raw <- data.table(chromosome = character(), effect_allele = character(), other_allele = character(),
                      beta = numeric(), standard_error = numeric(), effect_allele_frequency = numeric())
  } else
  raw <- fread(raw_file,
               select = c("chromosome", "effect_allele", "other_allele", "beta",
                          "standard_error", "effect_allele_frequency"))
  raw[, chromosome := as.character(chromosome)]
  raw[, key := paste(chromosome, toupper(effect_allele), toupper(other_allele),
                     round(beta / standard_error, 5))]
  m[, key := paste(chr, ea, oa, round(zscore, 5))]
  raw <- raw[key %in% m$key]
  raw <- raw[!(key %in% raw[duplicated(key), key])]
  m <- merge(m, raw[, .(key, beta, se = standard_error, eaf = effect_allele_frequency)],
             by = "key", all.x = TRUE)

  m[, .(variant_id,
        gwas_z    = zscore * to_alt,
        gwas_p    = pval,
        gwas_beta = beta * to_alt,
        gwas_se   = se,
        gwas_eaf_alt = fifelse(to_alt == 1, eaf, 1 - eaf),
        gwas_EA_was = fifelse(to_alt == 1, "ALT", "REF"))]
}

if (REQUIRE_GWAS_ALL_TRAITS) {
  gw <- lapply(names(STUDIES), function(tr) harmonize_gwas(tr, STUDIES[[tr]]))
  names(gw) <- names(STUDIES)
  for (tr in names(gw)) cat(sprintf("  %s: %d / %d candidate SNPs allele-matched\n",
                                    tr, nrow(gw[[tr]]), nrow(cand_vars)))
  in_all <- Reduce(intersect, lapply(gw, `[[`, "variant_id"))
  n_before <- uniqueN(cand$gene_id)
  cand <- cand[variant_id %in% in_all]
  lost <- setdiff(egene_cat$gene_id, cand$gene_id)
  cat(sprintf("\nGWAS filter: %d → %d eGenes with ≥1 candidate SNP in all 3 GWAS (%d lost)\n",
              n_before, uniqueN(cand$gene_id), length(lost)))
  fwrite(egene_cat[gene_id %in% lost], file.path(OUT_DIR, "eGenes_lost_no_GWAS_SNP.txt"), sep = "\t")
} else {
  cat("\nSelecting on eQTL results only — every eGene is tested\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# 4. SELECT ONE SNP PER eGENE
# ══════════════════════════════════════════════════════════════════════════════

cand[, max_absz := pmax(abs(pm_EtOH_T6 / sd_EtOH_T6), abs(pm_MBP_T6 / sd_MBP_T6),
                        abs(pm_EtOH_T24 / sd_EtOH_T24), abs(pm_MBP_T24 / sd_MBP_T24))]
cand[, n_candidates := .N, by = gene_id]
setorder(cand, gene_id, min_lfsr, -max_absz)
sel <- cand[, .SD[1], by = gene_id]

# Condition that gave the minimum LFSR (ties → largest |PM/SD|)
long <- rbindlist(lapply(CONDS, function(cn) sel[, .(gene_id, cond = cn,
  lfsr = get(paste0("lfsr_", cn)), absz = abs(get(paste0("pm_", cn)) / get(paste0("sd_", cn))))]))
long <- merge(long, sel[, .(gene_id, min_lfsr)], by = "gene_id")
at_min <- long[lfsr == min_lfsr]
n_tied <- at_min[, .N, by = gene_id]
setorder(at_min, gene_id, -absz)
sel <- merge(sel, at_min[, .(selected_condition = cond[1]), by = gene_id], by = "gene_id")
sel <- merge(sel, n_tied[, .(gene_id, n_conditions_at_min = N)], by = "gene_id")

sel[, gene_clean := sub("\\..*", "", gene_id)]
sel[, symbol := ID2NAME[gene_clean]]
sel[, palindromic := paste0(ref, alt) %in% c("AT", "TA", "CG", "GC")]
sel[, sel_category := factor(sel_category, levels = CAT_LEVELS)]
sel[, snp_context  := factor(snp_context,  levels = CTX_LEVELS)]

# ══════════════════════════════════════════════════════════════════════════════
# 4b. GWAS EFFECTS FOR THE SELECTED SNPs — exact match or nearest-SNP imputation
# ══════════════════════════════════════════════════════════════════════════════

sel_vars <- unique(sel[, .(variant_id, chr, pos, ref, alt)])

gwas_for_selected <- function(tr, acc) {
  cat(sprintf("  %s: exact / imputed GWAS effects for selected SNPs...\n", tr))
  src <- fread(file.path(GWAS_DIR, paste0(tr, "_source_hg38.txt.gz")),
               select = c("id_b38", "zscore", "pval"))
  src[, c("chr", "pos", "ea", "oa") := tstrsplit(id_b38, ":", fixed = TRUE)]
  src[, `:=`(pos = as.integer(pos), ea = toupper(ea), oa = toupper(oa))]
  src <- src[chr %in% unique(sel_vars$chr)]

  # Exact: same position, alleles match in either order → orient to ALT
  ex <- merge(sel_vars, src[, .(chr, pos, ea, oa, zscore, pval, id_b38)],
              by = c("chr", "pos"), allow.cartesian = TRUE)
  ex[, to_alt := fcase(ea == alt & oa == ref, 1, ea == ref & oa == alt, -1)]
  ex <- unique(ex[!is.na(to_alt)], by = "variant_id")
  ex[, `:=`(gwas_status = "exact", proxy_id = NA_character_, proxy_dist = 0L)]

  # Imputed: nearest GWAS SNP within the window (proxy z kept as reported)
  miss <- sel_vars[!(variant_id %in% ex$variant_id)]
  s2 <- unique(src[, .(chr, pos, src_pos = pos, ea, oa, zscore, pval, id_b38)],
               by = c("chr", "pos"))
  setkey(s2, chr, pos)
  im <- s2[miss[, .(variant_id, chr, pos, ref, alt)], on = .(chr, pos), roll = "nearest"]
  im[, proxy_dist := as.integer(abs(src_pos - pos))]
  im <- im[!is.na(src_pos) & proxy_dist <= IMPUTE_WINDOW]
  im[, `:=`(to_alt = 1, gwas_status = "imputed", proxy_id = id_b38)]

  keep <- c("variant_id", "ea", "oa", "zscore", "pval", "to_alt",
            "gwas_status", "proxy_id", "proxy_dist")
  res <- rbind(ex[, ..keep], im[, ..keep])

  # beta / se / EAF from the raw file (matched on chr + EA + OA + z)
  raw_file <- if (is.na(acc)) NA_character_ else file.path(GWAS_DIR, paste0(acc, ".tsv.gz"))
  if (is.na(raw_file) || !file.exists(raw_file)) {
    cat("    no raw beta/SE file — z only\n")
    raw <- data.table(chromosome = character(), effect_allele = character(), other_allele = character(),
                      beta = numeric(), standard_error = numeric(), effect_allele_frequency = numeric())
  } else
  raw <- fread(raw_file,
               select = c("chromosome", "effect_allele", "other_allele", "beta",
                          "standard_error", "effect_allele_frequency"))
  raw[, chromosome := as.character(chromosome)]
  raw[, key := paste(chromosome, toupper(effect_allele), toupper(other_allele),
                     round(beta / standard_error, 5))]
  res[, chr := tstrsplit(fifelse(is.na(proxy_id), variant_id, proxy_id), ":", fixed = TRUE)[[1]]]
  res[, key := paste(chr, ea, oa, round(zscore, 5))]
  raw <- raw[key %in% res$key]
  raw <- raw[!(key %in% raw[duplicated(key), key])]
  res <- merge(res, raw[, .(key, beta, se = standard_error, eaf = effect_allele_frequency)],
               by = "key", all.x = TRUE)

  cat(sprintf("    exact %d | imputed %d | missing %d (of %d selected SNPs)\n",
              res[gwas_status == "exact", .N], res[gwas_status == "imputed", .N],
              nrow(sel_vars) - nrow(res), nrow(sel_vars)))
  res[, .(variant_id, gwas_status, proxy_id, proxy_dist,
          gwas_z = zscore * to_alt, gwas_p = pval,
          gwas_beta = beta * to_alt, gwas_se = se,
          gwas_eaf_alt = fifelse(to_alt == 1, eaf, 1 - eaf))]
}

gw_sel <- lapply(names(STUDIES), function(tr) gwas_for_selected(tr, STUDIES[[tr]]))
names(gw_sel) <- names(STUDIES)

# Per-trait status columns on the selected SNPs
for (tr in names(gw_sel)) {
  m <- gw_sel[[tr]][, .(variant_id, st = gwas_status, px = proxy_id, pd = proxy_dist)]
  sel[m, on = "variant_id", `:=`(tmp_st = i.st, tmp_px = i.px, tmp_pd = i.pd)]
  sel[is.na(tmp_st), tmp_st := "missing"]
  setnames(sel, c("tmp_st", "tmp_px", "tmp_pd"),
           paste0(c("gwas_status_", "gwas_proxy_", "gwas_proxy_dist_"), tr))
}
sel[, gwas_all_exact := Reduce(`&`, lapply(paste0("gwas_status_", names(STUDIES)),
                                           function(cl) get(cl) == "exact"))]

s_status <- rbindlist(lapply(names(STUDIES), function(tr)
  sel[, .N, by = .(sel_category, status = get(paste0("gwas_status_", tr)))][, trait := tr]))
s_status <- dcast(s_status, trait + sel_category ~ status, value.var = "N", fill = 0)
cat("\n=== GWAS status of selected SNPs (exact / imputed / missing) ===\n"); print(s_status)
fwrite(s_status, file.path(OUT_DIR, "summary_GWAS_status_by_category.txt"), sep = "\t")

snp_cols <- c("gene_id", "symbol", "variant_id", "sel_category", "snp_context",
              "selected_condition", "n_conditions_at_min", "min_lfsr", "n_candidates",
              paste0(rep(c("pm_", "sd_", "lfsr_"), each = 4), CONDS),
              "delta_T6", "delta_T24", "palindromic",
              paste0(rep(c("gwas_status_", "gwas_proxy_", "gwas_proxy_dist_"), each = 3),
                     names(STUDIES)),
              "gwas_all_exact")
snp_list <- sel[, ..snp_cols]
setnames(snp_list, paste0("pm_", CONDS), paste0("beta_", CONDS))   # beta = mashr PM
setorder(snp_list, sel_category, min_lfsr)
fwrite(snp_list, file.path(OUT_DIR, "SMR_lfsr_selected_SNPs.txt"), sep = "\t")
cat(sprintf("\nSelected SNPs: %d eGenes → %d unique SNPs\n",
            nrow(snp_list), uniqueN(snp_list$variant_id)))

# ══════════════════════════════════════════════════════════════════════════════
# 5. SUMMARY TABLES OF THE SELECTED SNPs
# ══════════════════════════════════════════════════════════════════════════════

lfsr_floor <- min(sel$min_lfsr[sel$min_lfsr > 0], na.rm = TRUE)
s_cat <- sel[, .(n_eGenes = .N,
                 n_unique_SNPs = uniqueN(variant_id),
                 lfsr_min = min(min_lfsr), lfsr_median = median(min_lfsr),
                 lfsr_max = max(min_lfsr),
                 pct_lfsr_zero = round(100 * mean(min_lfsr == 0), 1),
                 median_candidates = as.numeric(median(n_candidates)),
                 pct_palindromic = round(100 * mean(palindromic), 1)),
             by = sel_category][order(sel_category)]
s_ctx  <- dcast(sel[, .N, by = .(sel_category, snp_context)],
                sel_category ~ snp_context, value.var = "N", fill = 0)
s_cond <- dcast(sel[, .N, by = .(sel_category, selected_condition)],
                sel_category ~ selected_condition, value.var = "N", fill = 0)

cat("\n=== Selected SNPs per category ===\n");     print(s_cat)
cat("\n=== SNP context within category ===\n");    print(s_ctx)
cat("\n=== Condition giving the minimum LFSR ===\n"); print(s_cond)
fwrite(s_cat,  file.path(OUT_DIR, "summary_SNPs_by_category.txt"), sep = "\t")
fwrite(s_ctx,  file.path(OUT_DIR, "summary_SNP_context_by_category.txt"), sep = "\t")
fwrite(s_cond, file.path(OUT_DIR, "summary_selected_condition_by_category.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# 6. MR (SMR + Wald) — 3 traits × 4 conditions, same SNP per gene
# ══════════════════════════════════════════════════════════════════════════════

mr <- rbindlist(lapply(names(gw_sel), function(tr) {
  g <- merge(sel[, c("gene_id", "symbol", "variant_id", "sel_category", "snp_context",
                     "selected_condition", paste0("pm_", CONDS), paste0("sd_", CONDS),
                     paste0("lfsr_", CONDS)), with = FALSE],
             gw_sel[[tr]], by = "variant_id", all.x = TRUE)
  g[is.na(gwas_status), gwas_status := "missing"]
  rbindlist(lapply(CONDS, function(cn) g[, .(
    trait = tr, condition = cn, gene_id, symbol, variant_id, sel_category, snp_context,
    selected_condition,
    eqtl_beta = get(paste0("pm_", cn)), eqtl_se = get(paste0("sd_", cn)),
    eqtl_lfsr = get(paste0("lfsr_", cn)),
    gwas_status, proxy_id, proxy_dist,
    gwas_beta, gwas_se, gwas_z, gwas_p, gwas_eaf_alt)]))
}))

mr[, z_eqtl := eqtl_beta / eqtl_se]
mr[, z_gwas := fifelse(!is.na(gwas_beta) & !is.na(gwas_se), gwas_beta / gwas_se, gwas_z)]
mr[, b_SMR  := gwas_beta / eqtl_beta]
mr[, T_SMR  := (z_gwas^2 * z_eqtl^2) / (z_gwas^2 + z_eqtl^2)]
mr[, p_SMR  := pchisq(T_SMR, df = 1, lower.tail = FALSE)]
mr[, z_SMR  := sign(z_gwas) * sign(z_eqtl) * sqrt(T_SMR)]
mr[, se_SMR := abs(b_SMR) / sqrt(T_SMR)]
mr[, z_wald := z_gwas * sign(eqtl_beta)]            # first-order Wald ratio z
mr[, p_wald := 2 * pnorm(-abs(z_wald))]
mr[, FDR_SMR := p.adjust(p_SMR, "BH"), by = .(trait, condition)]
mr[, FDR_wald := p.adjust(p_wald, "BH"), by = .(trait, condition)]
mr[, sel_category := factor(sel_category, levels = CAT_LEVELS)]

fwrite(mr, file.path(OUT_DIR, "SMR_lfsr_results_all.txt"), sep = "\t")
for (tr in names(STUDIES)) for (cn in CONDS) {
  d <- file.path(OUT_DIR, tr); dir.create(d, showWarnings = FALSE)
  fwrite(mr[trait == tr & condition == cn][order(p_SMR)],
         file.path(d, paste0(tr, "_", cn, "_SMR_lfsr.txt")), sep = "\t")
}

s_mr <- mr[gwas_status != "missing", .(n_tested = .N,
               n_imputed  = sum(gwas_status == "imputed"),
               n_FDR_SMR_exact = sum(FDR_SMR < FDR_SIG & gwas_status == "exact", na.rm = TRUE),
               n_FDR_SMR  = sum(FDR_SMR  < FDR_SIG, na.rm = TRUE),
               n_FDR_wald = sum(FDR_wald < FDR_SIG, na.rm = TRUE),
               n_p05_SMR  = sum(p_SMR < 0.05, na.rm = TRUE)),
           by = .(trait, condition, sel_category)][order(trait, condition, sel_category)]
cat("\n=== MR results (FDR <", FDR_SIG, ") ===\n"); print(s_mr)
fwrite(s_mr, file.path(OUT_DIR, "summary_MR_by_trait_condition_category.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# 7. FIGURES
# ══════════════════════════════════════════════════════════════════════════════

FIGS <- file.path(FIG_DIR, "Response-SMR"); dir.create(FIGS, showWarnings = FALSE)
COND_LAB <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
COL_COND_LAB <- setNames(unname(COL_COND[CONDS]), COND_LAB)

# (a) eGenes per category, by the condition that gave the minimum LFSR
pa <- sel[, .N, by = .(sel_category, cond = factor(COND_LAB[selected_condition], levels = COND_LAB))]
p_a <- ggplot(pa, aes(x = N, y = factor(sel_category, levels = rev(CAT_LEVELS)), fill = cond)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
  geom_text(data = pa[, .(N = sum(N)), by = sel_category],
            aes(x = N, y = factor(sel_category, levels = rev(CAT_LEVELS)), label = N),
            inherit.aes = FALSE, hjust = -0.2, size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
  scale_fill_manual(values = COL_COND_LAB, name = "Min-LFSR condition") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "eGenes tested (one SNP each)", y = NULL) +
  NATURE_THEME + theme(legend.position = "right")
save_fig(p_a, "SMR_lfsr_eGenes_by_category_condition", width = 4.5, height = 2, dir = FIGS)

# (b) LFSR of the selected SNP (LFSR = 0 shown at the floor)
pb <- copy(sel)[, lfsr_plot := pmax(min_lfsr, lfsr_floor / 10)]
p_b <- ggplot(pb, aes(x = factor(sel_category, levels = CAT_LEVELS), y = -log10(lfsr_plot),
                      fill = sel_category)) +
  geom_violin(linewidth = 0.3, scale = "width", alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  geom_hline(yintercept = -log10(LFSR_THRESH), linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = COL_CAT, guide = "none") +
  labs(x = NULL, y = expression(-log[10]~"min LFSR of selected SNP"),
       caption = "LFSR = 0 plotted at one-tenth of the smallest non-zero value") +
  NATURE_THEME + theme(plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
save_fig(p_b, "SMR_lfsr_selected_SNP_lfsr", width = 3.2, height = 2.6, dir = FIGS)

# (c) Context of the selected SNP within each category
pc <- sel[, .N, by = .(sel_category, snp_context)]
pc[, pct := 100 * N / sum(N), by = sel_category]
p_c <- ggplot(pc, aes(x = pct, y = factor(sel_category, levels = rev(CAT_LEVELS)), fill = snp_context)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
  scale_fill_manual(values = c("RxT" = OI$vermil, "Response & Time" = OI$green,
                               "Response" = OI$blue, "Time" = OI$purple,
                               "Significant (no context)" = "grey80"),
                    name = "Selected SNP context", drop = FALSE) +
  labs(x = "% of eGenes", y = NULL) +
  NATURE_THEME + theme(legend.position = "right")
save_fig(p_c, "SMR_lfsr_selected_SNP_context", width = 4.8, height = 2, dir = FIGS)

# (d) FDR-significant SMR genes per trait × condition, by category
pd <- copy(s_mr)[, cond := factor(COND_LAB[condition], levels = COND_LAB)]
p_d <- ggplot(pd, aes(x = cond, y = n_FDR_SMR, fill = sel_category)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.7) +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = NULL, y = sprintf("SMR genes (FDR < %.2f)", FDR_SIG)) +
  NATURE_THEME +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "top")
save_fig(p_d, "SMR_lfsr_significant_genes", width = FIG_WIDTH, height = 2.8, dir = FIGS)

cat("\nTables in:", OUT_DIR, "\nFigures in:", FIGS, "\n")
