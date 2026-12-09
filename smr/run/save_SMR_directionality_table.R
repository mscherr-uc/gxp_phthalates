#!/usr/bin/env Rscript
################################################################################
# save_SMR_directionality_table.R
# One row per SMR-tested eGene with everything needed for direction analyses.
#
# Columns
#   gene_id, gene_clean, symbol
#   variant_id, chr, pos, ref, alt         instrument (cohort REF/ALT)
#   egene_status                           RxT / Response / Other eGene
#   snp_context, selected_condition        instrument's own context; min-LFSR condition
#   gwas_z_<T>                             GWAS z per ALT allele (exact SNPs);
#                                          proxy z as reported if imputed
#   gwas_status_<T>                        exact / imputed / missing
#   p_wald_<T>, smr_BH_<T>, smr_bonf_<T>   Wald p and SMR-hit flags (0.05)
#   beta_<cond>, sd_<cond>, lfsr_<cond>    mashr eQTL PM / SD / LFSR (ALT allele)
#   eqtl_delta_6h, eqtl_delta_24h          MBP − Ctrl eQTL PM
#   log2FC_6h, log2FC_24h, lfsr_DE_*       mashr DEG effects
#   is_DEG, temporal_class
#
# All eQTL betas and exact GWAS z refer to the ALT allele, so
# sign(gwas_z) × sign(beta) is the predicted direction (higher expression →
# higher BP if positive). Do not interpret direction where gwas_status is
# "imputed".
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages(library(data.table))
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

SMR_DIR  <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
TRAIT_ORDER <- c("SBP", "DBP", "PP", "VTE_CG", "DVT_SCI", "VTE_SCI", "CAD")   # display order
CONDS    <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
LFSR_SIG <- 0.05

# ── Instruments (one row per eGene) ──────────────────────────────────────────
sel <- fread(file.path(SMR_DIR, "SMR_lfsr_selected_SNPs.txt"))
sel[, gene_clean := sub("\\..*", "", gene_id)]
sel[, c("chr", "pos", "ref", "alt") := tstrsplit(variant_id, ":", fixed = TRUE)]
sel[, pos := as.integer(pos)]
out <- sel[, c("gene_id", "gene_clean", "symbol", "variant_id", "chr", "pos", "ref", "alt",
               "sel_category", "snp_context", "selected_condition",
               paste0("beta_", CONDS), paste0("sd_", CONDS), paste0("lfsr_", CONDS),
               "delta_T6", "delta_T24"), with = FALSE]
setnames(out, c("sel_category", "delta_T6", "delta_T24"),
         c("egene_status", "eqtl_delta_6h", "eqtl_delta_24h"))

# ── GWAS z, status and SMR calls per trait (wide) ────────────────────────────
# Combined BP + thrombosis/CAD results (rbind of the per-run files; falls back
# to the single results file if the combined one doesn't exist)
RESULTS_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")
if (!file.exists(RESULTS_FILE)) RESULTS_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
cat("Reading SMR results:", basename(RESULTS_FILE), "\n")
mr <- fread(RESULTS_FILE)
TRAITS <- c(intersect(TRAIT_ORDER, unique(mr$trait)), setdiff(sort(unique(mr$trait)), TRAIT_ORDER))
cat("Traits in SMR results:", paste(TRAITS, collapse = ", "), "\n")
g  <- unique(mr[condition == selected_condition,
                .(trait, gene_id, gwas_status, gwas_z, p_wald)], by = c("trait", "gene_id"))
g[!is.na(p_wald), `:=`(smr_BH   = p.adjust(p_wald, "BH") < 0.05,
                       smr_bonf = p.adjust(p_wald, "bonferroni") < 0.05), by = trait]
gw <- dcast(g, gene_id ~ trait, value.var = c("gwas_z", "gwas_status", "p_wald", "smr_BH", "smr_bonf"))
out <- merge(out, gw, by = "gene_id", all.x = TRUE)
for (tr in TRAITS) {
  st <- paste0("gwas_status_", tr)
  if (st %in% names(out)) out[is.na(get(st)), (st) := "missing"]
}

# ── DEG effects ──────────────────────────────────────────────────────────────
deg <- merged[, .(gene_clean, log2FC_6h = pm_T6, log2FC_24h = pm_T24,
                  lfsr_DE_6h = lfsr_T6, lfsr_DE_24h = lfsr_T24,
                  temporal_class = as.character(temporal_class))]
deg[, is_DEG := (lfsr_DE_6h < LFSR_SIG) | (lfsr_DE_24h < LFSR_SIG)]
deg[temporal_class == "Reversed", temporal_class := "Opposite"]
deg[is_DEG != TRUE, temporal_class := NA_character_]
out <- merge(out, deg, by = "gene_clean", all.x = TRUE)

# ── Column order and save ────────────────────────────────────────────────────
trait_cols <- as.vector(t(outer(TRAITS, c("gwas_z_", "gwas_status_", "p_wald_", "smr_BH_", "smr_bonf_"),
                                function(t, p) paste0(p, t))))
setcolorder(out, c("gene_id", "gene_clean", "symbol", "variant_id", "chr", "pos", "ref", "alt",
                   "egene_status", "snp_context", "selected_condition",
                   intersect(trait_cols, names(out)),
                   paste0("beta_", CONDS), "eqtl_delta_6h", "eqtl_delta_24h",
                   "log2FC_6h", "log2FC_24h", "lfsr_DE_6h", "lfsr_DE_24h", "is_DEG", "temporal_class",
                   paste0("sd_", CONDS), paste0("lfsr_", CONDS)))
setorder(out, egene_status, symbol)

f <- file.path(SMR_DIR, "SMR_eGene_directionality_table.txt")
fwrite(out, f, sep = "\t")
cat(sprintf("Saved %s\n  %d eGenes | RxT %d | Response %d | Other %d\n", f, nrow(out),
            out[egene_status == "RxT eGene", .N], out[egene_status == "Response eGene", .N],
            out[egene_status == "Other eGene", .N]))
cat("SMR hits (BH) per trait:", paste(sapply(TRAITS, function(tr)
  sprintf("%s %d", tr, sum(out[[paste0("smr_BH_", tr)]], na.rm = TRUE))), collapse = " | "), "\n")
