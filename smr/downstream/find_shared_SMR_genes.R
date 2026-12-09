#!/usr/bin/env Rscript
################################################################################
# find_shared_SMR_genes.R
# SMR hits that are DEGs and/or context eGenes, shared across traits:
#   • within the thrombosis/CAD group: hit in ≥2 of VTE, VTE (Science), DVT, CAD
#   • across groups: hit in ≥1 BP trait AND ≥1 thrombosis/CAD trait
#   Genes shared only within BP (e.g. SBP + PP) are excluded.
# Sharing types are labelled; VTE (Science) + DVT (Science) come from the same
# cohort, so sharing between only those two is flagged as non-independent.
# Direction per trait (exact instruments): sign(z_GWAS) × sign(control eQTL),
# control timepoint with the smaller LFSR (+ = higher expression ↔ higher risk).
#
# Input: SMR_eGene_directionality_table.txt (all traits)
################################################################################

suppressPackageStartupMessages(library(data.table))

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
SMR_ADJUST <- "BH"                                  # "BH" or "bonferroni"
BP  <- c("SBP", "DBP", "PP")
TC  <- c("VTE", "thrombosis", "DVT", "CAD")         # thrombosis = VTE (Science)
LABEL <- c(SBP = "SBP", DBP = "DBP", PP = "PP", VTE = "VTE(CG)", thrombosis = "VTE(Sci)",
           DVT = "DVT(Sci)", CAD = "CAD")
SAME_COHORT <- c("thrombosis", "DVT")               # Science VTE & DVT
L <- 0.05

dt <- fread(file.path(SMR_DIR, "SMR_eGene_directionality_table.txt"))
pre <- if (SMR_ADJUST == "BH") "smr_BH_" else "smr_bonf_"
traits <- intersect(c(BP, TC), sub(pre, "", grep(paste0("^", pre), names(dt), value = TRUE)))
dt[, ctx := egene_status %in% c("RxT eGene", "Response eGene")]
dt <- dt[is_DEG %in% TRUE | ctx]                     # DEGs and/or context eGenes

# Hit matrix and baseline direction per trait
dt[, ref_b := fifelse(lfsr_EtOH_T6 <= lfsr_EtOH_T24, beta_EtOH_T6, beta_EtOH_T24)]
dt[, ref_l := pmin(lfsr_EtOH_T6, lfsr_EtOH_T24)]
for (tr in traits) {
  dt[, paste0("hit_", tr) := get(paste0(pre, tr)) %in% TRUE]
  dt[, paste0("dir_", tr) := fifelse(get(paste0("hit_", tr)) & get(paste0("gwas_status_", tr)) == "exact" & ref_l < L,
                                     fifelse(get(paste0("gwas_z_", tr)) * sign(ref_b) > 0, "+", "-"), "")]
}
hit_cols <- paste0("hit_", traits)
dt[, n_BP := rowSums(.SD), .SDcols = intersect(paste0("hit_", BP), hit_cols)]
dt[, n_TC := rowSums(.SD), .SDcols = intersect(paste0("hit_", TC), hit_cols)]
dt[, traits_hit := apply(.SD, 1, function(r) paste(LABEL[traits[r]], collapse = "/")), .SDcols = hit_cols]

# Sharing types
dt[, tc_traits := apply(.SD, 1, function(r) paste(intersect(TC, traits)[r], collapse = ",")),
   .SDcols = intersect(paste0("hit_", TC), hit_cols)]
dt[, tc_independent := n_TC >= 2 & !(n_TC == 2 & tc_traits %in% c("thrombosis,DVT", "DVT,thrombosis"))]
dt[, share := fcase(n_BP >= 1 & n_TC >= 1, "Across groups (BP + thrombosis/CAD)",
                    n_TC >= 2 & tc_independent, "Within thrombosis/CAD (independent studies)",
                    n_TC >= 2,               "Within thrombosis/CAD (Science VTE + DVT only)",
                    default = NA_character_)]
sh <- dt[!is.na(share)]
sh[, gene_type := fcase(ctx & is_DEG %in% TRUE, "Context eGene + DEG", ctx, "Context eGene", default = "DEG")]

# Directions agree across the traits where they are interpretable?
dir_cols <- paste0("dir_", traits)
sh[, dir_pattern := apply(.SD, 1, function(r) paste0(LABEL[traits[r != ""]], r[r != ""], collapse = " ")),
   .SDcols = dir_cols]
sh[, dir_consistent := apply(.SD, 1, function(r) { r <- r[r != ""]; if (length(r) < 2) NA else length(unique(r)) == 1 }),
   .SDcols = dir_cols]

cat(sprintf("SMR hits (%s) that are DEGs and/or context eGenes — shared genes:\n", SMR_ADJUST))
print(dcast(sh[, .N, by = .(share, gene_type)], share ~ gene_type, value.var = "N", fill = 0))

out <- sh[order(share, -(n_BP + n_TC), symbol),
          .(share, symbol, gene_type, egene_status, temporal_class, traits_hit,
            n_BP, n_TC, dir_pattern, dir_consistent, variant_id)]
cat("\nShared genes:\n"); print(out, nrows = 200)
fwrite(out, file.path(SMR_DIR, paste0("shared_SMR_DEG_context_genes_", SMR_ADJUST, ".txt")), sep = "\t")
cat("\nSaved: shared_SMR_DEG_context_genes_", SMR_ADJUST, ".txt\n", sep = "")
