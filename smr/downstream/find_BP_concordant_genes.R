#!/usr/bin/env Rscript
################################################################################
# find_BP_concordant_genes.R
# Genes where MBP both (1) moves expression in the BP-raising direction and
# (2) shifts the risk allele's effect on expression in the BP-raising direction
# — i.e. "Group 1": harmful exposure, risk allele amplifies.
#
# For each SMR hit × trait × timepoint (exact instrument):
#   Δ_risk   = (β_MBP − β_Ctrl) × sign(z_GWAS)
#   DE_conc  = sign(log2FC)  == sign(z_ref)
#   RA_conc  = sign(Δ_risk)  == sign(z_ref)
#   both     = DE_conc & RA_conc
# Reference directions (z_ref), tried in order of independence:
#   Keaton GTEx artery TWAS → Keaton any GTEx tissue → our control eQTL
#   (control reference only counts if the control eQTL is significant; under it,
#    RA_conc ⇔ MBP strengthens the eQTL)
# Evidence tier:
#   A: Keaton reference, DEG at timepoint, both concordant
#   B: control reference, DEG, both concordant
#   C: as A/B but expression change not significant (direction only)
#
# Run after fig_SMR_directionality.R (needs `long`, `kb_art`, `kb_any`).
################################################################################

suppressPackageStartupMessages(library(data.table))

CONTEXT_ONLY <- TRUE     # FALSE: all SMR hits (non-context Δ is usually tiny)
MIN_DELTA    <- 0.1      # minimum |Δ| for the risk-allele shift to count
OUT <- file.path(FIG_DIR, "Response-SMR", "directionality")

d <- copy(long)[gwas_status == "exact" & !is.na(lfc) & !is.na(b_ctrl) & !is.na(b_mbp)]
if (CONTEXT_ONLY) d <- d[ctx == TRUE]
d[, trait_chr := as.character(trait)]
d[, delta_risk := (b_mbp - b_ctrl) * sign(gwas_z)]
d <- merge(d, kb_art[, .(gene_clean, trait_chr = trait, z_art = z_ref, art_tissue = ref_tissue)],
           by = c("gene_clean", "trait_chr"), all.x = TRUE)
d <- merge(d, kb_any[, .(gene_clean, trait_chr = trait, z_any = z_ref, any_tissue = ref_tissue)],
           by = c("gene_clean", "trait_chr"), all.x = TRUE)
d[, z_ctrl := fifelse(l_ctrl < L, gwas_z * sign(b_ctrl), NA_real_)]

# Pick the most independent available reference
d[, `:=`(z_ref = fcoalesce(z_art, z_any, z_ctrl),
         ref = fcase(!is.na(z_art), paste0("Keaton ", art_tissue),
                     !is.na(z_any), paste0("Keaton ", any_tissue),
                     !is.na(z_ctrl), "Control eQTL",
                     default = NA_character_))]
d <- d[!is.na(z_ref)]
d[, `:=`(DE_conc = sign(lfc) == sign(z_ref),
         RA_conc = sign(delta_risk) == sign(z_ref) & abs(delta_risk) >= MIN_DELTA)]
d[, both := DE_conc & RA_conc]
d[, tier := fcase(both & deg_tp & grepl("^Keaton", ref), "A",
                  both & deg_tp,                          "B",
                  both,                                   "C",
                  default = NA_character_)]

cat("Gene × trait × timepoint combinations evaluated, by reference:\n"); print(d[, .N, by = ref])
cat("\nBoth concordant with higher BP (Group 1), by tier:\n"); print(d[!is.na(tier), .N, by = tier][order(tier)])

hits <- d[!is.na(tier)][order(tier, symbol, trait, timepoint),
         .(tier, symbol, trait, timepoint, egene_status, ref, z_ref = round(z_ref, 1),
           log2FC = round(lfc, 3), DEG_at_tp = deg_tp,
           b_ctrl = round(b_ctrl, 2), b_mbp = round(b_mbp, 2), delta_risk = round(delta_risk, 2),
           ctrl_sig = l_ctrl < L, mbp_sig = l_mbp < L)]
print(hits)

# Gene-level summary (consistency across traits / timepoints)
gs <- d[, .(n_points = .N, n_both = sum(both),
            best_tier = if (any(!is.na(tier))) min(tier, na.rm = TRUE) else NA_character_,
            traits_both = paste(sort(unique(trait[both])), collapse = "/"),
            tps_both    = paste(unique(timepoint[both]), collapse = "/")),
        by = symbol][n_both > 0][order(best_tier, -n_both)]
cat("\nGene-level summary (genes with ≥1 Group 1 point):\n"); print(gs)

fwrite(d,    file.path(OUT, "BP_concordance_all_points.txt"), sep = "\t")
fwrite(hits, file.path(OUT, "BP_concordant_Group1_genes.txt"), sep = "\t")
