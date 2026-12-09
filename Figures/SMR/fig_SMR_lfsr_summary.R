#!/usr/bin/env Rscript
################################################################################
# fig_SMR_lfsr_summary.R
# Summary of the LFSR-selected SMR instruments and results.
#
#   1. LFSR and GWAS |z| of the selected SNP: context vs other eGenes
#   2. Condition giving the minimum LFSR: context vs other eGenes
#   3. Overlap with the previous fine-mapped instruments (MBP 6h OR 24h):
#        same SNP / same or other credible set / within 10 kb at EITHER
#        timepoint; "different region" only if > 10 kb from both
#   4. SMR hits (Wald) at FDR 10%, 5%, 1% per trait × eGene category
#   5. DEG overlap with all SMR hits and with context SMR hits (FDR 5%)
#
# Context eGenes = RxT + Response eGenes (instrument-selection categories).
# SMR: one test per gene × trait; SMR hits called with SMR_ADJUST (BH FDR or
#   Bonferroni) across genes within trait, threshold 0.05.
# DEG (mashr): LFSR < 0.05 at 6h or 24h.
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

SMR_DIR     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
INTACT_BASE <- PATHS$intact_base
TRAITS      <- c("SBP", "DBP", "PP")
CONDS       <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
COND_LAB    <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
LFSR_SIG    <- 0.05
FDR_LEVELS  <- c(0.10, 0.05, 0.01)
SMR_ADJUST  <- "bonferroni"   # "BH" (FDR) or "bonferroni" — used ONLY to call SMR hits
ADJ_LAB     <- if (SMR_ADJUST == "BH") "FDR" else "Bonferroni p"
WINDOW_BP   <- 1e4

# Previous fine-mapping (DAP-G) results, used for the credible-set check in Q3.
# Column names for gene, SNP (chr:pos:ref:alt) and cluster are auto-detected.
FINEMAP_FILES <- c(
  T6  = "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/daps_output/open_chromatin/MBP_T6_daps_pips.txt.gz",
  T24 = "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/daps_output/open_chromatin/MBP_T24_daps_pips.txt.gz")

CAT_LEVELS <- c("RxT eGene", "Response eGene", "Other eGene")
COL_CAT    <- c("RxT eGene" = OI$vermil, "Response eGene" = OI$blue, "Other eGene" = "grey60")
COL_CTX    <- c("Context" = OI$vermil, "Other" = "grey60")

OUT_DIR <- file.path(FIG_DIR, "Response-SMR",
                     if (SMR_ADJUST == "BH") "summary" else paste0("summary_", SMR_ADJUST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Inputs ───────────────────────────────────────────────────────────────────
snps <- fread(file.path(SMR_DIR, "SMR_lfsr_selected_SNPs.txt"))
snps[, gene_clean := sub("\\..*", "", gene_id)]
snps[, sel_category := factor(sel_category, levels = CAT_LEVELS)]
snps[, ctx := factor(fifelse(sel_category == "Other eGene", "Other", "Context"),
                     levels = c("Context", "Other"))]

RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")   # all traits (BP + thrombosis/CAD)
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
mr <- fread(RES_FILE)
g  <- unique(mr[condition == selected_condition & !is.na(p_wald),
                .(trait, gene_id, variant_id, sel_category, gwas_status, gwas_z, p_wald)])
g[, gene_clean := sub("\\..*", "", gene_id)]
g[, FDR := p.adjust(p_wald, SMR_ADJUST), by = trait]   # adjusted p (BH or Bonferroni)
g[, sel_category := factor(sel_category, levels = CAT_LEVELS)]
g[, ctx := factor(fifelse(sel_category == "Other eGene", "Other", "Context"),
                  levels = c("Context", "Other"))]
g[, trait := factor(trait, levels = TRAITS)]

base_theme <- NATURE_THEME +
  theme(plot.title = element_text(size = FONT_SIZE_PT + 0.5, face = "bold"),
        plot.subtitle = element_text(size = FONT_SIZE_PT - 1, colour = "grey30"),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
wilcox_lab <- function(x, grp) {
  p <- suppressWarnings(wilcox.test(x[grp == "Context"], x[grp == "Other"])$p.value)
  sprintf("Context vs Other: Wilcoxon p = %s", formatC(p, format = "g", digits = 2))
}

# ══════════════════════════════════════════════════════════════════════════════
# Q1. LFSR and GWAS |z| of the selected SNP
# ══════════════════════════════════════════════════════════════════════════════

lfsr_floor <- min(snps$min_lfsr[snps$min_lfsr > 0]) / 10
snps[, nlog_lfsr := -log10(pmax(min_lfsr, lfsr_floor))]

q1_lfsr <- snps[, .(n = .N, median_lfsr = median(min_lfsr),
                    pct_lfsr_zero = round(100 * mean(min_lfsr == 0), 1),
                    q90_lfsr = quantile(min_lfsr, 0.9)), by = sel_category][order(sel_category)]
cat("\nQ1. Selected-SNP LFSR by category:\n"); print(q1_lfsr)

p1a <- ggplot(snps, aes(x = sel_category, y = nlog_lfsr, fill = sel_category)) +
  geom_violin(scale = "width", linewidth = 0.3, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  geom_hline(yintercept = -log10(LFSR_SIG), linetype = "dashed", linewidth = 0.3) +
  scale_fill_manual(values = COL_CAT, guide = "none") +
  labs(x = NULL, y = expression(-log[10]~"min LFSR (selected SNP)"),
       title = "LFSR of the selected instrument",
       subtitle = paste0(wilcox_lab(snps$nlog_lfsr, snps$ctx),
                         "\nLFSR = 0 plotted at one-tenth of the smallest non-zero value")) +
  base_theme
save_fig(p1a, "Q1a_selected_lfsr", width = 3.4, height = 3, dir = OUT_DIR)

# GWAS |z| at the selected SNP — two versions:
#   exact: SNP present in the GWAS (statistic belongs to the selected SNP)
#   all:   exact + imputed (imputed = nearest GWAS SNP within 10 kb)
Z_SETS <- list(
  exact = list(d = g[gwas_status == "exact"],
               title = "GWAS signal at the selected instrument (exact matches only)"),
  all   = list(d = g[gwas_status %in% c("exact", "imputed")],
               title = "GWAS signal at the selected instrument (exact + imputed)")
)

for (zs in names(Z_SETS)) {
  gz <- Z_SETS[[zs]]$d
  q1_z <- gz[, .(n = .N, n_imputed = sum(gwas_status == "imputed"),
                 median_abs_z = round(median(abs(gwas_z)), 2),
                 pct_abs_z_gt_1.96 = round(100 * mean(abs(gwas_z) > 1.96), 1)),
             by = .(trait, sel_category)][order(trait, sel_category)]
  cat(sprintf("\nQ1. GWAS |z| of selected SNPs (%s):\n", zs)); print(q1_z)
  fwrite(q1_z, file.path(OUT_DIR, paste0("Q1b_gwas_absz_", zs, ".txt")), sep = "\t")

  z_sub <- paste(sapply(TRAITS, function(tr) {
    d <- gz[trait == tr]
    sprintf("%s p = %s", tr, formatC(suppressWarnings(
      wilcox.test(abs(d$gwas_z[d$ctx == "Context"]), abs(d$gwas_z[d$ctx == "Other"]))$p.value),
      format = "g", digits = 2))
  }), collapse = "; ")

  p1b <- ggplot(gz, aes(x = sel_category, y = abs(gwas_z), fill = sel_category)) +
    geom_violin(scale = "width", linewidth = 0.3, alpha = 0.6) +
    geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3, fill = "white") +
    geom_hline(yintercept = 1.96, linetype = "dashed", linewidth = 0.3) +
    facet_wrap(~ trait, nrow = 1) +
    scale_y_continuous(trans = "sqrt") +
    scale_fill_manual(values = COL_CAT, guide = "none") +
    labs(x = NULL, y = "GWAS |z| at selected SNP (sqrt scale)",
         title = Z_SETS[[zs]]$title,
         subtitle = paste("Context vs Other, Wilcoxon:", z_sub)) +
    base_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p1b, paste0("Q1b_selected_gwas_absz_", zs), width = FIG_WIDTH, height = 3, dir = OUT_DIR)
}

# ══════════════════════════════════════════════════════════════════════════════
# Q2. Condition giving the minimum LFSR
# ══════════════════════════════════════════════════════════════════════════════

q2 <- snps[, .N, by = .(sel_category, selected_condition)]
q2[, pct := 100 * N / sum(N), by = sel_category]
q2[, cond := factor(COND_LAB[selected_condition], levels = COND_LAB)]
chi <- suppressWarnings(chisq.test(table(snps$ctx, snps$selected_condition)))
cat(sprintf("\nQ2. Selected condition, Context vs Other: chi-square p = %.3g\n", chi$p.value))
print(dcast(q2, sel_category ~ selected_condition, value.var = "N", fill = 0))
cat(sprintf("Genes with ties at the minimum LFSR (>1 condition): %.1f%%\n",
            100 * snps[, mean(n_conditions_at_min > 1)]))

p2 <- ggplot(q2, aes(x = pct, y = factor(sel_category, levels = rev(CAT_LEVELS)), fill = cond)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
  geom_text(aes(label = ifelse(pct >= 6, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = (FONT_SIZE_PT - 1) / .pt,
            family = FONT_FAMILY) +
  scale_fill_manual(values = setNames(unname(COL_COND[CONDS]), COND_LAB), name = NULL) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "% of eGenes", y = NULL, title = "Condition with the smallest LFSR",
       subtitle = sprintf("Context vs Other: chi-square p = %s; ties broken by largest |PM/SD|",
                          formatC(chi$p.value, format = "g", digits = 2))) +
  base_theme + theme(legend.position = "top")
save_fig(p2, "Q2_selected_condition", width = 4.6, height = 2.4, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# Q3. Overlap with previous fine-mapped instruments — either timepoint
#     Original instrument per gene × trait × timepoint (MBP 6h, MBP 24h): the SNP
#     used in the previous TWAS (best cluster = lowest GWAS p, top-PIP SNP).
#     Each gene × trait gets the closest match across BOTH timepoints:
#       Same SNP            new SNP == original at 6h or 24h
#       Same credible set   in the original instrument's DAP-G cluster (6h or 24h)
#       Other credible set  in any DAP-G cluster for the gene (6h or 24h)
#       Within 10 kb        ≤ 10 kb from the original at 6h or 24h
#       Different region    > 10 kb from the original at both timepoints
# ══════════════════════════════════════════════════════════════════════════════

TP_COND <- c(T6 = "MBP_T6", T24 = "MBP_T24")

old <- rbindlist(lapply(TRAITS, function(tr) rbindlist(lapply(names(TP_COND), function(tp) {
  cn <- TP_COND[[tp]]
  f <- file.path(INTACT_BASE, paste0("SMR_", tr), "2_summary_twas", cn, paste0(tr, "_", cn, "_twas.txt"))
  if (!file.exists(f)) { cat("  Missing:", f, "\n"); return(NULL) }
  d <- fread(f, fill = TRUE)[!is.na(pval_gwas)]
  d[, gene_clean := sub("\\..*", "", phenotype_id)]
  setorder(d, gene_clean, pval_gwas)
  d[, .SD[1], by = gene_clean][, .(trait = tr, timepoint = tp, gene_clean,
                                   old_snp = SNP_ID, old_cluster = as.integer(SC_ID))]
}))))

# DAP-G credible sets (clusters) at each timepoint
read_cs <- function(f, tp) {
  if (is.na(f) || !file.exists(f)) { cat("  Fine-mapping file not found:", f, "\n"); return(NULL) }
  hdr <- names(fread(f, nrows = 0))
  pick <- function(c) intersect(c, hdr)[1]
  gcol <- pick(c("gene", "phenotype_id", "gene_id", "Gene"))
  scol <- pick(c("SNP_ID", "id_b38", "variant_id", "snp", "SNP"))
  ccol <- pick(c("SC_ID", "cluster", "cluster_id", "signal_cluster"))
  cat(sprintf("  %s fine-mapping columns: %s | using gene=%s, snp=%s, cluster=%s\n",
              tp, paste(hdr, collapse = ", "), gcol, scol, ccol))
  if (any(is.na(c(gcol, scol, ccol)))) { cat("  Could not identify columns — skipping\n"); return(NULL) }
  d <- fread(f, select = c(gcol, scol, ccol))
  setnames(d, c("gene", "snp", "cluster"))
  d[, cluster := suppressWarnings(as.integer(cluster))]
  unique(d[!is.na(cluster) & cluster > 0,
           .(timepoint = tp, gene_clean = sub("\\..*", "", gene), cs_snp = snp, cs_cluster = cluster)])
}
cs <- rbindlist(lapply(names(FINEMAP_FILES), function(tp) read_cs(FINEMAP_FILES[[tp]], tp)))
has_cs <- nrow(cs) > 0

# Per gene × trait × timepoint comparison
q3 <- merge(snps[, .(gene_clean, sel_category, ctx, new_snp = variant_id)], old, by = "gene_clean")
q3[, c("n_chr", "n_pos") := tstrsplit(new_snp, ":", keep = 1:2)]
q3[, c("o_chr", "o_pos") := tstrsplit(old_snp, ":", keep = 1:2)]
q3[, dist := fifelse(n_chr == o_chr, abs(as.numeric(n_pos) - as.numeric(o_pos)), Inf)]
q3[, same_snp := new_snp == old_snp]
q3[, within_10kb := dist <= WINDOW_BP]
if (has_cs) {
  q3[, in_same_cs := paste(timepoint, gene_clean, new_snp, old_cluster) %in%
                       cs[, paste(timepoint, gene_clean, cs_snp, cs_cluster)]]
  q3[, in_any_cs  := paste(timepoint, gene_clean, new_snp) %in%
                       cs[, paste(timepoint, gene_clean, cs_snp)]]
} else q3[, `:=`(in_same_cs = FALSE, in_any_cs = FALSE)]

# Collapse to gene × trait: closest match at EITHER timepoint
q3g <- q3[, .(sel_category = sel_category[1], ctx = ctx[1], new_snp = new_snp[1],
              n_timepoints = .N,
              same_snp = any(same_snp), in_same_cs = any(in_same_cs),
              in_any_cs = any(in_any_cs), within_10kb = any(within_10kb),
              min_dist = min(dist),
              match_tp = paste(timepoint[same_snp | in_any_cs | within_10kb], collapse = "+")),
          by = .(trait, gene_clean)]
OV_LEVELS <- c("Same SNP", "Same credible set", "Other credible set", "Within 10 kb",
               "Different region (> 10 kb at both)")
q3g[, overlap := factor(fcase(same_snp,    OV_LEVELS[1],
                              in_same_cs,  OV_LEVELS[2],
                              in_any_cs,   OV_LEVELS[3],
                              within_10kb, OV_LEVELS[4],
                              default =    OV_LEVELS[5]), levels = OV_LEVELS)]

# Cumulative summary (each count includes the stricter categories)
q3_sum <- q3g[, .(n_genes = .N,
                  same_snp      = sum(same_snp),
                  same_snp_or_cs = sum(same_snp | in_any_cs),
                  within_10kb   = sum(same_snp | in_any_cs | within_10kb),
                  different_region = sum(overlap == OV_LEVELS[5])),
              by = .(trait, ctx)][order(trait, ctx)]
q3_sum[, `:=`(pct_same = round(100 * same_snp / n_genes, 1),
              pct_same_or_cs = round(100 * same_snp_or_cs / n_genes, 1),
              pct_within_10kb = round(100 * within_10kb / n_genes, 1),
              pct_different = round(100 * different_region / n_genes, 1))]
cat("\nQ3. Overlap with previous fine-mapped instruments (MBP 6h or 24h; cumulative):\n")
print(q3_sum)
cat("\nQ3. Closest-match category counts:\n")
print(dcast(q3g[, .N, by = .(trait, ctx, overlap)], trait + ctx ~ overlap, value.var = "N", fill = 0))
fwrite(q3,     file.path(OUT_DIR, "Q3_overlap_by_timepoint.txt"), sep = "\t")
fwrite(q3g,    file.path(OUT_DIR, "Q3_overlap_either_timepoint.txt"), sep = "\t")
fwrite(q3_sum, file.path(OUT_DIR, "Q3_overlap_summary.txt"), sep = "\t")

q3p <- q3g[, .N, by = .(trait, ctx, overlap)]
q3p[, pct := 100 * N / sum(N), by = .(trait, ctx)]
p3 <- ggplot(q3p, aes(x = pct, y = ctx, fill = overlap)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
  geom_text(aes(label = ifelse(pct >= 6, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = (FONT_SIZE_PT - 1) / .pt,
            family = FONT_FAMILY) +
  facet_wrap(~ factor(trait, levels = TRAITS), ncol = 1) +
  scale_fill_manual(values = setNames(c(OI$vermil, OI$orange, "#F0E442", OI$skyblue, "grey80"),
                                      OV_LEVELS), name = NULL, drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "% of eGenes", y = NULL,
       title = "LFSR-selected vs previous fine-mapped instrument (MBP 6h or 24h)",
       subtitle = "Closest match at either timepoint; different region = > 10 kb from both") +
  base_theme + theme(legend.position = "top") +
  guides(fill = guide_legend(nrow = 2))
save_fig(p3, "Q3_overlap_finemapped_either_tp", width = 5.2, height = 3.8, dir = OUT_DIR)

# Same plot, number of genes instead of percent
q3_tot <- q3p[, .(N = sum(N)), by = .(trait, ctx)]
p3n <- ggplot(q3p, aes(x = N, y = ctx, fill = overlap)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
  geom_text(aes(label = ifelse(pct >= 6, N, "")),
            position = position_stack(vjust = 0.5), size = (FONT_SIZE_PT - 1) / .pt,
            family = FONT_FAMILY) +
  geom_text(data = q3_tot, aes(x = N, y = ctx, label = N), inherit.aes = FALSE,
            hjust = -0.15, size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY) +
  facet_wrap(~ factor(trait, levels = TRAITS), ncol = 1) +
  scale_fill_manual(values = setNames(c(OI$vermil, OI$orange, "#F0E442", OI$skyblue, "grey80"),
                                      OV_LEVELS), name = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Number of eGenes", y = NULL,
       title = "LFSR-selected vs previous fine-mapped instrument (MBP 6h or 24h)",
       subtitle = "Closest match at either timepoint; different region = > 10 kb from both") +
  base_theme + theme(legend.position = "top") +
  guides(fill = guide_legend(nrow = 2))
save_fig(p3n, "Q3_overlap_finemapped_either_tp_counts", width = 5.2, height = 3.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# Q4. SMR hits at FDR 10 / 5 / 1 %
# ══════════════════════════════════════════════════════════════════════════════

q4 <- rbindlist(lapply(FDR_LEVELS, function(fdr)
  g[FDR < fdr, .N, by = .(trait, sel_category)][, fdr := fdr]))
q4 <- merge(CJ(trait = factor(TRAITS, levels = TRAITS), sel_category = factor(CAT_LEVELS, levels = CAT_LEVELS),
               fdr = FDR_LEVELS), q4, by = c("trait", "sel_category", "fdr"), all.x = TRUE)
q4[is.na(N), N := 0L]
q4[, fdr_lab := factor(sprintf("%s < %g", ADJ_LAB, fdr), levels = sprintf("%s < %g", ADJ_LAB, FDR_LEVELS))]
cat("\nQ4. SMR hits (Wald):\n")
print(dcast(q4, trait + sel_category ~ fdr_lab, value.var = "N"))
fwrite(q4, file.path(OUT_DIR, "Q4_SMR_hits_by_FDR.txt"), sep = "\t")

p4 <- ggplot(q4, aes(x = fdr_lab, y = N, fill = sel_category)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = N), position = position_dodge(width = 0.8), vjust = -0.3,
            size = (FONT_SIZE_PT - 1.5) / .pt, family = FONT_FAMILY) +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "SMR hits (Wald)", title = sprintf("SMR hits by %s threshold and eGene category", ADJ_LAB)) +
  base_theme + theme(legend.position = "top")
save_fig(p4, "Q4_SMR_hits_by_FDR", width = FIG_WIDTH, height = 3, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# Q5. DEG overlap with SMR hits (FDR 5%)
# ══════════════════════════════════════════════════════════════════════════════

if (exists("merged")) {
  deg_genes <- merged[(lfsr_T6 < LFSR_SIG) | (lfsr_T24 < LFSR_SIG), unique(gene_clean)]
  g[, is_DEG := gene_clean %in% deg_genes]
  hits <- g[FDR < 0.05]
  sets <- list("All SMR hits" = hits, "Context SMR hits" = hits[ctx == "Context"],
               "RxT SMR hits" = hits[sel_category == "RxT eGene"],
               "Response SMR hits" = hits[sel_category == "Response eGene"])
  q5 <- rbindlist(lapply(names(sets), function(s) {
    d <- sets[[s]]
    rbind(d[, .(set = s, n_hits = .N, n_DEG = sum(is_DEG)), by = trait],
          data.table(trait = "Any trait (unique genes)", set = s,
                     n_hits = uniqueN(d$gene_clean),
                     n_DEG = uniqueN(d[is_DEG == TRUE, gene_clean])))
  }))
  q5[, pct_DEG := round(100 * n_DEG / n_hits, 1)]
  cat(sprintf("\nQ5. DEG overlap with SMR hits (Wald %s < 0.05):\n", ADJ_LAB)); print(q5)
  fwrite(q5, file.path(OUT_DIR, "Q5_DEG_overlap_SMR_hits.txt"), sep = "\t")

  q5p <- melt(q5, id.vars = c("trait", "set"), measure.vars = c("n_DEG"), value.name = "DEG")
  q5p <- merge(q5p, q5[, .(trait, set, n_hits)], by = c("trait", "set"))
  q5p <- rbind(q5p[, .(trait, set, status = "DEG", N = DEG)],
               q5p[, .(trait, set, status = "Not DEG", N = n_hits - DEG)])
  q5p[, trait := factor(trait, levels = c(TRAITS, "Any trait (unique genes)"))]
  q5p[, set := factor(set, levels = rev(names(sets)))]
  q5p[, status := factor(status, levels = c("Not DEG", "DEG"))]

  p5 <- ggplot(q5p, aes(x = N, y = set, fill = status)) +
    geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
    geom_text(data = q5[, .(trait = factor(trait, levels = levels(q5p$trait)),
                            set = factor(set, levels = levels(q5p$set)),
                            N = n_hits, lab = sprintf("%d / %d", n_DEG, n_hits))],
              aes(x = N, y = set, label = lab), inherit.aes = FALSE, hjust = -0.1,
              size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY) +
    facet_wrap(~ trait, nrow = 1, scales = "free_x") +
    scale_fill_manual(values = c("DEG" = OI$green, "Not DEG" = "grey85"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
    labs(x = sprintf("SMR hits (Wald %s < 0.05)", ADJ_LAB), y = NULL,
         title = "DEG overlap with SMR hits", subtitle = "Labels: DEGs / SMR hits") +
    base_theme + theme(legend.position = "top")
  save_fig(p5, "Q5_DEG_overlap_SMR_hits", width = FIG_WIDTH, height = 2.6, dir = OUT_DIR)

  # ── Final summary bar: SMR hits per trait, colour = category, stripes = DEG ──
  suppressPackageStartupMessages(library(ggpattern))
  fb <- hits[, .N, by = .(trait, sel_category, deg = fifelse(is_DEG, "DEG", "Not DEG"))]
  fb <- merge(CJ(trait = factor(TRAITS, levels = TRAITS),
                 sel_category = factor(CAT_LEVELS, levels = CAT_LEVELS),
                 deg = c("DEG", "Not DEG")),
              fb, by = c("trait", "sel_category", "deg"), all.x = TRUE)
  fb[is.na(N), N := 0L]
  fb[, segment := factor(paste(sel_category, deg, sep = " \u2014 "),
                         levels = as.vector(t(outer(CAT_LEVELS, c("DEG", "Not DEG"),
                                                    paste, sep = " \u2014 "))))]
  fb[, trait := factor(trait, levels = rev(TRAITS))]
  seg_fill <- setNames(rep(COL_CAT, each = 2), levels(fb$segment))
  seg_pat  <- setNames(rep(c("stripe", "none"), times = 3), levels(fb$segment))
  fb_tot   <- fb[, .(N = sum(N)), by = trait]
  x_max    <- max(fb_tot$N)

  p_final <- ggplot(fb, aes(x = N, y = trait, fill = segment, pattern = segment)) +
    geom_col_pattern(position = position_stack(reverse = TRUE), width = 0.65,
                     colour = "black", linewidth = 0.3,
                     pattern_fill = "white", pattern_colour = NA,
                     pattern_density = 0.35, pattern_spacing = 0.02, pattern_angle = 45) +
    geom_text(aes(x = N, y = trait, group = segment,
                  label = ifelse(N >= 0.04 * x_max, as.character(N), "")),
              position = position_stack(vjust = 0.5, reverse = TRUE), inherit.aes = FALSE,
              size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY) +
    geom_text(data = fb_tot, aes(x = N, y = trait, label = N), inherit.aes = FALSE,
              hjust = -0.2, size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, fontface = "bold") +
    scale_fill_manual(values = seg_fill, name = NULL) +
    scale_pattern_manual(values = seg_pat, name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = sprintf("SMR hits (Wald %s < 0.05)", ADJ_LAB), y = NULL,
         caption = "Striped = DEG (mashr LFSR < 0.05 at 6h or 24h)") +
    guides(fill = guide_legend(ncol = 2, byrow = TRUE),
           pattern = guide_legend(ncol = 2, byrow = TRUE)) +
    base_theme +
    theme(legend.position = "bottom",
          legend.key.size = unit(FONT_SIZE_PT * 0.7, "pt"),
          axis.text.y = element_text(face = "bold", colour = "black"),
          plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
  save_fig(p_final, "SMR_hits_by_trait_category_DEG", width = 4.6, height = 2.6, dir = OUT_DIR)

  # Table behind the plot: one row per trait × category, DEG / not DEG columns
  fb_tab <- dcast(fb[, .(trait = factor(trait, levels = TRAITS), sel_category, deg, N)],
                  trait + sel_category ~ deg, value.var = "N", fill = 0)
  setnames(fb_tab, c("DEG", "Not DEG"), c("n_DEG", "n_not_DEG"))
  fb_tab[, n_hits  := n_DEG + n_not_DEG]
  fb_tab[, pct_DEG := round(100 * n_DEG / pmax(n_hits, 1), 1)]
  # Context (RxT + Response) and all-hits rows per trait
  ctx_rows <- fb_tab[sel_category %in% c("RxT eGene", "Response eGene"),
                     .(sel_category = "Context (RxT + Response)", n_DEG = sum(n_DEG),
                       n_not_DEG = sum(n_not_DEG), n_hits = sum(n_hits)), by = trait]
  all_rows <- fb_tab[, .(sel_category = "All SMR hits", n_DEG = sum(n_DEG),
                         n_not_DEG = sum(n_not_DEG), n_hits = sum(n_hits)), by = trait]
  fb_tab <- rbind(fb_tab[, .(trait, sel_category = as.character(sel_category),
                             n_DEG, n_not_DEG, n_hits)],
                  ctx_rows, all_rows)
  fb_tab[, pct_DEG := round(100 * n_DEG / pmax(n_hits, 1), 1)]
  fb_tab[, sel_category := factor(sel_category, levels = c(CAT_LEVELS,
                                  "Context (RxT + Response)", "All SMR hits"))]
  setorder(fb_tab, trait, sel_category)
  cat(sprintf("\nSMR hits (Wald %s < 0.05) by trait × category × DEG:\n", ADJ_LAB)); print(fb_tab)
  fwrite(fb_tab, file.path(OUT_DIR, "SMR_hits_by_trait_category_DEG.txt"), sep = "\t")
} else cat("\nQ5 skipped: `merged` not found (source fig_temporal_DEGs.R)\n")

cat("\nOutputs in:", OUT_DIR, "\n")
