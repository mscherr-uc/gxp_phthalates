#!/usr/bin/env Rscript
################################################################################
# fig_SMR_hits_quickplots.R
# Quick plots for SMR hits (LFSR-selected instruments):
#   1. LFSR vs posterior mean of the selected variant (selected condition)
#   2. LD-block position of the selected SNP vs the previous fine-mapped
#      instrument (MBP 6h or 24h): same SNP / same LD block / different block,
#      plus the distance between them
#   3. GWAS p-value distribution at the selected SNPs (all tested genes and
#      SMR hits; context vs other eGenes)
#
# SMR hits: Wald p adjusted within trait (SMR_ADJUST) < 0.05.
# LD blocks: the AFR hg38 blocks used for TORUS (donor ancestry). Set
#   LD_BLOCK_FILE to a EUR file to use GWAS-ancestry blocks instead.
#
# Requires: source("00_config_and_load.R")
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

SMR_DIR       <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
LD_BLOCK_FILE <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/ld_blocks/AFR_ld_blocks_hg38.bed"
INTACT_BASE   <- PATHS$intact_base
SMR_ADJUST    <- "BH"          # or "bonferroni"
SIG           <- 0.05
TRAITS        <- c("SBP", "DBP", "PP")
COND_LAB      <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
CAT_LEVELS    <- c("RxT eGene", "Response eGene", "Other eGene")
COL_CAT       <- c("RxT eGene" = OI$vermil, "Response eGene" = OI$blue, "Other eGene" = "grey60")

OUT_DIR <- file.path(FIG_DIR, "Response-SMR", paste0("hits_quickplots_", SMR_ADJUST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
base_theme <- NATURE_THEME +
  theme(plot.title = element_text(size = FONT_SIZE_PT + 0.5, face = "bold"),
        plot.subtitle = element_text(size = FONT_SIZE_PT - 1, colour = "grey30"),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

# ── Gene × trait table (selected-condition row) ──────────────────────────────
RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")   # all traits (BP + thrombosis/CAD)
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
mr <- fread(RES_FILE)
g <- mr[condition == selected_condition & !is.na(p_wald)]
g <- unique(g, by = c("trait", "gene_id"))
g[, gene_clean := sub("\\..*", "", gene_id)]
g[, p_adj := p.adjust(p_wald, SMR_ADJUST), by = trait]
g[, smr := p_adj < SIG]
g[, sel_category := factor(sel_category, levels = CAT_LEVELS)]
g[, ctx := factor(fifelse(sel_category == "Other eGene", "Other", "Context"), levels = c("Context", "Other"))]
g[, trait := factor(trait, levels = TRAITS)]
hits <- g[smr == TRUE]
cat("SMR hits per trait × category:\n")
print(dcast(hits[, .N, by = .(trait, sel_category)], trait ~ sel_category, value.var = "N", fill = 0))

# ══════════════════════════════════════════════════════════════════════════════
# 1. LFSR vs PM of the selected variant (in its selected condition)
# ══════════════════════════════════════════════════════════════════════════════

floor_l <- min(hits$eqtl_lfsr[hits$eqtl_lfsr > 0], na.rm = TRUE) / 10
h1 <- copy(hits)[, nlog_lfsr := -log10(pmax(eqtl_lfsr, floor_l))]
setorder(h1, -sel_category)                     # grey "Other" drawn first
p1 <- ggplot(h1, aes(x = eqtl_beta, y = nlog_lfsr, fill = sel_category)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  geom_point(shape = 21, colour = "grey25", stroke = 0.2, size = 1.5, alpha = 0.85) +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = "eQTL effect (mashr PM, selected condition)",
       y = expression(-log[10]~"LFSR (selected condition)"),
       title = sprintf("Selected instruments of SMR hits (%s < 0.05)", SMR_ADJUST),
       subtitle = "LFSR = 0 plotted at one-tenth of the smallest non-zero value") +
  base_theme + theme(legend.position = "top")
save_fig(p1, "1_SMR_hits_lfsr_vs_pm", width = FIG_WIDTH, height = 3, dir = OUT_DIR)

# ── 1b. Response Δ (MBP − Ctrl) at 6h and 24h vs LFSR of the selected variant ─
#     y = LFSR in the selected condition (same as plot 1)
snp_tab <- fread(file.path(SMR_DIR, "SMR_lfsr_selected_SNPs.txt"),
                 select = c("gene_id", "delta_T6", "delta_T24"))
h1 <- merge(h1, snp_tab, by = "gene_id", all.x = TRUE)
h1d <- melt(h1, id.vars = c("trait", "gene_id", "sel_category", "nlog_lfsr"),
            measure.vars = c("delta_T6", "delta_T24"), variable.name = "tp", value.name = "delta")
h1d[, tp := factor(fifelse(tp == "delta_T6", "\u0394 6h", "\u0394 24h"), levels = c("\u0394 6h", "\u0394 24h"))]
setorder(h1d, -sel_category)

p1b <- ggplot(h1d, aes(x = delta, y = nlog_lfsr, fill = sel_category)) +
  annotate("rect", xmin = -0.3, xmax = 0.3, ymin = -Inf, ymax = Inf, fill = "grey94") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  geom_point(shape = 21, colour = "grey25", stroke = 0.2, size = 1.4, alpha = 0.85) +
  facet_grid(tp ~ trait) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = "Response \u0394 (MBP \u2212 Ctrl mashr PM)",
       y = expression(-log[10]~"LFSR (selected condition)"),
       title = sprintf("Response \u0394 of SMR-hit instruments (%s < 0.05)", SMR_ADJUST),
       subtitle = "Shaded: |\u0394| < 0.3 (below the response threshold)") +
  base_theme + theme(legend.position = "top")
save_fig(p1b, "1b_SMR_hits_delta_vs_lfsr", width = FIG_WIDTH, height = 4.6, dir = OUT_DIR)

# ── 1c. Δ6h vs Δ24h of the selected variant ──────────────────────────────────
lim_d <- max(abs(c(h1$delta_T6, h1$delta_T24)), na.rm = TRUE) * 1.05
p1c <- ggplot(h1, aes(x = delta_T6, y = delta_T24, fill = sel_category)) +
  annotate("rect", xmin = -0.3, xmax = 0.3, ymin = -0.3, ymax = 0.3, fill = "grey94") +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_point(shape = 21, colour = "grey25", stroke = 0.2, size = 1.4, alpha = 0.85) +
  facet_wrap(~ trait, nrow = 1) +
  coord_equal(xlim = c(-lim_d, lim_d), ylim = c(-lim_d, lim_d)) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = "\u0394 6h (MBP \u2212 Ctrl)", y = "\u0394 24h (MBP \u2212 Ctrl)",
       title = sprintf("6h vs 24h response \u0394 of SMR-hit instruments (%s < 0.05)", SMR_ADJUST),
       subtitle = "Shaded: |\u0394| < 0.3 at both timepoints; dashed: equal \u0394") +
  base_theme + theme(legend.position = "top")
save_fig(p1c, "1c_SMR_hits_delta6_vs_delta24", width = FIG_WIDTH, height = 3, dir = OUT_DIR)

# ── 1d–1f. Same plots for ALL tested eGenes; SMR hits outlined in black ──────
floor_a <- min(g$eqtl_lfsr[g$eqtl_lfsr > 0], na.rm = TRUE) / 10
ga <- merge(copy(g)[, nlog_lfsr := -log10(pmax(eqtl_lfsr, floor_a))],
            snp_tab, by = "gene_id", all.x = TRUE)
setorder(ga, -sel_category)                     # grey "Other" drawn first
hit_sub <- sprintf("All tested eGenes; black border = SMR hit (%s < 0.05)", SMR_ADJUST)

# Two layers with explicit data: non-hits first (smaller, lighter, thin white
# edge so overlapping points stay visible), then SMR hits with a black border
pt_layers <- function(d, xvar, yvar) list(
  geom_point(data = d[smr == FALSE], aes(x = .data[[xvar]], y = .data[[yvar]], fill = sel_category),
             shape = 21, colour = "white", stroke = 0.1, size = 1.1, alpha = 0.7),
  geom_point(data = d[smr == TRUE], aes(x = .data[[xvar]], y = .data[[yvar]], fill = sel_category),
             shape = 21, colour = "black", stroke = 0.5, size = 1.8)
)
cat(sprintf("\nAll-tested plots: %d non-hit and %d SMR-hit gene × trait points\n",
            ga[smr == FALSE, .N], ga[smr == TRUE, .N]))

# 1d. PM vs LFSR
p1d <- ggplot(ga) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  pt_layers(ga, "eqtl_beta", "nlog_lfsr") +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = "eQTL effect (mashr PM, selected condition)",
       y = expression(-log[10]~"LFSR (selected condition)"),
       title = "Selected instruments, all tested eGenes", subtitle = hit_sub) +
  base_theme + theme(legend.position = "top") +
  guides(fill = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
save_fig(p1d, "1d_all_tested_lfsr_vs_pm", width = FIG_WIDTH, height = 3, dir = OUT_DIR)

# 1e. Δ6h / Δ24h vs LFSR
gad <- melt(ga, id.vars = c("trait", "gene_id", "sel_category", "nlog_lfsr", "smr"),
            measure.vars = c("delta_T6", "delta_T24"), variable.name = "tp", value.name = "delta")
gad[, tp := factor(fifelse(tp == "delta_T6", "\u0394 6h", "\u0394 24h"), levels = c("\u0394 6h", "\u0394 24h"))]
setorder(gad, -sel_category)
p1e <- ggplot(gad) +
  annotate("rect", xmin = -0.3, xmax = 0.3, ymin = -Inf, ymax = Inf, fill = "grey94") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  pt_layers(gad, "delta", "nlog_lfsr") +
  facet_grid(tp ~ trait) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = "Response \u0394 (MBP \u2212 Ctrl mashr PM)",
       y = expression(-log[10]~"LFSR (selected condition)"),
       title = "Response \u0394 of selected instruments, all tested eGenes",
       subtitle = paste0(hit_sub, "; shaded: |\u0394| < 0.3")) +
  base_theme + theme(legend.position = "top") +
  guides(fill = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
save_fig(p1e, "1e_all_tested_delta_vs_lfsr", width = FIG_WIDTH, height = 4.6, dir = OUT_DIR)

# 1f. Δ6h vs Δ24h
lim_a <- max(abs(c(ga$delta_T6, ga$delta_T24)), na.rm = TRUE) * 1.05
p1f <- ggplot(ga) +
  annotate("rect", xmin = -0.3, xmax = 0.3, ymin = -0.3, ymax = 0.3, fill = "grey94") +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  pt_layers(ga, "delta_T6", "delta_T24") +
  facet_wrap(~ trait, nrow = 1) +
  coord_equal(xlim = c(-lim_a, lim_a), ylim = c(-lim_a, lim_a)) +
  scale_fill_manual(values = COL_CAT, name = NULL) +
  labs(x = "\u0394 6h (MBP \u2212 Ctrl)", y = "\u0394 24h (MBP \u2212 Ctrl)",
       title = "6h vs 24h response \u0394 of selected instruments, all tested eGenes",
       subtitle = paste0(hit_sub, "; shaded: |\u0394| < 0.3 at both")) +
  base_theme + theme(legend.position = "top") +
  guides(fill = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
save_fig(p1f, "1f_all_tested_delta6_vs_delta24", width = FIG_WIDTH, height = 3, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 2. LD-block comparison with the previous fine-mapped instrument (6h or 24h)
# ══════════════════════════════════════════════════════════════════════════════

ld <- fread(LD_BLOCK_FILE, header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
ld[, chr := sub("^chr", "", as.character(chr))]
ld[, block := paste0(chr, ":", start, "-", end)]
setkey(ld, chr, start, end)

assign_block <- function(ids) {
  d <- data.table(id = ids)
  d[, c("chr", "pos") := tstrsplit(id, ":", keep = 1:2)]
  d[, pos := as.integer(pos)][, `:=`(start = pos, end = pos)]
  o <- foverlaps(d[!is.na(pos)], ld, by.x = c("chr", "start", "end"), type = "within", mult = "first")
  setNames(o$block, o$id)
}

old <- rbindlist(lapply(TRAITS, function(tr) rbindlist(lapply(c(T6 = "MBP_T6", T24 = "MBP_T24"), function(cn) {
  f <- file.path(INTACT_BASE, paste0("SMR_", tr), "2_summary_twas", cn, paste0(tr, "_", cn, "_twas.txt"))
  if (!file.exists(f)) return(NULL)
  d <- fread(f, fill = TRUE)[!is.na(pval_gwas)]
  d[, gene_clean := sub("\\..*", "", phenotype_id)]
  setorder(d, gene_clean, pval_gwas)
  d[, .SD[1], by = gene_clean][, .(trait = tr, timepoint = sub("MBP_", "", cn), gene_clean, old_snp = SNP_ID)]
}))))

LD_LEVELS <- c("Same SNP", "Same LD block", "Different LD block", "No previous instrument")

# Closest relationship to the previous instrument across 6h / 24h, per gene × trait
build_rel <- function(dt) {
  cmp <- merge(dt[, .(trait = as.character(trait), gene_clean, symbol, sel_category, ctx, smr,
                      new_snp = variant_id)], old, by = c("trait", "gene_clean"), all.x = TRUE)
  blk <- assign_block(unique(c(cmp$new_snp, cmp$old_snp[!is.na(cmp$old_snp)])))
  cmp[, `:=`(new_block = blk[new_snp], old_block = blk[old_snp])]
  cmp[, c("nc", "np") := tstrsplit(new_snp, ":", keep = 1:2)]
  cmp[, c("oc", "op") := tstrsplit(old_snp, ":", keep = 1:2)]
  cmp[, dist := fifelse(!is.na(old_snp) & nc == oc, as.numeric(np) - as.numeric(op), NA_real_)]
  r <- cmp[, .(sel_category = sel_category[1], ctx = ctx[1], symbol = symbol[1],
               smr = smr[1], new_snp = new_snp[1],
               same_snp = any(new_snp == old_snp, na.rm = TRUE),
               same_blk = any(!is.na(new_block) & new_block == old_block, na.rm = TRUE),
               has_old  = any(!is.na(old_snp)),
               min_abs_dist = suppressWarnings(min(abs(dist), na.rm = TRUE)),
               signed_dist  = dist[which.min(abs(dist))][1]),
           by = .(trait, gene_clean)]
  r[!is.finite(min_abs_dist), min_abs_dist := NA_real_]
  r[, ld_rel := factor(fcase(!has_old, LD_LEVELS[4], same_snp, LD_LEVELS[1],
                             same_blk, LD_LEVELS[2], default = LD_LEVELS[3]), levels = LD_LEVELS)]
  r[, trait := factor(trait, levels = TRAITS)]
  r[]
}
rel <- build_rel(hits)
cat("\nSMR hits: selected SNP vs previous fine-mapped instrument (6h or 24h), LD blocks:\n")
print(dcast(rel[, .N, by = .(trait, ctx, ld_rel)], trait + ctx ~ ld_rel, value.var = "N", fill = 0))
fwrite(rel, file.path(OUT_DIR, "2_SMR_hits_vs_finemapped_LDblock.txt"), sep = "\t")

r2 <- rel[, .N, by = .(trait, ctx, ld_rel)]
r2[, pct := 100 * N / sum(N), by = .(trait, ctx)]
p2a <- ggplot(r2, aes(x = N, y = ctx, fill = ld_rel)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.65) +
  geom_text(aes(label = ifelse(pct >= 8, N, "")), position = position_stack(vjust = 0.5),
            size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY) +
  facet_wrap(~ trait, ncol = 1) +
  scale_fill_manual(values = setNames(c(OI$vermil, OI$orange, OI$skyblue, "grey85"), LD_LEVELS),
                    name = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "SMR hits", y = NULL,
       title = "Selected SNP vs previous fine-mapped instrument (MBP 6h or 24h)",
       subtitle = "LD blocks: AFR hg38 (TORUS blocks); closest relationship at either timepoint") +
  base_theme + theme(legend.position = "top") + guides(fill = guide_legend(nrow = 2))
save_fig(p2a, "2a_SMR_hits_LDblock_vs_finemapped", width = 5, height = 3.6, dir = OUT_DIR)

# Distance between selected and previous instrument (closest of 6h / 24h)
r3 <- rel[!is.na(min_abs_dist) & ld_rel != "Same SNP"]
p2b <- ggplot(r3, aes(x = signed_dist / 1e3, fill = ld_rel)) +
  geom_histogram(bins = 50, colour = "black", linewidth = 0.15) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_wrap(~ trait, nrow = 1) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(-1000, -100, -10, -1, 0, 1, 10, 100, 1000)) +
  scale_fill_manual(values = setNames(c(OI$orange, OI$skyblue), LD_LEVELS[2:3]), name = NULL) +
  labs(x = "Selected \u2212 previous instrument position (kb, pseudo-log)", y = "SMR hits",
       title = "Distance from the previous fine-mapped instrument (excluding same SNP)") +
  base_theme + theme(legend.position = "top", axis.text.x = element_text(angle = 35, hjust = 1))
save_fig(p2b, "2b_SMR_hits_distance_to_finemapped", width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

# ── 2c / 2d. Same comparison for ALL tested eGenes, SMR hits vs not ─────────
rel_all <- build_rel(g)
rel_all[, hit_lab := factor(fifelse(smr, "SMR hit", "Not SMR hit"), levels = c("SMR hit", "Not SMR hit"))]
rel_all[, row_lab := factor(paste(ctx, hit_lab, sep = " \u2014 "),
                            levels = rev(c("Context \u2014 SMR hit", "Context \u2014 Not SMR hit",
                                           "Other \u2014 SMR hit", "Other \u2014 Not SMR hit")))]
cat("\nAll tested eGenes: selected SNP vs previous fine-mapped instrument (LD blocks):\n")
print(dcast(rel_all[, .N, by = .(trait, ctx, hit_lab, ld_rel)],
            trait + ctx + hit_lab ~ ld_rel, value.var = "N", fill = 0))
fwrite(rel_all, file.path(OUT_DIR, "2_all_tested_vs_finemapped_LDblock.txt"), sep = "\t")

ra <- rel_all[, .N, by = .(trait, row_lab, ld_rel)]
ra[, pct := 100 * N / sum(N), by = .(trait, row_lab)]
ra_n <- ra[, .(n = sum(N)), by = .(trait, row_lab)]
p2c <- ggplot(ra, aes(x = pct, y = row_lab, fill = ld_rel)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = ifelse(pct >= 8, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5), size = (FONT_SIZE_PT - 1.5) / .pt,
            family = FONT_FAMILY) +
  geom_text(data = ra_n, aes(x = 100, y = row_lab, label = paste0("n = ", n)), inherit.aes = FALSE,
            hjust = -0.1, size = (FONT_SIZE_PT - 1.5) / .pt, family = FONT_FAMILY) +
  facet_wrap(~ trait, ncol = 1) +
  scale_fill_manual(values = setNames(c(OI$vermil, OI$orange, OI$skyblue, "grey85"), LD_LEVELS),
                    name = NULL, drop = FALSE) +
  scale_x_continuous(limits = c(0, 118), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = "% of eGenes", y = NULL,
       title = "Selected SNP vs previous fine-mapped instrument, all tested eGenes",
       subtitle = sprintf("SMR hits (%s < 0.05) vs other tested eGenes; AFR hg38 LD blocks; either timepoint",
                          SMR_ADJUST)) +
  coord_cartesian(clip = "off") +
  base_theme + theme(legend.position = "top") + guides(fill = guide_legend(nrow = 2))
save_fig(p2c, "2c_all_tested_LDblock_vs_finemapped", width = 5.4, height = 5.2, dir = OUT_DIR)

ra3 <- rel_all[!is.na(min_abs_dist) & ld_rel != "Same SNP"]
p2d <- ggplot(ra3, aes(x = signed_dist / 1e3, fill = ld_rel)) +
  geom_histogram(bins = 50, colour = "black", linewidth = 0.15) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  facet_grid(hit_lab ~ trait, scales = "free_y") +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(-1000, -100, -10, -1, 0, 1, 10, 100, 1000)) +
  scale_fill_manual(values = setNames(c(OI$orange, OI$skyblue), LD_LEVELS[2:3]), name = NULL) +
  labs(x = "Selected \u2212 previous instrument position (kb, pseudo-log)", y = "eGenes",
       title = "Distance from the previous fine-mapped instrument, all tested eGenes (excluding same SNP)") +
  base_theme + theme(legend.position = "top", axis.text.x = element_text(angle = 35, hjust = 1))
save_fig(p2d, "2d_all_tested_distance_to_finemapped", width = FIG_WIDTH, height = 3.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 3. GWAS p-value distribution at the selected SNPs
# ══════════════════════════════════════════════════════════════════════════════

g[, set := factor(fifelse(smr, "SMR hit", "Not SMR hit"), levels = c("SMR hit", "Not SMR hit"))]

p3a <- ggplot(g, aes(x = p_wald, fill = ctx)) +
  geom_histogram(breaks = seq(0, 1, 0.025), colour = "black", linewidth = 0.15) +
  facet_grid(ctx ~ trait, scales = "free_y") +
  scale_fill_manual(values = c(Context = OI$vermil, Other = "grey60"), guide = "none") +
  labs(x = "GWAS p-value at selected SNP", y = "eGenes",
       title = "GWAS p-values at the selected instruments (all tested eGenes)",
       subtitle = "Uniform = null; a spike near 0 = SMR signal") +
  base_theme
save_fig(p3a, "3a_GWAS_p_hist_all_tested", width = FIG_WIDTH, height = 3.2, dir = OUT_DIR)

p3b <- ggplot(hits, aes(x = sel_category, y = -log10(p_wald), fill = sel_category)) +
  geom_violin(scale = "width", linewidth = 0.3, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  geom_jitter(width = 0.08, height = 0, size = 0.4, alpha = 0.4) +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_CAT, guide = "none") +
  labs(x = NULL, y = expression(-log[10]~"GWAS p (selected SNP)"),
       title = sprintf("GWAS p-values of SMR hits (%s < 0.05)", SMR_ADJUST)) +
  base_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p3b, "3b_GWAS_p_SMR_hits", width = FIG_WIDTH, height = 3, dir = OUT_DIR)

# ── 3c. QQ plot of GWAS p at the selected instruments, all tested eGenes ─────
#     Expected p_i = i / (n + 1) within each trait × category;
#     λ = median χ² / 0.455 (genomic inflation).
qq <- g[!is.na(p_wald) & p_wald > 0, .(trait, sel_category, p = p_wald)]
setorder(qq, trait, sel_category, p)
qq[, `:=`(n = .N, i = seq_len(.N)), by = .(trait, sel_category)]
qq[, `:=`(exp = -log10(i / (n + 1)), obs = -log10(p))]
lam <- qq[, .(lambda = median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), n = .N),
          by = .(trait, sel_category)]
lam[, lab := sprintf("%s: \u03BB = %.2f (n = %d)", sub(" eGene", "", sel_category), lambda, n)]
cat("\nGenomic inflation (\u03BB) of GWAS p at selected instruments:\n"); print(lam)
lam_txt <- lam[order(sel_category), .(lab = paste(lab, collapse = "\n")), by = trait]

p3c <- ggplot(qq, aes(x = exp, y = obs, colour = sel_category)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey40") +
  geom_point(size = 0.6, alpha = 0.8) +
  geom_text(data = lam_txt, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.2, size = (FONT_SIZE_PT - 1.5) / .pt,
            family = FONT_FAMILY, lineheight = 0.95) +
  facet_wrap(~ trait, nrow = 1) +
  scale_colour_manual(values = COL_CAT, name = NULL) +
  labs(x = expression("Expected"~-log[10]~italic(p)),
       y = expression("Observed"~-log[10]~"GWAS"~italic(p)),
       title = "QQ plot: GWAS p-values at the selected instruments (all tested eGenes)") +
  base_theme + theme(legend.position = "top") +
  guides(colour = guide_legend(override.aes = list(size = 2)))
save_fig(p3c, "3c_GWAS_p_QQ_all_tested", width = FIG_WIDTH, height = 3.2, dir = OUT_DIR)

cat("\nOutputs in:", OUT_DIR, "\n")
