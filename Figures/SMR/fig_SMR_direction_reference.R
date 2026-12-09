#!/usr/bin/env Rscript
################################################################################
# fig_SMR_direction_reference.R
# TWAS direction from the instrument's MOST SIGNIFICANT condition vs from the
# baseline (vehicle control) eQTL, for blood pressure SMR hits.
#
# TWAS direction = sign(z_GWAS, ALT) × sign(β_eQTL, ALT) under each reference:
#   Most significant   β from the condition with the smallest LFSR (the SMR
#                      selection condition; same sign as the SMR Wald z)
#   Baseline (matched) β_Ctrl at the same timepoint as the comparison (requires
#                      control LFSR < 0.05) — the reference used previously
#   Baseline (best)    β_Ctrl at the control timepoint with the smaller LFSR
#                      (gene-level; requires LFSR < 0.05)
#
# Outputs (FIG_DIR/Response-SMR/direction_reference/):
#   1  Condition giving the most significant eQTL, context vs non-context
#   2  Direction under "most significant" vs baseline: same / flipped / no baseline
#   3  Concordance of MBP log2FC with TWAS direction (Fig. 4 analogue), both
#      references, on the common gene set; counts table + bar plot
#   4  Scatter: MBP log2FC vs TWAS z (most-significant reference)
#
# SMR hit: SMR_ADJUST < 0.05; exact instruments only; DEG: mashr LFSR < 0.05.
# Input: SMR_eGene_directionality_table.txt
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
OUT_DIR    <- file.path(FIG_DIR, "Response-SMR", "direction_reference")
SMR_ADJUST <- "bonferroni"           # "BH" or "bonferroni"
TRAITS     <- c("SBP", "DBP", "PP")
L          <- 0.05
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

CONDS    <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
COND_LAB <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
COL_COND_LAB <- setNames(unname(COL_COND[CONDS]), COND_LAB)
COL_DIR  <- c("Same as baseline" = "grey60", "Flipped vs baseline" = "#CC79A7", "No baseline eQTL" = "grey88")
COL_REF  <- c("Baseline (Ctrl, matched timepoint)" = "grey45", "Most significant condition" = "#CC79A7")
COL_TP   <- c("6h" = OI$blue, "24h" = OI$skyblue)

box_theme <- NATURE_THEME +
  theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt"))
bar_theme <- NATURE_THEME +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(colour = "black"),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.key.size = unit(FONT_SIZE_PT * 0.7, "pt"))

# ══════════════════════════════════════════════════════════════════════════════
# DATA: one row per SMR hit × trait (exact instruments)
# ══════════════════════════════════════════════════════════════════════════════

dt  <- fread(file.path(SMR_DIR, "SMR_eGene_directionality_table.txt"))
pre <- if (SMR_ADJUST == "BH") "smr_BH_" else "smr_bonf_"
dt[, ctx := fifelse(egene_status %in% c("RxT eGene", "Response eGene"), "Context", "Non-context")]

g <- rbindlist(lapply(TRAITS, function(tr) {
  d <- dt[get(paste0(pre, tr)) %in% TRUE & get(paste0("gwas_status_", tr)) == "exact"]
  d[, .(trait = tr, gene_clean, symbol, ctx, selected_condition, z = get(paste0("gwas_z_", tr)),
        beta_EtOH_T6, beta_MBP_T6, beta_EtOH_T24, beta_MBP_T24,
        lfsr_EtOH_T6, lfsr_MBP_T6, lfsr_EtOH_T24, lfsr_MBP_T24,
        log2FC_6h, log2FC_24h, lfsr_DE_6h, lfsr_DE_24h)]
}))
g[, beta_sel := fcase(selected_condition == "EtOH_T6", beta_EtOH_T6, selected_condition == "MBP_T6", beta_MBP_T6,
                      selected_condition == "EtOH_T24", beta_EtOH_T24, selected_condition == "MBP_T24", beta_MBP_T24)]
g[, dir_sel := sign(z) * sign(beta_sel)]
g[, dir_ctrl_T6  := fifelse(lfsr_EtOH_T6  < L, sign(z) * sign(beta_EtOH_T6),  NA_real_)]
g[, dir_ctrl_T24 := fifelse(lfsr_EtOH_T24 < L, sign(z) * sign(beta_EtOH_T24), NA_real_)]
g[, dir_ctrl_best := fifelse(pmin(lfsr_EtOH_T6, lfsr_EtOH_T24) < L,
                             sign(z) * sign(fifelse(lfsr_EtOH_T6 <= lfsr_EtOH_T24, beta_EtOH_T6, beta_EtOH_T24)), NA_real_)]
g[, `:=`(trait = factor(trait, levels = TRAITS), ctx = factor(ctx, levels = c("Context", "Non-context")))]
cat(sprintf("SMR hits (%s, exact instruments): %s\n", SMR_ADJUST,
            paste(g[, .N, by = trait][, sprintf("%s %d", trait, N)], collapse = " | ")))
fwrite(g, file.path(OUT_DIR, "SMR_direction_references_genes.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# 1. WHICH CONDITION GIVES THE MOST SIGNIFICANT eQTL?
# ══════════════════════════════════════════════════════════════════════════════

p1d <- g[, .N, by = .(trait, ctx, cond = factor(COND_LAB[selected_condition], levels = COND_LAB))]
p1d[, pct := 100 * N / sum(N), by = .(trait, ctx)]
cat("\n1. Most significant condition (% of SMR hits):\n")
print(dcast(p1d, trait + ctx ~ cond, value.var = "pct", fill = 0)[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)])
fwrite(p1d, file.path(OUT_DIR, "1_most_significant_condition.txt"), sep = "\t")
p1 <- ggplot(p1d, aes(pct, ctx, fill = cond)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(pct >= 8, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = (FONT_SIZE_PT - 1) / .pt,
            family = FONT_FAMILY, colour = "white", fontface = "bold") +
  facet_wrap(~ trait, ncol = 1) +
  scale_fill_manual(values = COL_COND_LAB, name = NULL) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "% of SMR hits", y = NULL, title = "Condition with the most significant eQTL") +
  bar_theme + theme(legend.position = "top", plot.title = element_text(size = FONT_SIZE_PT, face = "bold"))
save_fig(p1, paste0("1_most_significant_condition_", SMR_ADJUST), width = 3.6, height = 3.0, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 2. DOES THE DIRECTION CHANGE vs BASELINE?
# ══════════════════════════════════════════════════════════════════════════════

g[, change := factor(fcase(is.na(dir_ctrl_best), "No baseline eQTL",
                           dir_sel == dir_ctrl_best, "Same as baseline",
                           default = "Flipped vs baseline"), levels = names(COL_DIR))]
p2d <- g[, .N, by = .(trait, ctx, change)]
p2d[, pct := 100 * N / sum(N), by = .(trait, ctx)]
cat("\n2. TWAS direction (most significant) vs baseline (Ctrl, best timepoint):\n")
print(dcast(p2d, trait + ctx ~ change, value.var = "N", fill = 0))
fwrite(p2d, file.path(OUT_DIR, "2_direction_change_vs_baseline.txt"), sep = "\t")
flipped <- g[change == "Flipped vs baseline", .(trait, symbol, ctx, selected_condition, z, beta_sel,
                                                 beta_EtOH_T6, beta_EtOH_T24, lfsr_EtOH_T6, lfsr_EtOH_T24)]
fwrite(flipped, file.path(OUT_DIR, "2_flipped_genes.txt"), sep = "\t")
p2 <- ggplot(p2d, aes(pct, ctx, fill = change)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(pct >= 6, N, "")), position = position_stack(vjust = 0.5, reverse = TRUE),
            size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY) +
  facet_wrap(~ trait, ncol = 1) +
  scale_fill_manual(values = COL_DIR, name = NULL, drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "% of SMR hits", y = NULL, title = "TWAS direction: most significant condition vs baseline") +
  bar_theme + theme(legend.position = "top", plot.title = element_text(size = FONT_SIZE_PT, face = "bold"))
save_fig(p2, paste0("2_direction_change_vs_baseline_", SMR_ADJUST), width = 3.6, height = 3.0, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 3. CONCORDANCE WITH MBP EXPRESSION CHANGE (Fig. 4 analogue)
#    SMR DEGs at each timepoint; concordant = sign(log2FC) == TWAS direction.
#    "Common set": genes with a baseline direction at that timepoint, so both
#    references are evaluated on the same genes. "All": every SMR DEG for the
#    most-significant reference.
# ══════════════════════════════════════════════════════════════════════════════

lc <- rbindlist(lapply(c("6h", "24h"), function(tp) {
  T <- if (tp == "6h") "T6" else "T24"
  g[get(paste0("lfsr_DE_", tp)) < L,
    .(trait, gene_clean, symbol, ctx, timepoint = tp, lfc = get(paste0("log2FC_", tp)),
      z, dir_sel, dir_base = get(paste0("dir_ctrl_", T)))]
}))
lc[, timepoint := factor(timepoint, levels = c("6h", "24h"))]
conc_tab <- function(d, dircol) d[!is.na(get(dircol)), {
  k <- sum(sign(lfc) == get(dircol)); n <- .N
  .(n = n, concordant = k, discordant = n - k, pct_concordant = round(100 * k / n, 1),
    binom_p = signif(binom.test(k, n)$p.value, 3))
}, by = .(trait, timepoint)]
common <- lc[!is.na(dir_base)]
c3 <- rbind(conc_tab(common, "dir_base")[, `:=`(reference = names(COL_REF)[1], set = "Common set")],
            conc_tab(common, "dir_sel")[,  `:=`(reference = names(COL_REF)[2], set = "Common set")],
            conc_tab(lc,     "dir_sel")[,  `:=`(reference = names(COL_REF)[2], set = "All SMR DEGs")])
setorder(c3, set, timepoint, trait, reference)
cat("\n3. Concordance of MBP log2FC with TWAS direction:\n"); print(c3)
fwrite(c3, file.path(OUT_DIR, "3_concordance_by_reference.txt"), sep = "\t")
cat(sprintf("   SMR DEGs whose TWAS direction differs between references (common set): %d of %d\n",
            common[dir_sel != dir_base, .N], nrow(common)))

p3d <- c3[set == "Common set"]
p3d[, reference := factor(reference, levels = names(COL_REF))]
p3 <- ggplot(p3d, aes(trait, pct_concordant, fill = reference)) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%d/%d", concordant, n), y = pct_concordant + 2),
            position = position_dodge(width = 0.75), vjust = 0, size = (FONT_SIZE_PT - 1.5) / .pt,
            family = FONT_FAMILY) +
  facet_wrap(~ timepoint, nrow = 1) +
  scale_fill_manual(values = COL_REF, name = "TWAS direction from") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "% SMR DEGs concordant",
       caption = "Concordant: MBP shifts expression in the direction associated with higher BP. Common gene set.") +
  NATURE_THEME +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "top", legend.key.size = unit(FONT_SIZE_PT * 0.7, "pt"),
        plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
save_fig(p3, paste0("3_concordance_by_reference_", SMR_ADJUST), width = 3.8, height = 2.6, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 4. SCATTER: MBP log2FC vs TWAS z (most-significant reference)
# ══════════════════════════════════════════════════════════════════════════════

lc[, z_twas_sel := abs(z) * dir_sel]
lc[, flipped := !is.na(dir_base) & dir_sel != dir_base]
p4 <- ggplot(lc, aes(lfc, z_twas_sel)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_point(data = lc[flipped == FALSE], aes(fill = timepoint), shape = 21, colour = "grey25",
             stroke = 0.2, size = 1.6, alpha = 0.9) +
  geom_point(data = lc[flipped == TRUE], aes(fill = timepoint), shape = 21, colour = "#CC79A7",
             stroke = 0.9, size = 2.0) +
  facet_wrap(~ trait, nrow = 1) +
  scale_fill_manual(values = COL_TP, name = NULL) +
  labs(x = expression("MBP "*log[2]*"FC"), y = "TWAS z (most significant condition)",
       caption = "Pink outline: TWAS direction differs from the baseline (control) direction. Upper-right / lower-left: concordant.") +
  box_theme + theme(legend.position = "top",
                    plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40", hjust = 0))
save_fig(p4, paste0("4_lfc_vs_twas_mostSig_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

# ── 4b. Concordance table + enrichment test (Fisher 2×2: sign(log2FC) × sign(TWAS z))
#     OR > 1: MBP shifts expression in the BP-raising direction more often than
#     expected from the up/down and +/− proportions alone. Unadjusted p.
t4 <- lc[!is.na(dir_sel), {
  up <- lfc > 0; pos <- dir_sel > 0
  ft <- fisher.test(table(factor(up, levels = c(TRUE, FALSE)), factor(pos, levels = c(TRUE, FALSE))))
  k <- sum(sign(lfc) == dir_sel)
  .(n = .N, concordant = k, discordant = .N - k, pct_concordant = round(100 * k / .N, 1),
    OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2], fisher_p = ft$p.value)
}, by = .(trait, timepoint)][order(match(trait, TRAITS), timepoint)]
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
t4[, report := sprintf("OR = %.2f (95%% CI %.2f\u2013%.2f), p = %s", OR, CI_lo, CI_hi, fmt_p(fisher_p))]
cat("\n4. Concordance and enrichment (most-significant reference, all SMR DEGs):\n")
print(t4[, .(trait, timepoint, n, concordant, discordant, pct_concordant, report)])
fwrite(t4, file.path(OUT_DIR, "4_concordance_table_mostSig.txt"), sep = "\t")

tab <- copy(t4)[, `:=`(row = .I, Trait = as.character(trait), Time = as.character(timepoint),
                       ORtxt = sprintf("%.2f", OR), ptxt = fmt_p(fisher_p))]
cols <- data.table(col = c("Trait", "Time", "Concordant", "Discordant", "OR", "p"),
                   x = c(1, 1.9, 3.0, 4.2, 5.2, 6.1))
cells <- rbindlist(list(
  tab[, .(row, col = "Trait", lab = Trait)], tab[, .(row, col = "Time", lab = Time)],
  tab[, .(row, col = "Concordant", lab = as.character(concordant))],
  tab[, .(row, col = "Discordant", lab = as.character(discordant))],
  tab[, .(row, col = "OR", lab = ORtxt)], tab[, .(row, col = "p", lab = ptxt)]))
cells <- merge(cells, cols, by = "col")
nr <- nrow(tab)
p_tab <- ggplot() +
  annotate("rect", xmin = 0.45, xmax = 6.7, ymin = 0.5, ymax = 1.5, fill = "black") +
  annotate("rect", xmin = 0.45, xmax = 6.7,
           ymin = seq(1.5, by = 1, length.out = nr)[c(TRUE, FALSE)],
           ymax = seq(2.5, by = 1, length.out = nr)[c(TRUE, FALSE)], fill = "grey92") +
  geom_text(data = cols, aes(x = x, y = 1, label = col), colour = "white", fontface = "bold",
            size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
  geom_text(data = cells, aes(x = x, y = row + 1, label = lab), size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
  scale_y_reverse() +
  coord_cartesian(xlim = c(0.45, 6.7), expand = FALSE, clip = "off") +
  labs(caption = "Fisher's exact test, sign(log2FC) \u00D7 sign(TWAS z); OR > 1 = concordance enrichment") +
  theme_void() + theme(plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40", hjust = 0))
save_fig(p_tab, paste0("4b_concordance_table_mostSig_", SMR_ADJUST), width = 3.2, height = 0.35 + 0.2 * (nr + 1), dir = OUT_DIR)

p4c <- (p4 | p_tab) + plot_layout(widths = c(3, 1.4))
save_fig(p4c, paste0("4_lfc_vs_twas_mostSig_withTable_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 5. TIMEPOINT-MATCHED MOST-SIGNIFICANT REFERENCE
#    For the comparison at timepoint tp, the TWAS direction comes from the more
#    significant of Ctrl_tp and MBP_tp (smallest LFSR, must be < 0.05), so the
#    eQTL and the DEG come from the same timepoint. 6h and 24h plotted separately.
# ══════════════════════════════════════════════════════════════════════════════

for (TPC in c("T6", "T24")) {
  lc_ <- paste0("lfsr_EtOH_", TPC); lm_ <- paste0("lfsr_MBP_", TPC)
  bc_ <- paste0("beta_EtOH_", TPC); bm_ <- paste0("beta_MBP_", TPC)
  g[, paste0("cond_tp_", TPC) := fifelse(pmin(get(lc_), get(lm_)) >= L, NA_character_,
                                        fifelse(get(lc_) <= get(lm_), "Ctrl", "MBP"))]
  g[, paste0("dir_tp_", TPC)  := fifelse(is.na(get(paste0("cond_tp_", TPC))), NA_real_,
                                        sign(z) * sign(fifelse(get(lc_) <= get(lm_), get(bc_), get(bm_))))]
}
lc[, tpc := fifelse(timepoint == "6h", "T6", "T24")]
tpref <- rbindlist(lapply(c("T6", "T24"), function(TPC)
  g[, .(trait, gene_clean, tpc = TPC, cond_tp = get(paste0("cond_tp_", TPC)), dir_tp = get(paste0("dir_tp_", TPC)))]))
lc <- merge(lc, tpref, by = c("trait", "gene_clean", "tpc"), all.x = TRUE)
lc[, z_twas_tp := abs(z) * dir_tp]
lc[, flipped_tp := !is.na(dir_base) & !is.na(dir_tp) & dir_tp != dir_base]

cat("\n5. Timepoint-matched reference: condition used, and direction vs baseline at the same timepoint\n")
print(dcast(lc[, .N, by = .(trait, timepoint, cond_tp = fifelse(is.na(cond_tp), "No eQTL at timepoint", cond_tp))],
            trait + timepoint ~ cond_tp, value.var = "N", fill = 0))
cat(sprintf("   Direction differs from baseline (same timepoint): %d of %d SMR DEGs with both directions\n",
            lc[flipped_tp == TRUE, .N], lc[!is.na(dir_base) & !is.na(dir_tp), .N]))

t5 <- lc[!is.na(dir_tp), {
  ft <- fisher.test(table(factor(lfc > 0, levels = c(TRUE, FALSE)), factor(dir_tp > 0, levels = c(TRUE, FALSE))))
  k <- sum(sign(lfc) == dir_tp)
  .(n = .N, n_MBP_ref = sum(cond_tp == "MBP"), concordant = k, discordant = .N - k,
    pct_concordant = round(100 * k / .N, 1),
    OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2], fisher_p = ft$p.value)
}, by = .(trait, timepoint)][order(timepoint, match(trait, TRAITS))]
t5[, report := sprintf("OR = %.2f (95%% CI %.2f\u2013%.2f), p = %s", OR, CI_lo, CI_hi, fmt_p(fisher_p))]
cat("\n5. Concordance and enrichment (timepoint-matched most-significant reference):\n")
print(t5[, .(trait, timepoint, n, n_MBP_ref, concordant, discordant, pct_concordant, report)])
fwrite(t5, file.path(OUT_DIR, "5_concordance_table_tpMatched.txt"), sep = "\t")

make_table <- function(tt) {
  tab <- copy(tt)[, `:=`(row = .I, Trait = as.character(trait), ORtxt = sprintf("%.2f", OR), ptxt = fmt_p(fisher_p))]
  cols <- data.table(col = c("Trait", "Concordant", "Discordant", "OR", "p"), x = c(1, 2.2, 3.5, 4.6, 5.6))
  cells <- rbindlist(list(tab[, .(row, col = "Trait", lab = Trait)],
                          tab[, .(row, col = "Concordant", lab = as.character(concordant))],
                          tab[, .(row, col = "Discordant", lab = as.character(discordant))],
                          tab[, .(row, col = "OR", lab = ORtxt)], tab[, .(row, col = "p", lab = ptxt)]))
  cells <- merge(cells, cols, by = "col"); nr <- nrow(tab)
  ggplot() +
    annotate("rect", xmin = 0.4, xmax = 6.2, ymin = 0.5, ymax = 1.5, fill = "black") +
    annotate("rect", xmin = 0.4, xmax = 6.2, ymin = seq(1.5, by = 1, length.out = nr)[c(TRUE, FALSE)],
             ymax = seq(2.5, by = 1, length.out = nr)[c(TRUE, FALSE)], fill = "grey92") +
    geom_text(data = cols, aes(x = x, y = 1, label = col), colour = "white", fontface = "bold",
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    geom_text(data = cells, aes(x = x, y = row + 1, label = lab), size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    scale_y_reverse() + coord_cartesian(xlim = c(0.4, 6.2), expand = FALSE, clip = "off") +
    theme_void()
}

for (tp in c("6h", "24h")) {
  d  <- lc[timepoint == tp & !is.na(dir_tp)]
  tt <- t5[timepoint == tp]
  if (!nrow(d)) next
  ps <- ggplot(d, aes(lfc, z_twas_tp)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_point(data = d[flipped_tp == FALSE], fill = COL_TP[[tp]], shape = 21, colour = "grey25",
               stroke = 0.2, size = 1.6, alpha = 0.9) +
    geom_point(data = d[flipped_tp == TRUE], fill = COL_TP[[tp]], shape = 21, colour = "#CC79A7",
               stroke = 0.9, size = 2.0) +
    facet_wrap(~ trait, nrow = 1) +
    labs(x = bquote("MBP "*log[2]*"FC at "*.(tp)),
         y = sprintf("TWAS z (most significant eQTL at %s)", tp),
         title = sprintf("%s: eQTL and DEG from the same timepoint", tp),
         caption = paste("Pink outline: direction differs from the baseline (control) eQTL at this timepoint.",
                         "Table: Fisher's exact test, sign(log2FC) \u00D7 sign(TWAS z); OR > 1 = concordance enrichment.", sep = "\n")) +
    box_theme + theme(plot.title = element_text(size = FONT_SIZE_PT, face = "bold"),
                      plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40", hjust = 0))
  pt <- make_table(tt)
  save_fig(ps, sprintf("5_lfc_vs_twas_tpMatched_%s_%s", tp, SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)
  save_fig(pt, sprintf("5b_concordance_table_tpMatched_%s_%s", tp, SMR_ADJUST), width = 2.8, height = 0.9, dir = OUT_DIR)
  save_fig((ps | pt) + plot_layout(widths = c(3, 1.2)),
           sprintf("5_lfc_vs_twas_tpMatched_%s_withTable_%s", tp, SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)
}

cat("\nOutputs in:", OUT_DIR, "\n")
