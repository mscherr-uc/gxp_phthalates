#!/usr/bin/env Rscript
################################################################################
# fig_INTACT_concordance_clean.R
# INTACT-prioritized genes: corrected TWAS z vs mashr log2FC, per timepoint.
#
# ── POST-HOC SIGN CORRECTION ─────────────────────────────────────────────────
# check_allele_harmonization.R showed that zscore_gwas in the TWAS files is
# oriented to the REF allele (1b_reformat_ebi_gwas.R negated the ALT-oriented
# GWAS z), while mashr / tensorQTL effects (pm_tx) are per ALT allele.
# Corrected single-instrument TWAS z:
#     z_TWAS = (−zscore_gwas) × sign(pm_tx)      [−zscore_gwas = GWAS z per ALT]
# Instruments that were nearest-SNP imputed in 2_impute.R have no reliable
# sign and are excluded (EXCLUDE_IMPUTED). INTACT prioritization itself is
# sign-agnostic and unaffected.
#
# Concordant: sign(log2FC) == sign(z_TWAS) — MBP moves expression in the
# direction predicted to raise BP (quadrants I and III).
#
# Gene sets (per timepoint TP, INTACT FDR < 0.05 at TP):
#   same  — DEG at TP                (LFSR < 0.05 at TP)
#   union — DEG at 6h, 24h, or both
# For each set × TP:
#   scatter coloured by DEG timing, scatter coloured by temporal class,
#   quadrant counts (on plot + table), concordance bar plot
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

INTACT_BASE    <- PATHS$intact_base
GWAS_DIR       <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas"
TRAITS         <- c(SBP = "Systolic BP", DBP = "Diastolic BP", PP = "Pulse pressure")
TIMEPOINTS     <- c(T6 = "MBP_T6", T24 = "MBP_T24")
TP_LABEL       <- c(T6 = "6h", T24 = "24h")

INTACT_FDR_SIG  <- 0.05
LFSR_SIG        <- 0.05
SIGN_FIX        <- -1      # REF-oriented zscore_gwas → ALT-oriented
EXCLUDE_IMPUTED <- TRUE    # drop genes whose TWAS instrument was imputed

SET_LABEL <- c(same  = "DEGs at the same timepoint",
               union = "DEGs at any timepoint")

TEXT_PT <- FONT_SIZE_PT
N_LABEL <- 6

COL_DEG_WHEN <- c("6h only" = OI$blue, "24h only" = OI$skyblue,
                  "6h & 24h" = OI$orange)
if (exists("COL_TEMPORAL") &&
    all(c("Sustained", "Transient", "Delayed", "Reversed") %in% names(COL_TEMPORAL))) {
  COL_TEMPORAL_PLOT <- c(Sustained = COL_TEMPORAL[["Sustained"]],
                         Transient = COL_TEMPORAL[["Transient"]],
                         Delayed   = COL_TEMPORAL[["Delayed"]],
                         Opposite  = COL_TEMPORAL[["Reversed"]])
} else {
  COL_TEMPORAL_PLOT <- c(Sustained = "#F0E442", Transient = "#D55E00",
                         Delayed   = "#0072B2", Opposite  = "#CC79A7")
}
COL_TEMPORAL_PLOT <- c(COL_TEMPORAL_PLOT, Unclassified = "grey70")
COL_CONC <- c("Concordant" = OI$vermil, "Discordant" = OI$blue)

# ══════════════════════════════════════════════════════════════════════════════
# 2. LOAD INTACT, TWAS (sign-corrected), DEG
# ══════════════════════════════════════════════════════════════════════════════

imputed_ids <- lapply(setNames(names(TRAITS), names(TRAITS)), function(tr) {
  fs <- list.files(file.path(GWAS_DIR, paste0(tr, "_imputed_chunks")),
                   pattern = "_imputed\\.txt\\.gz$", full.names = TRUE)
  if (length(fs) == 0) return(character(0))
  unique(rbindlist(lapply(fs, fread, select = "id_b38"))$id_b38)
})

load_intact_tp <- function(trait, cond) {
  f <- file.path(INTACT_BASE, paste0("intact_output_", trait), trait,
                 paste0(cond, "_intact.txt"))
  if (!file.exists(f)) { cat("  Missing:", f, "\n"); return(NULL) }
  unique(fread(f)[, .(gene_clean = sub("\\..*", "", Gene), FDR_intact)])
}

load_twas_tp <- function(trait, cond) {
  f <- file.path(INTACT_BASE, paste0("SMR_", trait), "2_summary_twas", cond,
                 paste0(trait, "_", cond, "_twas.txt"))
  if (!file.exists(f)) { cat("  Missing:", f, "\n"); return(NULL) }
  d <- fread(f, fill = TRUE)
  d[, gene_clean := sub("\\..*", "", phenotype_id)]
  d <- d[!is.na(pval_gwas) & !is.na(zscore_gwas) & !is.na(pm_tx)]
  setorder(d, gene_clean, pval_gwas)
  d <- d[, .SD[1], by = gene_clean]                     # best cluster per gene
  d[, .(gene_clean, SNP_ID,
        gwas_z_alt = SIGN_FIX * zscore_gwas,            # GWAS z per ALT
        eqtl_pm    = pm_tx,                             # eQTL PM per ALT (MBP)
        twas_z     = SIGN_FIX * zscore_gwas * sign(pm_tx),
        imputed    = SNP_ID %in% imputed_ids[[trait]])]
}

deg_info <- merged[, .(gene_clean, pm_T6, pm_T24, lfsr_T6, lfsr_T24,
                       temporal_class = as.character(temporal_class))]
deg_info[, `:=`(deg_T6 = lfsr_T6 < LFSR_SIG, deg_T24 = lfsr_T24 < LFSR_SIG)]
deg_info[, deg_when := fcase(deg_T6 & deg_T24, "6h & 24h",
                             deg_T6,           "6h only",
                             deg_T24,          "24h only",
                             default = "Not DEG")]
deg_info[, temporal_plot := fcase(
  deg_when == "Not DEG",                                      NA_character_,
  temporal_class == "Reversed",                               "Opposite",
  temporal_class %in% c("Sustained", "Transient", "Delayed"), temporal_class,
  default = "Unclassified")]

conc_list <- list()
for (tr in names(TRAITS)) for (tp in names(TIMEPOINTS)) {
  cond <- TIMEPOINTS[[tp]]
  it <- load_intact_tp(tr, cond); tw <- load_twas_tp(tr, cond)
  if (is.null(it) || is.null(tw)) next
  d <- merge(it[FDR_intact < INTACT_FDR_SIG], tw, by = "gene_clean", all.x = TRUE)
  d <- merge(d, deg_info, by = "gene_clean", all.x = TRUE)

  n_all     <- nrow(d)
  n_no_twas <- d[is.na(twas_z), .N]
  n_imp     <- d[!is.na(twas_z) & imputed == TRUE, .N]
  d <- d[!is.na(twas_z) & !is.na(pm_T6)]
  if (EXCLUDE_IMPUTED) d <- d[imputed == FALSE]
  cat(sprintf("  %s %s: %d INTACT genes | %d kept (%d no TWAS row, %d imputed instrument%s)\n",
              tr, TP_LABEL[tp], n_all, nrow(d), n_no_twas, n_imp,
              if (EXCLUDE_IMPUTED) " — excluded" else ""))

  d[, `:=`(trait = tr, timepoint = tp,
           deg_pm     = if (tp == "T6") pm_T6  else pm_T24,
           deg_sig_tp = if (tp == "T6") deg_T6 else deg_T24)]
  conc_list[[paste(tr, tp)]] <- d
}
conc <- rbindlist(conc_list)
if (nrow(conc) == 0) stop("No INTACT genes loaded")

conc[, gene_name := ID2NAME[gene_clean]]
conc[is.na(gene_name) | gene_name == "", gene_name := gene_clean]
conc[, quadrant := fcase(twas_z > 0 & deg_pm > 0, "I",
                         twas_z < 0 & deg_pm > 0, "II",
                         twas_z < 0 & deg_pm < 0, "III",
                         twas_z > 0 & deg_pm < 0, "IV")]
conc[, concordance := fcase(quadrant %in% c("I", "III"), "Concordant",
                            quadrant %in% c("II", "IV"), "Discordant")]

# Two gene sets
plot_dt <- rbind(
  conc[deg_sig_tp == TRUE][, set := "same"],
  conc[deg_when != "Not DEG"][, set := "union"]
)
plot_dt[, n_facet := .N, by = .(set, timepoint, trait)]
plot_dt[, trait_label := sprintf("%s (n = %d)", TRAITS[trait], n_facet)]

# ══════════════════════════════════════════════════════════════════════════════
# 3. QUADRANT COUNTS
# ══════════════════════════════════════════════════════════════════════════════

quad <- plot_dt[!is.na(quadrant), .N, by = .(set, timepoint, trait, quadrant)]
quad <- merge(CJ(set = names(SET_LABEL), timepoint = names(TIMEPOINTS),
                 trait = names(TRAITS), quadrant = c("I", "II", "III", "IV")),
              quad, by = c("set", "timepoint", "trait", "quadrant"), all.x = TRUE)
quad[is.na(N), N := 0L]
quad_wide <- dcast(quad, set + timepoint + trait ~ quadrant, value.var = "N")
setnames(quad_wide, c("I", "II", "III", "IV"),
         c("I_conc_up", "II_disc", "III_conc_down", "IV_disc"))
cat("\nQuadrant counts (I/III concordant, II/IV discordant):\n")
print(quad_wide[order(set, timepoint, trait)])
fwrite(quad_wide, file.path(FIG_DIR, "INTACT_concordance_quadrants.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# 4. SCATTER PLOTS
# ══════════════════════════════════════════════════════════════════════════════

quad_pos <- data.table(
  quadrant = c("I", "II", "III", "IV"),
  x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
  hjust = c(1.05, -0.05, -0.05, 1.05), vjust = c(1.3, 1.3, -0.4, -0.4),
  type = c("Concordant", "Discordant", "Concordant", "Discordant")
)

make_scatter <- function(dt, colour_col, palette, legend_title, title) {
  dt <- copy(dt)
  dt[, colour_var := factor(get(colour_col), levels = names(palette))]
  dt[, trait_label := factor(trait_label,
          levels = unique(trait_label[order(match(trait, names(TRAITS)))]))]

  ql <- merge(quad[set == dt$set[1] & timepoint == dt$timepoint[1]],
              quad_pos, by = "quadrant")
  ql <- merge(ql, unique(dt[, .(trait, trait_label)]), by = "trait")
  ql[, label := sprintf("%s\nn = %d", type, N)]

  lab_dt <- dt[order(-abs(deg_pm))][, head(.SD, N_LABEL), by = trait]

  ggplot(dt, aes(x = twas_z, y = deg_pm)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_text(data = ql, inherit.aes = FALSE,
              aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
              size = (TEXT_PT - 1) / .pt, family = FONT_FAMILY,
              colour = "grey40", lineheight = 0.9) +
    geom_point(aes(fill = colour_var), shape = 21, size = 1.8,
               colour = "grey25", stroke = 0.2, alpha = 0.9) +
    geom_text_repel(data = lab_dt, aes(label = gene_name),
                    size = (TEXT_PT - 1) / .pt, family = FONT_FAMILY,
                    fontface = "italic", segment.size = 0.2,
                    box.padding = 0.35, min.segment.length = 0,
                    max.overlaps = Inf, seed = 42) +
    facet_wrap(~ trait_label, nrow = 1) +
    scale_fill_manual(values = palette, name = legend_title, drop = TRUE) +
    scale_y_continuous(expand = expansion(mult = 0.18)) +
    scale_x_continuous(expand = expansion(mult = 0.12)) +
    labs(x = "TWAS z-score (ALT-allele corrected)",
         y = bquote("MBP effect ("*log[2]*"FC, mashr) at "*.(TP_LABEL[[dt$timepoint[1]]])),
         title = title) +
    NATURE_THEME +
    theme(
      text             = element_text(size = TEXT_PT, family = FONT_FAMILY),
      plot.title       = element_text(size = TEXT_PT + 1, face = "bold"),
      strip.text       = element_text(size = TEXT_PT, face = "bold"),
      strip.background = element_blank(),
      legend.position  = "right",
      legend.key.size  = unit(TEXT_PT * 0.5, "pt")
    ) +
    guides(fill = guide_legend(override.aes = list(size = 2.5)))
}

for (st in names(SET_LABEL)) for (tp in names(TIMEPOINTS)) {
  dt <- plot_dt[set == st & timepoint == tp]
  if (nrow(dt) == 0) { cat("  No genes for", st, tp, "\n"); next }
  title <- sprintf("INTACT genes at %s \u2014 %s", TP_LABEL[[tp]], SET_LABEL[[st]])

  save_fig(make_scatter(dt, "deg_when", COL_DEG_WHEN, "DEG at", title),
           sprintf("INTACT_conc_scatter_%s_DEGtiming_%s", st, TP_LABEL[[tp]]),
           width = FIG_WIDTH, height = 2.9)
  save_fig(make_scatter(dt, "temporal_plot", COL_TEMPORAL_PLOT,
                        "DEG temporal class", title),
           sprintf("INTACT_conc_scatter_%s_temporal_%s", st, TP_LABEL[[tp]]),
           width = FIG_WIDTH, height = 2.9)
}

# ══════════════════════════════════════════════════════════════════════════════
# 5. CONCORDANCE BAR PLOTS
# ══════════════════════════════════════════════════════════════════════════════

bar_all <- plot_dt[!is.na(concordance), .N, by = .(set, timepoint, trait, concordance)]
bar_all <- merge(CJ(set = names(SET_LABEL), timepoint = names(TIMEPOINTS),
                    trait = names(TRAITS), concordance = names(COL_CONC)),
                 bar_all, by = c("set", "timepoint", "trait", "concordance"), all.x = TRUE)
bar_all[is.na(N), N := 0L]
bar_all[, total := sum(N), by = .(set, timepoint, trait)]
bar_all[, pct   := fifelse(total > 0, 100 * N / total, NA_real_)]
bar_all[, trait_lab       := factor(TRAITS[trait], levels = TRAITS)]
bar_all[, concordance     := factor(concordance, levels = names(COL_CONC))]
bar_all[, timepoint_label := factor(TP_LABEL[timepoint], levels = TP_LABEL)]
bar_all[, set_label       := factor(SET_LABEL[set], levels = SET_LABEL)]

summ <- dcast(bar_all, set + timepoint + trait + total ~ concordance, value.var = "N")
summ[, pct_concordant := round(100 * Concordant / total, 1)]
summ[, binom_p := mapply(function(k, n) if (n > 0) binom.test(k, n, 0.5)$p.value
                         else NA_real_, Concordant, total)]

# Fisher 2×2 concordance enrichment: rows = sign(log2FC) up/down,
# columns = sign(TWAS z) +/−. Diagonal (up & +, down & −) = concordant, so
# OR > 1 means more concordance than expected given each margin's imbalance.
# exp_pct_concordant = concordance expected by chance from the margins alone:
#   P(up)·P(z>0) + P(down)·P(z<0)
fisher_dt <- plot_dt[!is.na(concordance), {
  tab <- table(factor(deg_pm > 0, levels = c(TRUE, FALSE)),
               factor(twas_z > 0, levels = c(TRUE, FALSE)))
  ft  <- tryCatch(fisher.test(tab), error = function(e) NULL)
  p_up <- mean(deg_pm > 0); p_pos <- mean(twas_z > 0)
  .(n_up_pos = tab[1, 1], n_up_neg = tab[1, 2],
    n_down_pos = tab[2, 1], n_down_neg = tab[2, 2],
    exp_pct_concordant = round(100 * (p_up * p_pos + (1 - p_up) * (1 - p_pos)), 1),
    fisher_OR    = if (is.null(ft)) NA_real_ else round(unname(ft$estimate), 2),
    fisher_CI_lo = if (is.null(ft)) NA_real_ else round(ft$conf.int[1], 2),
    fisher_CI_hi = if (is.null(ft)) NA_real_ else round(ft$conf.int[2], 2),
    fisher_p     = if (is.null(ft)) NA_real_ else signif(ft$p.value, 3))
}, by = .(set, timepoint, trait)]
summ <- merge(summ, fisher_dt, by = c("set", "timepoint", "trait"), all.x = TRUE)

cat("\nConcordance summary (corrected TWAS z):\n")
print(summ[order(set, timepoint, trait),
           .(set, timepoint, trait, total, Concordant, pct_concordant,
             exp_pct_concordant, binom_p = signif(binom_p, 3),
             fisher_OR, fisher_CI_lo, fisher_CI_hi, fisher_p)])

# ── Pooled tests (traits pooled; each gene counted ONCE) ──────────────────────
#   6h    — INTACT at 6h (any BP trait) ∩ DEG at 6h;   6h log2FC, 6h TWAS z
#   24h   — INTACT at 24h (any BP trait) ∩ DEG at 24h; 24h log2FC, 24h TWAS z
#   Union — INTACT at 6h or 24h (any trait) ∩ DEG at 6h or 24h; log2FC and
#           TWAS z taken at the INTACT timepoint (as in the union scatters)
# A gene hit by several traits / timepoints keeps its lowest-FDR INTACT row.
# n_mixed = genes whose concordance call differs between those rows.

conc_tests <- function(dt) {
  dt  <- dt[!is.na(concordance)]
  n   <- nrow(dt); k <- dt[concordance == "Concordant", .N]
  tab <- table(factor(dt$deg_pm > 0, levels = c(TRUE, FALSE)),
               factor(dt$twas_z > 0, levels = c(TRUE, FALSE)))
  ft  <- tryCatch(fisher.test(tab), error = function(e) NULL)
  p_up <- mean(dt$deg_pm > 0); p_pos <- mean(dt$twas_z > 0)
  data.table(
    n_genes = n, n_concordant = k,
    pct_concordant     = round(100 * k / n, 1),
    exp_pct_concordant = round(100 * (p_up * p_pos + (1 - p_up) * (1 - p_pos)), 1),
    n_up_pos = tab[1, 1], n_up_neg = tab[1, 2],
    n_down_pos = tab[2, 1], n_down_neg = tab[2, 2],
    binom_p      = if (n > 0) signif(binom.test(k, n, 0.5)$p.value, 3) else NA_real_,
    fisher_OR    = if (is.null(ft)) NA_real_ else round(unname(ft$estimate), 2),
    fisher_CI_lo = if (is.null(ft)) NA_real_ else round(ft$conf.int[1], 2),
    fisher_CI_hi = if (is.null(ft)) NA_real_ else round(ft$conf.int[2], 2),
    fisher_p     = if (is.null(ft)) NA_real_ else signif(ft$p.value, 3)
  )
}

POOLS <- list(
  "6h: INTACT 6h \u2229 DEG 6h"         = plot_dt[set == "same"  & timepoint == "T6"],
  "24h: INTACT 24h \u2229 DEG 24h"      = plot_dt[set == "same"  & timepoint == "T24"],
  "Union: INTACT any \u2229 DEG any"    = plot_dt[set == "union"]
)

pooled <- rbindlist(lapply(names(POOLS), function(nm) {
  d <- copy(POOLS[[nm]])[!is.na(concordance)]
  n_mixed <- d[, uniqueN(concordance), by = gene_clean][V1 > 1, .N]
  setorder(d, gene_clean, FDR_intact)
  d1 <- d[, .SD[1], by = gene_clean]
  cbind(data.table(pool = nm, n_rows_before_dedup = nrow(d), n_mixed = n_mixed),
        conc_tests(d1))
}))

cat("\nPooled concordance tests (each gene once):\n")
print(pooled[, .(pool, n_genes, n_concordant, pct_concordant, exp_pct_concordant,
                 binom_p, fisher_OR, fisher_CI_lo, fisher_CI_hi, fisher_p, n_mixed)])
fwrite(pooled, file.path(FIG_DIR, "INTACT_concordance_pooled.txt"), sep = "\t")
cat("Saved: INTACT_concordance_pooled.txt\n")

make_bar <- function(bd, title) {
  tot   <- unique(bd[, .(trait_lab, total, set_label, timepoint_label)])
  y_max <- max(bd$N, 1)
  ggplot(bd, aes(x = trait_lab, y = N, fill = concordance)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7,
             colour = "black", linewidth = 0.3) +
    geom_text(aes(label = ifelse(is.na(pct), "", sprintf("%d\n(%.0f%%)", N, pct))),
              position = position_dodge(width = 0.75), vjust = -0.25,
              lineheight = 0.9, size = (TEXT_PT - 1) / .pt, family = FONT_FAMILY) +
    geom_text(data = tot, inherit.aes = FALSE,
              aes(x = trait_lab, y = y_max * 1.42, label = paste0("n = ", total)),
              size = TEXT_PT / .pt, family = FONT_FAMILY, fontface = "bold") +
    scale_fill_manual(values = COL_CONC, name = NULL) +
    scale_y_continuous(limits = c(0, y_max * 1.55), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "Number of genes", title = title) +
    NATURE_THEME +
    theme(
      text             = element_text(size = TEXT_PT, family = FONT_FAMILY),
      plot.title       = element_text(size = TEXT_PT + 1, face = "bold"),
      axis.text.x      = element_text(size = TEXT_PT, face = "bold", colour = "black"),
      strip.text       = element_text(size = TEXT_PT, face = "bold"),
      strip.background = element_blank(),
      legend.position  = "top",
      legend.key.size  = unit(TEXT_PT * 0.6, "pt")
    )
}

for (st in names(SET_LABEL)) for (tp in names(TIMEPOINTS)) {
  bd <- bar_all[set == st & timepoint == tp]
  if (bd[, sum(N)] == 0) next
  save_fig(make_bar(bd, sprintf("%s \u2014 %s", TP_LABEL[[tp]], SET_LABEL[[st]])),
           sprintf("INTACT_conc_bar_%s_%s", st, TP_LABEL[[tp]]),
           width = 3.5, height = 2.8)
}

# Combined overview: rows = gene set, columns = timepoint (shared y-axis)
p_all <- make_bar(bar_all, NULL) + facet_grid(set_label ~ timepoint_label)
save_fig(p_all, "INTACT_conc_bar_all", width = FIG_WIDTH, height = 4.5)

# ══════════════════════════════════════════════════════════════════════════════
# 6. SAVE TABLES
# ══════════════════════════════════════════════════════════════════════════════

fwrite(plot_dt[order(set, timepoint, trait, -abs(twas_z)),
               .(set, trait, timepoint, gene_clean, gene_name, FDR_intact,
                 SNP_ID, imputed, gwas_z_alt, eqtl_pm, twas_z, deg_pm,
                 deg_when, temporal_class, quadrant, concordance)],
       file.path(FIG_DIR, "INTACT_concordance_genes_corrected.txt"), sep = "\t")
fwrite(summ, file.path(FIG_DIR, "INTACT_concordance_summary_corrected.txt"), sep = "\t")
cat("Saved: INTACT_concordance_genes_corrected.txt, INTACT_concordance_quadrants.txt,",
    "INTACT_concordance_summary_corrected.txt\n")
