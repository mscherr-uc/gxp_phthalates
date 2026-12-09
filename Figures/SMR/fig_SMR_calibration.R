#!/usr/bin/env Rscript
################################################################################
# fig_SMR_calibration.R
# Calibration of SMR (Wald) tests: QQ plots of GWAS p-values at the selected
# instruments for all tested eGenes, per BP trait, context vs non-context
# eGenes, with genomic inflation (λ = median χ² / 0.455).
#   Version "all":   exact + proxy instruments
#   Version "exact": exactly matched instruments only
# Dashed line: Bonferroni threshold (0.05 / genes tested in that trait).
#
# Requires: source("00_config_and_load.R")
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

SMR_DIR <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
OUT_DIR <- file.path(FIG_DIR, "Response-SMR", "paper")
TRAITS  <- c("SBP", "DBP", "PP")
COL_CTX <- c("Context eGenes" = "#D55E00", "Non-context eGenes" = "#5B5B5B")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")   # all traits (BP + thrombosis/CAD)
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
mr <- fread(RES_FILE)
g  <- unique(mr[condition == selected_condition & !is.na(p_wald) & p_wald > 0,
                .(trait, gene_id, sel_category, gwas_status, p = p_wald)], by = c("trait", "gene_id"))
g[, grp := factor(fifelse(sel_category %in% c("RxT eGene", "Response eGene"),
                          "Context eGenes", "Non-context eGenes"), levels = names(COL_CTX))]
g[, trait := factor(trait, levels = TRAITS)]
bonf <- g[, .(thr = -log10(0.05 / .N)), by = trait]

make_qq <- function(d, subtitle) {
  d <- copy(d)
  setorder(d, trait, grp, p)
  d[, `:=`(n = .N, i = seq_len(.N)), by = .(trait, grp)]
  d[, `:=`(exp = -log10(i / (n + 1)), obs = -log10(p))]
  lam <- d[, .(lambda = median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1), n = .N), by = .(trait, grp)]
  lam_txt <- lam[order(grp), .(lab = paste(sprintf("\u03BB = %.2f (n = %s)", lambda,
                                                   format(n, big.mark = ",")), collapse = "\n")), by = trait]
  lam_col <- lam[order(grp)]
  list(lambda = lam,
       plot = ggplot(d, aes(exp, obs, colour = grp)) +
         geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = "grey50") +
         geom_hline(data = bonf, aes(yintercept = thr), linetype = "dashed", linewidth = 0.3,
                    colour = "grey50") +
         geom_point(size = 0.5) +
         geom_text(data = lam_col, aes(x = -Inf, y = Inf, colour = grp,
                                       label = sprintf("\u03BB = %.2f", lambda)),
                   hjust = -0.1, vjust = ifelse(lam_col$grp == "Context eGenes", 1.4, 2.9),
                   size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY, show.legend = FALSE) +
         facet_wrap(~ trait, nrow = 1) +
         scale_colour_manual(values = COL_CTX, name = NULL) +
         labs(x = expression("Expected"~-log[10]~italic(p)),
              y = expression("Observed"~-log[10]~italic(p)),
              subtitle = subtitle) +
         NATURE_THEME +
         theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
               plot.subtitle = element_text(size = FONT_SIZE_PT - 0.5, colour = "grey30"),
               legend.position = "bottom") +
         guides(colour = guide_legend(override.aes = list(size = 2))))
}

res_all   <- make_qq(g, "All instruments (exact + proxy)")
res_exact <- make_qq(g[gwas_status == "exact"], "Exactly matched instruments")

lam <- rbind(res_all$lambda[, set := "All"], res_exact$lambda[, set := "Exact"])
cat("Genomic inflation of GWAS p-values at selected instruments:\n")
print(lam[order(set, trait, grp)][, lambda := round(lambda, 3)][])
fwrite(lam, file.path(OUT_DIR, "SMR_calibration_lambda.txt"), sep = "\t")

save_fig(res_all$plot,   "SMR_calibration_QQ_all",   width = FIG_WIDTH, height = 2.6, dir = OUT_DIR)
save_fig(res_exact$plot, "SMR_calibration_QQ_exact", width = FIG_WIDTH, height = 2.6, dir = OUT_DIR)
