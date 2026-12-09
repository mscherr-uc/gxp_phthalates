#!/usr/bin/env Rscript
################################################################################
# plot_forest_single_gene.R
# Wide, short forest plots for one gene, side by side:
#   left:  eQTL effect of the SMR instrument (mashr PM ± 95% CrI, 4 conditions)
#   right: DEG log2FC (mashr ± 95% CrI, 6h and 24h)
# No Gencode / GWAS needed.
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

GENE    <- "HPS6"
SMR_DIR <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
OUT_DIR <- file.path(FIG_DIR, "Response-SMR", "locus_zoom")
FIG_W   <- 7.2       # inches — wide
FIG_H   <- 1.6       # inches — skinny
TXT     <- 8         # pt; keeps labels legible at this height
CI_MULT <- 1.96
L       <- 0.05

CONDS    <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
COND_LAB <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

gid <- names(ID2NAME)[ID2NAME == GENE][1]
sel <- fread(file.path(SMR_DIR, "SMR_lfsr_selected_SNPs.txt"))
s   <- sel[sub("\\..*", "", gene_id) == gid][1]
if (is.na(s$variant_id)) stop("No selected instrument for ", GENE)

# ── eQTL effects of the instrument (from the selected-SNP table) ────────────
fe <- data.table(cond = factor(COND_LAB[CONDS], levels = rev(COND_LAB)),
                 pm   = unlist(s[, paste0("beta_", CONDS), with = FALSE]),
                 sd   = unlist(s[, paste0("sd_",   CONDS), with = FALSE]),
                 lfsr = unlist(s[, paste0("lfsr_", CONDS), with = FALSE]))
fe[, sig := factor(fifelse(lfsr < L, "LFSR < 0.05", "n.s."), levels = c("LFSR < 0.05", "n.s."))]

# ── DEG log2FC ───────────────────────────────────────────────────────────────
m  <- merged[gene_clean == gid]
fd <- data.table(tp = factor(c("6h", "24h"), levels = c("24h", "6h")),
                 pm = c(m$pm_T6, m$pm_T24), sd = c(m$sd_T6, m$sd_T24),
                 lfsr = c(m$lfsr_T6, m$lfsr_T24))
fd[, sig := factor(fifelse(lfsr < L, "LFSR < 0.05", "n.s."), levels = c("LFSR < 0.05", "n.s."))]
tc <- as.character(m$temporal_class); if (identical(tc, "Reversed")) tc <- "Opposite"

thm <- NATURE_THEME +
  theme(text = element_text(size = TXT, family = FONT_FAMILY),
        axis.text  = element_text(size = TXT, colour = "black"),
        axis.title = element_text(size = TXT),
        plot.title = element_text(size = TXT, face = "bold"),
        plot.margin = margin(2, 6, 2, 2))
alpha_sc <- scale_alpha_manual(values = c("LFSR < 0.05" = 1, "n.s." = 0.3), guide = "none", drop = FALSE)

p_e <- ggplot(fe, aes(pm, cond)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_hline(yintercept = 2.5, linetype = "dotted", linewidth = 0.3, colour = "grey70") +
  geom_errorbar(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd, colour = cond),
                width = 0.3, linewidth = 0.5, orientation = "y") +
  geom_point(aes(fill = cond, alpha = sig), shape = 21, size = 2, colour = "black", stroke = 0.3) +
  scale_colour_manual(values = setNames(unname(COL_COND[CONDS]), COND_LAB), guide = "none") +
  scale_fill_manual(values = setNames(unname(COL_COND[CONDS]), COND_LAB), guide = "none") +
  alpha_sc +
  labs(x = "eQTL effect (mashr PM \u00B1 95% CrI)", y = NULL,
       title = sprintf("%s eQTL  %s  (%s)", GENE, s$variant_id, sub(" eGene", "", s$sel_category))) +
  thm

p_d <- ggplot(fd, aes(pm, tp)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_errorbar(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd), width = 0.25,
                linewidth = 0.5, orientation = "y", colour = "grey20") +
  geom_point(aes(alpha = sig), shape = 21, size = 2, fill = OI$green, colour = "black", stroke = 0.3) +
  alpha_sc +
  labs(x = expression("MBP "*log[2]*"FC (mashr \u00B1 95% CrI)"), y = NULL,
       title = sprintf("%s DE  (%s)", GENE, tc)) +
  thm

p <- (p_e | p_d) + plot_layout(widths = c(1.4, 1))
save_fig(p, paste0("forest_", GENE, "_wide"), width = FIG_W, height = FIG_H, dir = OUT_DIR)
