#!/usr/bin/env Rscript
################################################################################
# fig_eQTL_main.R
# eQTL figure panels (mashr), styled like the SMR / Fig. 6 figures.
# Every panel is saved on its own in FIG_DIR/eQTL_main/.
#
#   a  Schematic forest plots of eQTL contexts (shared / response / time / RxT)
#   b  Shared vs context eGenes per timepoint (pairs with c)
#   c  Ctrl vs MBP effect of the top eQTL per eGene, per timepoint (context highlighted)
#   d  Time eGenes in Ctrl and MBP (+ d2: time effect Ctrl vs MBP scatter)
#   e  RxT trajectory: Δ6h vs Δ24h for each RxT eGene's lead eQTL, by class
#   f  One example gene per trajectory class (interaction plots)
#   g  Enrichment forest: context eGenes among DEGs; RxT eGenes by DEG
#      temporal class
#
# Definitions (same as the SMR instrument selection):
#   significant: mashr LFSR < 0.05;  Δ_tp = PM(MBP) − PM(Ctrl)
#   response eQTL (tp): significant at tp in either treatment & |Δ_tp| ≥ 0.3
#   time eQTL (treatment): significant at either tp & |PM(24h) − PM(6h)| ≥ 0.3
#   RxT eQTL: significant, not shared at either tp, |Δ6h − Δ24h| > 0.5
#     (shared at tp = significant at tp & |Δ_tp| < 0.3)
#   eGene classes are gene-level (≥1 eQTL of that class).
#   RxT trajectory (lead RxT eQTL per gene):
#     delayed |Δ6| < 0.3 & |Δ24| ≥ 0.3; transient |Δ6| ≥ 0.3 & |Δ24| < 0.3;
#     opposite sign(Δ6) ≠ sign(Δ24); otherwise magnitude change
#   DEG: mashr LFSR < 0.05 at 6h or 24h; temporal class from `merged`
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(ggrepel); library(patchwork)
})
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

# ══════════════════════════════════════════════════════════════════════════════
# 1. PARAMETERS & STYLE
# ══════════════════════════════════════════════════════════════════════════════

L <- 0.05; DELTA_THRESH <- 0.3; RXT_THRESH <- 0.5
CONDS <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
OUT_DIR <- file.path(FIG_DIR, "eQTL_main")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

COL_CTX  <- c("RxT" = "#CC79A7", "Response" = "#56B4E9", "Time" = "#4D4D4D", "Shared" = "grey55")   # distinct from trajectory colours
COL_TP   <- c("6h" = OI$blue, "24h" = OI$skyblue)
COL_TRT  <- c("Ctrl" = "grey45", "MBP" = unname(COL_CTX["RxT"]))   # MBP line in RxT pink (panel f)
# RxT trajectory colours, set manually to match the DEG temporal-class colours
COL_TRAJ <- c("Opposite"         = "#D55E00",   # orange (Okabe-Ito vermilion)
              "Delayed"          = "#009E73",   # green
              "Transient"        = "#E69F00",   # gold
              "Magnitude change" = "#0072B2")   # blue (= sustained)
TRAJ_LEVELS <- names(COL_TRAJ)

# Boxed panels and dashed references (Fig. 6 style); clean bars (SMR summary style)
box_theme <- NATURE_THEME +
  theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(size = FONT_SIZE_PT, face = "bold"),
        legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt"))
bar_theme <- NATURE_THEME +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(colour = "black", size = FONT_SIZE_PT),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
        strip.placement = "outside")

# ══════════════════════════════════════════════════════════════════════════════
# 2. MASHR AND eQTL CLASSIFICATION
# ══════════════════════════════════════════════════════════════════════════════

cat("Loading mashr...\n")
lf  <- as.matrix(readRDS(PATHS$mash_lfsr))[, CONDS]
pmm <- as.matrix(readRDS(PATHS$mash_pm))[rownames(lf), CONDS]
sdm <- as.matrix(readRDS(PATHS$mash_sd))[rownames(lf), CONDS]

q <- data.table(variant_gene = rownames(lf), gene = sub("\\..*", "", sub("_.*", "", rownames(lf))))
for (cn in CONDS) {
  set(q, j = paste0("pm_", cn), value = unname(pmm[, cn]))
  set(q, j = paste0("sd_", cn), value = unname(sdm[, cn]))
  set(q, j = paste0("lf_", cn), value = unname(lf[, cn]))
}
rm(lf, pmm, sdm); invisible(gc())

q[, sig_any := pmin(lf_EtOH_T6, lf_MBP_T6, lf_EtOH_T24, lf_MBP_T24) < L]
q <- q[sig_any == TRUE]
q[, `:=`(d6 = pm_MBP_T6 - pm_EtOH_T6, d24 = pm_MBP_T24 - pm_EtOH_T24,
         tM = pm_MBP_T24 - pm_MBP_T6,  tE = pm_EtOH_T24 - pm_EtOH_T6,
         s6 = lf_MBP_T6 < L | lf_EtOH_T6 < L, s24 = lf_MBP_T24 < L | lf_EtOH_T24 < L)]
q[, `:=`(resp6  = s6  & abs(d6)  >= DELTA_THRESH,
         resp24 = s24 & abs(d24) >= DELTA_THRESH,
         timeM  = (lf_MBP_T6  < L | lf_MBP_T24  < L) & abs(tM) >= DELTA_THRESH,
         timeE  = (lf_EtOH_T6 < L | lf_EtOH_T24 < L) & abs(tE) >= DELTA_THRESH)]
q[, not_shared := !(s6 & abs(d6) < DELTA_THRESH) & !(s24 & abs(d24) < DELTA_THRESH)]
q[, rxt := not_shared & abs(d6 - d24) > RXT_THRESH]

eg6  <- q[lf_MBP_T6  < L | lf_EtOH_T6  < L, unique(gene)]
eg24 <- q[lf_MBP_T24 < L | lf_EtOH_T24 < L, unique(gene)]
G <- list(
  egene_6h = eg6, egene_24h = eg24, egene_any = unique(q$gene),
  resp_6h  = q[resp6 == TRUE, unique(gene)], resp_24h = q[resp24 == TRUE, unique(gene)],
  time_ctrl = q[timeE == TRUE, unique(gene)], time_mbp = q[timeM == TRUE, unique(gene)],
  rxt = q[rxt == TRUE, unique(gene)])
G$resp_any <- union(G$resp_6h, G$resp_24h)
G$time_any <- union(G$time_ctrl, G$time_mbp)
cat(sprintf("eGenes: 6h %d | 24h %d | any %d\n", length(eg6), length(eg24), length(G$egene_any)))
cat(sprintf("Response eGenes: 6h %d (%.1f%%) | 24h %d (%.1f%%) | unique %d\n",
            length(G$resp_6h), 100 * length(G$resp_6h) / length(eg6),
            length(G$resp_24h), 100 * length(G$resp_24h) / length(eg24), length(G$resp_any)))
cat(sprintf("Time eGenes: Ctrl %d | MBP %d | both %d | unique %d\n", length(G$time_ctrl), length(G$time_mbp),
            length(intersect(G$time_ctrl, G$time_mbp)), length(G$time_any)))
cat(sprintf("RxT eGenes: %d (%d of them also response eGenes)\n", length(G$rxt), length(intersect(G$rxt, G$resp_any))))

# ══════════════════════════════════════════════════════════════════════════════
# a. SCHEMATIC — one mini forest per eQTL definition (simple, stacked)
#    All points circles; filled = significant, open = not significant.
#    No titles (definitions are given in the legend / added in layout).
#    β_MBP / β_Ctrl in MBP pink / Ctrl grey; timepoint rows in 6h / 24h colours.
# ══════════════════════════════════════════════════════════════════════════════

SCHEM_LAYOUT <- "column"          # "column" (narrow, stacked) or "row" (full width)
CI_SCH <- 0.35
sch <- list(
  list(title = "Significant in \u22651 condition",            xlab = "Effect size",
       rows = c("beta[MBP]"),                 eff = c(1.6),        sig = c(TRUE),
       col = c(COL_TRT[["MBP"]])),
  list(title = "Response: differs between treatments",        xlab = "Effect size",
       rows = c("beta[MBP]", "beta[Ctrl]"),   eff = c(1.6, -0.3),  sig = c(TRUE, FALSE),
       col = c(COL_TRT[["MBP"]], COL_TRT[["Ctrl"]])),
  list(title = "Time: differs between timepoints",            xlab = "Effect size",
       rows = c("beta[6*h]", "beta[24*h]"),   eff = c(-0.1, 1.4),  sig = c(FALSE, TRUE),
       col = c(COL_TP[["6h"]], COL_TP[["24h"]])),
  list(title = "RxT: response differs across time",           xlab = "MBP effect \u2212 Ctrl effect",
       rows = c("Delta[6*h]", "Delta[24*h]"), eff = c(1.0, -0.4),  sig = c(TRUE, TRUE),
       col = c(COL_TP[["6h"]], COL_TP[["24h"]])),
  list(title = "Shared: concordant between treatments",       xlab = "Effect size",
       rows = c("beta[MBP]", "beta[Ctrl]"),   eff = c(1.8, 1.5),   sig = c(TRUE, TRUE),
       col = c(COL_TRT[["MBP"]], COL_TRT[["Ctrl"]])))

mini_forest <- function(x) {
  d <- data.table(row = factor(x$rows, levels = rev(x$rows)), eff = x$eff, sig = x$sig, col = x$col)
  ggplot(d, aes(eff, row)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, colour = "grey55") +
    geom_errorbar(aes(xmin = eff - CI_SCH, xmax = eff + CI_SCH, colour = col),
                  width = 0, linewidth = 0.6, orientation = "y") +
    geom_point(data = d[sig == TRUE],  aes(fill = col), shape = 21, colour = "black", stroke = 0.3, size = 2.4) +
    geom_point(data = d[sig == FALSE], aes(colour = col), shape = 21, fill = "white", stroke = 0.8, size = 2.4) +
    scale_colour_identity() + scale_fill_identity() +
    scale_y_discrete(labels = function(l) parse(text = l)) +
    scale_x_continuous(limits = c(-1.2, 2.8), breaks = -1:3) +
    labs(x = x$xlab, y = NULL) +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT - 0.5, hjust = 0.5, face = "plain"),
          axis.text.y = element_text(size = FONT_SIZE_PT + 1, face = "bold", colour = "black"),
          axis.text.x = element_text(size = FONT_SIZE_PT - 1.5),
          axis.title.x = element_text(size = FONT_SIZE_PT - 1),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(3, 6, 3, 3))
}
sch_plots <- lapply(sch, mini_forest)
heights <- sapply(sch, function(x) 0.4 + 0.25 * length(x$rows))
p_a <- if (SCHEM_LAYOUT == "column") wrap_plots(sch_plots, ncol = 1, heights = heights) else
                                     wrap_plots(sch_plots, nrow = 1)
save_fig(p_a, "a_schematic_eQTL_contexts",
         width  = if (SCHEM_LAYOUT == "column") 2.0 else FIG_WIDTH,
         height = if (SCHEM_LAYOUT == "column") sum(heights) * 0.85 else 1.4, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# b. SHARED vs CONTEXT eGENES PER TIMEPOINT (pairs with panel c)
#    Context eGene at tp = ≥1 response eQTL at tp; shared = eGene at tp without one
# ══════════════════════════════════════════════════════════════════════════════

COL_SC <- c("Shared" = "grey65", "Context" = unname(COL_CTX["Response"]))
b <- rbindlist(lapply(c("6h", "24h"), function(tp) {
  eg  <- if (tp == "6h") eg6 else eg24
  ctx <- if (tp == "6h") G$resp_6h else G$resp_24h
  data.table(timepoint = tp, cls = c("Shared", "Context"),
             n = c(length(setdiff(eg, ctx)), length(ctx)), total = length(eg))
}))
b[, pct := 100 * n / total]
b[, `:=`(timepoint = factor(timepoint, levels = c("6h", "24h")), cls = factor(cls, levels = c("Shared", "Context")))]
fwrite(b, file.path(OUT_DIR, "b_shared_vs_context_eGenes.txt"), sep = "\t")
cat(sprintf("Context eGenes: 6h %d / %d (%.1f%%) | 24h %d / %d (%.1f%%) | unique across timepoints %d\n",
            b[timepoint == "6h" & cls == "Context", n], length(eg6), b[timepoint == "6h" & cls == "Context", pct],
            b[timepoint == "24h" & cls == "Context", n], length(eg24), b[timepoint == "24h" & cls == "Context", pct],
            length(G$resp_any)))
b_tot <- b[, .(total = total[1]), by = timepoint]
p_b <- ggplot(b, aes(timepoint, n, fill = cls)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  geom_text(data = b[cls == "Context"], inherit.aes = FALSE,
            aes(x = as.numeric(timepoint) + 0.33, y = total - n / 2,
                label = sprintf("%s (%.1f%%)", format(n, big.mark = ","), pct)),
            hjust = 0, colour = COL_SC[["Context"]], size = (FONT_SIZE_PT - 0.5) / .pt,
            family = FONT_FAMILY, fontface = "bold") +
  geom_text(data = b_tot, aes(x = timepoint, y = total, label = format(total, big.mark = ",")), inherit.aes = FALSE,
            vjust = -0.4, size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, fontface = "bold") +
  scale_fill_manual(values = COL_SC, labels = c(Shared = "Shared eGenes", Context = "Context eGenes"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), labels = function(x) format(x, big.mark = ",")) +
  scale_x_discrete(expand = expansion(add = c(0.5, 1.1))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "eGenes") +
  NATURE_THEME +
  theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        legend.position = "top", legend.key.size = unit(FONT_SIZE_PT * 0.7, "pt"),
        axis.text.x = element_text(face = "bold", colour = "black"))
save_fig(p_b, "b_shared_vs_context_eGenes", width = 2.3, height = 2.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# c. CTRL vs MBP EFFECTS PER TIMEPOINT
# ══════════════════════════════════════════════════════════════════════════════

# One point per eGene at each timepoint, so points match panel b:
#   RxT eGene (context at tp & RxT eGene) → its lead RxT eQTL (largest
#     |Δ6h − Δ24h| / SD; same variant at both timepoints and as in panel e)
#   Response eGene (context at tp, not RxT) → top response eQTL at tp
#   Shared eGene → top eQTL at tp
#   top = smallest LFSR in either treatment at that timepoint (ties: largest |PM|)
q[, z_rxt := fifelse(rxt, abs(d6 - d24) / sqrt(sd_MBP_T6^2 + sd_EtOH_T6^2 + sd_MBP_T24^2 + sd_EtOH_T24^2), NA_real_)]
sc <- rbindlist(lapply(c("T6", "T24"), function(tp) {
  eg  <- if (tp == "T6") eg6 else eg24
  ctx <- if (tp == "T6") G$resp_6h else G$resp_24h
  d <- data.table(timepoint = fifelse(tp == "T6", "6h", "24h"), gene = q$gene, variant_gene = q$variant_gene,
                  ctl = q[[paste0("pm_EtOH_", tp)]], mbp = q[[paste0("pm_MBP_", tp)]],
                  min_lf = pmin(q[[paste0("lf_EtOH_", tp)]], q[[paste0("lf_MBP_", tp)]]),
                  sig = if (tp == "T6") q$s6 else q$s24, rsp = if (tp == "T6") q$resp6 else q$resp24,
                  rxt = q$rxt, z_rxt = q$z_rxt)
  d[, maxabs := pmax(abs(ctl), abs(mbp))]
  d_rxt  <- d[gene %in% intersect(ctx, G$rxt) & rxt == TRUE][order(gene, -z_rxt)][, .SD[1], by = gene][, cls := "RxT"]
  d_resp <- d[gene %in% setdiff(ctx, G$rxt) & rsp == TRUE][order(gene, min_lf, -maxabs)][, .SD[1], by = gene][, cls := "Response"]
  d_sh   <- d[gene %in% setdiff(eg, ctx) & sig == TRUE][order(gene, min_lf, -maxabs)][, .SD[1], by = gene][, cls := "Shared"]
  rbind(d_rxt, d_resp, d_sh)[, delta := abs(mbp - ctl)]
}))
sc[, timepoint := factor(timepoint, levels = c("6h", "24h"))]
cat("Panel c — eGenes plotted (top eQTL each):\n"); print(sc[, .N, by = .(timepoint, cls)])
fwrite(sc[, .(timepoint, gene, gene_name = ID2NAME[gene], variant_gene, cls, ctl, mbp, delta, min_lf)],
       file.path(OUT_DIR, "c_top_eQTL_per_eGene.txt"), sep = "\t")
sc[, cls := factor(cls, levels = c("Shared", "Response", "RxT"))]
setorder(sc, cls)                                     # Shared first, then Response, RxT on top
AX_Q <- 0.99                                          # axis range: 99th percentile of |effect|
ax <- quantile(abs(c(sc$ctl, sc$mbp)), AX_Q)
cnt <- sc[, .(n_ctx = sum(cls != "Shared"), n_rxt = sum(cls == "RxT"), n = .N), by = timepoint]
cat("Panel c counts (not drawn on the figure):\n"); print(cnt)
p_c <- ggplot(sc, aes(ctl, mbp, fill = cls)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_point(data = sc[cls == "Shared"],   shape = 21, colour = "grey45", stroke = 0.1, size = 1.1, alpha = 0.45) +
  geom_point(data = sc[cls == "Response"], shape = 21, colour = "black",  stroke = 0.2, size = 1.8, alpha = 0.9) +
  geom_point(data = sc[cls == "RxT"],      shape = 21, colour = "black",  stroke = 0.2, size = 1.8, alpha = 0.95) +
  facet_wrap(~ timepoint, nrow = 1) +
  scale_fill_manual(values = c(Shared = "grey70", Response = unname(COL_CTX["Response"]),
                               RxT = unname(COL_CTX["RxT"])),
                    labels = c(Shared = "Shared eGene", Response = "Response eGene", RxT = "RxT eGene"),
                    name = NULL) +
  coord_fixed(xlim = c(-ax, ax), ylim = c(-ax, ax)) +
  labs(x = "eQTL effect, Ctrl (mashr PM)", y = "eQTL effect, MBP (mashr PM)",
       caption = "One point per eGene: lead RxT eQTL (RxT), top response eQTL (response) or top eQTL (shared)") +
  box_theme + theme(legend.position = "top",
                    plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40")) +
  guides(fill = guide_legend(override.aes = list(size = 2.5, alpha = 1, colour = "black", stroke = 0.2)))
save_fig(p_c, "c_scatter_ctrl_vs_mbp", width = 4.8, height = 2.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# d. TIME eGENES IN CTRL AND MBP
# ══════════════════════════════════════════════════════════════════════════════

d <- data.table(set = factor(c("Ctrl only", "Both", "MBP only"), levels = rev(c("Ctrl only", "Both", "MBP only"))),
                n = c(length(setdiff(G$time_ctrl, G$time_mbp)), length(intersect(G$time_ctrl, G$time_mbp)),
                      length(setdiff(G$time_mbp, G$time_ctrl))))
p_d <- ggplot(d, aes(n, set)) +
  geom_col(width = 0.62, fill = COL_CTX[["Time"]], colour = "white") +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.15, size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Time eGenes", y = NULL, title = "Time eQTLs occur in both treatments") +
  bar_theme + theme(plot.title = element_text(size = FONT_SIZE_PT, face = "bold"))
save_fig(p_d, "d_time_eGenes_ctrl_mbp", width = 2.8, height = 1.5, dir = OUT_DIR)

tq <- q[timeE == TRUE | timeM == TRUE]
r_t <- cor(tq$tE, tq$tM)
axt <- quantile(abs(c(tq$tE, tq$tM)), 0.995)
p_d2 <- ggplot(tq, aes(tE, tM)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
  geom_point(size = 0.4, alpha = 0.5, shape = 16, colour = COL_CTX[["Time"]]) +
  annotate("text", x = -axt, y = axt, hjust = 0, vjust = 1, label = sprintf("r = %.2f (n = %s)", r_t, format(nrow(tq), big.mark = ",")),
           size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY) +
  coord_fixed(xlim = c(-axt, axt), ylim = c(-axt, axt)) +
  labs(x = "Time effect, Ctrl (24h \u2212 6h)", y = "Time effect, MBP (24h \u2212 6h)") +
  box_theme
save_fig(p_d2, "d2_time_effect_ctrl_vs_mbp", width = 2.6, height = 2.6, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# e. RxT TRAJECTORY CLASSES (lead RxT eQTL per gene)
# ══════════════════════════════════════════════════════════════════════════════

rq <- q[rxt == TRUE]
rq[, z_rxt := abs(d6 - d24) / sqrt(sd_MBP_T6^2 + sd_EtOH_T6^2 + sd_MBP_T24^2 + sd_EtOH_T24^2)]
setorder(rq, gene, -z_rxt)
lead <- rq[, .SD[1], by = gene]
lead[, traj := factor(fcase(abs(d6) <  DELTA_THRESH & abs(d24) >= DELTA_THRESH, "Delayed",
                            abs(d6) >= DELTA_THRESH & abs(d24) <  DELTA_THRESH, "Transient",
                            sign(d6) != sign(d24),                              "Opposite",
                            default =                                           "Magnitude change"),
                      levels = TRAJ_LEVELS)]
tcount <- lead[, .N, by = traj][order(traj)]
cat("\nRxT trajectory classes (lead eQTL per RxT eGene):\n"); print(tcount)
fwrite(lead[, .(gene, gene_name = ID2NAME[gene], variant_gene, d6, d24, z_rxt, traj)],
       file.path(OUT_DIR, "e_RxT_trajectory_genes.txt"), sep = "\t")
traj_lab <- setNames(sprintf("%s (n = %d)", tcount$traj, tcount$N), tcount$traj)
lim_e <- max(abs(c(lead$d6, lead$d24))) * 1.05
setorder(lead, -traj)
p_e <- ggplot(lead, aes(d6, d24, fill = traj)) +
  annotate("rect", xmin = -DELTA_THRESH, xmax = DELTA_THRESH, ymin = -DELTA_THRESH, ymax = DELTA_THRESH, fill = "grey94") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", linewidth = 0.3, colour = "grey50") +
  geom_point(shape = 21, colour = "black", stroke = 0.2, size = 1.6, alpha = 0.9) +
  scale_fill_manual(values = COL_TRAJ, labels = traj_lab, name = "RxT trajectory", drop = FALSE) +
  coord_fixed(xlim = c(-lim_e, lim_e), ylim = c(-lim_e, lim_e)) +
  labs(x = "Response \u0394 at 6h (MBP \u2212 Ctrl)", y = "Response \u0394 at 24h (MBP \u2212 Ctrl)") +
  box_theme + theme(legend.position = "right") +
  guides(fill = guide_legend(override.aes = list(size = 2.5)))
save_fig(p_e, "e_RxT_trajectory_delta6_vs_delta24", width = 3.8, height = 2.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# f. EXAMPLE GENE PER TRAJECTORY CLASS (strongest lead eQTL, named genes)
# ══════════════════════════════════════════════════════════════════════════════

ex <- lead[, gene_name := ID2NAME[gene]][!is.na(gene_name) & !grepl("^(AC|AL|LINC)[0-9]", gene_name)][
  order(-z_rxt)][, .SD[1], by = traj]
ex_long <- rbindlist(lapply(seq_len(nrow(ex)), function(i) {
  r <- ex[i]
  data.table(traj = r$traj, gene_name = r$gene_name,
             trt = rep(c("Ctrl", "MBP"), each = 2), tp = rep(c("6h", "24h"), 2),
             pm = c(r$pm_EtOH_T6, r$pm_EtOH_T24, r$pm_MBP_T6, r$pm_MBP_T24),
             sd = c(r$sd_EtOH_T6, r$sd_EtOH_T24, r$sd_MBP_T6, r$sd_MBP_T24),
             lfsr = c(r$lf_EtOH_T6, r$lf_EtOH_T24, r$lf_MBP_T6, r$lf_MBP_T24))
}))
ex_long[, `:=`(tp = factor(tp, levels = c("6h", "24h")), traj = factor(traj, levels = TRAJ_LEVELS),
               panel = factor(paste0(traj, ": ", gene_name), levels = unique(paste0(ex$traj, ": ", ex$gene_name)[order(ex$traj)])))]
pd <- position_dodge(width = 0.15)
p_f <- ggplot(ex_long, aes(tp, pm, colour = trt, group = trt)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey60") +
  geom_line(linewidth = 0.7, position = pd) +
  geom_errorbar(aes(ymin = pm - 1.96 * sd, ymax = pm + 1.96 * sd), width = 0.12, linewidth = 0.4, position = pd) +
  geom_point(data = ex_long[lfsr < L], aes(fill = trt), shape = 21, colour = "black", stroke = 0.3, size = 2, position = pd) +
  geom_point(data = ex_long[lfsr >= L], shape = 21, fill = "white", stroke = 0.7, size = 1.8, position = pd) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = COL_TRT, name = NULL) +
  scale_fill_manual(values = COL_TRT, guide = "none") +
  labs(x = NULL, y = "eQTL effect (mashr PM \u00B1 95% CrI)",
       caption = "Filled: LFSR < 0.05; open: not significant") +
  box_theme + theme(legend.position = "top", strip.text = element_text(face = "bold.italic"),
                    plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
save_fig(p_f, "f_RxT_trajectory_examples", width = FIG_WIDTH, height = 2.3, dir = OUT_DIR)
fwrite(ex[, .(traj, gene_name, variant_gene, d6, d24, z_rxt)], file.path(OUT_DIR, "f_example_genes.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# g. ENRICHMENT FOREST (context eGenes among DEGs; RxT by DEG temporal class)
# ══════════════════════════════════════════════════════════════════════════════

deg <- merged[, .(gene = gene_clean, is_DEG = (lfsr_T6 < L) | (lfsr_T24 < L),
                  temporal_class = as.character(temporal_class))]
deg[temporal_class == "Reversed", temporal_class := "Opposite"]
uni_all <- deg[gene %in% G$egene_any]                       # eGenes tested for DE
uni_all[, `:=`(ctx = gene %in% union(G$resp_any, G$rxt), rxt = gene %in% G$rxt)]   # context = RxT ∪ response
uni_deg <- uni_all[is_DEG == TRUE & temporal_class %in% c("Sustained", "Transient", "Delayed", "Opposite")]

fisher_row <- function(x, y, label, section) {
  a1 <- sum(x & y); b1 <- sum(x & !y); c1 <- sum(!x & y); d1 <- sum(!x & !y)
  ft <- fisher.test(matrix(c(a1, b1, c1, d1), 2, byrow = TRUE))
  data.table(section = section, label = label, a = a1, b = b1, c = c1, d = d1,
             OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value)
}
gtab <- rbind(
  fisher_row(uni_all$ctx, uni_all$is_DEG %in% TRUE, "Context eGenes vs DEGs", "All DEGs"),
  rbindlist(lapply(c("Sustained", "Transient", "Delayed", "Opposite"), function(cl)
    fisher_row(uni_deg$rxt, uni_deg$temporal_class == cl, cl, "RxT eGenes, by DEG temporal class"))))
cat("\nEnrichment (Fisher, unadjusted p):\n")
print(gtab[, .(section, label, a, b, c, d, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 3))])
fwrite(gtab, file.path(OUT_DIR, "g_enrichment_forest.txt"), sep = "\t")

LMAX <- 4
gp <- copy(gtab)
gp[, `:=`(lor = pmin(pmax(log2(OR), -LMAX), LMAX), llo = pmin(pmax(log2(lo), -LMAX), LMAX),
          lhi = pmin(pmax(log2(hi), -LMAX), LMAX),
          stars = fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = ""))]
gp[, lab_p := fifelse(stars != "", paste0(stars, "  p = ", formatC(p, format = "g", digits = 2)), "")]
# Section headers name the comparison once; rows are the sets / categories
gp[label == "Context eGenes vs DEGs", label := "All DEGs"]
gp[, label := factor(label, levels = rev(c("All DEGs", "Sustained", "Transient", "Delayed", "Opposite")))]
SEC_LAB <- c("All DEGs" = "Context eGenes \u2229 DEGs",
             "RxT eGenes, by DEG temporal class" = "RxT eGenes \u2229\ntemporal class\n(among DEGs)")
gp[, section := factor(SEC_LAB[section], levels = SEC_LAB)]
p_g <- ggplot(gp, aes(lor, label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
  geom_errorbar(aes(xmin = llo, xmax = lhi), width = 0.2, linewidth = 0.5, orientation = "y") +
  geom_point(size = 2.2) +
  geom_text(aes(x = LMAX + 0.3, label = lab_p), hjust = 0, size = (FONT_SIZE_PT - 0.5) / .pt, family = FONT_FAMILY) +
  facet_grid(section ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(-LMAX, LMAX + 3), breaks = seq(-LMAX, LMAX, 2)) +
  labs(x = "\u2190 Depleted      log2 odds ratio (95% CI)      Enriched \u2192", y = NULL) +
  coord_cartesian(clip = "off") +
  bar_theme + theme(strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = FONT_SIZE_PT - 0.5))
save_fig(p_g, "g_enrichment_forest", width = 3.8, height = 2.2, dir = OUT_DIR)

cat("\nPanels saved to:", OUT_DIR, "\n")
