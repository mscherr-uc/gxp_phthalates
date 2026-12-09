#!/usr/bin/env Rscript
################################################################################
# fig_SMR_directionality.R
# Direction of effect for SMR genes, following Findley et al. 2019 (Genetics
# 213:651), Figures 4 and 6.
#
# TWAS direction (baseline reference, as GTEx in the paper):
#   z_TWAS = z_GWAS(ALT) × sign(β_eQTL in vehicle control at timepoint tp)
#   > 0: increased expression ↔ higher BP. Requires exact GWAS SNP and a
#   significant control eQTL (LFSR < 0.05). Genes whose eQTL is significant
#   only under MBP have no baseline direction ("MBP-induced eQTL") and are
#   reported separately.
#
# Fig. 4 analogue — risk from treatment (SMR hits that are DEGs at tp):
#   concordant = sign(MBP log2FC_tp) == sign(z_TWAS)
#                (MBP moves expression in the BP-raising direction → amplifies risk)
#   discordant = MBP buffers risk. Reported as counts (+ binomial, descriptive).
#
# Fig. 6 analogue — genetic modulation (context SMR hits, DEGs at tp, baseline
# direction defined):
#   reQTL effect     Δ_tp   = β_MBP,tp − β_Ctrl,tp   (mashr PM, per ALT)
#   risk-polarized   Δ_risk = Δ_tp × sign(z_GWAS)
#   risk from treatment   = z_TWAS × sign(log2FC_tp)
#   genetic modulation    = Δ_risk × sign(log2FC_tp)
#   Group 1 (+,+) harmful, risk allele amplifies   Group 2 (+,−) harmful, buffers
#   Group 3 (−,−) protective, buffers              Group 4 (−,+) protective, amplifies
#
# Higher/lower BP counts use a gene-level baseline direction: the control
# eQTL (6h or 24h) with the smaller LFSR.
#
# Input: SMR_eGene_directionality_table.txt (save_SMR_directionality_table.R)
# Requires: source("00_config_and_load.R"); ggrepel
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
# Trait set for this run (names must match the SMR results exactly). Run the BP
# and thrombosis/CAD sets separately; each gets its own output folder.
RUN_LABEL  <- "thrombosis_CAD"                      # e.g. "BP"
TRAITS     <- c("VTE", "DVT", "CAD", "thrombosis")    # e.g. c("SBP", "DBP", "PP")
# Display labels for figure panels (names = trait names in the SMR results)
TRAIT_LABEL <- c(VTE = "VTE (Cell Genomics)", DVT = "DVT (Science)",
                 thrombosis = "VTE (Science)", CAD = "CAD",
                 SBP = "SBP", DBP = "DBP", PP = "PP")
trait_lab <- function(x) ifelse(x %in% names(TRAIT_LABEL), TRAIT_LABEL[x], x)
OUT_DIR    <- file.path(FIG_DIR, "Response-SMR", "directionality", RUN_LABEL)
SMR_ADJUST <- "bonferroni"   # "BH" or "bonferroni"
L          <- 0.05
TPS        <- c(T6 = "6h", T24 = "24h")
COL_TP     <- c("6h" = OI$blue, "24h" = OI$skyblue)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

dt <- fread(file.path(SMR_DIR, "SMR_eGene_directionality_table.txt"))
dt[, ctx := egene_status %in% c("RxT eGene", "Response eGene")]
avail <- sub("^smr_bonf_", "", grep("^smr_bonf_", names(dt), value = TRUE))
if (length(setdiff(TRAITS, avail)))
  stop("Traits not in the directionality table: ", paste(setdiff(TRAITS, avail), collapse = ", "),
       "\n  Available: ", paste(avail, collapse = ", "),
       "\n  Re-run save_SMR_directionality_table.R if new traits are missing.")
smr_col <- if (SMR_ADJUST == "BH") "smr_BH_" else "smr_bonf_"

# ── Long table: SMR hit × trait × timepoint (exact GWAS only) ───────────────
long <- rbindlist(lapply(TRAITS, function(tr) rbindlist(lapply(names(TPS), function(tp) {
  d <- dt[get(paste0(smr_col, tr)) %in% TRUE]
  d[, .(gene_clean, symbol, variant_id, egene_status, ctx, temporal_class,
        trait = tr, timepoint = TPS[[tp]],
        gwas_status = get(paste0("gwas_status_", tr)),
        gwas_z      = get(paste0("gwas_z_", tr)),
        b_ctrl = get(paste0("beta_EtOH_", tp)), l_ctrl = get(paste0("lfsr_EtOH_", tp)),
        b_mbp  = get(paste0("beta_MBP_", tp)),  l_mbp  = get(paste0("lfsr_MBP_", tp)),
        lfc    = get(paste0("log2FC_", TPS[[tp]])),
        deg_tp = get(paste0("lfsr_DE_", TPS[[tp]])) < L)]
}))))
long[, `:=`(trait = factor(trait, levels = TRAITS), timepoint = factor(timepoint, levels = TPS))]
long[, baseline := fcase(gwas_status != "exact",        "Proxy instrument",
                         l_ctrl < L,                    "Baseline eQTL",
                         l_mbp  < L,                    "MBP-induced eQTL",
                         default =                      "No eQTL at timepoint")]
long[baseline == "Baseline eQTL", z_twas := gwas_z * sign(b_ctrl)]
long[, deg_tp := deg_tp %in% TRUE]

cat(sprintf("SMR hits (%s) — instrument status at each timepoint:\n", SMR_ADJUST))
print(dcast(long[, .N, by = .(trait, timepoint, baseline)], trait + timepoint ~ baseline,
            value.var = "N", fill = 0))

# ══════════════════════════════════════════════════════════════════════════════
# Higher / lower BP (gene-level baseline direction)
# ══════════════════════════════════════════════════════════════════════════════

hl <- rbindlist(lapply(TRAITS, function(tr) {
  d <- dt[get(paste0(smr_col, tr)) %in% TRUE]
  d[, `:=`(gs = get(paste0("gwas_status_", tr)), z = get(paste0("gwas_z_", tr)))]
  d[, best_ctrl := fifelse(lfsr_EtOH_T6 <= lfsr_EtOH_T24, "T6", "T24")]
  d[, `:=`(b_ref = fifelse(best_ctrl == "T6", beta_EtOH_T6, beta_EtOH_T24),
           l_ref = pmin(lfsr_EtOH_T6, lfsr_EtOH_T24),
           mbp_sig = pmin(lfsr_MBP_T6, lfsr_MBP_T24) < L)]
  d[, cls := fcase(gs != "exact", "Proxy (not interpreted)",
                   l_ref < L & z * sign(b_ref) > 0, "Higher BP",
                   l_ref < L & z * sign(b_ref) < 0, "Lower BP",
                   mbp_sig, "MBP-induced eQTL (no baseline direction)",
                   default = "No significant eQTL in Ctrl or MBP")]
  d[, .N, by = cls][, trait := tr]
}))
hl_w <- dcast(hl, trait ~ cls, value.var = "N", fill = 0)
cat("\nDirection of SMR genes (baseline = control eQTL, 6h or 24h with smaller LFSR):\n"); print(hl_w)
fwrite(hl_w, file.path(OUT_DIR, "SMR_direction_higher_lower_baseline.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# Fig. 4 analogue — risk from treatment
# ══════════════════════════════════════════════════════════════════════════════

f4 <- long[baseline == "Baseline eQTL" & deg_tp == TRUE & !is.na(lfc)]
f4[, concordant := sign(lfc) == sign(z_twas)]
f4_tab <- f4[, .(n = .N, concordant = sum(concordant), discordant = sum(!concordant),
                 pct_concordant = round(100 * mean(concordant), 1),
                 binom_p = signif(binom.test(sum(concordant), .N)$p.value, 3)),
             by = .(trait, timepoint)][order(timepoint, trait)]
f4_ctx <- f4[, .(n = .N, concordant = sum(concordant), discordant = sum(!concordant)),
             by = .(trait, timepoint, context = fifelse(ctx, "Context", "Non-context"))][order(timepoint, trait, context)]
cat("\nFig. 4 analogue — SMR DEGs, MBP effect vs baseline TWAS direction:\n"); print(f4_tab)
cat("\n  split by context:\n"); print(f4_ctx)
fwrite(f4_tab, file.path(OUT_DIR, "Fig4_concordance_counts.txt"), sep = "\t")
fwrite(f4_ctx, file.path(OUT_DIR, "Fig4_concordance_counts_by_context.txt"), sep = "\t")

p4 <- ggplot(f4, aes(x = lfc, y = z_twas, fill = timepoint)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_point(shape = 21, colour = "grey25", stroke = 0.2, size = 1.4, alpha = 0.85) +
  facet_wrap(~ trait, nrow = 1, labeller = as_labeller(trait_lab)) +
  scale_fill_manual(values = COL_TP, name = NULL) +
  labs(x = expression("MBP "*log[2]*"FC"), y = "TWAS z (baseline control eQTL)",
       caption = "Upper-right / lower-left: concordant (MBP amplifies BP risk)") +
  NATURE_THEME +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "top", plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
save_fig(p4, paste0("Fig4_analogue_lfc_vs_twas_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

# ── Concordant / discordant count table (as in Findley et al. Fig. 4C) ──────
tab <- copy(f4_tab)[order(match(trait, TRAITS), timepoint)]
tab[, `:=`(row = .I, Trait = as.character(trait), Time = as.character(timepoint))]
cols <- data.table(col = c("Trait", "Time", "Concordant", "Discordant"), x = c(1, 2, 3.2, 4.5))
cells <- rbindlist(list(
  tab[, .(row, col = "Trait", lab = Trait)], tab[, .(row, col = "Time", lab = Time)],
  tab[, .(row, col = "Concordant", lab = as.character(concordant))],
  tab[, .(row, col = "Discordant", lab = as.character(discordant))]))
cells <- merge(cells, cols, by = "col")
n_row <- nrow(tab)

p_tab <- ggplot() +
  annotate("rect", xmin = 0.4, xmax = 5.2, ymin = 0.5, ymax = 1.5, fill = "black") +       # header
  annotate("rect", xmin = 0.4, xmax = 5.2,
           ymin = seq(1.5, by = 1, length.out = n_row)[c(TRUE, FALSE)],
           ymax = seq(2.5, by = 1, length.out = n_row)[c(TRUE, FALSE)], fill = "grey92") +  # zebra rows
  geom_text(data = cols, aes(x = x, y = 1, label = col), colour = "white", fontface = "bold",
            size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
  geom_text(data = cells, aes(x = x, y = row + 1, label = lab),
            size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
  scale_y_reverse() +
  coord_cartesian(xlim = c(0.4, 5.2), expand = FALSE, clip = "off") +
  theme_void()

p4c <- (p4 | p_tab) + plot_layout(widths = c(3.2, 1.1))
save_fig(p4c, paste0("Fig4_analogue_with_counts_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# Fig. 6 analogue — genetic modulation (context SMR DEGs)
# ══════════════════════════════════════════════════════════════════════════════

f6 <- long[ctx == TRUE & baseline == "Baseline eQTL" & deg_tp == TRUE & !is.na(lfc)]
f6[, delta      := b_mbp - b_ctrl]
f6[, delta_risk := delta * sign(gwas_z)]
f6[, `:=`(risk_from_treatment = z_twas * sign(lfc),
          genetic_modulation  = delta_risk * sign(lfc))]
f6[, group := fcase(risk_from_treatment > 0 & genetic_modulation > 0, "Group 1",
                    risk_from_treatment > 0 & genetic_modulation < 0, "Group 2",
                    risk_from_treatment < 0 & genetic_modulation < 0, "Group 3",
                    risk_from_treatment < 0 & genetic_modulation > 0, "Group 4")]
cat("\nFig. 6 analogue — context SMR DEGs by group:\n")
print(dcast(f6[, .N, by = .(trait, timepoint, group)], trait + timepoint ~ group, value.var = "N", fill = 0))
fwrite(f6[order(trait, timepoint, group),
          .(trait, timepoint, symbol, variant_id, egene_status, temporal_class, gwas_z, b_ctrl, b_mbp,
            delta, delta_risk, lfc, z_twas, risk_from_treatment, genetic_modulation, group)],
       file.path(OUT_DIR, "Fig6_genetic_modulation_genes.txt"), sep = "\t")

# Genes without a baseline direction (reported, not placed on the axes)
mi <- long[ctx == TRUE & baseline == "MBP-induced eQTL"]
cat(sprintf("\nContext SMR hits with an MBP-induced eQTL (no baseline direction): %d gene × trait × timepoint\n",
            nrow(mi)))
fwrite(mi, file.path(OUT_DIR, "context_SMR_MBP_induced_eQTL.txt"), sep = "\t")

if (nrow(f6)) {
  qlab <- data.table(x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
                     hj = c(1.1, -0.1, -0.1, 1.1), vj = c(1.4, 1.4, -0.5, -0.5),
                     lab = c("Group 1", "Group 4", "Group 3", "Group 2"))
  p6 <- ggplot(f6, aes(risk_from_treatment, genetic_modulation)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_text(data = qlab, aes(x = x, y = y, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, colour = "grey45", fontface = "bold") +
    geom_point(aes(fill = timepoint), shape = 21, colour = "black", stroke = 0.3, size = 2) +
    geom_text_repel(aes(label = symbol), size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY,
                    fontface = "italic", segment.size = 0.2, min.segment.length = 0,
                    box.padding = 0.3, max.overlaps = Inf, seed = 42) +
    facet_wrap(~ trait, nrow = 1, labeller = as_labeller(trait_lab)) +
    scale_fill_manual(values = COL_TP, name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = "Risk from treatment (TWAS z \u00D7 sign MBP log2FC)",
         y = "Genetic modulation (risk-allele \u0394 \u00D7 sign MBP log2FC)",
         caption = "Group 1: harmful, risk allele amplifies; 2: harmful, buffers; 3: protective, buffers; 4: protective, amplifies") +
    NATURE_THEME +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "top", plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
  save_fig(p6, paste0("Fig6_analogue_genetic_modulation_", SMR_ADJUST), width = FIG_WIDTH, height = 3.2, dir = OUT_DIR)
}

# ── Fig. 6 analogue WITHOUT requiring a significant control eQTL ─────────────
#    Same SNPs and values; TWAS direction still z_GWAS × sign(β_Ctrl,tp), but
#    β_Ctrl may be non-significant. Hollow points = control eQTL LFSR ≥ 0.05
#    (direction rests on a weak baseline effect; interpret with caution).
f6b <- long[ctx == TRUE & gwas_status == "exact" & deg_tp == TRUE & !is.na(lfc) & !is.na(b_ctrl)]
f6b[, `:=`(z_twas_any = gwas_z * sign(b_ctrl),
           delta      = b_mbp - b_ctrl)]
f6b[, delta_risk := delta * sign(gwas_z)]
f6b[, `:=`(risk_from_treatment = z_twas_any * sign(lfc),
           genetic_modulation  = delta_risk * sign(lfc),
           ctrl_sig = factor(fifelse(l_ctrl < L, "Control eQTL significant", "Control eQTL not significant"),
                             levels = c("Control eQTL significant", "Control eQTL not significant")))]
f6b[, group := fcase(risk_from_treatment > 0 & genetic_modulation > 0, "Group 1",
                     risk_from_treatment > 0 & genetic_modulation < 0, "Group 2",
                     risk_from_treatment < 0 & genetic_modulation < 0, "Group 3",
                     risk_from_treatment < 0 & genetic_modulation > 0, "Group 4")]
cat("\nFig. 6 analogue without control-significance filter — groups (all / control-significant):\n")
print(dcast(f6b[, .N, by = .(trait, timepoint, group)], trait + timepoint ~ group, value.var = "N", fill = 0))
cat(sprintf("Points: %d total | %d with non-significant control eQTL (hollow)\n",
            nrow(f6b), f6b[l_ctrl >= L, .N]))
fwrite(f6b[order(trait, timepoint, group),
           .(trait, timepoint, symbol, variant_id, egene_status, temporal_class, gwas_z,
             b_ctrl, l_ctrl, b_mbp, l_mbp, delta, delta_risk, lfc, z_twas_any,
             risk_from_treatment, genetic_modulation, group, ctrl_sig)],
       file.path(OUT_DIR, "Fig6_genetic_modulation_genes_noCtrlFilter.txt"), sep = "\t")

if (nrow(f6b)) {
  qlab <- data.table(x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
                     hj = c(1.1, -0.1, -0.1, 1.1), vj = c(1.4, 1.4, -0.5, -0.5),
                     lab = c("Group 1", "Group 4", "Group 3", "Group 2"))
  p6b <- ggplot(f6b, aes(risk_from_treatment, genetic_modulation)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_text(data = qlab, aes(x = x, y = y, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, colour = "grey45", fontface = "bold") +
    geom_point(aes(colour = timepoint, shape = ctrl_sig), fill = "white", size = 2, stroke = 0.6) +
    geom_point(data = f6b[l_ctrl < L], aes(fill = timepoint), shape = 21, colour = "black",
               size = 2, stroke = 0.3) +
    geom_text_repel(aes(label = symbol), size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY,
                    fontface = "italic", segment.size = 0.2, min.segment.length = 0,
                    box.padding = 0.3, max.overlaps = Inf, seed = 42) +
    facet_wrap(~ trait, nrow = 1, labeller = as_labeller(trait_lab)) +
    scale_colour_manual(values = COL_TP, name = NULL) +
    scale_fill_manual(values = COL_TP, guide = "none") +
    scale_shape_manual(values = c("Control eQTL significant" = 21, "Control eQTL not significant" = 21),
                       name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = "Risk from treatment (TWAS z \u00D7 sign MBP log2FC)",
         y = "Genetic modulation (risk-allele \u0394 \u00D7 sign MBP log2FC)",
         caption = "Filled: control eQTL LFSR < 0.05; hollow: not significant (baseline direction uncertain)") +
    NATURE_THEME +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "top", plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40")) +
    guides(colour = guide_legend(override.aes = list(shape = 21, fill = COL_TP, colour = "black")),
           shape = "none")
  save_fig(p6b, paste0("Fig6_analogue_genetic_modulation_noCtrlFilter_", SMR_ADJUST),
           width = FIG_WIDTH, height = 3.4, dir = OUT_DIR)
}

# ══════════════════════════════════════════════════════════════════════════════
# KEATON-REFERENCE VERSION (closest to Findley et al.: TWAS direction from an
# external, treatment-independent GTEx artery TWAS)
#   z_ref  = Keaton GTEx TWAS z for the same gene × trait, most significant
#            row among KEATON_TISSUES (default: artery tissues)
#   Fig. 4 analogue: concordant = sign(MBP log2FC) == sign(z_ref)
#   Fig. 6 analogue: x = z_ref × sign(log2FC); y = Δ_risk × sign(log2FC)
#            (Δ_risk = (β_MBP − β_Ctrl) × sign(z_GWAS) at our SMR instrument,
#             so the instrument must be exactly matched in the GWAS)
# ══════════════════════════════════════════════════════════════════════════════

KEATON_FILE    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Keaton_supp18.txt"
KEATON_TISSUES <- "^Artery"       # regex; use "." for all tissues

kt <- fread(KEATON_FILE, na.strings = c("-", "NA", ""))
setnames(kt, c("Tissue", "Gene", "Trait", "Z-score", "P-value"), c("k_tissue", "k_symbol", "trait", "k_z", "k_p"))
kt[, `:=`(k_z = as.numeric(k_z), k_p = as.numeric(k_p))]
kt <- kt[!is.na(k_z) & trait %in% TRAITS]
sym_map <- unique(data.table(gene_clean = names(ID2NAME), k_symbol = unname(ID2NAME)))[!is.na(k_symbol)]
kt <- merge(kt, sym_map, by = "k_symbol", allow.cartesian = TRUE)
cat("\nKeaton tissues available:", paste(unique(kt$k_tissue), collapse = ", "), "\n")

k_best <- function(tissue_regex) {
  k <- kt[grepl(tissue_regex, k_tissue)]
  setorder(k, gene_clean, trait, k_p)
  k[, .(z_ref = k_z[1], ref_tissue = k_tissue[1], n_rows = .N,
        ref_sign_consistent = uniqueN(sign(k_z)) == 1), by = .(gene_clean, trait)]
}
if (nrow(kt) == 0) {
  cat("No Keaton GTEx TWAS results for these traits (Keaton covers SBP / DBP / PP only) — Keaton sections will be empty\n")
  kb_art <- kb_any <- data.table(gene_clean = character(), trait = character(), z_ref = numeric(),
                                 ref_tissue = character(), n_rows = integer(), ref_sign_consistent = logical())
} else {
  kb_art <- k_best(KEATON_TISSUES)
  kb_any <- k_best(".")
}

# ── How many SMR genes can be matched? ───────────────────────────────────────
gene_trait <- unique(long[, .(gene_clean, trait = as.character(trait), ctx, gwas_status)])
match_tab <- gene_trait[, .(SMR_hits          = .N,
                            in_Keaton_artery  = sum(paste(gene_clean, trait) %in% kb_art[, paste(gene_clean, trait)]),
                            in_Keaton_any     = sum(paste(gene_clean, trait) %in% kb_any[, paste(gene_clean, trait)])),
                        by = .(trait, context = fifelse(ctx, "Context", "Non-context"))][order(trait, context)]
cat("\nSMR hits (", SMR_ADJUST, ") matched to Keaton GTEx TWAS (same trait):\n", sep = ""); print(match_tab)
deg_match <- long[deg_tp == TRUE, .(SMR_DEGs = .N,
                                    in_Keaton_artery = sum(paste(gene_clean, trait) %in% kb_art[, paste(gene_clean, trait)])),
                  by = .(trait, timepoint, context = fifelse(ctx, "Context", "Non-context"))][order(trait, timepoint, context)]
cat("\nSMR DEGs at each timepoint matched to Keaton artery TWAS:\n"); print(deg_match)
fwrite(match_tab, file.path(OUT_DIR, "Keaton_match_SMR_hits.txt"), sep = "\t")
fwrite(deg_match, file.path(OUT_DIR, "Keaton_match_SMR_DEGs.txt"), sep = "\t")

kl <- merge(long[, `:=`(trait_chr = as.character(trait))], kb_art,
            by.x = c("gene_clean", "trait_chr"), by.y = c("gene_clean", "trait"))

# ── Fig. 4 analogue with Keaton reference ───────────────────────────────────
k4 <- kl[deg_tp == TRUE & !is.na(lfc)]
k4[, concordant := sign(lfc) == sign(z_ref)]
k4_tab <- k4[, .(n = .N, concordant = sum(concordant), discordant = sum(!concordant),
                 pct_concordant = round(100 * mean(concordant), 1),
                 binom_p = signif(binom.test(sum(concordant), .N)$p.value, 3)),
             by = .(trait, timepoint)][order(timepoint, trait)]
cat("\nFig. 4 analogue (Keaton artery reference) — SMR DEGs:\n"); print(k4_tab)
fwrite(k4_tab, file.path(OUT_DIR, "Fig4_Keaton_concordance_counts.txt"), sep = "\t")
# Agreement of Keaton direction with our baseline (control) direction
agree <- kl[gwas_status == "exact" & l_ctrl < L, .(n = .N,
            pct_same_sign = round(100 * mean(sign(z_ref) == sign(gwas_z * sign(b_ctrl))), 1)), by = trait]
cat("\nKeaton artery TWAS direction vs our control-eQTL direction (exact, control-significant):\n"); print(agree)

if (nrow(k4)) {
  pk4 <- ggplot(k4, aes(x = lfc, y = z_ref, fill = timepoint)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_point(shape = 21, colour = "grey25", stroke = 0.2, size = 1.6, alpha = 0.9) +
    facet_wrap(~ trait, nrow = 1, labeller = as_labeller(trait_lab)) +
    scale_fill_manual(values = COL_TP, name = NULL) +
    labs(x = expression("MBP "*log[2]*"FC"), y = "GTEx artery TWAS z (Keaton et al.)",
         caption = "Upper-right / lower-left: MBP shifts expression in the BP-raising direction") +
    NATURE_THEME +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "top", plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"))
  save_fig(pk4, paste0("Fig4_analogue_Keaton_", SMR_ADJUST), width = FIG_WIDTH, height = 2.8, dir = OUT_DIR)
}

# ── Fig. 6 analogue with Keaton reference (context SMR DEGs, exact instruments) ──
k6 <- kl[ctx == TRUE & gwas_status == "exact" & deg_tp == TRUE & !is.na(lfc)]
k6[, `:=`(delta = b_mbp - b_ctrl)]
k6[, delta_risk := delta * sign(gwas_z)]
k6[, `:=`(risk_from_treatment = z_ref * sign(lfc),
          genetic_modulation  = delta_risk * sign(lfc))]
k6[, group := fcase(risk_from_treatment > 0 & genetic_modulation > 0, "Group 1",
                    risk_from_treatment > 0 & genetic_modulation < 0, "Group 2",
                    risk_from_treatment < 0 & genetic_modulation < 0, "Group 3",
                    risk_from_treatment < 0 & genetic_modulation > 0, "Group 4")]
cat(sprintf("\nFig. 6 analogue (Keaton reference): %d context SMR DEG points (%d unique genes)\n",
            nrow(k6), uniqueN(k6$gene_clean)))
if (nrow(k6)) print(k6[, .(trait, timepoint, symbol, ref_tissue, z_ref, ref_sign_consistent,
                           delta_risk = round(delta_risk, 2), lfc = round(lfc, 3), group)])
fwrite(k6, file.path(OUT_DIR, "Fig6_Keaton_genetic_modulation_genes.txt"), sep = "\t")

if (nrow(k6)) {
  qlab <- data.table(x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
                     hj = c(1.1, -0.1, -0.1, 1.1), vj = c(1.4, 1.4, -0.5, -0.5),
                     lab = c("Group 1", "Group 4", "Group 3", "Group 2"))
  pk6 <- ggplot(k6, aes(risk_from_treatment, genetic_modulation)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_text(data = qlab, aes(x = x, y = y, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, colour = "grey45", fontface = "bold") +
    geom_point(aes(fill = timepoint), shape = 21, colour = "black", stroke = 0.3, size = 2) +
    geom_text_repel(aes(label = symbol), size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY,
                    fontface = "italic", segment.size = 0.2, min.segment.length = 0,
                    box.padding = 0.3, max.overlaps = Inf, seed = 42) +
    facet_wrap(~ trait, nrow = 1, labeller = as_labeller(trait_lab)) +
    scale_fill_manual(values = COL_TP, name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = "Risk from treatment (GTEx artery TWAS z \u00D7 sign MBP log2FC)",
         y = "Genetic modulation (risk-allele \u0394 \u00D7 sign MBP log2FC)") +
    NATURE_THEME +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "top")
  save_fig(pk6, paste0("Fig6_analogue_Keaton_", SMR_ADJUST), width = FIG_WIDTH, height = 3.2, dir = OUT_DIR)
}

# ══════════════════════════════════════════════════════════════════════════════
# RISK-ALLELE MODULATION BY MBP — ALL CONTEXT SMR HITS (no DEG requirement)
#   Risk allele      = allele with positive GWAS z (ALT if z_GWAS > 0)
#   Δ_risk           = (β_MBP − β_Ctrl) × sign(z_GWAS)   [change in the risk
#                      allele's effect on expression under MBP, per timepoint]
#   TWAS direction   = control reference: z_GWAS × sign(β_Ctrl)
#                      Keaton reference:  GTEx artery TWAS z (independent)
#   Concordant       = sign(Δ_risk) == sign(TWAS): MBP shifts risk-allele
#                      carriers toward the BP-raising expression level (amplifies
#                      genetic risk); discordant = buffers.
#   NOTE: with the control reference, concordance ≡ MBP strengthens the
#   baseline eQTL (sign(β_Ctrl)·sign(Δ) > 0), i.e. it restates the eQTL
#   pattern. Only the Keaton reference gives an independent test.
# ══════════════════════════════════════════════════════════════════════════════

ra <- long[ctx == TRUE & gwas_status == "exact" & !is.na(b_ctrl) & !is.na(b_mbp)]
ra[, `:=`(delta = b_mbp - b_ctrl, z_twas_ctrl = gwas_z * sign(b_ctrl))]
ra[, delta_risk := delta * sign(gwas_z)]
ra[, eqtl_pattern := factor(fcase(sign(b_mbp) != sign(b_ctrl) & l_mbp < L & l_ctrl < L, "Reversed",
                                  l_ctrl < L & sign(b_mbp) != sign(b_ctrl),               "Lost",
                                  l_ctrl < L & abs(b_mbp) <  abs(b_ctrl),                 "Weakened",
                                  l_ctrl < L & abs(b_mbp) >= abs(b_ctrl),                 "Strengthened",
                                  l_mbp  < L,                                             "Gained under MBP",
                                  default =                                               "Weak in both"),
                            levels = c("Reversed", "Lost", "Weakened", "Strengthened",
                                       "Gained under MBP", "Weak in both"))]
ra[, ctrl_sig := l_ctrl < L]
ra[, conc_ctrl := sign(delta_risk) == sign(z_twas_ctrl)]

# RxT response-trajectory class of the instrument (Δ = β_MBP − β_Ctrl at 6h / 24h)
RESP_T <- 0.3
TRAJ_LEVELS <- c("Opposite", "Delayed", "Transient", "Magnitude change", "Response eGene (not RxT)")
classify_traj <- function(d6, d24, is_rxt) fcase(
  !is_rxt,                                        "Response eGene (not RxT)",
  abs(d6) <  RESP_T & abs(d24) >= RESP_T,         "Delayed",
  abs(d6) >= RESP_T & abs(d24) <  RESP_T,         "Transient",
  sign(d6) != sign(d24),                          "Opposite",
  default =                                       "Magnitude change")
traj <- dt[, .(gene_clean, rxt_traj = classify_traj(eqtl_delta_6h, eqtl_delta_24h, egene_status == "RxT eGene"))]
ra <- merge(ra, traj, by = "gene_clean", all.x = TRUE)
ra[, rxt_traj := factor(rxt_traj, levels = TRAJ_LEVELS)]
cat("\nRxT trajectory classes across ALL RxT eGenes (instrument Δ; check vs manuscript counts):\n")
print(traj[dt$egene_status == "RxT eGene", .N, by = rxt_traj][order(-N)])
ra <- merge(ra, kb_art[, .(gene_clean, trait_chr = trait, z_keaton = z_ref)],
            by = c("gene_clean", "trait_chr"), all.x = TRUE)
ra[, conc_keaton := fifelse(is.na(z_keaton), NA, sign(delta_risk) == sign(z_keaton))]

cat("\nRisk-allele modulation, all context SMR hits (exact instruments):\n")
ra_tab <- ra[, .(n = .N,
                 ctrl_ref_n = sum(ctrl_sig), ctrl_concordant = sum(conc_ctrl & ctrl_sig),
                 ctrl_discordant = sum(!conc_ctrl & ctrl_sig),
                 keaton_n = sum(!is.na(conc_keaton)), keaton_concordant = sum(conc_keaton, na.rm = TRUE),
                 keaton_discordant = sum(!conc_keaton, na.rm = TRUE)),
             by = .(trait, timepoint)][order(timepoint, trait)]
print(ra_tab)
cat("\nBy eQTL pattern (control reference):\n")
print(dcast(ra[, .N, by = .(timepoint, eqtl_pattern, conc = fifelse(conc_ctrl, "concordant", "discordant"))],
            timepoint + eqtl_pattern ~ conc, value.var = "N", fill = 0))
fwrite(ra_tab, file.path(OUT_DIR, "risk_allele_modulation_counts.txt"), sep = "\t")
fwrite(ra[order(trait, timepoint, symbol),
          .(trait, timepoint, symbol, variant_id, egene_status, gwas_z, b_ctrl, l_ctrl, b_mbp, l_mbp,
            delta, delta_risk, z_twas_ctrl, conc_ctrl, z_keaton, conc_keaton, eqtl_pattern, rxt_traj, deg_tp)],
       file.path(OUT_DIR, "risk_allele_modulation_genes.txt"), sep = "\t")

COL_PAT <- c("Reversed" = OI$vermil, "Lost" = OI$orange, "Weakened" = "#F0E442",
             "Strengthened" = OI$green, "Gained under MBP" = OI$blue, "Weak in both" = "grey70")
COL_TRAJ <- if (exists("COL_TEMPORAL") && all(c("Sustained", "Transient", "Delayed", "Reversed") %in% names(COL_TEMPORAL))) {
  c("Opposite" = COL_TEMPORAL[["Reversed"]], "Delayed" = COL_TEMPORAL[["Delayed"]],
    "Transient" = COL_TEMPORAL[["Transient"]], "Magnitude change" = COL_TEMPORAL[["Sustained"]])
} else c("Opposite" = "#CC79A7", "Delayed" = "#0072B2", "Transient" = "#D55E00", "Magnitude change" = "#F0E442")
COL_TRAJ <- c(COL_TRAJ, "Response eGene (not RxT)" = "grey75")
qtxt <- data.table(x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
                   hj = c(1.1, -0.1, -0.1, 1.1), vj = c(1.4, 1.4, -0.5, -0.5),
                   lab = c("Amplifies", "Buffers", "Amplifies", "Buffers"))

plot_ra <- function(d, xvar, xlab, fname, title) {
  if (!nrow(d)) return(invisible(NULL))
  p <- ggplot(d, aes(x = .data[[xvar]], y = delta_risk)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_text(data = qtxt, aes(x = x, y = y, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, colour = "grey45", fontface = "bold") +
    geom_point(aes(fill = rxt_traj, shape = ctrl_sig), colour = "black", stroke = 0.3, size = 1.9) +
    geom_text_repel(aes(label = symbol), size = (FONT_SIZE_PT - 1.5) / .pt, family = FONT_FAMILY,
                    fontface = "italic", segment.size = 0.15, min.segment.length = 0,
                    max.overlaps = 15, seed = 42) +
    facet_grid(timepoint ~ trait, labeller = labeller(trait = as_labeller(trait_lab))) +
    scale_fill_manual(values = COL_TRAJ, name = "RxT response trajectory", drop = TRUE) +
    scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 24),
                       labels = c(`TRUE` = "Control eQTL significant", `FALSE` = "Control eQTL not significant"),
                       name = NULL) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = xlab, y = "MBP effect on risk-allele expression (\u0394, risk allele)", title = title) +
    NATURE_THEME +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(size = FONT_SIZE_PT + 0.5, face = "bold"),
          legend.position = "right", legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt")) +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.5), order = 1),
           shape = guide_legend(override.aes = list(fill = "grey60", size = 2.5), order = 2))
  save_fig(p, fname, width = FIG_WIDTH, height = 4.6, dir = OUT_DIR)
}
plot_ra(ra, "z_twas_ctrl", "TWAS z (control eQTL reference)",
        paste0("risk_allele_modulation_ctrlRef_", SMR_ADJUST),
        "Context SMR hits: MBP effect on risk-allele expression vs TWAS direction (control reference)")
plot_ra(ra[!is.na(z_keaton)], "z_keaton", "GTEx artery TWAS z (Keaton et al.)",
        paste0("risk_allele_modulation_KeatonRef_", SMR_ADJUST),
        "Context SMR hits: MBP effect on risk-allele expression vs GTEx TWAS direction")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 6 — PAPER STYLE (Findley et al. 2019, Fig. 6B)
#   Points: context SMR hits (RxT / Response eGenes, our "reQTLs"), exact
#           instruments, each timepoint. DEG not required (paper uses only the
#           sign of the treatment logFC); set FIG6_REQUIRE_DE <- TRUE to restrict.
#   x = Risk from treatment  = TWAS z × sign(MBP log2FC)
#   y = Genetic modulation   = Δ_risk × sign(MBP log2FC),
#       Δ_risk = (β_MBP − β_Ctrl) × sign(z_GWAS)   (risk-allele polarized reQTL effect)
#   TWAS z: Keaton GTEx artery → Keaton any GTEx tissue → control eQTL (significant)
#           (shape shows the source; only the GTEx reference is independent of Δ)
# ══════════════════════════════════════════════════════════════════════════════

FIG6_REQUIRE_DE <- FALSE
FIG6_REF        <- "gtex_then_control"   # or "gtex_only", "control_only"

pf <- copy(long)[ctx == TRUE & gwas_status == "exact" & !is.na(lfc) & lfc != 0 &
                 !is.na(b_ctrl) & !is.na(b_mbp)]
if (FIG6_REQUIRE_DE) pf <- pf[deg_tp == TRUE]
pf[, trait_chr := as.character(trait)]
pf <- merge(pf, kb_art[, .(gene_clean, trait_chr = trait, z_art = z_ref)], by = c("gene_clean", "trait_chr"), all.x = TRUE)
pf <- merge(pf, kb_any[, .(gene_clean, trait_chr = trait, z_any = z_ref)], by = c("gene_clean", "trait_chr"), all.x = TRUE)
pf[, z_ctrl := fifelse(l_ctrl < L, gwas_z * sign(b_ctrl), NA_real_)]
pf[, z_gtex := fcoalesce(z_art, z_any)]
pf[, `:=`(z_ref = switch(FIG6_REF, gtex_then_control = fcoalesce(z_gtex, z_ctrl),
                         gtex_only = z_gtex, control_only = z_ctrl))]
pf[, ref_src := fifelse(!is.na(z_gtex) & FIG6_REF != "control_only", "GTEx TWAS (Keaton et al.)",
                        "Control eQTL (HUVEC)")]
pf <- pf[!is.na(z_ref)]
pf[, delta_risk := (b_mbp - b_ctrl) * sign(gwas_z)]
pf[, `:=`(risk_from_treatment = z_ref * sign(lfc),
          genetic_modulation  = delta_risk * sign(lfc))]
pf[, group := fcase(risk_from_treatment > 0 & genetic_modulation > 0, "Group 1",
                    risk_from_treatment > 0 & genetic_modulation < 0, "Group 2",
                    risk_from_treatment < 0 & genetic_modulation < 0, "Group 3",
                    risk_from_treatment < 0 & genetic_modulation > 0, "Group 4")]
cat(sprintf("\nFigure 6 (paper style): %d points, %d genes | reference: %s\n",
            nrow(pf), uniqueN(pf$gene_clean), paste(names(table(pf$ref_src)), table(pf$ref_src), collapse = "; ")))
print(dcast(pf[, .N, by = .(ref_src, group)], ref_src ~ group, value.var = "N", fill = 0))
fwrite(pf[order(trait, group, symbol),
          .(trait, timepoint, symbol, egene_status, ref_src, z_ref, lfc, deg_tp, b_ctrl, b_mbp, delta_risk,
            risk_from_treatment, genetic_modulation, group)],
       file.path(OUT_DIR, paste0("Fig6_paperStyle_genes_", SMR_ADJUST, ".txt")), sep = "\t")

plot_fig6 <- function(d, fname, title = NULL, split_ref = FALSE, de_encode = FALSE) {
  if (!nrow(d)) { cat("  No points for", fname, "\n"); return(invisible(NULL)) }
  d <- copy(d)
  d[, ref_src := factor(ref_src, levels = c("GTEx TWAS (Keaton et al.)", "Control eQTL (HUVEC)"))]
  byv <- if (split_ref) c("trait", "ref_src") else "trait"
  ext  <- d[, .(xm = max(abs(risk_from_treatment)) * 1.15, ym = max(abs(genetic_modulation)) * 1.15), by = byv]
  glab <- ext[, .(x = c(xm / 2, -xm / 2, -xm / 2, xm / 2), y = c(ym / 2, ym / 2, -ym / 2, -ym / 2),
                  lab = c("Group 1", "Group 4", "Group 3", "Group 2")), by = byv]
  rlab <- ext[, .(x = c(-xm, xm), y = -ym, lab = c("Low risk", "High risk"), hj = c(0, 1)), by = byv]
  lims <- ext[, .(x = c(-xm, xm), y = c(-ym, ym)), by = byv]
  fac <- if (split_ref)
    facet_grid(ref_src ~ trait, scales = "free",
               labeller = labeller(trait = as_labeller(trait_lab), ref_src = label_wrap_gen(14)))
  else facet_wrap(~ trait, nrow = 1, scales = "free", labeller = as_labeller(trait_lab))

  p <- ggplot(d, aes(risk_from_treatment, genetic_modulation)) +
    geom_blank(data = lims, aes(x = x, y = y), inherit.aes = FALSE) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_text(data = glab, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
              size = (FONT_SIZE_PT + 2) / .pt, family = FONT_FAMILY, colour = "grey35") +
    geom_text(data = rlab, aes(x = x, y = y, label = lab, hjust = hj), inherit.aes = FALSE, vjust = 0,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY, colour = "#C0392B") +
    { if (de_encode) list(
        # not DE at this timepoint: open point outlined in the timepoint colour
        geom_point(data = d[deg_tp != TRUE], aes(colour = timepoint), shape = 21, fill = "white",
                   stroke = 0.8, size = 2.2),
        # DE at this timepoint: filled
        geom_point(data = d[deg_tp == TRUE], aes(fill = timepoint), shape = 21, colour = "black",
                   stroke = 0.3, size = 2.4))
      else geom_point(aes(fill = timepoint), shape = 21, colour = "black", stroke = 0.3, size = 2.2) } +
    geom_label_repel(aes(label = symbol, colour = timepoint), fill = "white", size = (FONT_SIZE_PT - 1) / .pt,
                     family = FONT_FAMILY, label.size = 0.25, label.padding = unit(0.12, "lines"),
                     box.padding = 0.3, segment.size = 0.2, min.segment.length = 0,
                     max.overlaps = Inf, seed = 42, show.legend = FALSE) +
    fac +
    scale_fill_manual(values = COL_TP, name = "Timepoint") +
    scale_colour_manual(values = COL_TP, guide = "none") +
    labs(x = "Risk from treatment", y = "Genetic modulation", title = title,
         caption = paste(c("Risk from treatment = TWAS z \u00D7 sign(MBP log2FC); positive = MBP amplifies risk.",
                           "Genetic modulation = risk-allele reQTL effect \u00D7 sign(MBP log2FC); positive = risk allele amplifies the MBP effect.",
                           if (de_encode) paste("Filled: DEG at that timepoint (mashr LFSR < 0.05). Open: not DE \u2014 only Groups 1/3 vs 2/4",
                                                "(risk allele increases vs decreases risk under MBP) is interpretable.")),
                         collapse = "\n")) +
    NATURE_THEME +
    theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
          strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(size = FONT_SIZE_PT + 0.5, face = "bold"),
          legend.position = "right", legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt"),
          plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40", hjust = 0)) +
    guides(fill = guide_legend(override.aes = list(size = 2.5)))
  n_rows <- if (split_ref) uniqueN(d$ref_src) else 1
  save_fig(p, fname, width = FIG_WIDTH, height = 0.9 + 2.5 * n_rows, dir = OUT_DIR)
}

# Option A — context DEGs only (all four groups interpretable)
pfA <- pf[deg_tp == TRUE]
cat(sprintf("\nFig 6 option A (context DEGs only): %d points | option B (all, DE marked): %d points (%d DE)\n",
            nrow(pfA), nrow(pf), pf[deg_tp == TRUE, .N]))
plot_fig6(pfA[ref_src == "GTEx TWAS (Keaton et al.)"], paste0("Fig6_paperStyle_GTExRef_DEonly_", SMR_ADJUST),
          "Context DEGs \u2014 TWAS direction from GTEx artery (Keaton et al.)")
plot_fig6(pfA[ref_src == "Control eQTL (HUVEC)"], paste0("Fig6_paperStyle_ControlRef_DEonly_", SMR_ADJUST),
          "Context DEGs \u2014 TWAS direction from HUVEC control eQTL")
plot_fig6(pfA, paste0("Fig6_paperStyle_splitRef_DEonly_", SMR_ADJUST), split_ref = TRUE)

# Option B — all context SMR hits, DE status encoded (filled = DE, open = not DE)
plot_fig6(pf[ref_src == "GTEx TWAS (Keaton et al.)"], paste0("Fig6_paperStyle_GTExRef_DEmarked_", SMR_ADJUST),
          "Context SMR hits \u2014 TWAS direction from GTEx artery (Keaton et al.)", de_encode = TRUE)
plot_fig6(pf[ref_src == "Control eQTL (HUVEC)"], paste0("Fig6_paperStyle_ControlRef_DEmarked_", SMR_ADJUST),
          "Context SMR hits \u2014 TWAS direction from HUVEC control eQTL", de_encode = TRUE)
plot_fig6(pf, paste0("Fig6_paperStyle_splitRef_DEmarked_", SMR_ADJUST), split_ref = TRUE, de_encode = TRUE)

cat("\nOutputs in:", OUT_DIR, "\n")
