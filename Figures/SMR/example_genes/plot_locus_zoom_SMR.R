#!/usr/bin/env Rscript
################################################################################
# plot_locus_zoom_SMR.R
# LocusZoom-style figure per gene (LFSR-selected SMR instruments).
#
# Left column (shared x-axis, window centred on the gene TSS):
#   GWAS −log10 p for SBP, DBP, PP (exact GWAS SNPs, hg38; no imputed proxies)
#   −log10(min mashr LFSR across the 4 conditions) for every eQTL of the gene,
#     coloured by eQTL context
#   Gene track (Gencode v31; protein-coding genes + the focal gene)
#   Dashed line = TSS; dotted line + diamond = selected SMR instrument
#   (GWAS panels: filled diamond = exact; open diamond = nearest-SNP proxy if imputed)
# Right column:
#   eQTL forest: mashr PM ± 95% CrI of the selected SNP in the 4 conditions
#   DEG forest:  mashr log2FC ± 95% CrI at 6h and 24h
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

# ── CONFIG ───────────────────────────────────────────────────────────────────
# Context SMR DEGs (RxT / Response eGenes that are SMR hits and DEGs)
TARGET_GENES <- c(
  # Response eGenes
  "CWF19L2", "FBXL19", "CREBBP", "WDR46", "DCP1A", "SCAND1", "COX14", "UNC119",
  "GPR137C", "SLC27A1", "PPP1R10", "DNAJA3", "C6orf136", "TEAD1",
  # RxT eGenes
  "TMEM87A", "CUEDC2", "DHX40", "HPS6", "ST7")

BASE      <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
SMR_DIR   <- file.path(BASE, "INTACT", "Response-SMR")
GWAS_DIR  <- file.path(BASE, "INTACT", "gwas")
GENCODE   <- "/wsu/home/groups/piquelab/data/gencode/Gencode_human/release_31/gencode.v31.annotation.gff3.gz"
OUT_DIR   <- file.path(FIG_DIR, "Response-SMR", "locus_zoom")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

TRAITS    <- c("SBP", "DBP", "PP")
CONDS     <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
COND_LAB  <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
WINDOW_KB <- 500            # ± around the TSS (expanded if the instrument lies outside)
CI_MULT   <- 1.96
L         <- 0.05
DELTA_THRESH <- 0.3; RXT_THRESH <- 0.5

CTX_LEVELS <- c("RxT", "Response & Time", "Response", "Time", "Significant (no context)", "Not significant")
COL_CTX <- c("RxT" = OI$vermil, "Response & Time" = OI$green, "Response" = OI$blue,
             "Time" = OI$purple, "Significant (no context)" = "grey45", "Not significant" = "grey85")
COL_SEL <- OI$vermil

# ── Shared resources ─────────────────────────────────────────────────────────
target_ids <- names(ID2NAME)[ID2NAME %in% TARGET_GENES]
missing <- setdiff(TARGET_GENES, ID2NAME[target_ids])
if (length(missing)) cat("Symbols not found:", paste(missing, collapse = ", "), "\n")

cat("Loading Gencode genes...\n")
anno <- fread(cmd = paste("zcat", GENCODE, "| grep -v '^#' | awk -F'\\t' '$3==\"gene\"'"),
              header = FALSE, sep = "\t",
              col.names = c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attr"))
anno[, `:=`(gene_base = sub("\\..*", "", sub("ID=([^;]+).*", "\\1", attr)),
            gene_name = sub(".*gene_name=([^;]+).*", "\\1", attr),
            gene_type = sub(".*gene_type=([^;]+).*", "\\1", attr),
            chr = sub("^chr", "", chr))]
anno <- anno[!grepl("PAR_Y", attr)]
anno[, tss := fifelse(strand == "+", start, end)]

cat("Loading mashr...\n")
lf  <- as.matrix(readRDS(PATHS$mash_lfsr))[, CONDS]
pmm <- as.matrix(readRDS(PATHS$mash_pm))[rownames(lf), CONDS]
sdm <- as.matrix(readRDS(PATHS$mash_sd))[rownames(lf), CONDS]
row_gene <- sub("\\..*", "", sub("_.*", "", rownames(lf)))
keep <- row_gene %in% target_ids
lf <- lf[keep, , drop = FALSE]; pmm <- pmm[keep, , drop = FALSE]; sdm <- sdm[keep, , drop = FALSE]
row_gene <- row_gene[keep]

sel <- fread(file.path(SMR_DIR, "SMR_lfsr_selected_SNPs.txt"))
sel[, gene_clean := sub("\\..*", "", gene_id)]

# GWAS (exact SNPs on hg38) for the chromosomes needed
need_chr <- unique(anno[gene_base %in% target_ids, chr])
gwas <- rbindlist(lapply(TRAITS, function(tr) {
  d <- fread(file.path(GWAS_DIR, paste0(tr, "_source_hg38.txt.gz")), select = c("id_b38", "pval"))
  d[, c("chr", "pos") := tstrsplit(id_b38, ":", keep = 1:2)]
  d <- d[chr %in% need_chr]
  d[, `:=`(pos = as.integer(pos), trait = tr)]
  d[, .(trait, chr, pos, id_b38, pval)]
}))

# ── Per-gene figure ──────────────────────────────────────────────────────────
classify_ctx <- function(P, Lf) {
  d6 <- P[, "MBP_T6"] - P[, "EtOH_T6"]; d24 <- P[, "MBP_T24"] - P[, "EtOH_T24"]
  tM <- P[, "MBP_T24"] - P[, "MBP_T6"]; tE <- P[, "EtOH_T24"] - P[, "EtOH_T6"]
  s6 <- Lf[, "MBP_T6"] < L | Lf[, "EtOH_T6"] < L; s24 <- Lf[, "MBP_T24"] < L | Lf[, "EtOH_T24"] < L
  sany <- apply(Lf < L, 1, any)
  resp <- (s6 & abs(d6) >= DELTA_THRESH) | (s24 & abs(d24) >= DELTA_THRESH)
  tim  <- ((Lf[, "MBP_T6"] < L | Lf[, "MBP_T24"] < L) & abs(tM) >= DELTA_THRESH) |
          ((Lf[, "EtOH_T6"] < L | Lf[, "EtOH_T24"] < L) & abs(tE) >= DELTA_THRESH)
  ns   <- !(s6 & abs(d6) < DELTA_THRESH) & !(s24 & abs(d24) < DELTA_THRESH)
  rxt  <- sany & ns & abs(d6 - d24) > RXT_THRESH
  fcase(rxt, "RxT", resp & tim, "Response & Time", resp, "Response", tim, "Time",
        sany, "Significant (no context)", default = "Not significant")
}

theme_lz <- NATURE_THEME +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2),
        plot.margin = margin(2, 5, 2, 5))

plot_gene <- function(gid) {
  sym <- ID2NAME[[gid]]
  ga  <- anno[gene_base == gid][1]
  if (is.na(ga$tss)) { cat("  No Gencode record for", sym, "\n"); return(NULL) }
  chr_g <- ga$chr; tss <- ga$tss

  rows <- which(row_gene == gid)
  if (length(rows) == 0) { cat("  No mashr eQTLs for", sym, "\n"); return(NULL) }
  P <- pmm[rows, , drop = FALSE]; S <- sdm[rows, , drop = FALSE]; Lf <- lf[rows, , drop = FALSE]
  ev <- data.table(variant = sub("^[^_]+_", "", rownames(P)), min_lfsr = apply(Lf, 1, min),
                   context = classify_ctx(P, Lf))
  ev[, pos := as.integer(tstrsplit(variant, ":", keep = 2)[[1]])]
  floor_l <- if (any(ev$min_lfsr > 0)) min(ev$min_lfsr[ev$min_lfsr > 0]) / 10 else 1e-16
  ev[, nlog := -log10(pmax(min_lfsr, floor_l))]
  ev[, context := factor(context, levels = CTX_LEVELS)]

  s_row <- sel[gene_clean == gid][1]
  sel_snp <- if (nrow(s_row) && !is.na(s_row$variant_id)) s_row$variant_id else NA_character_
  sel_pos <- if (!is.na(sel_snp)) as.integer(strsplit(sel_snp, ":")[[1]][2]) else NA_integer_

  half <- max(WINDOW_KB * 1e3, if (!is.na(sel_pos)) abs(sel_pos - tss) + 5e4 else 0)
  xmin <- tss - half; xmax <- tss + half
  xsc  <- scale_x_continuous(limits = c(xmin, xmax) / 1e6, expand = c(0, 0))
  vlines <- list(geom_vline(xintercept = tss / 1e6, linetype = "dashed", linewidth = 0.3, colour = "grey40"),
                 if (!is.na(sel_pos)) geom_vline(xintercept = sel_pos / 1e6, linetype = "dotted",
                                                 linewidth = 0.4, colour = COL_SEL))

  # GWAS panels (one per trait)
  gw_panels <- lapply(TRAITS, function(tr) {
    gd <- gwas[trait == tr & chr == chr_g & pos >= xmin & pos <= xmax]
    flip <- if (!is.na(sel_snp)) paste(strsplit(sel_snp, ":")[[1]][c(1, 2, 4, 3)], collapse = ":") else NA
    gs <- gd[id_b38 %in% c(sel_snp, flip)]                       # exact instrument
    status <- if (nrow(s_row)) s_row[[paste0("gwas_status_", tr)]] else NA
    proxy  <- if (nrow(s_row)) s_row[[paste0("gwas_proxy_", tr)]] else NA
    gp <- if (identical(status, "imputed") && !is.na(proxy)) gd[id_b38 == proxy] else gd[0]
    lab <- paste0(tr, "\n-log10 p", if (identical(status, "imputed")) "\n(proxy)" else "")
    ggplot(gd, aes(pos / 1e6, -log10(pval))) +
      vlines +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "red", linewidth = 0.3) +
      geom_point(colour = "#2166AC", size = 0.5, alpha = 0.6) +
      geom_point(data = gs, shape = 23, fill = COL_SEL, colour = "black", size = 2.2, stroke = 0.4) +
      geom_point(data = gp, shape = 23, fill = "white", colour = COL_SEL, size = 2.4, stroke = 0.7) +
      xsc + labs(y = lab) + theme_lz
  })

  # eQTL min-LFSR panel
  setorder(ev, -context)
  p_eq <- ggplot(ev, aes(pos / 1e6, nlog, fill = context)) +
    vlines +
    geom_hline(yintercept = -log10(L), linetype = "dashed", linewidth = 0.3) +
    geom_point(shape = 21, colour = "grey30", stroke = 0.15, size = 1.3, alpha = 0.9) +
    geom_point(data = ev[variant == sel_snp], shape = 23, fill = COL_SEL, colour = "black",
               size = 2.6, stroke = 0.5) +
    scale_fill_manual(values = COL_CTX, name = "eQTL context", drop = TRUE) +
    xsc + labs(y = "eQTL\n-log10 min LFSR") + theme_lz +
    theme(legend.position = "right", legend.key.size = unit(FONT_SIZE_PT * 0.5, "pt"))

  # Gene track (protein-coding + focal), greedy row stacking
  gw <- anno[chr == chr_g & end >= xmin & start <= xmax & (gene_type == "protein_coding" | gene_base == gid)]
  setorder(gw, start)
  gw[, row := 0L]
  ends <- numeric(0)
  for (j in seq_len(nrow(gw))) {
    r <- which(ends < gw$start[j] - 2e4)[1]
    if (is.na(r)) { ends <- c(ends, gw$end[j]); r <- length(ends) } else ends[r] <- gw$end[j]
    gw$row[j] <- r
  }
  gw[, focal := gene_base == gid]
  p_gt <- ggplot(gw) +
    vlines +
    geom_segment(aes(x = pmax(start, xmin) / 1e6, xend = pmin(end, xmax) / 1e6, y = -row, yend = -row,
                     colour = focal), linewidth = 2.2) +
    geom_text(aes(x = (pmax(start, xmin) + pmin(end, xmax)) / 2e6, y = -row + 0.45,
                  label = paste0(gene_name, ifelse(strand == "+", " \u2192", " \u2190")),
                  fontface = ifelse(focal, "bold.italic", "italic")),
              size = (FONT_SIZE_PT - 1.5) / .pt, family = FONT_FAMILY, vjust = 0) +
    scale_colour_manual(values = c(`TRUE` = OI$vermil, `FALSE` = "grey55"), guide = "none") +
    scale_y_continuous(expand = expansion(add = c(0.4, 0.9)), breaks = NULL) +
    scale_x_continuous(sprintf("chr%s position (Mb)", chr_g), limits = c(xmin, xmax) / 1e6, expand = c(0, 0)) +
    labs(y = NULL) + NATURE_THEME + theme(plot.margin = margin(2, 5, 2, 5))

  left <- wrap_plots(c(gw_panels, list(p_eq, p_gt)), ncol = 1,
                     heights = c(rep(1, length(TRAITS)), 1.3, 0.25 + 0.3 * max(gw$row))) +
    plot_layout(guides = "collect") & theme(legend.position = "right")

  # eQTL forest (selected SNP)
  if (!is.na(sel_snp)) {
    rn <- rownames(P)[sub("^[^_]+_", "", rownames(P)) == sel_snp][1]
    fe <- data.table(cond = factor(COND_LAB[CONDS], levels = rev(COND_LAB)),
                     pm = pmm[rn, CONDS], sd = sdm[rn, CONDS], lfsr = lf[rn, CONDS])
    fe[, sig := factor(fifelse(lfsr < L, "LFSR < 0.05", "n.s."), levels = c("LFSR < 0.05", "n.s."))]
    p_fe <- ggplot(fe, aes(pm, cond)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
      geom_hline(yintercept = 2.5, linetype = "dotted", linewidth = 0.3, colour = "grey70") +
      geom_errorbar(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd, colour = cond),
                    width = 0.25, linewidth = 0.6, orientation = "y") +
      geom_point(aes(fill = cond, alpha = sig), shape = 21, size = 2.4, colour = "black", stroke = 0.3) +
      scale_colour_manual(values = setNames(unname(COL_COND[CONDS]), COND_LAB), guide = "none") +
      scale_fill_manual(values = setNames(unname(COL_COND[CONDS]), COND_LAB), guide = "none") +
      scale_alpha_manual(values = c("LFSR < 0.05" = 1, "n.s." = 0.3), guide = "none", drop = FALSE) +
      labs(x = "eQTL effect (mashr PM \u00B1 95% CrI)", y = NULL,
           title = sprintf("Instrument %s", sel_snp),
           subtitle = sprintf("%s; selected in %s", s_row$sel_category, COND_LAB[s_row$selected_condition])) +
      NATURE_THEME + theme(plot.title = element_text(size = FONT_SIZE_PT, face = "bold"),
                           plot.subtitle = element_text(size = FONT_SIZE_PT - 1, colour = "grey30"))
  } else p_fe <- plot_spacer()

  # DEG forest
  m <- merged[gene_clean == gid]
  if (nrow(m)) {
    fd <- data.table(tp = factor(c("6h", "24h"), levels = c("24h", "6h")),
                     pm = c(m$pm_T6, m$pm_T24), sd = c(m$sd_T6, m$sd_T24), lfsr = c(m$lfsr_T6, m$lfsr_T24))
    fd[, sig := factor(fifelse(lfsr < L, "LFSR < 0.05", "n.s."), levels = c("LFSR < 0.05", "n.s."))]
    tc <- as.character(m$temporal_class); tc <- if (identical(tc, "Reversed")) "Opposite" else tc
    p_fd <- ggplot(fd, aes(pm, tp)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
      geom_errorbar(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd), width = 0.2,
                    linewidth = 0.6, orientation = "y", colour = "grey20") +
      geom_point(aes(alpha = sig), shape = 21, size = 2.6, fill = OI$green, colour = "black", stroke = 0.3) +
      scale_alpha_manual(values = c("LFSR < 0.05" = 1, "n.s." = 0.3), guide = "none", drop = FALSE) +
      labs(x = expression("MBP "*log[2]*"FC (mashr \u00B1 95% CrI)"), y = NULL,
           title = "Differential expression", subtitle = paste("Temporal class:", tc)) +
      NATURE_THEME + theme(plot.title = element_text(size = FONT_SIZE_PT, face = "bold"),
                           plot.subtitle = element_text(size = FONT_SIZE_PT - 1, colour = "grey30"))
  } else p_fd <- plot_spacer()

  right <- (p_fe / p_fd) + plot_layout(heights = c(1.6, 1))
  (left | right) + plot_layout(widths = c(2.4, 1)) +
    plot_annotation(title = sym,
                    subtitle = sprintf("Window centred on TSS (chr%s:%s, %s strand), \u00B1%d kb",
                                       chr_g, format(tss, big.mark = ","), ga$strand, round(half / 1e3)),
                    theme = theme(plot.title = element_text(face = "bold.italic", size = FONT_SIZE_PT + 3),
                                  plot.subtitle = element_text(size = FONT_SIZE_PT - 0.5, colour = "grey30")))
}

for (gid in target_ids) {
  cat("Plotting", ID2NAME[[gid]], "\n")
  p <- tryCatch(plot_gene(gid), error = function(e) { cat("  Error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(p))
    save_fig(p, paste0("locus_", ID2NAME[[gid]]), width = 10, height = 7.5, dir = OUT_DIR)
}
cat("Outputs in:", OUT_DIR, "\n")
