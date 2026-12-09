#!/usr/bin/env Rscript
################################################################################
# fig_example_gene_panels.R
# Example-gene panels styled to match the paper-style Figure 6.
#
# Left  — locus zoom (same content as plot_locus_zoom_SMR.R), window centred on
#         the TSS: GWAS −log10 p per trait (filled diamond = exact instrument,
#         open = proxy), eQTL −log10 min LFSR coloured by context, gene track.
# Right — eQTL forest: instrument effect in Ctrl and MBP at 6h and 24h, for the
#         BP-RISK allele (as Fig. 6 genetic modulation), with arrows Ctrl → MBP
#         (the reQTL effect Δ_risk). Circle = Ctrl, diamond = MBP.
#       — DE forest: MBP log2FC ± 95% CrI at 6h / 24h.
#         Both forests: timepoint colours as Fig. 6; filled = LFSR < 0.05, open = n.s.
#         (same filled/open convention as Fig. 6 option B)
#       — Fig. 6 group membership per timepoint (if the paper-style table exists).
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

# ── CONFIG ───────────────────────────────────────────────────────────────────
# Genes to plot. Optionally name the GWAS trait used to define the risk allele
# (default: trait with the largest |GWAS z| at the instrument, exact SNPs only).
# One panel per gene × trait: the trait defines the risk allele, the Fig. 6
# group line, and is highlighted among the GWAS tracks.
GENE_TRAITS <- list(
  SBP = c("CUEDC2", "CREBBP", "DNAJA3"),
  DBP = c("SLC27A1", "DNAJA3", "CREBBP"),
  PP  = c("CUEDC2", "SCAND1", "ST7", "UNC119"))
TARGET_GENES <- unique(unlist(GENE_TRAITS))
RISK_TRAIT   <- c()        # only used if a gene is plotted without a focal trait

BASE      <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
SMR_DIR   <- file.path(BASE, "INTACT", "Response-SMR")
GWAS_DIR  <- file.path(BASE, "INTACT", "gwas")
GENCODE   <- "/wsu/home/groups/piquelab/data/gencode/Gencode_human/release_31/gencode.v31.annotation.gff3.gz"
FIG6_CANDIDATES <- file.path(FIG_DIR, "Response-SMR", c("directionality_fixed", "directionality"), "BP",
                             "Fig6_paperStyle_genes_bonferroni.txt")
FIG6_TABLE <- FIG6_CANDIDATES[file.exists(FIG6_CANDIDATES)][1]
cat("Fig. 6 group table:", if (is.na(FIG6_TABLE)) "not found (group line omitted)" else FIG6_TABLE, "\n")
OUT_DIR   <- file.path(FIG_DIR, "Response-SMR", "example_genes")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

TRAITS    <- c("SBP", "DBP", "PP")
CONDS     <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
COND_LAB  <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")
WINDOW_KB <- 500
CI_MULT   <- 1.96
L         <- 0.05
DELTA_THRESH <- 0.3; RXT_THRESH <- 0.5

COL_TP  <- c("6h" = OI$blue, "24h" = OI$skyblue)      # same as Fig. 6
CTX_LEVELS <- c("RxT", "Response & Time", "Response", "Time", "Significant (no context)", "Not significant")
COL_CTX <- c("RxT" = OI$vermil, "Response & Time" = OI$green, "Response" = OI$blue,
             "Time" = OI$purple, "Significant (no context)" = "grey45", "Not significant" = "grey85")
COL_SEL <- OI$vermil

# Fig. 6 house style: boxed panels, dashed reference lines
fig6_theme <- NATURE_THEME +
  theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
        plot.title = element_text(size = FONT_SIZE_PT, face = "bold"),
        plot.subtitle = element_text(size = FONT_SIZE_PT - 1, colour = "grey30"),
        plot.margin = margin(2, 5, 2, 5))
theme_lz <- fig6_theme +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2))

fig6_groups <- if (!is.na(FIG6_TABLE)) fread(FIG6_TABLE) else NULL
dirtab <- fread(file.path(SMR_DIR, "SMR_eGene_directionality_table.txt"))   # GWAS z per trait (ALT)

# ── Shared resources ─────────────────────────────────────────────────────────
target_ids <- names(ID2NAME)[ID2NAME %in% TARGET_GENES]
missing <- setdiff(TARGET_GENES, ID2NAME[target_ids])
if (length(missing)) cat("Symbols not found:", paste(missing, collapse = ", "), "\n")

cat("Loading Gencode genes...\n")
GENCODE_CACHE <- file.path(OUT_DIR, "gencode_v31_genes.rds")
if (file.exists(GENCODE_CACHE)) {
  anno <- readRDS(GENCODE_CACHE)
} else {
  if (!file.exists(GENCODE)) stop("Gencode file not found or not readable from this session: ", GENCODE)
  gl <- readLines(gzfile(GENCODE))
  gl <- gl[!startsWith(gl, "#") & grepl("\tgene\t", gl, fixed = FALSE)]
  anno <- fread(text = gl, header = FALSE, sep = "\t", quote = "",
                col.names = c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attr"))
  anno <- anno[feature == "gene"]
  rm(gl); invisible(gc())
}
anno[, `:=`(gene_base = sub("\\..*", "", sub("ID=([^;]+).*", "\\1", attr)),
            gene_name = sub(".*gene_name=([^;]+).*", "\\1", attr),
            gene_type = sub(".*gene_type=([^;]+).*", "\\1", attr),
            chr = sub("^chr", "", chr))]
anno <- anno[!grepl("PAR_Y", attr)]
anno[, tss := fifelse(strand == "+", start, end)]
if (!file.exists(GENCODE_CACHE)) saveRDS(anno, GENCODE_CACHE)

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
# Exact / proxy status and proxy SNP per gene × trait — from the combined results,
# which cover every trait (the selected-SNP file may only hold the last run's traits)
RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
gstat <- unique(fread(RES_FILE)[condition == selected_condition,
                                .(trait, gene_clean = sub("\\..*", "", gene_id), gwas_status, proxy_id)],
                by = c("trait", "gene_clean"))
cat("GWAS status per trait from", basename(RES_FILE), ":",
    paste(gstat[, .N, by = trait][, sprintf("%s %d", trait, N)], collapse = ", "), "\n")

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

plot_gene <- function(gid, focal = NA_character_) {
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
  vlines <- list(geom_vline(xintercept = tss / 1e6, linetype = "dashed", linewidth = 0.4, colour = "grey40"),
                 if (!is.na(sel_pos)) geom_vline(xintercept = sel_pos / 1e6, linetype = "dotted",
                                                 linewidth = 0.4, colour = COL_SEL))

  # GWAS panels (one per trait)
  gw_panels <- lapply(TRAITS, function(tr) {
    gd <- gwas[trait == tr & chr == chr_g & pos >= xmin & pos <= xmax]
    flip <- if (!is.na(sel_snp)) paste(strsplit(sel_snp, ":")[[1]][c(1, 2, 4, 3)], collapse = ":") else NA
    gs <- gd[id_b38 %in% c(sel_snp, flip)]                       # exact instrument
    gs_row <- gstat[gene_clean == gid & trait == tr]
    status <- if (nrow(gs_row)) gs_row$gwas_status[1] else NA
    proxy  <- if (nrow(gs_row)) gs_row$proxy_id[1] else NA
    gp <- if (identical(status, "imputed") && !is.na(proxy)) gd[id_b38 == proxy] else gd[0]
    lab <- paste0(tr, "\n-log10 p", if (identical(status, "imputed")) "\n(proxy)" else "")
    ggplot(gd, aes(pos / 1e6, -log10(pval))) +
      vlines +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", colour = "red", linewidth = 0.3) +
      geom_point(colour = "#2166AC", size = 0.5, alpha = 0.6) +
      geom_point(data = gs, shape = 23, fill = COL_SEL, colour = "black", size = 2.2, stroke = 0.4) +
      geom_point(data = gp, shape = 23, fill = "white", colour = COL_SEL, size = 2.4, stroke = 0.7) +
      xsc + labs(y = lab) + theme_lz +
      theme(axis.title.y = element_text(face = if (identical(tr, focal)) "bold" else "plain",
                                        colour = if (identical(tr, focal)) "black" else "grey45"))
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
    xsc + labs(y = "eQTL\n-log10 min LFSR") + theme_lz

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
    labs(y = NULL) + fig6_theme


  left <- wrap_plots(c(gw_panels, list(p_eq, p_gt)), ncol = 1,
                     heights = c(rep(1, length(TRAITS)), 1.3, 0.25 + 0.3 * max(gw$row))) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom",
                                             legend.key.size = unit(FONT_SIZE_PT * 0.5, "pt"))

  # ── Risk allele (chosen trait, or the trait with the largest |GWAS z|; exact only)
  dr <- dirtab[gene_clean == gid][1]
  zs <- sapply(TRAITS, function(tr) if (nrow(dr) && identical(dr[[paste0("gwas_status_", tr)]], "exact"))
                                      dr[[paste0("gwas_z_", tr)]] else NA_real_)
  rt <- if (!is.na(focal)) focal else if (sym %in% names(RISK_TRAIT)) RISK_TRAIT[[sym]] else
        if (all(is.na(zs))) NA_character_ else names(which.max(abs(zs)))
  if (!is.na(focal) && is.na(zs[focal]))
    cat(sprintf("  %s / %s: instrument not exactly matched in the %s GWAS — risk allele defaults to ALT\n",
                sym, focal, focal))
  dirz <- if (!is.na(rt) && !is.na(zs[rt])) sign(zs[[rt]]) else 1        # +1: ALT is the risk allele
  al <- strsplit(sel_snp, ":")[[1]]
  risk_allele <- if (dirz > 0) al[4] else al[3]

  # ── eQTL forest: risk-allele effect, Ctrl → MBP arrows per timepoint ───────
  if (!is.na(sel_snp)) {
    rn <- rownames(P)[sub("^[^_]+_", "", rownames(P)) == sel_snp][1]
    fe <- data.table(cond = CONDS, pm = pmm[rn, CONDS] * dirz, sd = sdm[rn, CONDS], lfsr = lf[rn, CONDS])
    fe[, `:=`(tp = factor(fifelse(grepl("T6", cond), "6h", "24h"), levels = c("6h", "24h")),
              trt = factor(fifelse(grepl("^EtOH", cond), "Ctrl", "MBP"), levels = c("Ctrl", "MBP")),
              sig = lfsr < L)]
    fe[, y := as.numeric(factor(paste(tp, trt), levels = rev(c("6h Ctrl", "6h MBP", "24h Ctrl", "24h MBP"))))]
    arr <- dcast(fe, tp ~ trt, value.var = c("pm", "y"))
    p_fe <- ggplot(fe, aes(pm, y)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
      geom_hline(yintercept = 2.5, linetype = "dotted", linewidth = 0.3, colour = "grey70") +
      geom_segment(data = arr, aes(x = pm_Ctrl, xend = pm_MBP, y = (y_Ctrl + y_MBP) / 2,
                                   yend = (y_Ctrl + y_MBP) / 2, colour = tp),
                   arrow = arrow(length = unit(1.4, "mm"), type = "closed"), linewidth = 0.5,
                   inherit.aes = FALSE, alpha = 0.6) +
      geom_errorbar(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd, colour = tp),
                    width = 0.25, linewidth = 0.5, orientation = "y") +
      geom_point(data = fe[sig == TRUE], aes(fill = tp, shape = trt), colour = "black", stroke = 0.3, size = 2.4) +
      geom_point(data = fe[sig == FALSE], aes(colour = tp, shape = trt), fill = "white", stroke = 0.8, size = 2.2) +
      scale_y_continuous(breaks = 1:4, labels = rev(c("6h Ctrl", "6h MBP", "24h Ctrl", "24h MBP")),
                         expand = expansion(add = 0.5)) +
      scale_colour_manual(values = COL_TP, guide = "none") +
      scale_fill_manual(values = COL_TP, guide = "none") +
      scale_shape_manual(values = c(Ctrl = 21, MBP = 23), name = NULL) +
      labs(x = sprintf("eQTL effect of risk allele %s (mashr PM \u00B1 95%% CrI)", risk_allele), y = NULL,
           title = sprintf("Instrument %s", sel_snp),
           subtitle = sprintf("%s; risk allele from %s GWAS; arrow = \u0394 (Ctrl \u2192 MBP)",
                              s_row$sel_category, ifelse(is.na(rt), "no exact", rt))) +
      fig6_theme + theme(legend.position = "top", legend.key.size = unit(FONT_SIZE_PT * 0.6, "pt"))
  } else p_fe <- plot_spacer()

  # ── DE forest ──────────────────────────────────────────────────────────────
  m <- merged[gene_clean == gid]
  if (nrow(m)) {
    fd <- data.table(tp = factor(c("6h", "24h"), levels = c("24h", "6h")),
                     pm = c(m$pm_T6, m$pm_T24), sd = c(m$sd_T6, m$sd_T24), lfsr = c(m$lfsr_T6, m$lfsr_T24))
    fd[, sig := lfsr < L]
    tc <- as.character(m$temporal_class); tc <- if (identical(tc, "Reversed")) "Opposite" else tc
    p_fd <- ggplot(fd, aes(pm, tp)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey50") +
      geom_errorbar(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd, colour = tp),
                    width = 0.2, linewidth = 0.5, orientation = "y") +
      geom_point(data = fd[sig == TRUE], aes(fill = tp), shape = 21, colour = "black", stroke = 0.3, size = 2.6) +
      geom_point(data = fd[sig == FALSE], aes(colour = tp), shape = 21, fill = "white", stroke = 0.8, size = 2.4) +
      scale_colour_manual(values = COL_TP, guide = "none") +
      scale_fill_manual(values = COL_TP, guide = "none") +
      labs(x = expression("MBP "*log[2]*"FC (mashr \u00B1 95% CrI)"), y = NULL,
           title = "Differential expression", subtitle = paste("Temporal class:", tc)) +
      fig6_theme
  } else p_fd <- plot_spacer()

  # ── Fig. 6 group membership (if available) ────────────────────────────────
  fg <- if (!is.null(fig6_groups)) fig6_groups[symbol == sym & (is.na(focal) | trait == focal)] else NULL
  grp_txt <- if (!is.null(fg) && nrow(fg))
    fg[, paste(sprintf("%s %s: %s (%s)", trait, timepoint, group, sub(" \\(.*", "", ref_src)), collapse = "; ")] else NULL

  right <- (p_fe / p_fd) + plot_layout(heights = c(1.5, 1))
  (left | right) + plot_layout(widths = c(2, 1)) +
    plot_annotation(title = if (is.na(focal)) sym else paste0(sym, " \u2014 ", focal),
                    subtitle = paste0(sprintf("Window centred on TSS (chr%s:%s, %s strand), \u00B1%d kb",
                                              chr_g, format(tss, big.mark = ","), ga$strand, round(half / 1e3)),
                                      if (!is.null(grp_txt)) paste0("\nFig. 6: ", grp_txt) else ""),
                    theme = theme(plot.title = element_text(face = "bold.italic", size = FONT_SIZE_PT + 3),
                                  plot.subtitle = element_text(size = FONT_SIZE_PT - 0.5, colour = "grey30")))
}

for (tr in names(GENE_TRAITS)) for (g in GENE_TRAITS[[tr]]) {
  gid <- names(ID2NAME)[ID2NAME == g][1]
  if (is.na(gid)) { cat("Symbol not found:", g, "\n"); next }
  cat("Plotting", g, "/", tr, "\n")
  p <- tryCatch(plot_gene(gid, focal = tr), error = function(e) { cat("  Error:", conditionMessage(e), "\n"); NULL })
  if (!is.null(p))
    save_fig(p, paste0("example_gene_", g, "_", tr), width = FIG_WIDTH, height = 6.2, dir = OUT_DIR)
}
cat("Outputs in:", OUT_DIR, "\n")
