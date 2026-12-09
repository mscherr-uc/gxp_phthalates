#!/usr/bin/env Rscript
################################################################################
# plot_gene_genotype_boxplots.R
# Genotype boxplots for ONE gene: CPM (top) and INT-normalized expression from
# the tensorQTL BED files (bottom), one panel per condition.
#
# Set GENE (symbol) and optionally VARIANT (chr:pos:ref:alt). If VARIANT is NA,
# the gene's lead context eQTL is used (RxT: largest |Δ6h − Δ24h|; otherwise
# largest |Δ|); if the gene has no context eQTL, its lowest-LFSR mashr variant.
#
# Requires: source("00_config_and_load.R") — uses zcat/awk only (no tabix)
################################################################################

GENE    <- "SPR"
VARIANT <- NA_character_        # e.g. "2:73134023:C:G"
MIN_HOM <- 5                    # merge a homozygous group into het if < this many donors

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(edgeR)
})

BASE     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
VCF_FILE <- file.path(BASE, "starter_files", "GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.vcf.gz")
BED_COND <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h", EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")

g_id <- names(ID2NAME)[ID2NAME == GENE][1]
if (is.na(g_id)) stop("Gene symbol not found: ", GENE)

# ── Variant ──────────────────────────────────────────────────────────────────
if (is.na(VARIANT)) {
  ctx_f <- file.path(FIG_DIR, "eQTL_context_eQTLs.txt")
  ctx_g <- if (file.exists(ctx_f)) fread(ctx_f)[sub("\\..*", "", gene_id) == g_id] else data.table()
  if (nrow(ctx_g) > 0) {
    ctx_g[, score := fifelse(context == "RxT", abs(rxt_diff), pmax(abs(delta_T6), abs(delta_T24)))]
    ctx_g[, prio := match(context, c("RxT", "Response & Time", "Response", "Time"))]
    VARIANT <- ctx_g[order(prio, -score)]$variant_id[1]
    cat(sprintf("Using lead %s eQTL: %s\n", ctx_g[order(prio, -score)]$context[1], VARIANT))
  } else {
    lf <- readRDS(PATHS$mash_lfsr)
    rows <- rownames(lf)[sub("\\..*", "", sub("_.*", "", rownames(lf))) == g_id]
    if (length(rows) == 0) stop("No eQTL variants for ", GENE)
    best <- rows[which.min(apply(as.matrix(lf[rows, , drop = FALSE]), 1, min))]
    VARIANT <- sub("^[^_]+_", "", best)
    cat("Using lowest-LFSR mashr variant:", VARIANT, "\n")
  }
}
vp <- strsplit(VARIANT, ":")[[1]]

# ── Genotypes (hard calls from GT) ───────────────────────────────────────────
hdr <- system(sprintf("zcat %s | grep -m1 '^#CHROM'", VCF_FILE), intern = TRUE)
vcf_samples <- strsplit(hdr, "\t")[[1]][-(1:9)]
line <- system(sprintf(
  "zcat %s | awk -F'\\t' '$1==\"%s\" && $2==%s && $4==\"%s\" && $5==\"%s\" {print; exit}'",
  VCF_FILE, vp[1], vp[2], vp[3], vp[4]), intern = TRUE)
if (length(line) == 0) stop("Variant not in VCF: ", VARIANT)
f <- strsplit(line, "\t")[[1]]
gt_idx <- which(strsplit(f[9], ":")[[1]] == "GT")
geno <- vapply(f[-(1:9)], function(s) {
  a <- strsplit(strsplit(s, ":")[[1]][gt_idx], "[/|]")[[1]]
  if (any(a == ".")) NA_real_ else sum(as.integer(a))
}, numeric(1), USE.NAMES = FALSE)
gt <- data.table(vcf_sample = vcf_samples, geno = geno)[!is.na(geno)]
gt[, donor := make.names(vcf_sample)]

# Genotype labels, merging rare homozygotes into het
lab <- c("0" = paste0(vp[3], "/", vp[3]), "1" = paste0(vp[3], "/", vp[4]),
         "2" = paste0(vp[4], "/", vp[4]))
if (gt[geno == 2, .N] > 0 && gt[geno == 2, .N] < MIN_HOM) {
  gt[geno == 2, geno := 1]; lab["1"] <- paste0(lab["1"], " + ", lab["2"])
}
if (gt[geno == 0, .N] > 0 && gt[geno == 0, .N] < MIN_HOM) {
  gt[geno == 0, geno := 1]; lab["1"] <- paste0(lab["0"], " + ", lab["1"])
}
lvl <- sort(unique(gt$geno))
gt[, genotype := factor(geno, levels = lvl,
                        labels = sprintf("%s\n(n=%d)", lab[as.character(lvl)],
                                         sapply(lvl, function(x) gt[geno == x, .N])))]

# ── CPM ──────────────────────────────────────────────────────────────────────
load(file.path(BASE, "GxP_Filtered.RData"))
dge <- filtered_data$dge
dge <- dge[, dge$samples$Treatment %in% c("MBP_500nM", "EtOH")]
cpm_row <- grep(paste0("^", g_id, "(\\.|$)"), rownames(dge), value = TRUE)[1]
cpm_dt <- data.table(donor = make.names(dge$samples$dbGaP_ID),
                     cond  = paste0(ifelse(dge$samples$Treatment == "EtOH", "EtOH", "MBP"),
                                    "_T", dge$samples$Timepoint),
                     value = cpm(dge)[cpm_row, ])
cpm_dt <- merge(cpm_dt, gt[, .(donor, genotype)], by = "donor")

# ── INT-normalized expression (tensorQTL BEDs) ───────────────────────────────
norm_dt <- rbindlist(lapply(names(BED_COND), function(cn) {
  bf <- file.path(BASE, paste0("GxP-eQTL_", cn, "_int.sorted.bed.gz"))
  if (!file.exists(bf)) return(NULL)
  ids <- strsplit(system(sprintf("zcat %s | head -1", bf), intern = TRUE), "\t")[[1]][-(1:4)]
  row <- system(sprintf("zcat %s | grep -m1 -P '\\t%s(\\.[0-9]+)?\\t'", bf, g_id), intern = TRUE)
  if (length(row) == 0) return(NULL)
  data.table(vcf_sample = ids, cond = cn,
             value = as.numeric(strsplit(row, "\t")[[1]][-(1:4)]))
}))
norm_dt <- merge(norm_dt, gt[, .(vcf_sample, genotype)], by = "vcf_sample")

# ── Plot ─────────────────────────────────────────────────────────────────────
COL4 <- setNames(unname(COL_COND[names(BED_COND)]), BED_COND)

geno_panel <- function(dt, ylab) {
  dt[, cond_lab := factor(BED_COND[cond], levels = BED_COND)]
  ggplot(dt, aes(genotype, value)) +
    geom_boxplot(aes(fill = cond_lab), outlier.shape = NA, linewidth = 0.3, width = 0.6) +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 42),
               size = 0.5, alpha = 0.5, shape = 16, colour = "grey15") +
    facet_wrap(~ cond_lab, nrow = 1) +
    scale_fill_manual(values = COL4, guide = "none") +
    labs(x = NULL, y = ylab) +
    NATURE_THEME +
    theme(strip.background = element_blank(),
          strip.text  = element_text(face = "bold"),
          axis.text.x = element_text(size = FONT_SIZE_PT - 1),
          panel.spacing.x = unit(3, "mm"))
}

p <- (geno_panel(cpm_dt, "CPM") / geno_panel(norm_dt, "Normalized expression (INT)")) +
  plot_annotation(title = GENE, subtitle = VARIANT,
                  theme = theme(plot.title = element_text(face = "bold.italic", size = FONT_SIZE_PT + 3),
                                plot.subtitle = element_text(colour = "grey30")))

save_fig(p, sprintf("genotype_boxplots_%s_%s", GENE, gsub(":", "_", VARIANT)),
         width = FIG_WIDTH, height = 4.2)
