#!/usr/bin/env Rscript
################################################################################
# fig_INTACT_comprehensive_profiles.R
# Per-gene profile figures for INTACT-prioritized reGenes and RxT-eGenes.
#
# Per gene — figure (comprehensive_profiles/<fname>.svg):
#   Row 1: A — CPM boxplots (4 conditions)
#          B — mashr DEG PM ± SD (6h, 24h)
#          C — mashr eQTL PM ± SD (4 conditions) with response Δ
#   Row 2: D — Genotype × normalized expression (INT, tensorQTL BED),
#              faceted by condition
#
# Per gene — table (comprehensive_profiles/<fname>_summary.txt)
# All genes — comprehensive_profile_genes.txt        (one row per gene)
#             comprehensive_profile_intact_hits.txt  (every INTACT-sig hit)
#
# Concordance is evaluated at each INTACT-significant trait × condition, using
# the GWAS z and eQTL PM from the SAME TWAS instrument row:
#   GWAS: sign(DEG PM at matched timepoint) == sign(GWAS z)
#   TWAS: sign(DEG PM at matched timepoint) == sign(GWAS z) * sign(eQTL PM)
#         → MBP shifts expression in the direction predicted to raise the trait
# Per gene, the figure/table report the best (lowest FDR) INTACT hit, plus a
# Yes / No / Mixed summary across all of that gene's INTACT hits.
#
# Requires: source("00_config_and_load.R") already run
#           merged (fig_temporal_DEGs.R), GxP_Filtered.RData, eQTL mashr, VCF
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(edgeR)
})

if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

LFSR_SIG  <- 0.05
MIN_HOM   <- 5      # min homozygous individuals before collapsing into het

COND_LEVELS <- c("EtOH\n6h", "MBP\n6h", "EtOH\n24h", "MBP\n24h")
X_LABS      <- c("EtOH\n6h" = "Ctrl\n6h", "MBP\n6h" = "MBP\n6h",
                 "EtOH\n24h" = "Ctrl\n24h", "MBP\n24h" = "MBP\n24h")
STRIP_LABS  <- c("EtOH\n6h" = "Ctrl 6h", "MBP\n6h" = "MBP 6h",
                 "EtOH\n24h" = "Ctrl 24h", "MBP\n24h" = "MBP 24h")

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD DATA
# ══════════════════════════════════════════════════════════════════════════════

cat("Loading data...\n")

# --- INTACT results ---
INTACT_DIR   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT"
TRAITS       <- c("DBP", "PP", "SBP")
TRAIT_LABELS <- c(DBP = "Diastolic BP", PP = "Pulse Pressure", SBP = "Systolic BP")

intact_list <- lapply(TRAITS, function(trait) {
  f <- file.path(INTACT_DIR, paste0("intact_output_", trait),
                 "intact_annotated_list.txt")
  if (!file.exists(f)) return(NULL)
  dt <- fread(f); dt[, trait := trait]; dt
})
intact <- rbindlist(intact_list[!sapply(intact_list, is.null)], fill = TRUE)
intact[, gene_clean := sub("\\..*", "", Gene)]
intact[, intact_sig := FDR_intact < 0.05]
intact[, timepoint := fcase(
  grepl("T6|_6$",   condition), "T6",
  grepl("T24|_24$", condition), "T24"
)]

# Attach current mashr DEG results (drop any stale copies in the INTACT file)
stale <- intersect(c("pm_T6", "pm_T24", "lfsr_T6", "lfsr_T24"), names(intact))
if (length(stale) > 0) intact[, (stale) := NULL]
intact <- merge(intact,
                merged[, .(gene_clean, pm_T6, pm_T24, lfsr_T6, lfsr_T24)],
                by = "gene_clean", all.x = TRUE)

# --- Expression data (CPM for panel A) ---
INPUT_EXPR <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/GxP_Filtered.RData"
load(INPUT_EXPR)
dge <- filtered_data$dge
samples_keep <- rownames(dge$samples[dge$samples$Treatment %in%
                                       c("MBP_500nM", "EtOH"), ])
dge <- dge[, samples_keep]
dge$samples$Treatment <- factor(dge$samples$Treatment,
                                levels = c("EtOH", "MBP_500nM"))
dge$samples$Timepoint <- factor(dge$samples$Timepoint, levels = c(6, 24))

raw_cpm <- cpm(dge, log = FALSE)

meta <- as.data.table(dge$samples, keep.rownames = "sample_id")
meta[, condition := factor(
  paste0(ifelse(Treatment == "EtOH", "EtOH", "MBP"), "\n", Timepoint, "h"),
  levels = COND_LEVELS
)]

# --- eQTL mashr ---
eqtl_pm   <- readRDS(PATHS$mash_pm)
eqtl_sd   <- readRDS(PATHS$mash_sd)
eqtl_gene_clean <- sub("\\..*", "", sub("_.*", "", rownames(eqtl_pm)))

# --- VCF genotypes ---
VCF_FILE <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/starter_files/GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.vcf.gz"

.vcf_samples <- NULL
get_vcf_samples <- function() {
  if (!is.null(.vcf_samples)) return(.vcf_samples)
  hdr <- system(paste("zcat", VCF_FILE, "| grep -m1 '^#CHROM'"), intern = TRUE)
  fields <- strsplit(hdr, "\t")[[1]]
  .vcf_samples <<- fields[10:length(fields)]
  .vcf_samples
}

# Returns hard-called genotypes (0/1/2). GT is used first; DS is only a
# fallback and is ROUNDED — continuous dosages must never become factor levels.
read_genotype <- function(var_id) {
  parts <- strsplit(var_id, ":")[[1]]
  chr <- parts[1]; pos <- parts[2]; ref <- parts[3]; alt <- parts[4]
  vcf_samples <- get_vcf_samples()

  vd <- NULL
  if (Sys.which("tabix") != "") {
    for (chr_fmt in c(chr, paste0("chr", chr))) {
      cmd   <- paste0("tabix ", VCF_FILE, " ", chr_fmt, ":", pos, "-", pos)
      lines <- tryCatch(system(cmd, intern = TRUE), error = function(e) character(0))
      if (length(lines) > 0) { vd <- lines; break }
    }
  }
  if (is.null(vd)) {
    cmd <- sprintf("zcat %s | grep -P '^%s\\t%s\\t'", VCF_FILE, chr, pos)
    vd  <- tryCatch(system(cmd, intern = TRUE), error = function(e) character(0))
  }
  if (length(vd) == 0) return(NULL)

  for (line in vd) {
    fields <- strsplit(line, "\t")[[1]]
    if (fields[4] != ref || fields[5] != alt) next

    fmt_parts <- strsplit(fields[9], ":")[[1]]
    gt_idx <- which(fmt_parts == "GT")
    ds_idx <- which(fmt_parts == "DS")

    geno <- vapply(fields[10:length(fields)], function(s) {
      flds <- strsplit(s, ":")[[1]]
      if (length(gt_idx) == 1 && length(flds) >= gt_idx) {
        al <- strsplit(flds[gt_idx], "[/|]")[[1]]
        if (!any(al == ".")) return(as.numeric(sum(as.integer(al))))
      }
      if (length(ds_idx) == 1 && length(flds) >= ds_idx) {
        ds <- suppressWarnings(as.numeric(flds[ds_idx]))
        if (!is.na(ds)) return(round(ds))
      }
      NA_real_
    }, numeric(1), USE.NAMES = FALSE)

    return(data.table(vcf_sample = vcf_samples, geno = geno,
                      ref = ref, alt = alt))
  }
  NULL
}

# --- BED files: INT-normalized expression (tensorQTL input) ---
BED_DIR <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
BED_CONDITIONS <- c("EtOH_T6"  = "EtOH\n6h",  "MBP_T6"  = "MBP\n6h",
                    "EtOH_T24" = "EtOH\n24h", "MBP_T24" = "MBP\n24h")

.bed_headers <- list()
load_bed_expression <- function(bed_label, gene_id) {
  bed_file <- file.path(BED_DIR, paste0("GxP-eQTL_", bed_label, "_int.sorted.bed.gz"))
  if (!file.exists(bed_file)) {
    cat(sprintf("    BED not found: %s\n", bed_file)); return(NULL)
  }
  if (is.null(.bed_headers[[bed_label]])) {
    hdr <- fread(cmd = paste("zcat", bed_file, "| head -1"), header = FALSE)
    .bed_headers[[bed_label]] <<- as.character(hdr[1, 5:ncol(hdr)])
  }
  sample_ids <- .bed_headers[[bed_label]]

  # Exact gene match, with or without a version suffix
  cmd <- paste0("zcat ", bed_file, " | grep -m1 -P '\\t", gene_id,
                "(\\.[0-9]+)?\\t'")
  gene_row <- tryCatch(suppressWarnings(fread(cmd = cmd, header = FALSE)),
                       error = function(e) data.table())
  if (nrow(gene_row) == 0) return(NULL)

  setNames(as.numeric(gene_row[1, 5:ncol(gene_row)]), sample_ids)
}

cat("  Data loaded.\n")

# ══════════════════════════════════════════════════════════════════════════════
# 2. GENE SET — reGenes + RxT-eGenes (RxT label wins if a gene is both)
# ══════════════════════════════════════════════════════════════════════════════

reGene_file <- file.path(FIG_DIR, "reGene_profile_summary.txt")
rxt_file    <- file.path(FIG_DIR, "RxT_profile_summary.txt")

gene_set <- data.table()
if (file.exists(reGene_file)) {
  re <- fread(reGene_file); re[, eqtl_type := "reGene"]
  gene_set <- rbind(gene_set, re, fill = TRUE)
  cat(sprintf("  reGenes: %d\n", nrow(re)))
}
if (file.exists(rxt_file)) {
  rxt <- fread(rxt_file); rxt[, eqtl_type := "RxT"]
  gene_set <- rbind(gene_set, rxt, fill = TRUE)
  cat(sprintf("  RxT-eGenes: %d\n", nrow(rxt)))
}

# Explicit priority (string sorting in data.table is C-locale, where
# "RxT" < "reGene", so sorting on -eqtl_type picked reGene, not RxT)
gene_set[, type_priority := fifelse(eqtl_type == "RxT", 1L, 2L)]
setorder(gene_set, gene_clean, type_priority)
gene_set <- gene_set[, .SD[1], by = gene_clean]
gene_set[, type_priority := NULL]

cat(sprintf("\nTotal genes to profile: %d\n", nrow(gene_set)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. INTACT TIMING PER GENE
# ══════════════════════════════════════════════════════════════════════════════

intact_timing <- intact[intact_sig == TRUE & gene_clean %in% gene_set$gene_clean,
  .(intact_tps    = paste(sort(unique(timepoint)), collapse = "+"),
    intact_traits = paste(sort(unique(trait)), collapse = "/")),
  by = gene_clean]
intact_timing[, intact_when := fcase(
  grepl("T6", intact_tps) & grepl("T24", intact_tps), "6h & 24h",
  intact_tps == "T6",  "6h only",
  intact_tps == "T24", "24h only",
  default = intact_tps
)]

gene_set <- merge(gene_set,
                  intact_timing[, .(gene_clean, intact_when, intact_traits)],
                  by = "gene_clean", all.x = TRUE)

# ══════════════════════════════════════════════════════════════════════════════
# 4. TWAS z AND GWAS / TWAS CONCORDANCE
# ══════════════════════════════════════════════════════════════════════════════

cat("\nLoading TWAS files for eQTL PMs...\n")

CONDITIONS_TWAS <- c("MBP_T6", "MBP_T24", "EtOH_T6", "EtOH_T24")

twas_list <- list()
for (trait in TRAITS) {
  for (cond in CONDITIONS_TWAS) {
    twas_file <- file.path(INTACT_DIR, paste0("SMR_", trait),
                           "2_summary_twas", cond,
                           paste0(trait, "_", cond, "_twas.txt"))
    if (!file.exists(twas_file)) next
    dt <- fread(twas_file, fill = TRUE)
    dt[, trait := trait]
    dt[, twas_condition := cond]
    dt[, gene_clean := sub("\\..*", "", phenotype_id)]
    twas_list[[paste(trait, cond)]] <- dt
  }
}
twas_all <- rbindlist(twas_list, fill = TRUE)
cat(sprintf("  Loaded %d TWAS entries across %d trait × condition combos\n",
            nrow(twas_all), length(twas_list)))

# Does the TWAS output carry its own TWAS z column? If so it is used directly;
# otherwise the single-instrument TWAS z is computed as
#   z_TWAS = z_GWAS * sign(eQTL effect)
twas_z_col <- grep("twas.*z|z.*twas", names(twas_all),
                   value = TRUE, ignore.case = TRUE)[1]
if (!is.na(twas_z_col)) {
  cat(sprintf("  Using TWAS z column from file: '%s'\n", twas_z_col))
  twas_all[, twas_z_file := get(twas_z_col)]
} else {
  cat("  No TWAS z column in file; computing z_GWAS * sign(eQTL PM)\n")
  twas_all[, twas_z_file := NA_real_]
}

# Best (lowest GWAS p) instrument per gene × trait × condition
setorder(twas_all, gene_clean, trait, twas_condition, pval_gwas)
twas_best <- twas_all[, .SD[1], by = .(gene_clean, trait, twas_condition)]

intact[, twas_condition := fcase(
  grepl("MBP",  condition), paste0("MBP_",  timepoint),
  grepl("EtOH", condition), paste0("EtOH_", timepoint),
  default = NA_character_
)]

# GWAS z and eQTL PM taken from the same TWAS row so alleles are harmonized
intact <- merge(intact,
  twas_best[, .(gene_clean, trait, twas_condition,
                gwas_z_twas = zscore_gwas,
                eqtl_pm_tx  = pm_tx,
                eqtl_pm_ctl = pm_ctl,
                twas_z_file)],
  by = c("gene_clean", "trait", "twas_condition"), all.x = TRUE)

if ("zscore_gwas" %in% names(intact)) {
  n_mis <- intact[intact_sig == TRUE & !is.na(gwas_z_twas) & !is.na(zscore_gwas),
                  sum(sign(gwas_z_twas) != sign(zscore_gwas))]
  cat(sprintf("  GWAS z sign mismatches (INTACT file vs TWAS instrument): %d\n",
              n_mis))
  intact[, gwas_z := fcoalesce(gwas_z_twas, zscore_gwas)]
} else {
  intact[, gwas_z := gwas_z_twas]
}

intact[, eqtl_pm := fcase(
  grepl("MBP",  condition), eqtl_pm_tx,
  grepl("EtOH", condition), eqtl_pm_ctl,
  default = NA_real_
)]

intact[, twas_z_calc := gwas_z * sign(eqtl_pm)]
if (!is.na(twas_z_col)) {
  chk <- intact[intact_sig == TRUE & !is.na(twas_z_file) & !is.na(twas_z_calc)]
  cat(sprintf("  TWAS z sign check (file vs z_GWAS*sign(eQTL)): %d / %d agree\n",
              chk[sign(twas_z_file) == sign(twas_z_calc), .N], nrow(chk)))
}
intact[, twas_z := fcoalesce(twas_z_file, twas_z_calc)]

# DEG effect at the INTACT timepoint
intact[, mashr_pm_matched := fifelse(timepoint == "T6", pm_T6, pm_T24)]
intact[, deg_sig_matched  := fifelse(timepoint == "T6",
                                     lfsr_T6 < LFSR_SIG, lfsr_T24 < LFSR_SIG)]

# Concordance
intact[, conc_gwas      := sign(gwas_z) == sign(mashr_pm_matched)]
intact[, twas_direction := sign(gwas_z) * sign(eqtl_pm)]
intact[, conc_twas      := sign(mashr_pm_matched) == twas_direction]

cat("\nConcordance comparison (INTACT-sig genes):\n")
cat(sprintf("  GWAS concordant: %d / %d (%.1f%%)\n",
    intact[intact_sig == TRUE & conc_gwas == TRUE, .N],
    intact[intact_sig == TRUE & !is.na(conc_gwas), .N],
    intact[intact_sig == TRUE, mean(conc_gwas, na.rm = TRUE) * 100]))
cat(sprintf("  TWAS concordant: %d / %d (%.1f%%)\n",
    intact[intact_sig == TRUE & conc_twas == TRUE, .N],
    intact[intact_sig == TRUE & !is.na(conc_twas), .N],
    intact[intact_sig == TRUE, mean(conc_twas, na.rm = TRUE) * 100]))

both_avail  <- intact[intact_sig == TRUE & !is.na(conc_gwas) & !is.na(conc_twas)]
n_agree     <- both_avail[conc_gwas == conc_twas, .N]
n_gwas_only <- both_avail[conc_gwas == TRUE  & conc_twas == FALSE, .N]
n_twas_only <- both_avail[conc_gwas == FALSE & conc_twas == TRUE,  .N]
cat(sprintf("\nGWAS vs TWAS concordance overlap (%d entries with both):\n",
            nrow(both_avail)))
cat(sprintf("  Same call:        %d (%.1f%%)\n", n_agree,
            n_agree / nrow(both_avail) * 100))
cat(sprintf("  Both concordant:  %d\n",
            both_avail[conc_gwas == TRUE  & conc_twas == TRUE,  .N]))
cat(sprintf("  Both discordant:  %d\n",
            both_avail[conc_gwas == FALSE & conc_twas == FALSE, .N]))
cat(sprintf("  GWAS conc only:   %d\n", n_gwas_only))
cat(sprintf("  TWAS conc only:   %d\n", n_twas_only))
cat(sprintf("  Flipped by eQTL direction: %d (%.1f%%)\n",
            n_gwas_only + n_twas_only,
            (n_gwas_only + n_twas_only) / nrow(both_avail) * 100))

# --- Per-gene summary: best INTACT hit + agreement across all hits ---
hits <- intact[intact_sig == TRUE & gene_clean %in% gene_set$gene_clean]
setorder(hits, gene_clean, FDR_intact)

summarise_conc <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (all(x)) "Yes" else if (!any(x)) "No" else "Mixed"
}

best_hit <- hits[, .SD[1], by = gene_clean][, .(
  gene_clean,
  best_trait      = trait,
  best_condition  = condition,
  best_FDR_intact = FDR_intact,
  gwas_z, eqtl_pm_instrument = eqtl_pm, twas_z,
  deg_pm_matched  = mashr_pm_matched,
  deg_sig_matched,
  conc_gwas, conc_twas
)]
hit_agree <- hits[, .(n_intact_hits = .N,
                      conc_gwas_all = summarise_conc(conc_gwas),
                      conc_twas_all = summarise_conc(conc_twas)),
                  by = gene_clean]

# Compare against the summary-file TWAS z before replacing it
if ("max_TWAS_z" %in% names(gene_set)) {
  cmp <- merge(gene_set[, .(gene_clean, max_TWAS_z)],
               best_hit[, .(gene_clean, twas_z)], by = "gene_clean")
  cmp <- cmp[!is.na(max_TWAS_z) & !is.na(twas_z)]
  cat(sprintf("\nSummary-file max_TWAS_z vs matched TWAS z: %d / %d differ in sign, %d differ in value (>0.01)\n",
              cmp[sign(max_TWAS_z) != sign(twas_z), .N], nrow(cmp),
              cmp[abs(max_TWAS_z - twas_z) > 0.01, .N]))
  setnames(gene_set, "max_TWAS_z", "max_TWAS_z_summary")
}
if ("concordant" %in% names(gene_set)) gene_set[, concordant := NULL]

gene_set <- merge(gene_set, best_hit,  by = "gene_clean", all.x = TRUE)
gene_set <- merge(gene_set, hit_agree, by = "gene_clean", all.x = TRUE)

# ══════════════════════════════════════════════════════════════════════════════
# 5. COLORS (local names — do not overwrite COL_COND from the config)
# ══════════════════════════════════════════════════════════════════════════════

COL_COND_LAB <- c(
  "EtOH\n6h"  = unname(COL_COND["EtOH_T6"]),
  "MBP\n6h"   = unname(COL_COND["MBP_T6"]),
  "EtOH\n24h" = unname(COL_COND["EtOH_T24"]),
  "MBP\n24h"  = unname(COL_COND["MBP_T24"])
)

PANEL_TITLE <- theme(plot.title = element_text(size = FONT_SIZE_PT, face = "bold",
                                               family = FONT_FAMILY))

yn  <- function(x) fifelse(is.na(x), "NA", fifelse(x, "Yes", "No"))
f3  <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, digits = d, format = "f"))
fsc <- function(x) ifelse(is.na(x), "NA", format(x, scientific = TRUE, digits = 2))

# ══════════════════════════════════════════════════════════════════════════════
# 6. PER-GENE FIGURES AND TABLES
# ══════════════════════════════════════════════════════════════════════════════

cat("\n=== Generating comprehensive profiles ===\n")

COMP_DIR <- file.path(FIG_DIR, "comprehensive_profiles")
dir.create(COMP_DIR, showWarnings = FALSE)

gene_set[, c("eqtl_variant_found", "eqtl_pm_EtOH_T6", "eqtl_pm_MBP_T6",
             "eqtl_pm_EtOH_T24", "eqtl_pm_MBP_T24") :=
           list(FALSE, NA_real_, NA_real_, NA_real_, NA_real_)]

for (i in seq_len(nrow(gene_set))) {
  gs     <- gene_set[i]
  g      <- gs$gene_clean
  gname  <- gs$symbol
  var_id <- gs$variant_id
  tc_display <- ifelse(as.character(gs$temporal_class) == "Reversed",
                       "Opposite", as.character(gs$temporal_class))
  etype  <- gs$eqtl_type
  i_traits <- gs$traits
  if (is.na(i_traits) || i_traits == "") i_traits <- gs$intact_traits
  if (is.na(i_traits) || i_traits == "") i_traits <- "unknown"

  cat(sprintf("\n  %s (%s, %s) — %s, INTACT: %s\n",
              gname, etype, tc_display, i_traits, gs$intact_when))

  if (!(g %in% rownames(raw_cpm))) {
    cat("    Gene not in expression matrix, skipping.\n"); next
  }

  # === PANEL A: CPM boxplots ===
  cpm_dt <- merge(data.table(sample_id = colnames(raw_cpm), cpm = raw_cpm[g, ]),
                  meta[, .(sample_id, condition)], by = "sample_id")

  p_cpm <- ggplot(cpm_dt, aes(x = condition, y = cpm, fill = condition)) +
    geom_boxplot(notch = TRUE, outlier.size = 0.3, outlier.alpha = 0.5,
                 linewidth = 0.3, width = 0.65) +
    scale_fill_manual(values = COL_COND_LAB, guide = "none") +
    scale_x_discrete(labels = X_LABS) +
    labs(x = NULL, y = "CPM", title = "Gene expression") +
    NATURE_THEME + PANEL_TITLE

  # === PANEL B: mashr DEG PM ± SD ===
  m_row <- merged[gene_clean == g]
  deg_es <- data.table(
    Timepoint = factor(c("6h", "24h"), levels = c("6h", "24h")),
    pm   = c(m_row$pm_T6,   m_row$pm_T24),
    sd   = c(m_row$sd_T6,   m_row$sd_T24),
    lfsr = c(m_row$lfsr_T6, m_row$lfsr_T24)
  )
  deg_es[, sig_label := fifelse(lfsr < LFSR_SIG, "*", "")]

  p_deg <- ggplot(deg_es, aes(x = Timepoint, y = pm)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60",
               linetype = "dashed") +
    geom_errorbar(aes(ymin = pm - sd, ymax = pm + sd),
                  width = 0.2, linewidth = 0.4, colour = "grey30") +
    geom_point(size = 2.5, shape = 21, fill = OI$blue,
               colour = "black", stroke = 0.4) +
    geom_text(aes(y = pm + sd, label = sig_label),
              vjust = -0.3, size = 3, family = FONT_FAMILY) +
    labs(x = NULL, y = expression("DEG " * log[2]~FC),
         title = paste("DEG effect |", tc_display)) +
    NATURE_THEME + PANEL_TITLE

  # === PANEL C: mashr eQTL PM ± SD (exact variant match, no silent fallback) ===
  eqtl_vg <- rownames(eqtl_pm)[eqtl_gene_clean == g]
  vg <- eqtl_vg[endsWith(eqtl_vg, paste0("_", var_id))][1]

  if (!is.na(vg)) {
    pm4 <- eqtl_pm[vg, c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")]
    sd4 <- eqtl_sd[vg, c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")]
    gene_set[i, `:=`(eqtl_variant_found = TRUE,
                     eqtl_pm_EtOH_T6 = pm4[1], eqtl_pm_MBP_T6 = pm4[2],
                     eqtl_pm_EtOH_T24 = pm4[3], eqtl_pm_MBP_T24 = pm4[4])]

    eqtl_es <- data.table(condition = factor(COND_LEVELS, levels = COND_LEVELS),
                          pm = as.numeric(pm4), sd = as.numeric(sd4))
    delta_T6  <- pm4[2] - pm4[1]
    delta_T24 <- pm4[4] - pm4[3]

    p_eqtl <- ggplot(eqtl_es, aes(x = condition, y = pm, fill = condition)) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60",
                 linetype = "dashed") +
      geom_vline(xintercept = 2.5, linetype = "dotted",
                 linewidth = 0.4, colour = "grey30") +
      geom_errorbar(aes(ymin = pm - sd, ymax = pm + sd),
                    width = 0.25, linewidth = 0.4, colour = "grey30") +
      geom_point(size = 2.5, shape = 21, colour = "black", stroke = 0.4) +
      annotate("text", x = 1.5, y = -Inf, vjust = -0.5,
               label = sprintf("\u0394 = %.3f", delta_T6),
               size = 2, family = FONT_FAMILY, colour = "grey30") +
      annotate("text", x = 3.5, y = -Inf, vjust = -0.5,
               label = sprintf("\u0394 = %.3f", delta_T24),
               size = 2, family = FONT_FAMILY, colour = "grey30") +
      scale_fill_manual(values = COL_COND_LAB, guide = "none") +
      scale_x_discrete(labels = X_LABS) +
      labs(x = NULL, y = "eQTL effect",
           title = paste(etype, "eQTL |", var_id)) +
      NATURE_THEME + PANEL_TITLE
  } else {
    cat("    WARNING: variant", var_id, "not found in mashr eQTL matrix\n")
    p_eqtl <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "eQTL variant\nnot found",
               size = 2.5, family = FONT_FAMILY) +
      theme_void()
  }

  # === PANEL D: Genotype × normalized expression ===
  gt_dt   <- read_genotype(var_id)
  norm_dt <- NULL

  if (!is.null(gt_dt)) {
    norm_list <- lapply(names(BED_CONDITIONS), function(cn) {
      ev <- load_bed_expression(cn, g)
      if (is.null(ev)) return(NULL)
      shared <- intersect(names(ev), gt_dt$vcf_sample)
      if (length(shared) == 0) return(NULL)
      data.table(vcf_sample = shared, norm_expr = ev[shared],
                 condition = factor(BED_CONDITIONS[[cn]], levels = COND_LEVELS))
    })
    norm_dt <- rbindlist(norm_list)
    if (nrow(norm_dt) > 0) {
      norm_dt <- merge(norm_dt, gt_dt[, .(vcf_sample, geno)],
                       by = "vcf_sample")[!is.na(geno)]
    }
  }

  if (!is.null(norm_dt) && nrow(norm_dt) > 0) {
    ref <- gt_dt$ref[1]; alt <- gt_dt$alt[1]
    lab <- c("0" = paste0(ref, "/", ref),
             "1" = paste0(ref, "/", alt),
             "2" = paste0(alt, "/", alt))

    # Collapse rare homozygotes into het, counted on unique individuals
    n_ind <- function(d) norm_dt[geno == d, uniqueN(vcf_sample)]
    if (n_ind(2) > 0 && n_ind(2) < MIN_HOM) {
      norm_dt[geno == 2, geno := 1]
      lab["1"] <- paste0(lab["1"], " + ", lab["2"])
    }
    if (n_ind(0) > 0 && n_ind(0) < MIN_HOM) {
      norm_dt[geno == 0, geno := 1]
      lab["1"] <- paste0(lab["0"], " + ", lab["1"])
    }

    lvl   <- sort(unique(norm_dt$geno))
    n_lvl <- sapply(lvl, n_ind)
    norm_dt[, genotype := factor(geno, levels = lvl,
                                 labels = sprintf("%s\n(n=%d)",
                                                  lab[as.character(lvl)], n_lvl))]

    p_geno <- ggplot(norm_dt, aes(x = genotype, y = norm_expr)) +
      geom_boxplot(aes(fill = condition), outlier.shape = NA,
                   linewidth = 0.3, width = 0.6) +
      geom_point(position = position_jitter(width = 0.12, height = 0, seed = 42),
                 size = 0.4, alpha = 0.5, shape = 16, colour = "grey15") +
      facet_wrap(~ condition, nrow = 1,
                 labeller = as_labeller(STRIP_LABS)) +
      scale_fill_manual(values = COL_COND_LAB, guide = "none") +
      labs(x = NULL, y = "Normalized expression (INT)",
           title = paste("Genotype × expression |", var_id)) +
      NATURE_THEME + PANEL_TITLE +
      theme(strip.background = element_blank(),
            strip.text  = element_text(size = FONT_SIZE_PT, face = "bold",
                                       family = FONT_FAMILY),
            axis.text.x = element_text(size = FONT_SIZE_PT - 1),
            panel.spacing.x = unit(3, "mm"))
  } else {
    cat("    Genotype or BED expression not found for", var_id, "\n")
    p_geno <- ggplot() +
      annotate("text", x = 0.5, y = 0.5,
               label = "Genotype / normalized expression\nnot found",
               size = 2.5, family = FONT_FAMILY) +
      theme_void()
  }

  # === COMBINE ===
  p_row1 <- (p_cpm | p_deg | p_eqtl) + plot_layout(widths = c(2, 1, 2))

  p_full <- (p_row1 / p_geno) +
    plot_layout(heights = c(1, 1)) +
    plot_annotation(
      title = gname,
      theme = theme(plot.title = element_text(size = 12, face = "bold.italic",
                                              family = FONT_FAMILY, hjust = 0))
    )

  fname <- paste0("comp_profile_",
                  gsub("[^A-Za-z0-9]", "_", as.character(etype)), "_",
                  gsub("[^A-Za-z0-9]", "_", as.character(gname)), "_",
                  gsub("[^A-Za-z0-9]", "_", as.character(i_traits)))

  save_fig(p_full, fname, width = FIG_WIDTH, height = 5.5, dir = COMP_DIR)

  # === PER-GENE SUMMARY TABLE (separate file) ===
  gs <- gene_set[i]   # refresh after eQTL columns were filled
  info_dt <- data.table(
    field = c("Gene", "Ensembl ID", "Type", "Temporal class",
              "Trait(s)", "INTACT timing", "INTACT hits (n)",
              "Best INTACT hit", "Best INTACT FDR", "GLCP",
              "GWAS z (TWAS instrument)", "eQTL PM (TWAS instrument)", "TWAS z",
              "DEG PM at INTACT timepoint", "DEG sig at INTACT timepoint",
              "GWAS concordant (best hit)", "TWAS concordant (best hit)",
              "GWAS concordant (all hits)", "TWAS concordant (all hits)",
              "DEG PM 6h", "DEG LFSR 6h", "DEG PM 24h", "DEG LFSR 24h",
              "Profiled eQTL variant",
              "eQTL PM EtOH 6h", "eQTL PM MBP 6h", "eQTL \u0394 6h",
              "eQTL PM EtOH 24h", "eQTL PM MBP 24h", "eQTL \u0394 24h"),
    value = c(gname, g, etype, tc_display,
              i_traits, gs$intact_when, as.character(gs$n_intact_hits),
              paste(gs$best_trait, gs$best_condition, sep = " / "),
              fsc(gs$best_FDR_intact), f3(gs$best_GLCP),
              f3(gs$gwas_z, 2), f3(gs$eqtl_pm_instrument), f3(gs$twas_z, 2),
              f3(gs$deg_pm_matched, 4), yn(gs$deg_sig_matched),
              yn(gs$conc_gwas), yn(gs$conc_twas),
              gs$conc_gwas_all, gs$conc_twas_all,
              f3(m_row$pm_T6, 4), fsc(m_row$lfsr_T6),
              f3(m_row$pm_T24, 4), fsc(m_row$lfsr_T24),
              var_id,
              f3(gs$eqtl_pm_EtOH_T6), f3(gs$eqtl_pm_MBP_T6),
              f3(gs$eqtl_pm_MBP_T6 - gs$eqtl_pm_EtOH_T6),
              f3(gs$eqtl_pm_EtOH_T24), f3(gs$eqtl_pm_MBP_T24),
              f3(gs$eqtl_pm_MBP_T24 - gs$eqtl_pm_EtOH_T24))
  )
  fwrite(info_dt, file.path(COMP_DIR, paste0(fname, "_summary.txt")), sep = "\t")
  cat("    Saved:", paste0(fname, "_summary.txt"), "\n")
}

cat(sprintf("\nProfiles saved to: %s\n", COMP_DIR))

# ══════════════════════════════════════════════════════════════════════════════
# 7. COMBINED TABLES
# ══════════════════════════════════════════════════════════════════════════════

gene_set[, `:=`(eqtl_delta_T6  = eqtl_pm_MBP_T6  - eqtl_pm_EtOH_T6,
                eqtl_delta_T24 = eqtl_pm_MBP_T24 - eqtl_pm_EtOH_T24)]

fwrite(gene_set, file.path(FIG_DIR, "comprehensive_profile_genes.txt"), sep = "\t")
cat("Saved: comprehensive_profile_genes.txt\n")

fwrite(hits[, .(gene_clean, trait, condition, timepoint, FDR_intact,
                gwas_z, eqtl_pm, twas_z, mashr_pm_matched, deg_sig_matched,
                conc_gwas, conc_twas)],
       file.path(FIG_DIR, "comprehensive_profile_intact_hits.txt"), sep = "\t")
cat("Saved: comprehensive_profile_intact_hits.txt\n")

cat("\nDone.\n")
