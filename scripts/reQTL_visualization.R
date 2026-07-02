#!/usr/bin/env Rscript
################################################################################
# create_eQTL_plots_combo4.R
# For each gene+variant pair in a user-provided list:
#   1. Genotype x expression boxplot faceted by condition (3 contrasts)
#   2. Forest plot of mashr effect sizes across all 4 conditions
#
# Usage: Rscript create_eQTL_plots_combo4.R <gene_variant_list.txt>
# Input file: tab-separated, columns: gene_id, variant_id (no header)
# Example: ENSG00000100276  20:49935142:G:T
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

################################################################################
# CONFIG
################################################################################

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  cat("Usage: Rscript create_eQTL_plots_combo4.R <gene_variant_list.txt>\n")
  quit(status = 1)
}

gene_list_file <- args[1]

base_dir   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir   <- file.path(base_dir, "mash_results")
vcf_file   <- file.path(base_dir, "starter_files",
                        "GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.vcf.gz")
output_dir <- file.path(base_dir, "eQTL_plots")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Conditions: name matches BED file label and metadata Treatment values
CONDITIONS <- list(
  list(name = "MBP_T6",   label = "MBP T6",
       bed  = "MBP_T6",   treatment = "MBP_500nM", timepoint = "6"),
  list(name = "EtOH_T6",  label = "EtOH T6",
       bed  = "EtOH_T6",  treatment = "EtOH",      timepoint = "6"),
  list(name = "MBP_T24",  label = "MBP T24",
       bed  = "MBP_T24",  treatment = "MBP_500nM", timepoint = "24"),
  list(name = "EtOH_T24", label = "EtOH T24",
       bed  = "EtOH_T24", treatment = "EtOH",      timepoint = "24")
)

# Contrasts for boxplot faceting
CONTRASTS <- list(
  list(name = "MBP vs EtOH — T6",  trt = "MBP_T6",  ctrl = "EtOH_T6"),
  list(name = "MBP vs EtOH — T24", trt = "MBP_T24", ctrl = "EtOH_T24"),
  list(name = "MBP T6 vs T24",     trt = "MBP_T6",  ctrl = "MBP_T24")
)

geno_colors <- c("#c25757", "#e9c61d", "#3A68AE")

################################################################################
# LOAD DATA
################################################################################

cat("Loading metadata...\n")
load(file.path(base_dir, "starter_files", "GxP_SamplesRemoved_01182026.RData"))

cat("Loading mashr results...\n")
mean_all <- as.data.frame(readRDS(file.path(mash_dir, "mash_posterior_mean_combined.rds")))
sd_all   <- as.data.frame(readRDS(file.path(mash_dir, "mash_posterior_SD_combined.rds")))
lfsr_all <- as.data.frame(readRDS(file.path(mash_dir, "mash_lfsr_combined.rds")))

# Derive condition names and colors directly from mashr output
MASH_CONDITIONS <- colnames(mean_all)
cat("Conditions in mashr output:", paste(MASH_CONDITIONS, collapse = ", "), "\n")

cols_condition <- setNames(
  c("#C0392B", "#2980B9", "#922B21", "#1A5276"),
  MASH_CONDITIONS
)

cat("Reading VCF sample names...\n")
vcf_header  <- fread(cmd = paste("zcat", vcf_file, "| grep '^#CHROM'"), header = FALSE)
vcf_samples <- as.character(vcf_header[1, 10:ncol(vcf_header)])

################################################################################
# HELPER: load expression from BED file
################################################################################

load_expression <- function(bed_label, gene_id) {
  bed_file <- file.path(base_dir, paste0("GxP-eQTL_", bed_label, "_int.bed.gz"))
  if (!file.exists(bed_file)) stop("BED file not found: ", bed_file)

  header     <- fread(cmd = paste("zcat", bed_file, "| head -1"), header = FALSE)
  sample_ids <- as.character(header[1, 5:ncol(header)])

  gene_row <- fread(
    cmd    = paste0("zcat ", bed_file, " | grep -m1 '\t", gene_id, "\t'"),
    header = FALSE
  )

  if (nrow(gene_row) == 0) stop("Gene ", gene_id, " not found in ", bed_file)

  expr <- as.numeric(gene_row[1, 5:ncol(gene_row)])
  names(expr) <- sample_ids
  expr
}

################################################################################
# HELPER: extract genotype dosage from VCF
################################################################################

load_genotype <- function(variant_id) {
  parts <- strsplit(variant_id, ":")[[1]]
  chrom <- parts[1]; pos <- as.numeric(parts[2])
  ref   <- parts[3]; alt <- parts[4]

  tabix_cmd <- ifelse(Sys.which("tabix") == "", "tabix", Sys.which("tabix"))

  try_tabix <- function(chr, p) {
    cmd <- paste0(tabix_cmd, " ", vcf_file, " ", chr, ":", p, "-", p)
    tryCatch(fread(cmd = cmd, header = FALSE, sep = "\t"),
             error = function(e) data.table())
  }

  vd <- try_tabix(chrom, pos)
  if (nrow(vd) == 0) vd <- try_tabix(chrom, pos - 1)
  if (nrow(vd) == 0) vd <- try_tabix(paste0("chr", chrom), pos)
  if (nrow(vd) == 0) vd <- try_tabix(paste0("chr", chrom), pos - 1)
  if (nrow(vd) == 0) stop("Variant not found: ", variant_id)

  vd <- vd[V4 == ref & V5 == alt, ]
  if (nrow(vd) == 0) stop("REF/ALT mismatch for: ", variant_id)
  if (nrow(vd) > 1)  vd <- vd[1, ]

  format_field <- as.character(vd[1, 9])
  genotypes    <- as.character(vd[1, 10:ncol(vd)])
  names(genotypes) <- vcf_samples

  has_ds <- grepl("DS", format_field)

  dosage <- sapply(genotypes, function(gt) {
    fields <- strsplit(gt, ":")[[1]]
    if (has_ds) {
      fmt_parts <- strsplit(format_field, ":")[[1]]
      ds_idx    <- which(fmt_parts == "DS")
      if (length(ds_idx) > 0 && length(fields) >= ds_idx) {
        ds_val <- suppressWarnings(as.numeric(fields[ds_idx]))
        if (!is.na(ds_val)) return(ds_val)
      }
    }
    gt_field <- fields[1]
    if (gt_field %in% c("./.", ".|.", ".", "")) return(NA)
    alleles <- strsplit(gt_field, "[/|]")[[1]]
    sum(as.numeric(alleles), na.rm = TRUE)
  })

  list(dosage = dosage, ref = ref, alt = alt)
}

################################################################################
# HELPER: build plot data for one condition
################################################################################

build_condition_data <- function(cond, gene_id, dosage) {
  expr <- tryCatch(
    load_expression(cond$bed, gene_id),
    error = function(e) { cat("  Warning:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(expr)) return(NULL)

  meta_sub <- c2[c2$Treatment == cond$treatment &
                 c2$Timepoint == cond$timepoint, ]

  data_list <- lapply(rownames(meta_sub), function(rna_id) {
    lp_id <- c2[rna_id, "dbGaP_ID"]
    if (!lp_id %in% names(expr))   return(NULL)
    if (!lp_id %in% names(dosage)) return(NULL)
    data.frame(
      rna_id     = rna_id,
      dbgap_id   = lp_id,
      genotype   = round(dosage[lp_id]),
      expression = expr[lp_id],
      condition  = cond$name,
      label      = cond$label,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, Filter(Negate(is.null), data_list))
}

################################################################################
# PLOT 1: Genotype x expression boxplot for one contrast
################################################################################

make_boxplot <- function(plot_data, contrast, ref, alt) {
  geno_levels        <- c(paste0(ref, "/", ref),
                          paste0(ref, "/", alt),
                          paste0(alt, "/", alt))
  names(geno_colors) <- geno_levels

  ctrl_label <- CONDITIONS[[which(sapply(CONDITIONS, `[[`, "name") == contrast$ctrl)]]$label
  trt_label  <- CONDITIONS[[which(sapply(CONDITIONS, `[[`, "name") == contrast$trt)]]$label

  df <- plot_data %>%
    filter(condition %in% c(contrast$trt, contrast$ctrl)) %>%
    mutate(
      geno_label = case_when(
        genotype == 0 ~ paste0(ref, "/", ref),
        genotype == 1 ~ paste0(ref, "/", alt),
        genotype == 2 ~ paste0(alt, "/", alt),
        TRUE          ~ NA_character_
      ),
      geno_label = factor(geno_label, levels = geno_levels),
      label      = factor(label, levels = c(ctrl_label, trt_label))
    ) %>%
    filter(!is.na(geno_label))

  if (nrow(df) < 6) return(NULL)

  ggplot(df, aes(x = geno_label, y = expression, fill = geno_label)) +
    geom_boxplot(notch = TRUE, notchwidth = 0.5, outlier.shape = NA,
                 linewidth = 0.7, width = 0.65) +
    geom_smooth(method = "lm", se = FALSE, color = "black",
                linewidth = 1, aes(group = 1)) +
    geom_point(color = "black", size = 1.0, alpha = 1.0,
               position = position_jitter(width = 0.1, seed = 42)) +
    scale_fill_manual(values = geno_colors) +
    facet_wrap(~ label) +
    labs(title = contrast$name,
         x     = "Genotype",
         y     = "Normalized Expression") +
    theme_classic(base_size = 13) +
    theme(legend.position  = "none",
          plot.title       = element_text(hjust = 0.5, face = "bold"),
          strip.text       = element_text(face = "bold", size = 12),
          strip.background = element_rect(fill = "grey93", color = NA))
}

################################################################################
# PLOT 2: Forest plot of mashr effect sizes across 4 conditions
################################################################################

make_forest_plot <- function(gene_id, variant_id) {
  uniq_id <- paste0(gene_id, "_", variant_id)

  if (!uniq_id %in% rownames(mean_all)) {
    cat("  Warning: variant-gene pair not found in mashr output:", uniq_id, "\n")
    return(NULL)
  }

  df <- data.frame(
    condition = factor(MASH_CONDITIONS, levels = rev(MASH_CONDITIONS)),
    effect    = as.numeric(mean_all[uniq_id, ]),
    se        = as.numeric(sd_all[uniq_id, ]),
    lfsr      = as.numeric(lfsr_all[uniq_id, ])
  ) %>%
    mutate(
      ci_lo = effect - 1.96 * se,
      ci_hi = effect + 1.96 * se,
      sig   = lfsr < 0.05
    )

  ggplot(df, aes(x = effect, y = condition, color = condition)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "grey50", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi),
                   height = 0.2, linewidth = 0.8) +
    geom_point(aes(shape = sig), size = 3.5) +
    scale_color_manual(values = cols_condition) +
    scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                       labels = c("TRUE" = "lfsr < 0.05", "FALSE" = "ns"),
                       name   = "Significance") +
    labs(title = "Mashr effect sizes across conditions",
         x     = "Posterior mean effect size (\u00b1 1.96 SD)",
         y     = NULL) +
    theme_bw(base_size = 13) +
    theme(legend.position  = "right",
          panel.grid.minor = element_blank(),
          plot.title       = element_text(hjust = 0.5, face = "bold")) +
    guides(color = "none")
}

################################################################################
# MAIN LOOP
################################################################################

cat("Reading gene-variant list...\n")
gene_list <- fread(gene_list_file, header = FALSE, sep = "\t",
                   col.names = c("gene_id", "variant_id"))
cat("Plotting", nrow(gene_list), "gene-variant pairs\n")

for (i in seq_len(nrow(gene_list))) {
  gene_id    <- gene_list$gene_id[i]
  variant_id <- gene_list$variant_id[i]

  cat(sprintf("\n[%d/%d] %s  %s\n", i, nrow(gene_list), gene_id, variant_id))

  geno <- tryCatch(
    load_genotype(variant_id),
    error = function(e) {
      cat("  Genotype error:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(geno)) next

  all_expr  <- lapply(CONDITIONS, function(cond) {
    build_condition_data(cond, gene_id, geno$dosage)
  })
  plot_data <- do.call(rbind, Filter(Negate(is.null), all_expr))

  if (is.null(plot_data) || nrow(plot_data) < 10) {
    cat("  Skipping: insufficient data\n")
    next
  }

  cat("  Samples with data:", nrow(plot_data), "\n")

  box_plots <- lapply(CONTRASTS, make_boxplot,
                      plot_data = plot_data,
                      ref = geno$ref,
                      alt = geno$alt)
  box_plots <- Filter(Negate(is.null), box_plots)

  p_forest <- make_forest_plot(gene_id, variant_id)

  if (length(box_plots) == 3) {
    top_row <- box_plots[[1]] | box_plots[[2]] | box_plots[[3]]
  } else {
    top_row <- wrap_plots(box_plots)
  }

  if (!is.null(p_forest)) {
    p_combined <- top_row / p_forest +
      plot_layout(heights = c(2, 1)) +
      plot_annotation(
        title = paste0(gene_id, "  |  ", variant_id),
        theme = theme(plot.title = element_text(hjust = 0.5,
                                                face = "bold", size = 14))
      )
  } else {
    p_combined <- top_row +
      plot_annotation(
        title = paste0(gene_id, "  |  ", variant_id),
        theme = theme(plot.title = element_text(hjust = 0.5,
                                                face = "bold", size = 14))
      )
  }

  out_file <- file.path(output_dir,
                        paste0(gene_id, "_",
                               gsub(":", "_", variant_id), ".png"))
  ggsave(out_file, p_combined, width = 16, height = 10, dpi = 300)
  cat("  Saved:", basename(out_file), "\n")
}

cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")