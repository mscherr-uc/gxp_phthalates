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
  cat("Usage: forest_plot.R <gene_variant_list.txt>\n")
  quit(status = 1)
}

gene_list_file <- args[1]

base_dir   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir   <- file.path(base_dir, "mash_results")
output_dir <- file.path(mash_dir, "ASHG/forest_plot")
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
  list(name = "MBP vs EtOH — T24", trt = "MBP_T24", ctrl = "EtOH_T24")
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

  p_forest <- make_forest_plot(gene_id, variant_id)


  out_file <- file.path(output_dir,
                        paste0(gene_id, "_",
                               gsub(":", "_", variant_id), ".png"))
  ggsave(out_file, p_forest, width = 16, height = 10, dpi = 300)
  cat("  Saved:", basename(out_file), "\n")
}

cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")