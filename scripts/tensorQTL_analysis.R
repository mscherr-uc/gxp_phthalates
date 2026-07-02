#!/usr/bin/env Rscript
################################################################################
# tensorQTL_analysis.R
# Analyze tensorQTL results: QQ plots and eGene summary across PCA iterations
################################################################################

library(ggplot2)
library(dplyr)
library(tidyr)

# Configuration
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
tensor_dir <- file.path(base_dir, "tensor_cis")
output_dir <- file.path(tensor_dir, "analysis")
dir.create(output_dir, showWarnings = FALSE)
today <- format(Sys.time(), "%m%d%Y")

timepoints <- c(6, 24)
conditions <- c("MBP", "EtOH")
max_pcs <- 30
fdr_threshold <- 0.1

load_tensorqtl_results <- function(tensor_dir, pc_label, cond, tp) {
  
  concat_file <- file.path(tensor_dir, pc_label,
                           paste0(cond, "_T", tp, "_cis.cis_qtl.txt.gz"))
  
  if (!file.exists(concat_file)) {
    cat("  Skipping", pc_label, cond, "T", tp, "— concatenated file not found\n")
    return(NULL)
  }
  
  res <- tryCatch(
    read.table(concat_file, header = TRUE, sep = "\t", fill = TRUE),
    error = function(e) {
      cat("  Skipping", pc_label, cond, "T", tp, "— file read error:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  
  if (is.null(res)) return(NULL)
  
  # Drop any incomplete rows
  res <- res[complete.cases(res), ]
  
  # Parse chromosome from variant_id (format: chr:pos:ref:alt)
  chrs_present <- unique(as.integer(gsub(":.*", "", res$variant_id)))
  chrs_present <- chrs_present[!is.na(chrs_present)]
  
  if (length(chrs_present) < 22) {
    cat("  Skipping", pc_label, cond, "T", tp, "— only", length(chrs_present), 
        "of 22 chromosomes present (missing:", 
        paste(sort(setdiff(1:22, chrs_present)), collapse = ", "), ")\n")
    return(NULL)
  }
  
  return(res)
}

################################################################################
# Part 1: QQ plots for each condition-timepoint (all PCA iterations overlaid)
################################################################################

cat("Generating QQ plots...\n")

for (tp in timepoints) {
  for (cond in conditions) {
    cat("Processing", cond, "T", tp, "\n")
    
    # Collect data for all PCA iterations
    qq_data_list <- list()
    
    for (n_pc in 0:max_pcs) {
  if (n_pc == 0) {
    pc_label <- "PC0"
  } else {
    pc_label <- paste0("PC1-", n_pc)
  }

  res <- load_tensorqtl_results(tensor_dir, pc_label, cond, tp)
  if (is.null(res)) next
      
      # Extract p-values and calculate observed/expected
      pvals <- res$pval_beta
      pvals <- pvals[!is.na(pvals)]
      n <- length(pvals)
      
      observed <- -log10(sort(pvals))
      expected <- -log10(ppoints(n))
      
      qq_data_list[[pc_label]] <- data.frame(
        expected = expected,
        observed = observed,
        pc_label = pc_label,
        n_pc = n_pc
      )
    }
    
    # Combine data
    if (length(qq_data_list) == 0) {
      cat("  No data found for", cond, "T", tp, "\n")
      next
    }
    
    qq_data <- do.call(rbind, qq_data_list)
    
    # Create QQ plot with gradient color
    p <- ggplot(qq_data, aes(x = expected, y = observed, color = n_pc, group = pc_label)) +
      geom_point(alpha = 0.4, size = 1) +
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
      labs(
        title = paste("QQ Plot -", cond, "T", tp),
        subtitle = "PCA iterations (0-15)",
        x = "Expected -log10(p)",
        y = "Observed -log10(p)",
        color = "Number of PCs"
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(size = 14, face = "bold"),
        legend.position = "right"
      ) +
      scale_color_viridis_c(option = "turbo")
    
    # Save plot
    filename <- file.path(output_dir, paste0(today, "_QQ_tensorQTL_", cond, "_T", tp, ".png"))
    ggsave(filename, p, width = 10, height = 8, dpi = 300)
    cat("  Saved:", filename, "\n")
  }
}

################################################################################
# Part 2: eGene summary table (number of eGenes at 10% FDR)
################################################################################

cat("\nGenerating eGene summary table...\n")

# Initialize summary table
summary_table <- data.frame(
  PCs = 0:max_pcs
)

for (tp in timepoints) {
  for (cond in conditions) {
    col_name <- paste0(cond, "_T", tp)
    summary_table[[col_name]] <- 0
    
    for (n_pc in 0:max_pcs) {
  if (n_pc == 0) {
    pc_label <- "PC0"
  } else {
    pc_label <- paste0("PC1-", n_pc)
  }

  res <- load_tensorqtl_results(tensor_dir, pc_label, cond, tp)
  if (is.null(res)) next
      
      # Count eGenes at FDR < 10%
      n_egenes <- sum(res$qval < fdr_threshold, na.rm = TRUE)
      
      # Update summary table
      summary_table[summary_table$PCs == n_pc, col_name] <- n_egenes
      
      cat(cond, "T", tp, pc_label, ":", n_egenes, "eGenes\n")
    }
  }
}

# Save summary table
output_file <- file.path(output_dir, paste0(today, "_eGene_Summary_FDR10.txt"))
write.table(summary_table, output_file, quote = FALSE, sep = "\t", row.names = FALSE)

# Plot eGenes vs number of PCs per condition
egene_long <- summary_table %>%
  pivot_longer(cols = -PCs, names_to = "Condition", values_to = "eGenes")

p_egenes <- ggplot(egene_long, aes(x = PCs, y = eGenes, color = Condition, group = Condition)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 0:max_pcs) +
  scale_color_brewer(palette = "Set1") +
  labs(
    title = "eGenes by Number of Expression PCs",
    x     = "Number of PCs",
    y     = "eGenes (FDR < 10%)",
    color = "Condition"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor  = element_blank(),
    panel.border      = element_rect(color = "black"),
    axis.text         = element_text(color = "black"),
    axis.title        = element_text(color = "black"),
    axis.ticks        = element_line(color = "black"),
    legend.text       = element_text(color = "black"),
    legend.title      = element_text(color = "black"),
    plot.title        = element_text(face = "bold", color = "black")
  )

plot_file <- file.path(output_dir, paste0(today, "_eGene_Summary_FDR10.png"))
ggsave(plot_file, p_egenes, width = 8, height = 5, dpi = 300)

cat("Saved eGene plot to:", plot_file, "\n")
cat("\nSaved eGene summary to:", output_file, "\n")

# Print summary
cat("\n=== Summary ===\n")
cat("Total QQ plots:", length(timepoints) * length(conditions), "\n")
cat("PCA iterations analyzed: 0 -", max_pcs, "\n")

# Find optimal PCA number per condition (most eGenes)
cat("\nOptimal PCA counts (max eGenes):\n")
for (col in colnames(summary_table)[-1]) {
  max_idx <- which.max(summary_table[[col]])
  max_pcs_opt <- summary_table$PCs[max_idx]
  max_egenes <- summary_table[[col]][max_idx]
  cat(sprintf("  %s: %d PCAs (%d eGenes)\n", col, max_pcs_opt, max_egenes))
}

################################################################################
# Summary statistics
################################################################################

cat("\nGenerating p-value correlation summary...\n")

summary_list <- list()

for (tp in timepoints) {
  for (cond in conditions) {
    for (n_pc in 0:max_pcs) {
  if (n_pc == 0) {
    pc_label <- "PC0"
  } else {
    pc_label <- paste0("PC1-", n_pc)
  }

  res <- load_tensorqtl_results(tensor_dir, pc_label, cond, tp)
  if (is.null(res)) next
      res_filt <- res[!is.na(res$pval_nominal) & !is.na(res$pval_beta), ]
      
      # Calculate correlation
      cor_pearson <- cor(res_filt$pval_nominal, res_filt$pval_beta, method = "pearson")
      cor_spearman <- cor(res_filt$pval_nominal, res_filt$pval_beta, method = "spearman")
      
      # Calculate median ratio
      median_ratio <- median(res_filt$pval_beta / res_filt$pval_nominal, na.rm = TRUE)
      
      summary_list[[paste(cond, tp, pc_label, sep = "_")]] <- data.frame(
        Condition = cond,
        Timepoint = tp,
        n_PC = n_pc,
        Pearson_cor = cor_pearson,
        Spearman_cor = cor_spearman,
        Median_ratio = median_ratio,
        N_tests = nrow(res_filt)
      )
    }
  }
}

# Combine summary
summary_df <- do.call(rbind, summary_list)
rownames(summary_df) <- NULL

# Save summary
output_file <- file.path(output_dir, paste0(today, "_PvalCorrelation_Summary.txt"))
write.table(summary_df, output_file, quote = FALSE, sep = "\t", row.names = FALSE)
cat("Saved summary to:", output_file, "\n")

# Print summary
cat("\nP-value correlation summary:\n")
print(summary_df)

cat("\n=== Complete ===\n")