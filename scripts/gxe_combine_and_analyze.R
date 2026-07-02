#!/usr/bin/env Rscript
################################################################################
# gxe_combine_and_analyze.R
# Combine GxE interaction model chunks, apply FDR, generate plots.
#
# Usage: Rscript gxe_combine_and_analyze.R <daps|tensor> <6|24> <nchunks>
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(annotables)
})

args    <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: script.R <daps|tensor> <6|24> <nchunks>")
STRATEGY <- args[1]
TP       <- as.integer(args[2])
NCHUNKS  <- as.integer(args[3])

TX_COND  <- paste0("MBP_T",  TP)
CTL_COND <- paste0("EtOH_T", TP)
today    <- format(Sys.time(), "%m%d%Y")

cat(sprintf("Combining: strategy=%s TP=T%d nchunks=%d\n", STRATEGY, TP, NCHUNKS))

base_dir   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
chunk_dir  <- file.path(base_dir, "GxE_interaction",
                         paste0(STRATEGY, "_T", TP), "chunks")
out_dir    <- file.path(base_dir, "GxE_interaction",
                         paste0(STRATEGY, "_T", TP))
plot_dir   <- file.path(out_dir, "plots")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

FDR_THRESH <- 0.10

BASE_THEME <- theme_bw(base_size = 13) +
  theme(panel.border     = element_rect(color = "black"),
        panel.grid.minor = element_blank(),
        axis.text        = element_text(color = "black"),
        axis.title       = element_text(color = "black"),
        axis.ticks       = element_line(color = "black"),
        plot.title       = element_text(face = "bold", size = 14),
        plot.subtitle    = element_text(size = 11, color = "grey30"),
        strip.background = element_rect(fill = "grey92", color = "black"),
        strip.text       = element_text(face = "bold"))

save_plot <- function(p, name, w=9, h=6) {
  f <- file.path(plot_dir, paste0(today, "_", name, ".png"))
  ggsave(f, p, width=w, height=h, dpi=300)
  cat("Saved:", basename(f), "\n")
}

###############################################################################
# Combine chunks
###############################################################################

cat("\n=== Combining chunks ===\n")
chunk_files <- file.path(chunk_dir,
                          sprintf("chunk%03d_of_%03d.txt.gz",
                                  seq_len(NCHUNKS), NCHUNKS))
found <- chunk_files[file.exists(chunk_files)]
missing <- NCHUNKS - length(found)
if (missing > 0) cat("WARNING:", missing, "chunk files missing\n")
cat("Reading", length(found), "chunk files...\n")

res <- rbindlist(lapply(found, fread), fill = TRUE)
cat("Total results:", nrow(res), "\n")

if (nrow(res) == 0) stop("No results to analyze")

###############################################################################
# Add gene symbols
###############################################################################

grch38_unq <- grch38 %>%
  filter(chr %in% as.character(1:22), grepl("protein", biotype)) %>%
  distinct(ensgene, .keep_all = TRUE) %>%
  dplyr::select(gene = ensgene, symbol, chr, start, end)

res <- merge(res, grch38_unq, by = "gene", all.x = TRUE)

###############################################################################
# FDR correction on interaction p-value
###############################################################################

cat("\n=== Applying FDR correction ===\n")
res[, interaction_FDR := p.adjust(interaction_pval, method = "BH")]
res[, interaction_qval := {
  tryCatch(qvalue::qvalue(interaction_pval)$qvalues,
           error = function(e) p.adjust(interaction_pval, method = "BH"))
}]

n_sig_FDR  <- sum(res$interaction_FDR  < FDR_THRESH, na.rm = TRUE)
n_sig_qval <- sum(res$interaction_qval < FDR_THRESH, na.rm = TRUE)
lambda <- round(median(qchisq(1 - res$interaction_pval[!is.na(res$interaction_pval)],
                               df = 1)) / qchisq(0.5, 1), 3)

cat(sprintf("Lambda (genomic inflation): %.3f\n", lambda))
cat(sprintf("Significant at FDR < %.2f (BH):    %d / %d\n",
            FDR_THRESH, n_sig_FDR,  nrow(res)))
cat(sprintf("Significant at FDR < %.2f (qvalue): %d / %d\n",
            FDR_THRESH, n_sig_qval, nrow(res)))

###############################################################################
# Save full results
###############################################################################

out_file <- file.path(out_dir,
                       paste0("GxE_results_", STRATEGY, "_T", TP, ".txt.gz"))
fwrite(res[order(interaction_pval)], out_file, sep="\t", quote=FALSE)
cat("Saved:", basename(out_file), "\n")

# Significant hits table
sig_res <- res[interaction_FDR < FDR_THRESH][order(interaction_FDR)]
if (nrow(sig_res) > 0) {
  sig_file <- file.path(out_dir,
                         paste0("GxE_significant_", STRATEGY, "_T", TP, ".txt"))
  fwrite(sig_res[, .(gene, symbol, variant_id, chr, n_samples,
                      dosage_effect, condition_effect,
                      interaction_effect, interaction_se,
                      interaction_pval, interaction_FDR, interaction_qval)],
         sig_file, sep="\t", quote=FALSE)
  cat("Significant hits saved:", basename(sig_file), "\n")
  cat("\nTop 10 significant GxE interactions:\n")
  print(sig_res[1:min(10, nrow(sig_res)),
                .(gene, symbol, variant_id, interaction_effect,
                  interaction_pval, interaction_FDR)])
}

###############################################################################
# PLOT 1 — QQ plot
###############################################################################

cat("\n=== Generating plots ===\n")

pvals <- res$interaction_pval[!is.na(res$interaction_pval) &
                                res$interaction_pval > 0]
n     <- length(pvals)
qq_df <- data.frame(
  expected = -log10(seq_len(n) / (n + 1)),
  observed = -log10(sort(pvals))
)

p1 <- ggplot(qq_df, aes(x = expected, y = observed)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              color = "black", linewidth = 0.8) +
  geom_line(color = "#C0392B", linewidth = 1.5) +
  labs(title    = sprintf("GxE Interaction QQ — %s T%d (%s SNP selection)",
                           TX_COND, TP, toupper(STRATEGY)),
       subtitle = sprintf("n = %d  |  \u03bb = %.3f  |  FDR<10%%: %d genes",
                          n, lambda, n_sig_FDR),
       x = "Expected -log10(p)", y = "Observed -log10(p)") +
  BASE_THEME

save_plot(p1, paste0("01_QQ_", STRATEGY, "_T", TP), w=8, h=8)

###############################################################################
# PLOT 2 — P-value histogram with pi0
###############################################################################

pi0    <- round(tryCatch(qvalue::qvalue(pvals)$pi0,
                          error = function(e) mean(pvals > 0.5) * 2), 3)
n_bins <- 40
null_y <- (length(pvals) * pi0) / n_bins

p2 <- ggplot(data.frame(p = pvals), aes(x = p)) +
  geom_histogram(bins = n_bins, fill = "#C0392B", color = NA, alpha = 0.75) +
  geom_hline(yintercept = null_y, linetype = "dashed",
             color = "grey40", linewidth = 0.7) +
  annotate("text", x = 0.75, y = null_y * 1.15,
           label = bquote(pi[0] == .(pi0)), size = 4.5, color = "grey20") +
  scale_x_continuous("Interaction p-value", expand = c(0, 0)) +
  scale_y_continuous("Number of gene-SNP pairs",
                     expand = expansion(mult = c(0, 0.1))) +
  labs(title    = sprintf("GxE p-value distribution — %s T%d (%s)",
                           TX_COND, TP, toupper(STRATEGY)),
       subtitle = sprintf("Dashed = expected null (pi0 = %.3f)", pi0)) +
  BASE_THEME

save_plot(p2, paste0("02_pval_hist_", STRATEGY, "_T", TP), w=7, h=5)

###############################################################################
# PLOT 3 — Volcano: interaction effect vs -log10(p)
###############################################################################

res[, log10p := -log10(interaction_pval)]
res[, sig := interaction_FDR < FDR_THRESH]

label_df <- res[sig == TRUE][order(-log10p)][
  seq_len(min(15, sum(res$sig, na.rm=TRUE)))]
label_df[, label := ifelse(!is.na(symbol) & symbol != "", symbol, gene)]

p3 <- ggplot(res, aes(x = interaction_effect, y = log10p)) +
  geom_point(aes(color = sig), size = 0.8, alpha = 0.5) +
  geom_hline(yintercept = -log10(max(res$interaction_pval[res$interaction_FDR < FDR_THRESH],
                                      na.rm = TRUE)),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  ggrepel::geom_text_repel(data = label_df,
                            aes(label = label),
                            size = 3, fontface = "italic",
                            max.overlaps = 20,
                            segment.color = "grey50", segment.size = 0.3) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#C0392B"),
                     guide = "none") +
  labs(title    = sprintf("GxE Volcano — %s T%d (%s)",
                           TX_COND, TP, toupper(STRATEGY)),
       subtitle = sprintf("FDR < 10%%: %d genes", n_sig_FDR),
       x = "Interaction effect (MBP - EtOH eQTL beta)",
       y = "-log10(interaction p-value)") +
  BASE_THEME

save_plot(p3, paste0("03_volcano_", STRATEGY, "_T", TP), w=9, h=6)

###############################################################################
# PLOT 4 — Effect sizes: dosage (eQTL in EtOH) vs interaction (MBP delta)
###############################################################################

p4 <- ggplot(res[!is.na(dosage_effect) & !is.na(interaction_effect)],
             aes(x = dosage_effect, y = interaction_effect, color = sig)) +
  geom_point(size = 0.7, alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.4) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#C0392B"),
                     name = paste0("FDR < ", FDR_THRESH * 100, "%")) +
  labs(title    = sprintf("eQTL effect (EtOH) vs interaction effect — T%d (%s)", TP, toupper(STRATEGY)),
       subtitle = "x-axis = eQTL beta in EtOH; y-axis = additional effect in MBP",
       x = "Dosage effect (EtOH baseline eQTL beta)",
       y = "Interaction effect (MBP - EtOH delta)") +
  BASE_THEME + theme(legend.position = "bottom")

save_plot(p4, paste0("04_effect_scatter_", STRATEGY, "_T", TP), w=8, h=6)

###############################################################################
# Summary
###############################################################################

cat(sprintf("\n=== SUMMARY: %s T%d (%s) ===\n", TX_COND, TP, toupper(STRATEGY)))
cat(sprintf("Total gene-SNP pairs tested: %d\n", nrow(res)))
cat(sprintf("Lambda:                      %.3f\n", lambda))
cat(sprintf("pi0:                         %.3f\n", pi0))
cat(sprintf("Significant (BH FDR < 10%%):  %d\n", n_sig_FDR))
cat(sprintf("Significant (qvalue < 10%%):  %d\n", n_sig_qval))
cat(sprintf("Output directory: %s\n", out_dir))
cat("\n=== COMPLETE ===\n")