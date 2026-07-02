#!/usr/bin/env Rscript
################################################################################
# check_mashr_enrichment.R
# Test whether mashr-classified reGenes are enriched for low p-values
# in the GxE interaction model results.
#
# Three tests:
#   1. Wilcoxon rank-sum: are interaction p-values lower for reGenes vs eGenes?
#   2. KS test: do reGenes have a different p-value distribution?
#   3. Proportion test at multiple thresholds: are reGenes overrepresented
#      among significant interaction hits?
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

today    <- format(Sys.time(), "%m%d%Y")
base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir <- file.path(base_dir, "mash_results")
gxe_dir  <- file.path(base_dir, "GxE_interaction")
out_dir  <- file.path(gxe_dir,  "mashr_enrichment_check")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

lfsr_threshold <- 0.05; fc_threshold <- 2; min_effect <- 0.1

###############################################################################
# Load mashr classifications
###############################################################################

cat("Loading mashr...\n")
lfsr_all <- readRDS(file.path(mash_dir, "mash_lfsr_combined.rds"))
mean_all <- readRDS(file.path(mash_dir, "mash_posterior_mean_combined.rds"))

classify <- function(tx, ctl) {
  sig  <- lfsr_all[[tx]] < lfsr_threshold | lfsr_all[[ctl]] < lfsr_threshold
  ss   <- (mean_all[[tx]] >= min_effect & mean_all[[ctl]] >= min_effect) |
          (mean_all[[tx]] <= -min_effect & mean_all[[ctl]] <= -min_effect)
  fc   <- abs(mean_all[[tx]] / mean_all[[ctl]]); fc[!is.finite(fc)] <- 1
  sm   <- fc <= fc_threshold & fc >= 1/fc_threshold
  isSh <- sig & ss & sm
  isRe <- sig & (abs(mean_all[[tx]]) > min_effect | abs(mean_all[[ctl]]) > min_effect) &
          (sign(mean_all[[tx]]) != sign(mean_all[[ctl]]) |
           fc > fc_threshold | fc < 1/fc_threshold) & !isSh
  list(
    egenes  = unique(sapply(strsplit(rownames(lfsr_all)[sig],  "_"), `[`, 1)),
    regenes = setdiff(
      unique(sapply(strsplit(rownames(lfsr_all)[isRe], "_"), `[`, 1)),
      unique(sapply(strsplit(rownames(lfsr_all)[isSh], "_"), `[`, 1))
    )
  )
}

cls <- list(T6  = classify("MBP_T6",  "EtOH_T6"),
            T24 = classify("MBP_T24", "EtOH_T24"))
cat("T6  reGenes:", length(cls$T6$regenes),  "eGenes:", length(cls$T6$egenes),  "\n")
cat("T24 reGenes:", length(cls$T24$regenes), "eGenes:", length(cls$T24$egenes), "\n\n")

###############################################################################
# Run enrichment check per strategy x timepoint
###############################################################################

THRESHOLDS <- c(0.001, 0.01, 0.05, 0.10)

all_results <- list()
all_plots   <- list()

for (strategy in c("daps","tensor")) {
  for (tp in c(6, 24)) {

    tp_key <- paste0("T", tp)
    label  <- paste0(strategy, "_T", tp)
    cat(sprintf("=== %s ===\n", label))

    f <- file.path(gxe_dir, paste0(strategy, "_T", tp),
                   paste0("GxE_results_", strategy, "_T", tp, ".txt.gz"))
    if (!file.exists(f)) {
      cat("  Missing results file — skipping\n\n"); next
    }

    res <- fread(f)
    res[, gene := sub("\\..*", "", gene)]
    cat("  Loaded", nrow(res), "results\n")

    # Annotate mashr class
    res[, mashr_class := "other_eGene"]
    res[gene %in% cls[[tp_key]]$regenes, mashr_class := "reGene"]
    res[gene %in% cls[[tp_key]]$egenes &
        !gene %in% cls[[tp_key]]$regenes, mashr_class := "shared_eGene"]

    n_re  <- sum(res$mashr_class == "reGene")
    n_eg  <- sum(res$mashr_class == "shared_eGene")
    n_oth <- sum(res$mashr_class == "other_eGene")
    cat(sprintf("  reGene: %d | shared_eGene: %d | other: %d\n",
                n_re, n_eg, n_oth))

    pvals_re  <- res$interaction_pval[res$mashr_class == "reGene"]
    pvals_eg  <- res$interaction_pval[res$mashr_class != "reGene"]
    pvals_all <- res$interaction_pval

    pvals_re  <- pvals_re[!is.na(pvals_re)]
    pvals_eg  <- pvals_eg[!is.na(pvals_eg)]

    # ── Wilcoxon test ────────────────────────────────────────────────────────
    wt <- wilcox.test(pvals_re, pvals_eg, alternative = "less")
    cat(sprintf("  Wilcoxon (reGene p < other): p = %.2e | median reGene = %.4f | median other = %.4f\n",
                wt$p.value, median(pvals_re), median(pvals_eg)))

    # ── KS test ──────────────────────────────────────────────────────────────
    ks <- ks.test(pvals_re, pvals_eg, alternative = "greater")
    cat(sprintf("  KS test (reGene enriched low p): p = %.2e\n", ks$p.value))

    # ── Proportion tests at thresholds ───────────────────────────────────────
    prop_rows <- lapply(THRESHOLDS, function(thresh) {
      n_re_sig  <- sum(pvals_re  < thresh)
      n_eg_sig  <- sum(pvals_eg  < thresh)
      n_re_tot  <- length(pvals_re)
      n_eg_tot  <- length(pvals_eg)
      pt <- prop.test(c(n_re_sig, n_eg_sig),
                      c(n_re_tot, n_eg_tot),
                      alternative = "greater")
      data.frame(
        threshold    = thresh,
        n_re_sig     = n_re_sig,
        n_re_total   = n_re_tot,
        pct_re       = round(100 * n_re_sig / n_re_tot, 1),
        n_eg_sig     = n_eg_sig,
        n_eg_total   = n_eg_tot,
        pct_eg       = round(100 * n_eg_sig / n_eg_tot, 1),
        enrichment   = round((n_re_sig/n_re_tot) / (n_eg_sig/n_eg_tot), 2),
        prop_pval    = signif(pt$p.value, 3)
      )
    })
    prop_df <- do.call(rbind, prop_rows)
    cat("  Proportion enrichment:\n")
    print(prop_df, row.names = FALSE)
    cat("\n")

    # ── Store results ─────────────────────────────────────────────────────────
    all_results[[label]] <- list(
      label      = label,
      wilcoxon_p = wt$p.value,
      ks_p       = ks$p.value,
      median_re  = median(pvals_re),
      median_eg  = median(pvals_eg),
      prop_table = prop_df
    )

    # ── Plot: p-value density reGene vs other ─────────────────────────────────
    plot_df <- res[mashr_class %in% c("reGene","shared_eGene","other_eGene") &
                   !is.na(interaction_pval)]
    plot_df[, mashr_class := factor(mashr_class,
      levels = c("reGene","shared_eGene","other_eGene"))]

    wt_label <- sprintf("Wilcoxon p = %.2e\nKS p = %.2e", wt$p.value, ks$p.value)

    p <- ggplot(plot_df, aes(x = interaction_pval, color = mashr_class)) +
      geom_density(linewidth = 0.8) +
      geom_vline(xintercept = 0.05, linetype = "dashed",
                 color = "grey40", linewidth = 0.5) +
      annotate("text", x = 0.65, y = Inf, label = wt_label,
               hjust = 0, vjust = 1.5, size = 3.5, color = "grey20") +
      scale_color_manual(
        values = c(reGene        = "#C0392B",
                   shared_eGene  = "#2980B9",
                   other_eGene   = "#95A5A6"),
        name = "mashr class"
      ) +
      scale_x_continuous("GxE interaction p-value", expand = c(0, 0)) +
      scale_y_continuous("Density", expand = expansion(mult = c(0, 0.05))) +
      labs(title    = sprintf("GxE p-value distribution by mashr class — %s", label),
           subtitle = sprintf("reGene n=%d | shared_eGene n=%d | other n=%d",
                               n_re, n_eg, n_oth)) +
      theme_bw(base_size = 13) +
      theme(panel.border     = element_rect(color = "black"),
            panel.grid.minor = element_blank(),
            axis.text        = element_text(color = "black"),
            plot.title       = element_text(face = "bold", size = 13),
            plot.subtitle    = element_text(size = 10, color = "grey30"),
            legend.position  = "bottom")

    ggsave(file.path(out_dir, paste0(today, "_pval_density_", label, ".png")),
           p, width = 8, height = 5, dpi = 300)
    cat("  Plot saved\n\n")
  }
}

###############################################################################
# Summary table
###############################################################################

cat("=== SUMMARY ===\n")
summ <- do.call(rbind, lapply(names(all_results), function(lbl) {
  r <- all_results[[lbl]]
  data.frame(label      = lbl,
             wilcoxon_p = signif(r$wilcoxon_p, 3),
             ks_p       = signif(r$ks_p, 3),
             median_reGene = round(r$median_re, 4),
             median_other  = round(r$median_eg, 4))
}))
print(summ, row.names = FALSE)

fwrite(summ, file.path(out_dir, paste0(today, "_enrichment_summary.txt")),
       sep = "\t", quote = FALSE)

cat("\n=== COMPLETE ===\n")
cat("Output directory:", out_dir, "\n")