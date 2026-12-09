#!/usr/bin/env Rscript
################################################################################
# compare_logFC.R
# Compare logFC estimates across:
#   1. Timepoints (T6 vs T24) within the current analysis
#   2. Analyses (current phthalates pipeline vs RNA_021826)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

# ── Configuration ─────────────────────────────────────────────────────────────
base_dir     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
alt_base_dir <- "/rs/rs_grp_gxp/RNAseq_analysis/RNA_021826"
deg_dir      <- file.path(base_dir,     "DEG")
alt_deg_dir  <- file.path(alt_base_dir, "DEG")
output_dir   <- file.path(deg_dir, "figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

today    <- format(Sys.time(), "%m%d%Y")
FDR      <- 0.1
TOP_N    <- 15    # genes to label in scatter plots

BASE_THEME <- theme_bw(base_size = 12) +
  theme(
    panel.border       = element_rect(color = "black"),
    panel.grid.minor   = element_blank(),
    axis.text          = element_text(color = "black"),
    axis.title         = element_text(color = "black"),
    axis.ticks         = element_line(color = "black"),
    strip.background   = element_rect(fill = "grey92", color = "black"),
    strip.text         = element_text(face = "bold", color = "black"),
    plot.title         = element_text(face = "bold", color = "black", size = 13),
    plot.subtitle      = element_text(color = "grey30", size = 10),
    legend.text        = element_text(color = "black"),
    legend.title       = element_text(color = "black", face = "bold")
  )

save_plot <- function(p, name, w = 8, h = 6) {
  f <- file.path(output_dir, paste0(today, "_", name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = 300)
  cat("Saved:", basename(f), "\n")
}

# ── Helper: load most recent DEG file matching a pattern ─────────────────────
load_deg <- function(dir, pattern) {
  f <- tail(sort(list.files(dir, pattern = pattern, full.names = TRUE)), 1)
  if (length(f) == 0) { warning("No file found: ", pattern, " in ", dir); return(NULL) }
  cat("Loading:", basename(f), "\n")
  dt <- fread(f)
  if (colnames(dt)[1] %in% c("V1", "", "gene", "gene_id")) setnames(dt, 1, "ensgene")
  dt %>% filter(!is.na(adj.P.Val), !is.na(logFC))
}

# ── Helper: classify significance ────────────────────────────────────────────
classify_sig <- function(df, fdr = FDR, lfc_col = "logFC", fdr_col = "adj.P.Val") {
  df %>% mutate(
    sig = case_when(
      .data[[fdr_col]] < fdr & .data[[lfc_col]] > 0  ~ "Up",
      .data[[fdr_col]] < fdr & .data[[lfc_col]] < 0  ~ "Down",
      TRUE                                            ~ "NS"
    ),
    sig = factor(sig, levels = c("Up", "Down", "NS"))
  )
}

SIG_COLORS <- c("Up" = "#d6604d", "Down" = "#4393c3", "NS" = "#d9d9d9")

################################################################################
# PART 1 — Timepoint comparison (T6 vs T24, current analysis)
################################################################################

cat("\n=== PART 1: Timepoint comparison (T6 vs T24) ===\n")

deg_t6  <- load_deg(deg_dir, ".*_MBP_T6\\.txt$")
deg_t24 <- load_deg(deg_dir, ".*_MBP_T24\\.txt$")

if (!is.null(deg_t6) && !is.null(deg_t24)) {

  tp_merged <- inner_join(
    deg_t6  %>% select(ensgene, logFC_T6  = logFC, fdr_T6  = adj.P.Val,
                        pval_T6  = P.Value, AveExpr_T6  = AveExpr),
    deg_t24 %>% select(ensgene, logFC_T24 = logFC, fdr_T24 = adj.P.Val,
                        pval_T24 = P.Value, AveExpr_T24 = AveExpr),
    by = "ensgene"
  ) %>%
    mutate(
      sig_T6  = fdr_T6  < FDR,
      sig_T24 = fdr_T24 < FDR,
      sig_both = case_when(
        sig_T6  & sig_T24  ~ "Both",
        sig_T6  & !sig_T24 ~ "T6 only",
        !sig_T6 & sig_T24  ~ "T24 only",
        TRUE               ~ "Neither"
      ),
      sig_both = factor(sig_both,
                   levels = c("Both", "T6 only", "T24 only", "Neither"))
    )

  cat("Genes in common:", nrow(tp_merged), "\n")
  cat("Sig T6:", sum(tp_merged$sig_T6), "| Sig T24:", sum(tp_merged$sig_T24),
      "| Both:", sum(tp_merged$sig_T6 & tp_merged$sig_T24), "\n")

  tp_colors <- c("Both"    = "#4d9221", "T6 only" = "#d6604d",
                 "T24 only" = "#4393c3", "Neither" = "#d9d9d9")

  # Labels: top genes by average abs logFC
  top_labels <- tp_merged %>%
    filter(sig_both != "Neither") %>%
    mutate(avg_lfc = (abs(logFC_T6) + abs(logFC_T24)) / 2) %>%
    slice_max(avg_lfc, n = TOP_N, with_ties = FALSE)

  # ── Plot 1a: logFC scatter T6 vs T24 ───────────────────────────────────────
  p1a <- ggplot(tp_merged, aes(x = logFC_T6, y = logFC_T24, color = sig_both)) +
    geom_point(data = filter(tp_merged, sig_both == "Neither"),
               size = 0.5, alpha = 0.3) +
    geom_point(data = filter(tp_merged, sig_both != "Neither"),
               size = 1.2, alpha = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey50", linewidth = 0.3) +
    geom_text_repel(data = top_labels, aes(label = ensgene),
                    size = 2.8, max.overlaps = 20,
                    segment.color = "grey50", segment.size = 0.3,
                    show.legend = FALSE) +
    scale_color_manual(values = tp_colors, name = "Significant",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    labs(title    = "logFC Comparison: T6 vs T24 (MBP vs EtOH)",
         subtitle = paste0("FDR < ", FDR, "; diagonal = equal effect"),
         x = "logFC — T6", y = "logFC — T24") +
    BASE_THEME

  save_plot(p1a, "01a_logFC_scatter_T6_vs_T24", w = 8, h = 7)

  # ── Plot 1b: Bland-Altman — mean logFC vs difference (T24 - T6) ─────────────
  r_val   <- round(cor(tp_merged$logFC_T6, tp_merged$logFC_T24,
                       method = "pearson"), 3)
 
  ba_df <- tp_merged %>%
    mutate(
      ba_mean = (logFC_T6 + logFC_T24) / 2,
      ba_diff = logFC_T24 - logFC_T6
    )
 
  mean_diff <- mean(ba_df$ba_diff)
  sd_diff   <- sd(ba_df$ba_diff)
  loa_upper <- mean_diff + 1.96 * sd_diff
  loa_lower <- mean_diff - 1.96 * sd_diff
 
  # Label genes outside limits of agreement
 # ba_outliers <- ba_df %>%
 #   filter(ba_diff > loa_upper | ba_diff < loa_lower) %>%
 #   filter(sig_T6 | sig_T24) %>%
 #   slice_max(abs(ba_diff), n = TOP_N, with_ties = FALSE)
 
  p1b <- ggplot(ba_df, aes(x = ba_mean, y = ba_diff, color = sig_both)) +
    geom_point(data = filter(ba_df, sig_both == "Neither"),
               size = 0.5, alpha = 0.25) +
    geom_point(data = filter(ba_df, sig_both != "Neither"),
               size = 1.2, alpha = 0.8) +
    # Mean difference line
    geom_hline(yintercept = mean_diff, color = "black",
               linewidth = 0.8, linetype = "solid") +
    # Limits of agreement
    geom_hline(yintercept = loa_upper, color = "#858583",
               linewidth = 0.7, linetype = "dashed") +
    geom_hline(yintercept = loa_lower, color = "#858583",
               linewidth = 0.7, linetype = "dashed") +
    geom_hline(yintercept = 0, color = "black",
               linewidth = 0.4, linetype = "dotted") +
    # LoA band
    annotate("rect",
             xmin = -Inf, xmax = Inf,
             ymin = loa_lower, ymax = loa_upper,
             fill = "grey80", alpha = 0.15) +
    # Labels for outlier significant genes
#    geom_text_repel(data = ba_outliers, aes(label = ensgene),
#                    size = 2.8, max.overlaps = 20,
#                    segment.color = "grey50", segment.size = 0.3,
#                    show.legend = FALSE) +
    # Annotations: mean diff and LoA values
    annotate("text", x = Inf, y = mean_diff, hjust = 1.1, vjust = -0.4,
             label = paste0("Mean = ", round(mean_diff, 3)),
             size = 3.2, color = "#858583", fontface = "bold") +
    annotate("text", x = Inf, y = loa_upper, hjust = 1.1, vjust = -0.4,
             label = paste0("+1.96 SD = ", round(loa_upper, 3)),
             size = 3.2, color = "#858583") +
    annotate("text", x = Inf, y = loa_lower, hjust = 1.1, vjust = 1.3,
             label = paste0("-1.96 SD = ", round(loa_lower, 3)),
             size = 3.2, color = "#858583") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.2, vjust = 1.5,
             label = paste0("r = ", r_val),
             size = 4, color = "black", fontface = "bold") +
    scale_color_manual(values = tp_colors, name = "Significant",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    labs(title    = "Bland-Altman: logFC T6 vs T24",
         subtitle = "y = T24 − T6; dashed = ±1.96 SD limits of agreement",
         x = "Mean logFC ((T6 + T24) / 2)",
         y = "Difference in logFC (T24 − T6)") +
    BASE_THEME
 
  save_plot(p1b, "01b_logFC_bland_altman_T6_vs_T24", w = 8, h = 6)

  # ── Plot 1c: barplot of DEG counts per timepoint ────────────────────────────
  deg_counts <- data.frame(
    Timepoint = c("T6", "T6", "T24", "T24"),
    Direction = c("Up", "Down", "Up", "Down"),
    Count = c(
      sum(tp_merged$sig_T6  & tp_merged$logFC_T6  > 0),
      sum(tp_merged$sig_T6  & tp_merged$logFC_T6  < 0),
      sum(tp_merged$sig_T24 & tp_merged$logFC_T24 > 0),
      sum(tp_merged$sig_T24 & tp_merged$logFC_T24 < 0)
    )
  ) %>% mutate(
    Count_display = ifelse(Direction == "Down", -Count, Count),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

  p1c <- ggplot(deg_counts, aes(x = Timepoint, y = Count_display,
                                 fill = Direction)) +
    geom_col(color = "black", linewidth = 0.4, width = 0.6) +
    geom_text(aes(label = abs(Count_display),
                  vjust = ifelse(Count_display > 0, -0.3, 1.2)),
              size = 3.5, fontface = "bold") +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    scale_fill_manual(values = c("Up" = "#d6604d", "Down" = "#4393c3")) +
    scale_y_continuous(labels = abs) +
    labs(title    = paste0("DEG Counts by Timepoint (FDR < ", FDR, ")"),
         subtitle = "MBP vs EtOH",
         x = NULL, y = "Number of DEGs") +
    BASE_THEME

  save_plot(p1c, "01c_DEG_counts_by_timepoint", w = 5, h = 5)

  # Save merged table
  fwrite(tp_merged,
         file.path(output_dir, paste0(today, "_logFC_timepoint_comparison.txt")),
         sep = "\t", quote = FALSE)
  cat("Saved timepoint comparison table\n")

} else {
  cat("Could not load both timepoints — skipping Part 1\n")
}

################################################################################
# PART 2 — Analysis comparison (current vs RNA_021826)
################################################################################

cat("\n=== PART 2: Analysis comparison (current vs RNA_021826) ===\n")

for (tp in c("T6", "T24")) {

  cat("\n--- Timepoint:", tp, "---\n")

  deg_new <- load_deg(deg_dir,     paste0(".*_MBP_", tp, "\\.txt$"))
  deg_old <- load_deg(alt_deg_dir, paste0(".*_MBP_", tp, "_qnorm\\.txt$"))

  if (is.null(deg_new) || is.null(deg_old)) {
    cat("Could not load both analyses for", tp, "— skipping\n")
    next
  }

  an_merged <- inner_join(
    deg_new %>% select(ensgene, logFC_new = logFC, fdr_new = adj.P.Val,
                        pval_new = P.Value),
    deg_old %>% select(ensgene, logFC_old = logFC, fdr_old = adj.P.Val,
                        pval_old = P.Value),
    by = "ensgene"
  ) %>%
    mutate(
      sig_new  = fdr_new < FDR,
      sig_old  = fdr_old < FDR,
      sig_both = case_when(
        sig_new  & sig_old  ~ "Both",
        sig_new  & !sig_old ~ "Current only",
        !sig_new & sig_old  ~ "Previous only",
        TRUE                ~ "Neither"
      ),
      sig_both = factor(sig_both,
                   levels = c("Both", "Current only",
                              "Previous only", "Neither"))
    )

  cat("Genes in common:", nrow(an_merged), "\n")
  cat("Sig current:", sum(an_merged$sig_new),
      "| Sig Previous:", sum(an_merged$sig_old),
      "| Both:", sum(an_merged$sig_new & an_merged$sig_old), "\n")

  an_colors <- c("Both"            = "#4d9221",
                 "Current only"    = "#d6604d",
                 "Previous only" = "#984ea3",
                 "Neither"         = "#d9d9d9")

  top_labels <- an_merged %>%
    filter(sig_both != "Neither") %>%
    mutate(avg_lfc = (abs(logFC_new) + abs(logFC_old)) / 2) %>%
    slice_max(avg_lfc, n = TOP_N, with_ties = FALSE)

  r_val <- round(cor(an_merged$logFC_new, an_merged$logFC_old,
                     method = "pearson"), 3)

  # ── Plot 2a: logFC scatter current vs RNA_021826 ────────────────────────────
  p2a <- ggplot(an_merged, aes(x = logFC_old, y = logFC_new,
                                color = sig_both)) +
    geom_point(data = filter(an_merged, sig_both == "Neither"),
               size = 0.5, alpha = 0.3) +
    geom_point(data = filter(an_merged, sig_both != "Neither"),
               size = 1.2, alpha = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey50", linewidth = 0.3) +
    geom_text_repel(data = top_labels,
                    aes(x = logFC_old, y = logFC_new, label = ensgene),
                    size = 2.8, max.overlaps = 20,
                    segment.color = "grey50", segment.size = 0.3,
                    show.legend = FALSE) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.2, vjust = 1.5,
             label = paste0("r = ", r_val), size = 4,
             color = "black", fontface = "bold") +
    scale_color_manual(values = an_colors, name = "Significant",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    labs(title    = paste0("logFC Comparison: Current vs Previous — ", tp),
         subtitle = paste0("FDR < ", FDR,
                           "  |  x = Previous (qnorm), y = current (voom)"),
         x = "logFC — Previous", y = "logFC — Current") +
    BASE_THEME

  save_plot(p2a, paste0("02a_logFC_scatter_analyses_", tp), w = 8, h = 7)

  # ── Plot 2b: DEG count comparison ──────────────────────────────────────────
  deg_counts2 <- data.frame(
    Analysis  = rep(c("Current", "Previous"), each = 2),
    Direction = rep(c("Up", "Down"), 2),
    Count = c(
      sum(an_merged$sig_new & an_merged$logFC_new > 0),
      sum(an_merged$sig_new & an_merged$logFC_new < 0),
      sum(an_merged$sig_old & an_merged$logFC_old > 0),
      sum(an_merged$sig_old & an_merged$logFC_old < 0)
    )
  ) %>% mutate(
    Count_display = ifelse(Direction == "Down", -Count, Count),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

  p2b <- ggplot(deg_counts2, aes(x = Analysis, y = Count_display,
                                  fill = Direction)) +
    geom_col(color = "black", linewidth = 0.4, width = 0.6) +
    geom_text(aes(label = abs(Count_display),
                  vjust = ifelse(Count_display > 0, -0.3, 1.2)),
              size = 3.5, fontface = "bold") +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    scale_fill_manual(values = c("Up" = "#d6604d", "Down" = "#4393c3")) +
    scale_y_continuous(labels = abs) +
    labs(title    = paste0("DEG Counts by Analysis — ", tp,
                           " (FDR < ", FDR, ")"),
         subtitle = "MBP vs EtOH",
         x = NULL, y = "Number of DEGs") +
    BASE_THEME

  save_plot(p2b, paste0("02b_DEG_counts_analyses_", tp), w = 5, h = 5)

  # Save merged table
  fwrite(an_merged,
         file.path(output_dir,
                   paste0(today, "_logFC_analysis_comparison_", tp, ".txt")),
         sep = "\t", quote = FALSE)
  cat("Saved analysis comparison table for", tp, "\n")
}

cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")