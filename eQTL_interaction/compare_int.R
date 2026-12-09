#!/usr/bin/env Rscript
################################################################################
# compare_INT_normalization.R
# Compare per-condition vs all-condition INT normalization
# Plot 1: Expression distributions
# Plot 2: eGene counts per condition (paired dot + arrow)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(tidyr)
})

# ── Configuration ─────────────────────────────────────────────────────────────
base_dir     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
alt_dir      <- file.path(base_dir, "ALT_ANALYSIS")
deg_dir      <- file.path(base_dir, "DEG")
output_dir   <- file.path(base_dir, "INT_comparison")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

today        <- format(Sys.time(), "%m%d%Y")
timepoints   <- c(6, 24)
conditions   <- c("MBP", "EtOH")
N_GENES_EACH <- 5
PC_LABEL     <- "PC1-15"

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

COL_PER <- "#d6604d"   # red  = per-condition INT
COL_ALL <- "#4393c3"   # blue = all-condition INT

save_plot <- function(p, name, w = 10, h = 6) {
  f <- file.path(output_dir, paste0(today, "_", name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = 300)
  cat("Saved:", basename(f), "\n")
}

# ── Helper: load BED file ─────────────────────────────────────────────────────
load_bed <- function(path) {
  dt <- fread(cmd = paste("zcat", path), header = TRUE)
  mat <- as.matrix(dt[, 5:ncol(dt)])
  rownames(mat) <- dt[[4]]
  mat
}

# ── Helper: load tensorQTL permutation results ────────────────────────────────
load_cis <- function(dir, cond_tp) {
  f <- file.path(dir, "tensor_cis", PC_LABEL,
                 paste0(cond_tp, "_cis.cis_qtl.txt.gz"))
  if (!file.exists(f)) { warning("Missing: ", f); return(NULL) }
  fread(f)
}

# ── Load DEG results to select interesting genes ──────────────────────────────
cat("\n=== Selecting genes of interest ===\n")

deg_genes <- list()
for (tp in timepoints) {
  deg_file <- tail(sort(list.files(deg_dir,
    pattern = paste0(".*_MBP_T", tp, "\\.txt$"), full.names = TRUE)), 1)
  if (length(deg_file) == 0) next
  deg <- fread(deg_file)
  if (colnames(deg)[1] %in% c("V1","","gene","gene_id")) setnames(deg, 1, "ensgene")
  deg_genes[[paste0("T", tp)]] <- deg
  cat("Loaded DEG file for T", tp, ":", basename(deg_file), "\n")
}

select_genes <- function(deg_df, n = N_GENES_EACH) {
  deg_df <- deg_df %>% filter(!is.na(AveExpr), !is.na(adj.P.Val))
  bind_rows(
    deg_df %>% filter(adj.P.Val > 0.5) %>% slice_max(AveExpr, n = n) %>%
      mutate(category = "High expression"),
    deg_df %>% filter(adj.P.Val > 0.5) %>% slice_min(AveExpr, n = n) %>%
      mutate(category = "Low expression"),
    deg_df %>% filter(adj.P.Val < 0.05) %>% slice_min(adj.P.Val, n = n) %>%
      mutate(category = "Differentially expressed")
  ) %>% select(ensgene, AveExpr, logFC, adj.P.Val, category)
}

################################################################################
# PLOT 1: Expression distributions
# Rows = gene category, columns = condition
# Thin lines = individual genes, bold line = category aggregate
################################################################################

for (tp in timepoints) {
  cat("\n=== Timepoint T", tp, "— expression distributions ===\n")

  if (is.null(deg_genes[[paste0("T", tp)]])) next
  genes_of_interest <- select_genes(deg_genes[[paste0("T", tp)]])
  gene_ids <- genes_of_interest$ensgene
  cat("Genes selected:", length(gene_ids), "\n")

  expr_list <- list()

  for (cond in conditions) {
    cond_tp <- paste0(cond, "_T", tp)

    bed_per <- file.path(base_dir, paste0("GxP-eQTL_", cond_tp, "_int.bed.gz"))
    bed_all <- file.path(alt_dir,  paste0("GxP-eQTL_", cond_tp, "_int.bed.gz"))

    if (!file.exists(bed_per)) { warning("Missing per-cond BED: ", bed_per); next }
    if (!file.exists(bed_all)) { warning("Missing all-cond BED: ", bed_all); next }

    mat_per <- load_bed(bed_per)
    mat_all <- load_bed(bed_all)

    keep <- intersect(gene_ids, intersect(rownames(mat_per), rownames(mat_all)))

    expr_list[[cond_tp]] <- bind_rows(
      as.data.frame(t(mat_per[keep, , drop = FALSE])) %>%
        mutate(analysis = "Per-condition INT", condition = cond_tp),
      as.data.frame(t(mat_all[keep, , drop = FALSE])) %>%
        mutate(analysis = "All-condition INT", condition = cond_tp)
    )
  }

  if (length(expr_list) == 0) next

  expr_df <- bind_rows(expr_list) %>%
    pivot_longer(cols = all_of(intersect(gene_ids, colnames(.))),
                 names_to = "ensgene", values_to = "expression") %>%
    left_join(genes_of_interest %>% select(ensgene, category), by = "ensgene") %>%
    filter(!is.na(category)) %>%
    mutate(
      analysis = factor(analysis,
                   levels = c("Per-condition INT", "All-condition INT")),
      category = factor(category,
                   levels = c("High expression", "Low expression",
                              "Differentially expressed"))
    )

  p1 <- ggplot(expr_df,
               aes(x = expression, color = analysis, fill = analysis,
                   group = interaction(analysis, ensgene))) +
    geom_density(alpha = 0.10, linewidth = 0.35) +
    stat_density(aes(group = analysis), geom = "line",
                 position = "identity", linewidth = 1.1, alpha = 0.9) +
    scale_fill_manual(values  = c("Per-condition INT" = COL_PER,
                                  "All-condition INT"  = COL_ALL),
                      name = "Normalization") +
    scale_color_manual(values = c("Per-condition INT" = COL_PER,
                                  "All-condition INT"  = COL_ALL),
                       name = "Normalization") +
    facet_grid(category ~ condition, scales = "free_y") +
    labs(
      title    = paste0("Expression Distributions — T", tp),
      subtitle = paste0("Thin lines = individual genes (n=", N_GENES_EACH,
                        " per category); bold line = category aggregate"),
      x = "Normalized expression (INT)", y = "Density"
    ) +
    BASE_THEME +
    theme(legend.position = "bottom")

  save_plot(p1, paste0("01_expression_distributions_T", tp), w = 10, h = 8)
}

################################################################################
# PLOT 2: eGene counts — paired dot + arrow plot
################################################################################

cat("\n=== eGene count comparison ===\n")

cis_all_results <- list()

for (tp in timepoints) {
  for (cond in conditions) {
    cond_tp <- paste0(cond, "_T", tp)
    cis_per <- load_cis(base_dir, cond_tp)
    cis_alt <- load_cis(alt_dir,  cond_tp)
    if (is.null(cis_per) || is.null(cis_alt)) next
    cis_all_results[[cond_tp]] <- inner_join(
      cis_per %>% select(phenotype_id, qval_per = qval),
      cis_alt %>% select(phenotype_id, qval_all = qval),
      by = "phenotype_id"
    ) %>% mutate(condition = cond_tp)
  }
}

if (length(cis_all_results) > 0) {

  egene_arrow <- bind_rows(cis_all_results) %>%
    group_by(condition) %>%
    summarise(
      per = sum(qval_per < 0.1, na.rm = TRUE),
      all = sum(qval_all < 0.1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      direction = case_when(
        per > all ~ "Per-condition finds more",
        all > per ~ "All-condition finds more",
        TRUE      ~ "Equal"
      ),
      direction = factor(direction,
        levels = c("Per-condition finds more",
                   "All-condition finds more", "Equal")),
      condition = factor(condition,
        levels = c("MBP_T6","EtOH_T6","MBP_T24","EtOH_T24"))
    )

  dir_colors <- c(
    "Per-condition finds more" = COL_PER,
    "All-condition finds more" = COL_ALL,
    "Equal"                    = "grey50"
  )

  p6 <- ggplot(egene_arrow) +
    geom_segment(aes(x = all, xend = per, y = condition, yend = condition,
                     color = direction),
                 arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
                 linewidth = 1.2) +
    geom_point(aes(x = all, y = condition),
               color = COL_ALL, size = 4, shape = 21,
               fill = COL_ALL, stroke = 0.8) +
    geom_point(aes(x = per, y = condition),
               color = COL_PER, size = 4, shape = 21,
               fill = COL_PER, stroke = 0.8) +
    geom_text(aes(x = all, y = condition, label = all),
              vjust = -1.1, size = 3.2, color = COL_ALL, fontface = "bold") +
    geom_text(aes(x = per, y = condition, label = per),
              vjust = -1.1, size = 3.2, color = COL_PER, fontface = "bold") +
    scale_color_manual(values = dir_colors, guide = "none") +
    labs(
      title    = "eGene Counts by Normalization Method (qval < 0.1)",
      subtitle = "\u25cf Blue = All-condition INT   \u25cf Red = Per-condition INT   Arrow points toward higher count",
      x = "Number of eGenes", y = NULL
    ) +
    BASE_THEME +
    theme(
      axis.text.y        = element_text(size = 11, face = "bold"),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.4)
    )

  save_plot(p6, "02_eGene_status_change", w = 8, h = 5)

} else {
  cat("No tensorQTL results loaded — skipping plot 6\n")
}

cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")