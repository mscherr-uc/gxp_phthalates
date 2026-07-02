#!/usr/bin/env Rscript
################################################################################
# compare_INT_eQTL_mash.R
# Compare per-condition vs all-condition INT normalization effects on:
#   - Expression distributions for reGenes
#   - Cross-condition rank correlations
#   - TensorQTL slope and p-value concordance
#   - Venn diagram of reGene overlap
#   - Mashr effect size and LFSR concordance
#   - Forest plot overlays for example reGenes
#   - Shrinkage comparison
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(VennDiagram)
  library(grid)
})

# ── Configuration ─────────────────────────────────────────────────────────────
base_dir   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
alt_dir    <- file.path(base_dir, "ALT_ANALYSIS")
output_dir <- file.path(base_dir, "INT_comp")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

today      <- format(Sys.time(), "%m%d%Y")
timepoints <- c(6, 24)
PC_LABEL   <- "PC1-15"

lfsr_threshold <- 0.05
fc_threshold   <- 2
min_effect     <- 0.1
N_FOREST       <- 6    # example genes for forest plots

COL_PER  <- "#d6604d"
COL_ALL  <- "#4393c3"
COL_BOTH <- "#4d9221"
COL_NONE <- "#d9d9d9"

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

save_plot <- function(p, name, w = 9, h = 6) {
  f <- file.path(output_dir, paste0(today, "_", name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = 300)
  cat("Saved:", basename(f), "\n")
}

# ── Helpers ───────────────────────────────────────────────────────────────────
load_mash <- function(dir) {
  md <- file.path(dir, "mash_results")
  list(
    mean = readRDS(file.path(md, "mash_posterior_mean_combined.rds")),
    sd   = readRDS(file.path(md, "mash_posterior_SD_combined.rds")),
    lfsr = readRDS(file.path(md, "mash_lfsr_combined.rds"))
  )
}

load_cis <- function(dir, cond_tp) {
  f <- file.path(dir, "tensor_cis", PC_LABEL,
                 paste0(cond_tp, "_cis.cis_qtl.txt.gz"))
  if (!file.exists(f)) { warning("Missing: ", f); return(NULL) }
  fread(f)
}

load_bed_gene <- function(dir, cond_tp, gene_ids) {
  f <- file.path(dir, paste0("GxP-eQTL_", cond_tp, "_int.bed.gz"))
  if (!file.exists(f)) { warning("Missing BED: ", f); return(NULL) }
  dt     <- fread(cmd = paste("zcat", f), header = TRUE)
  dt_sub <- dt[dt[[4]] %in% gene_ids]
  mat    <- as.matrix(dt_sub[, 5:ncol(dt_sub)])
  rownames(mat) <- dt_sub[[4]]
  mat
}

extract_genes <- function(ids) unique(sapply(strsplit(ids, "_"), `[`, 1))

classify_reqtls <- function(lfsr_df, mean_df, tx, ctl) {
  sig_either <- lfsr_df[[tx]] < lfsr_threshold | lfsr_df[[ctl]] < lfsr_threshold
  same_sign  <- (mean_df[[tx]] >= min_effect  & mean_df[[ctl]] >= min_effect) |
                (mean_df[[tx]] <= -min_effect & mean_df[[ctl]] <= -min_effect)
  fc         <- abs(mean_df[[tx]] / mean_df[[ctl]])
  fc[!is.finite(fc)] <- 1
  sim_mag    <- fc <= fc_threshold & fc >= 1/fc_threshold
  is_shared  <- sig_either & same_sign & sim_mag
  is_resp    <- sig_either &
                (abs(mean_df[[tx]]) > min_effect | abs(mean_df[[ctl]]) > min_effect) &
                (sign(mean_df[[tx]]) != sign(mean_df[[ctl]]) |
                 fc > fc_threshold | fc < 1/fc_threshold) & !is_shared
  list(shared = rownames(lfsr_df)[is_shared],
       response = rownames(lfsr_df)[is_resp])
}

################################################################################
# LOAD ALL DATA
################################################################################

cat("\n=== Loading mashr results ===\n")
mash_per <- load_mash(base_dir)
mash_all <- load_mash(alt_dir)
cat("Per-condition mashr pairs:", nrow(mash_per$mean), "\n")
cat("All-condition mashr pairs:", nrow(mash_all$mean), "\n")

cols_per <- colnames(mash_per$mean)
cols_all <- colnames(mash_all$mean)
cat("Per-cond conditions:", paste(cols_per, collapse = ", "), "\n")
cat("All-cond conditions:", paste(cols_all, collapse = ", "), "\n")

# ── Classify reQTLs for each analysis and timepoint ───────────────────────────
cat("\n=== Classifying reQTLs ===\n")

regenes_per <- list()
regenes_all <- list()
reqtls_per  <- list()
reqtls_all  <- list()

for (tp in timepoints) {
  tx  <- paste0("MBP_T",  tp)
  ctl <- paste0("EtOH_T", tp)
  key <- paste0("T", tp)

  cls_per <- classify_reqtls(mash_per$lfsr, mash_per$mean, tx, ctl)
  cls_all <- classify_reqtls(mash_all$lfsr, mash_all$mean, tx, ctl)

  reqtls_per[[key]]  <- cls_per$response
  reqtls_all[[key]]  <- cls_all$response
  regenes_per[[key]] <- setdiff(extract_genes(cls_per$response),
                                extract_genes(cls_per$shared))
  regenes_all[[key]] <- setdiff(extract_genes(cls_all$response),
                                extract_genes(cls_all$shared))

  cat(sprintf("T%s — reQTLs per: %d | all: %d | reGenes per: %d | all: %d\n",
              tp, length(cls_per$response), length(cls_all$response),
              length(regenes_per[[key]]), length(regenes_all[[key]])))
}

################################################################################
# PLOT 1 — Venn: reGene overlap per-cond vs all-cond, per timepoint
################################################################################

cat("\n--- Plot 1: Venn reGene overlap ---\n")

for (tp in timepoints) {
  key  <- paste0("T", tp)
  rg_p <- regenes_per[[key]]
  rg_a <- regenes_all[[key]]

  venn_file <- file.path(output_dir,
    paste0(today, "_01_reGene_venn_T", tp, ".png"))
  png(venn_file, width = 1800, height = 1600, res = 300)
  grid.newpage()
  vd <- draw.pairwise.venn(
    area1        = length(rg_p),
    area2        = length(rg_a),
    cross.area   = length(intersect(rg_p, rg_a)),
    category     = c("Per-condition INT", "All-condition INT"),
    fill         = c(COL_PER, COL_ALL),
    alpha        = 0.5, lty = "blank",
    cex          = 1.4, cat.cex = 1.2,
    cat.fontface = "bold",
    cat.col      = c(COL_PER, COL_ALL),
    euler.d      = TRUE, scaled = TRUE
  )
  grid.draw(vd)
  grid.text(paste0("reGene overlap — T", tp),
            y = unit(0.95, "npc"),
            gp = gpar(fontsize = 14, fontface = "bold"))
  dev.off()
  cat("Saved:", basename(venn_file), "\n")
}

################################################################################
# PLOT 2 — Expression distributions for reGenes (per-cond vs all-cond INT)
################################################################################

cat("\n--- Plot 2: Expression distributions for reGenes ---\n")

for (tp in timepoints) {
  key  <- paste0("T", tp)

  # Genes to plot: shared reGenes (in both) + unique to each
  rg_p    <- regenes_per[[key]]
  rg_a    <- regenes_all[[key]]
  both_rg <- intersect(rg_p, rg_a)
  only_p  <- setdiff(rg_p, rg_a)
  only_a  <- setdiff(rg_a, rg_p)

  # Sample up to 5 from each group
  sample_genes <- c(
    sample(both_rg, min(5, length(both_rg))),
    sample(only_p,  min(3, length(only_p))),
    sample(only_a,  min(3, length(only_a)))
  )

  if (length(sample_genes) == 0) next

  expr_list <- list()
  for (cond in c(paste0("MBP_T", tp), paste0("EtOH_T", tp))) {
    mat_per <- load_bed_gene(base_dir, cond, sample_genes)
    mat_all <- load_bed_gene(alt_dir,  cond, sample_genes)
    if (is.null(mat_per) || is.null(mat_all)) next

    keep <- intersect(rownames(mat_per), rownames(mat_all))
    expr_list[[cond]] <- bind_rows(
      as.data.frame(t(mat_per[keep, , drop = FALSE])) %>%
        mutate(analysis = "Per-condition INT", condition = cond),
      as.data.frame(t(mat_all[keep, , drop = FALSE])) %>%
        mutate(analysis = "All-condition INT", condition = cond)
    )
  }

  if (length(expr_list) == 0) next

  gene_status <- data.frame(
    ensgene = sample_genes,
    status  = case_when(
      sample_genes %in% both_rg ~ "Shared reGene",
      sample_genes %in% only_p  ~ "Per-cond only",
      sample_genes %in% only_a  ~ "All-cond only"
    )
  )

  expr_df <- bind_rows(expr_list) %>%
    pivot_longer(cols = all_of(intersect(sample_genes, colnames(.))),
                 names_to = "ensgene", values_to = "expression") %>%
    left_join(gene_status, by = "ensgene") %>%
    filter(!is.na(status)) %>%
    mutate(analysis = factor(analysis,
             levels = c("Per-condition INT", "All-condition INT")),
           status = factor(status,
             levels = c("Shared reGene", "Per-cond only", "All-cond only")))

  p2 <- ggplot(expr_df,
               aes(x = expression, color = analysis, fill = analysis,
                   group = interaction(analysis, ensgene))) +
    geom_density(alpha = 0.12, linewidth = 0.4) +
    stat_density(aes(group = analysis), geom = "line",
                 position = "identity", linewidth = 1.0, alpha = 0.9) +
    scale_fill_manual(values  = c("Per-condition INT" = COL_PER,
                                  "All-condition INT"  = COL_ALL),
                      name = "Normalization") +
    scale_color_manual(values = c("Per-condition INT" = COL_PER,
                                  "All-condition INT"  = COL_ALL),
                       name = "Normalization") +
    facet_grid(status ~ condition, scales = "free_y") +
    labs(title    = paste0("Expression Distributions for reGenes — T", tp),
         subtitle = "Thin = individual genes; bold = group aggregate",
         x = "Normalized expression (INT)", y = "Density") +
    BASE_THEME +
    theme(legend.position = "bottom")

  save_plot(p2, paste0("02_reGene_expression_dist_T", tp), w = 9, h = 8)
}

################################################################################
# PLOT 3 — Cross-condition rank correlation for reGenes
################################################################################

cat("\n--- Plot 3: Cross-condition rank correlation ---\n")

for (tp in timepoints) {
  key     <- paste0("T", tp)
  tx      <- paste0("MBP_T",  tp)
  ctl     <- paste0("EtOH_T", tp)
  all_rg  <- union(regenes_per[[key]], regenes_all[[key]])
  if (length(all_rg) == 0) next

  rank_list <- list()
  for (cond in c(tx, ctl)) {
    for (anlys in c("per", "all")) {
      dir_use <- if (anlys == "per") base_dir else alt_dir
      mat <- load_bed_gene(dir_use, cond, all_rg)
      if (is.null(mat)) next
      # Mean expression per gene across samples
      means <- rowMeans(mat, na.rm = TRUE)
      rank_list[[paste0(cond, "_", anlys)]] <- data.frame(
        ensgene = names(means),
        mean_expr = means,
        rank_expr = rank(means),
        condition = cond,
        analysis  = anlys
      )
    }
  }

  rank_df <- bind_rows(rank_list)

  # Compare ranks: per vs all within each condition
  rank_wide <- rank_df %>%
    pivot_wider(id_cols = c(ensgene, condition),
                names_from = analysis, values_from = rank_expr) %>%
    filter(!is.na(per), !is.na(all)) %>%
    mutate(
      status = case_when(
        ensgene %in% intersect(regenes_per[[key]], regenes_all[[key]]) ~ "Shared reGene",
        ensgene %in% regenes_per[[key]] ~ "Per-cond only",
        ensgene %in% regenes_all[[key]] ~ "All-cond only",
        TRUE ~ "Other"
      ),
      status = factor(status,
        levels = c("Shared reGene", "Per-cond only", "All-cond only", "Other"))
    )

  rank_colors <- c("Shared reGene" = COL_BOTH, "Per-cond only" = COL_PER,
                   "All-cond only" = COL_ALL,   "Other"         = COL_NONE)

  p3 <- ggplot(rank_wide, aes(x = per, y = all, color = status)) +
    geom_point(data = filter(rank_wide, status == "Other"),
               size = 0.4, alpha = 0.2) +
    geom_point(data = filter(rank_wide, status != "Other"),
               size = 1.5, alpha = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    scale_color_manual(values = rank_colors, name = "reGene status",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    facet_wrap(~ condition) +
    labs(title    = paste0("Cross-condition Rank Correlation — T", tp),
         subtitle = "Rank of mean expression: per-condition vs all-condition INT",
         x = "Expression rank — Per-condition INT",
         y = "Expression rank — All-condition INT") +
    BASE_THEME

  save_plot(p3, paste0("03_rank_correlation_T", tp), w = 10, h = 5)
}

################################################################################
# PLOT 4 — TensorQTL slope and p-value concordance for reGenes
################################################################################

cat("\n--- Plot 4: TensorQTL concordance for reGenes ---\n")

for (tp in timepoints) {
  key    <- paste0("T", tp)
  all_rg <- union(regenes_per[[key]], regenes_all[[key]])

  cis_list <- list()
  for (cond in c(paste0("MBP_T", tp), paste0("EtOH_T", tp))) {
    cis_p <- load_cis(base_dir, cond)
    cis_a <- load_cis(alt_dir,  cond)
    if (is.null(cis_p) || is.null(cis_a)) next

    cis_list[[cond]] <- inner_join(
      cis_p %>% filter(phenotype_id %in% all_rg) %>%
        select(phenotype_id, slope_per = slope, pval_per = pval_beta, qval_per = qval),
      cis_a %>% filter(phenotype_id %in% all_rg) %>%
        select(phenotype_id, slope_all = slope, pval_all = pval_beta, qval_all = qval),
      by = "phenotype_id"
    ) %>% mutate(
      condition = cond,
      status = case_when(
        phenotype_id %in% intersect(regenes_per[[key]], regenes_all[[key]]) ~ "Shared reGene",
        phenotype_id %in% regenes_per[[key]] ~ "Per-cond only",
        phenotype_id %in% regenes_all[[key]] ~ "All-cond only",
        TRUE ~ "Other"
      ),
      status = factor(status,
        levels = c("Shared reGene", "Per-cond only", "All-cond only", "Other"))
    )
  }

  if (length(cis_list) == 0) next
  cis_df <- bind_rows(cis_list)

  cis_colors <- c("Shared reGene" = COL_BOTH, "Per-cond only" = COL_PER,
                  "All-cond only" = COL_ALL,   "Other"         = COL_NONE)

  # Slope scatter
  p4a <- ggplot(cis_df, aes(x = slope_all, y = slope_per, color = status)) +
    geom_point(data = filter(cis_df, status == "Other"),
               size = 0.5, alpha = 0.3) +
    geom_point(data = filter(cis_df, status != "Other"),
               size = 1.5, alpha = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    scale_color_manual(values = cis_colors, name = "reGene status",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    facet_wrap(~ condition) +
    labs(title    = paste0("TensorQTL Slope Concordance — T", tp),
         subtitle = "Lead eQTL per reGene; diagonal = perfect agreement",
         x = "Slope — All-condition INT",
         y = "Slope — Per-condition INT") +
    BASE_THEME

  # P-value scatter
  p4b <- ggplot(cis_df, aes(x = -log10(pval_all), y = -log10(pval_per),
                              color = status)) +
    geom_point(data = filter(cis_df, status == "Other"),
               size = 0.5, alpha = 0.3) +
    geom_point(data = filter(cis_df, status != "Other"),
               size = 1.5, alpha = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    scale_color_manual(values = cis_colors, name = "reGene status",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    facet_wrap(~ condition) +
    labs(title    = paste0("TensorQTL -log10(p) Concordance — T", tp),
         subtitle = "Lead eQTL per reGene",
         x = "-log10(p) — All-condition INT",
         y = "-log10(p) — Per-condition INT") +
    BASE_THEME

  save_plot(p4a, paste0("04a_tensorQTL_slope_T", tp),  w = 10, h = 5)
  save_plot(p4b, paste0("04b_tensorQTL_pval_T",  tp),  w = 10, h = 5)
}

################################################################################
# PLOT 5 — Mashr effect size concordance for reQTLs
################################################################################

cat("\n--- Plot 5: Mashr effect size concordance ---\n")

for (tp in timepoints) {
  key <- paste0("T", tp)
  tx  <- paste0("MBP_T",  tp)
  ctl <- paste0("EtOH_T", tp)

  all_rq <- union(reqtls_per[[key]], reqtls_all[[key]])
  common  <- intersect(rownames(mash_per$mean), rownames(mash_all$mean))
  plot_rq <- intersect(all_rq, common)
  if (length(plot_rq) == 0) next

  eff_df <- data.frame(
    variant_gene   = plot_rq,
    effect_tx_per  = mash_per$mean[plot_rq, tx],
    effect_tx_all  = mash_all$mean[plot_rq, tx],
    effect_ctl_per = mash_per$mean[plot_rq, ctl],
    effect_ctl_all = mash_all$mean[plot_rq, ctl],
    status = case_when(
      plot_rq %in% intersect(reqtls_per[[key]], reqtls_all[[key]]) ~ "Shared reQTL",
      plot_rq %in% reqtls_per[[key]] ~ "Per-cond only",
      plot_rq %in% reqtls_all[[key]] ~ "All-cond only"
    ),
    stringsAsFactors = FALSE
  ) %>%
    mutate(status = factor(status,
             levels = c("Shared reQTL", "Per-cond only", "All-cond only")))

  eff_colors <- c("Shared reQTL" = COL_BOTH,
                  "Per-cond only" = COL_PER,
                  "All-cond only" = COL_ALL)

  p5 <- ggplot(eff_df, aes(x = effect_tx_all, y = effect_tx_per,
                            color = status)) +
    geom_point(size = 1.2, alpha = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey50", linewidth = 0.3) +
    scale_color_manual(values = eff_colors, name = "reQTL status",
                       guide = guide_legend(
                         override.aes = list(size = 3, alpha = 1))) +
    labs(title    = paste0("Mashr Posterior Effect Size Concordance (MBP) — T", tp),
         subtitle = "One point per reQTL; diagonal = perfect agreement",
         x = "Posterior mean effect (All-condition INT)",
         y = "Posterior mean effect (Per-condition INT)") +
    BASE_THEME

  save_plot(p5, paste0("05_mashr_effect_concordance_T", tp), w = 7, h = 6)
}

################################################################################
# PLOT 6 — Mashr LFSR concordance for reQTLs
################################################################################

cat("\n--- Plot 6: Mashr LFSR concordance ---\n")

for (tp in timepoints) {
  key <- paste0("T", tp)
  tx  <- paste0("MBP_T",  tp)
  ctl <- paste0("EtOH_T", tp)

  all_rq <- union(reqtls_per[[key]], reqtls_all[[key]])
  common  <- intersect(rownames(mash_per$lfsr), rownames(mash_all$lfsr))
  plot_rq <- intersect(all_rq, common)
  if (length(plot_rq) == 0) next

  lfsr_df <- data.frame(
    variant_gene  = plot_rq,
    lfsr_tx_per   = mash_per$lfsr[plot_rq, tx],
    lfsr_tx_all   = mash_all$lfsr[plot_rq, tx],
    lfsr_ctl_per  = mash_per$lfsr[plot_rq, ctl],
    lfsr_ctl_all  = mash_all$lfsr[plot_rq, ctl],
    status = case_when(
      plot_rq %in% intersect(reqtls_per[[key]], reqtls_all[[key]]) ~ "Shared reQTL",
      plot_rq %in% reqtls_per[[key]] ~ "Per-cond only",
      plot_rq %in% reqtls_all[[key]] ~ "All-cond only"
    ),
    stringsAsFactors = FALSE
  ) %>%
    mutate(status = factor(status,
             levels = c("Shared reQTL", "Per-cond only", "All-cond only")))

  lfsr_colors <- c("Shared reQTL" = COL_BOTH,
                   "Per-cond only" = COL_PER,
                   "All-cond only" = COL_ALL)

  p6 <- lfsr_df %>%
    pivot_longer(cols = c(lfsr_tx_per, lfsr_tx_all),
                 names_to = "analysis", values_to = "lfsr") %>%
    mutate(analysis = recode(analysis,
             "lfsr_tx_per" = "Per-condition INT",
             "lfsr_tx_all" = "All-condition INT")) %>%
    ggplot(aes(x = -log10(lfsr + 1e-10), fill = analysis, color = analysis)) +
    geom_density(alpha = 0.35, linewidth = 0.7) +
    geom_vline(xintercept = -log10(lfsr_threshold), linetype = "dashed",
               color = "black", linewidth = 0.5) +
    scale_fill_manual(values  = c("Per-condition INT" = COL_PER,
                                  "All-condition INT"  = COL_ALL),
                      name = "Normalization") +
    scale_color_manual(values = c("Per-condition INT" = COL_PER,
                                  "All-condition INT"  = COL_ALL),
                       name = "Normalization") +
    facet_wrap(~ status, scales = "free_y") +
    labs(title    = paste0("Mashr LFSR Distribution for reQTLs (MBP) — T", tp),
         subtitle = "Dashed = LFSR threshold (0.05)",
         x = "-log10(LFSR)", y = "Density") +
    BASE_THEME +
    theme(legend.position = "bottom")

  save_plot(p6, paste0("06_mashr_lfsr_concordance_T", tp), w = 10, h = 5)
}

################################################################################
# PLOT 7 — Shrinkage comparison: prior vs posterior for reQTLs
################################################################################

cat("\n--- Plot 7: Shrinkage comparison ---\n")

# Load tensorQTL nominal results for prior (observed) slopes
for (tp in timepoints) {
  key <- paste0("T", tp)
  tx  <- paste0("MBP_T",  tp)

  all_rq <- union(reqtls_per[[key]], reqtls_all[[key]])
  common  <- intersect(rownames(mash_per$mean), rownames(mash_all$mean))
  plot_rq <- intersect(all_rq, common)
  if (length(plot_rq) == 0) next

  shrink_df <- data.frame(
    variant_gene     = plot_rq,
    posterior_per    = mash_per$mean[plot_rq, tx],
    posterior_all    = mash_all$mean[plot_rq, tx],
    status = case_when(
      plot_rq %in% intersect(reqtls_per[[key]], reqtls_all[[key]]) ~ "Shared reQTL",
      plot_rq %in% reqtls_per[[key]] ~ "Per-cond only",
      plot_rq %in% reqtls_all[[key]] ~ "All-cond only"
    ),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      shrink_diff = abs(posterior_per) - abs(posterior_all),
      status = factor(status,
        levels = c("Shared reQTL", "Per-cond only", "All-cond only"))
    )

  p7 <- ggplot(shrink_df,
               aes(x = abs(posterior_all), y = abs(posterior_per),
                   color = status)) +
    geom_point(size = 1.2, alpha = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.5) +
    # Annotate which side means more shrinkage
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5,
             label = "All-cond shrinks more \u2192",
             size = 3, color = "grey40", fontface = "italic") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
             label = "\u2190 Per-cond shrinks more",
             size = 3, color = "grey40", fontface = "italic") +
    scale_color_manual(
      values = c("Shared reQTL" = COL_BOTH,
                 "Per-cond only" = COL_PER,
                 "All-cond only" = COL_ALL),
      name = "reQTL status",
      guide = guide_legend(override.aes = list(size = 3, alpha = 1))
    ) +
    labs(title    = paste0("Mashr Shrinkage Comparison (MBP) — T", tp),
         subtitle = "|posterior| per-condition vs all-condition INT; diagonal = equal shrinkage",
         x = "|Posterior effect| — All-condition INT",
         y = "|Posterior effect| — Per-condition INT") +
    BASE_THEME

  save_plot(p7, paste0("07_shrinkage_comparison_T", tp), w = 7, h = 6)
}

################################################################################
# PLOT 8 — Forest plot overlays for example reGenes
################################################################################

cat("\n--- Plot 8: Forest plot overlays ---\n")

for (tp in timepoints) {
  key    <- paste0("T", tp)
  tx     <- paste0("MBP_T",  tp)
  ctl    <- paste0("EtOH_T", tp)
  conds  <- c(tx, ctl)

  # Select example genes: prioritize shared, then per-only, then all-only
  shared_rg  <- intersect(regenes_per[[key]], regenes_all[[key]])
  only_p_rg  <- setdiff(regenes_per[[key]], regenes_all[[key]])
  only_a_rg  <- setdiff(regenes_all[[key]], regenes_per[[key]])

  # Get lead reQTL per gene (lowest LFSR in either analysis)
  get_lead_reqtl <- function(gene, mash_obj, tx) {
    rq_ids <- rownames(mash_obj$lfsr)[startsWith(rownames(mash_obj$lfsr),
                                                   paste0(gene, "_"))]
    if (length(rq_ids) == 0) return(NULL)
    best <- rq_ids[which.min(mash_obj$lfsr[rq_ids, tx])]
    best
  }

  example_genes <- c(
    sample(shared_rg, min(3, length(shared_rg))),
    sample(only_p_rg, min(2, length(only_p_rg))),
    sample(only_a_rg, min(1, length(only_a_rg)))
  )
  example_genes <- example_genes[!is.na(example_genes)]
  if (length(example_genes) == 0) next

  plot_list <- list()

  for (gene in example_genes) {
    rq_per <- get_lead_reqtl(gene, mash_per, tx)
    rq_all <- get_lead_reqtl(gene, mash_all, tx)
    if (is.null(rq_per) && is.null(rq_all)) next

    # Use the per-cond lead reQTL as reference; fall back to all-cond
    ref_rq <- if (!is.null(rq_per)) rq_per else rq_all
    variant <- sub(paste0(gene, "_"), "", ref_rq)

    forest_rows <- bind_rows(
      # Per-condition
      if (!is.null(rq_per) && rq_per %in% rownames(mash_per$mean)) {
        data.frame(
          condition = factor(conds, levels = rev(conds)),
          effect    = as.numeric(mash_per$mean[rq_per, conds]),
          se        = as.numeric(mash_per$sd[rq_per, conds]),
          lfsr      = as.numeric(mash_per$lfsr[rq_per, conds]),
          analysis  = "Per-condition INT"
        )
      },
      # All-condition (use same variant if available)
      if (!is.null(rq_all) && rq_all %in% rownames(mash_all$mean)) {
        data.frame(
          condition = factor(conds, levels = rev(conds)),
          effect    = as.numeric(mash_all$mean[rq_all, conds]),
          se        = as.numeric(mash_all$sd[rq_all, conds]),
          lfsr      = as.numeric(mash_all$lfsr[rq_all, conds]),
          analysis  = "All-condition INT"
        )
      }
    ) %>%
      mutate(
        ci_lo    = effect - 1.96 * se,
        ci_hi    = effect + 1.96 * se,
        sig      = lfsr < lfsr_threshold,
        analysis = factor(analysis,
                    levels = c("Per-condition INT", "All-condition INT")),
        # Dodge conditions slightly by analysis
        y_dodge  = as.numeric(condition) +
                   ifelse(analysis == "Per-condition INT", 0.15, -0.15)
      )

    gene_status <- case_when(
      gene %in% shared_rg ~ "Shared reGene",
      gene %in% only_p_rg ~ "Per-cond only reGene",
      gene %in% only_a_rg ~ "All-cond only reGene"
    )

    p <- ggplot(forest_rows,
                aes(x = effect, y = y_dodge, color = analysis)) +
      geom_vline(xintercept = 0, linetype = "dashed",
                 color = "grey50", linewidth = 0.5) +
      geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi),
                     height = 0.12, linewidth = 0.7) +
      geom_point(aes(shape = sig), size = 3) +
      scale_y_continuous(
        breaks = as.numeric(levels(forest_rows$condition)),
        labels = levels(forest_rows$condition)
      ) +
      scale_color_manual(
        values = c("Per-condition INT" = COL_PER,
                   "All-condition INT"  = COL_ALL),
        name = NULL
      ) +
      scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                         labels = c("TRUE" = "LFSR < 0.05", "FALSE" = "ns"),
                         name = NULL) +
      labs(title    = paste0(gene, " (", gene_status, ")"),
           subtitle = variant,
           x = "Posterior mean (\u00b11.96 SD)", y = NULL) +
      BASE_THEME +
      theme(legend.position = "bottom",
            plot.title      = element_text(size = 10),
            plot.subtitle   = element_text(size = 8))

    plot_list[[gene]] <- p
  }

  if (length(plot_list) > 0) {
    p8 <- wrap_plots(plot_list, ncol = min(3, length(plot_list))) +
      plot_annotation(
        title = paste0("Forest Plot Overlay — T", tp,
                       " (red = per-cond, blue = all-cond INT)"),
        theme = theme(plot.title = element_text(face = "bold",
                                                color = "black", size = 13))
      )
    save_plot(p8, paste0("08_forest_overlay_T", tp),
              w = 5 * min(3, length(plot_list)), h = 4 * ceiling(length(plot_list) / 3))
  }
}

cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")