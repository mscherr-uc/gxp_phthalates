#!/usr/bin/env Rscript
################################################################################
# mashr_visualize.R
# Visualize mashr results: eGene/reGene barplots, effect size scatter plots,
# timepoint comparison, Venn diagram, and additional diagnostic plots
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(VennDiagram)
  library(grid)
  library(RColorBrewer)
})

# ── Configuration ─────────────────────────────────────────────────────────────
base_dir   <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
mash_dir   <- file.path(base_dir, "mash_results")
output_dir <- file.path(mash_dir, "figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

today      <- format(Sys.time(), "%m%d%Y")
timepoints <- c(6, 24)

lfsr_threshold <- 0.05
fc_threshold   <- 2
min_effect     <- 0.1

# ── Color palette ─────────────────────────────────────────────────────────────
COL_SHARED   <- "#4393c3"   # blue
COL_RESPONSE <- "#d6604d"   # red
COL_NONE     <- "#d9d9d9"   # light grey
COL_MBP_T6   <- "#2166ac"
COL_MBPT24   <- "#4dac26"
COL_ETOH_T6  <- "#b2182b"
COL_ETOH_T24 <- "#1a9641"

COND_COLORS <- c(
  "MBP_T6"   = COL_MBP_T6,
  "MBP_T24"  = COL_MBPT24,
  "EtOH_T6"  = COL_ETOH_T6,
  "EtOH_T24" = COL_ETOH_T24
)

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

# ── Load mashr output ─────────────────────────────────────────────────────────
cat("\n=== Loading mashr results ===\n")
setwd(mash_dir)

load_mash_mat <- function(file, cols) {
  dt <- fread(file)
  df <- as.data.frame(dt)
  rownames(df) <- df[[1]]
  df <- df[, -1]
  colnames(df) <- cols
  df
}

cols     <- fread("conditions-colnames.txt", header = FALSE)$V1
lfsr_all <- load_mash_mat("mash_lfsr_combined.txt.gz",            cols)
mean_all <- load_mash_mat("mash_posterior_mean_combined.txt.gz",  cols)
sd_all   <- load_mash_mat("mash_posterior_SD_combined.txt.gz",    cols)

cat("Loaded", nrow(lfsr_all), "variant-gene pairs, conditions:", paste(cols, collapse = ", "), "\n")

extract_genes <- function(ids) unique(sapply(strsplit(ids, "_"), `[`, 1))

# ── Build per-timepoint classification ───────────────────────────────────────
results <- list()

for (tp in timepoints) {
  tx  <- paste0("MBP_T",  tp)
  ctl <- paste0("EtOH_T", tp)

  lfsr <- lfsr_all[, c(tx, ctl)]
  mu   <- mean_all[, c(tx, ctl)]

  sig_either    <- lfsr[[tx]] < lfsr_threshold | lfsr[[ctl]] < lfsr_threshold
  same_sign     <- (mu[[tx]] >= min_effect  & mu[[ctl]] >= min_effect) |
                   (mu[[tx]] <= -min_effect & mu[[ctl]] <= -min_effect)
  fc            <- abs(mu[[tx]] / mu[[ctl]])
  fc[!is.finite(fc)] <- 1
  sim_mag       <- fc <= fc_threshold & fc >= 1/fc_threshold

  is_shared   <- sig_either & same_sign & sim_mag
  is_response <- sig_either &
                 (abs(mu[[tx]]) > min_effect | abs(mu[[ctl]]) > min_effect) &
                 (sign(mu[[tx]]) != sign(mu[[ctl]]) | fc > fc_threshold | fc < 1/fc_threshold) &
                 !is_shared

  shared_eqtls   <- rownames(lfsr)[is_shared]
  response_eqtls <- rownames(lfsr)[is_response]

  egenes_tx  <- extract_genes(rownames(lfsr)[lfsr[[tx]]  < lfsr_threshold])
  egenes_ctl <- extract_genes(rownames(lfsr)[lfsr[[ctl]] < lfsr_threshold])
  regenes    <- setdiff(extract_genes(response_eqtls),
                        extract_genes(shared_eqtls))
  shared_genes <- setdiff(extract_genes(shared_eqtls), regenes)

  # Top eQTL per gene (lowest mean lfsr across both conditions)
  all_sig_ids <- union(shared_eqtls, response_eqtls)
  top_eqtl <- data.frame(
    variant_gene   = all_sig_ids,
    effect_tx      = mu[all_sig_ids, tx],
    effect_ctl     = mu[all_sig_ids, ctl],
    lfsr_tx        = lfsr[all_sig_ids, tx],
    lfsr_ctl       = lfsr[all_sig_ids, ctl],
    classification = ifelse(all_sig_ids %in% shared_eqtls, "Shared", "Response"),
    gene           = sapply(strsplit(all_sig_ids, "_"), `[`, 1),
    stringsAsFactors = FALSE
  ) %>%
    group_by(gene) %>%
    slice_min(order_by = pmin(lfsr_tx, lfsr_ctl), n = 1, with_ties = FALSE) %>%
    ungroup()

  results[[paste0("T", tp)]] <- list(
    tp             = tp,
    tx             = tx,
    ctl            = ctl,
    egenes_tx      = egenes_tx,
    egenes_ctl     = egenes_ctl,
    regenes        = regenes,
    shared_genes   = shared_genes,
    shared_eqtls   = shared_eqtls,
    response_eqtls = response_eqtls,
    top_eqtl       = top_eqtl
  )

  cat(sprintf("T%s — shared eQTLs: %d | response eQTLs: %d | reGenes: %d\n",
              tp, length(shared_eqtls), length(response_eqtls), length(regenes)))
}

################################################################################
# PLOT 1 — eGene counts across all 4 conditions
################################################################################

cat("\n--- Plot 1: eGene counts per condition ---\n")

egene_counts <- bind_rows(lapply(results, function(r) {
  data.frame(
    Condition = c(r$tx, r$ctl),
    Count     = c(length(r$egenes_tx), length(r$egenes_ctl)),
    Timepoint = paste0("T", r$tp),
    Treatment = c("MBP", "EtOH")
  )
})) %>%
  mutate(Condition = factor(Condition, levels = c("MBP_T6","EtOH_T6","MBP_T24","EtOH_T24")))

p1 <- ggplot(egene_counts, aes(x = Condition, y = Count, fill = Condition)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.4) +
  geom_text(aes(label = scales::comma(Count)), vjust = -0.4, size = 3.5,
            color = "black", fontface = "bold") +
  scale_fill_manual(values = COND_COLORS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)),
                     labels = scales::comma) +
  facet_wrap(~ Timepoint, scales = "free_x") +
  labs(title = "eGenes per Condition (mashr, LFSR < 0.05)",
       x = NULL, y = "Number of eGenes") +
  BASE_THEME

save_plot(p1, "01_eGene_counts_per_condition", w = 8, h = 5)

################################################################################
# PLOT 2 — eGenes vs reGenes comparison across timepoints
################################################################################

cat("\n--- Plot 2: eGenes vs reGenes by timepoint ---\n")

comp_df <- bind_rows(lapply(results, function(r) {
  bind_rows(
    data.frame(Timepoint = paste0("T", r$tp), Category = "eGenes (MBP)",
               Count = length(r$egenes_tx)),
    data.frame(Timepoint = paste0("T", r$tp), Category = "eGenes (EtOH)",
               Count = length(r$egenes_ctl)),
    data.frame(Timepoint = paste0("T", r$tp), Category = "reGenes",
               Count = length(r$regenes)),
    data.frame(Timepoint = paste0("T", r$tp), Category = "Shared genes",
               Count = length(r$shared_genes))
  )
})) %>%
  mutate(Category = factor(Category,
    levels = c("eGenes (MBP)", "eGenes (EtOH)", "Shared genes", "reGenes")))

cat_colors <- c(
  "eGenes (MBP)"   = COL_MBP_T6,
  "eGenes (EtOH)"  = COL_ETOH_T6,
  "Shared genes"   = COL_SHARED,
  "reGenes"        = COL_RESPONSE
)

p2 <- ggplot(comp_df, aes(x = Category, y = Count, fill = Category)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.4) +
  geom_text(aes(label = scales::comma(Count)), vjust = -0.4, size = 3.5,
            color = "black", fontface = "bold") +
  scale_fill_manual(values = cat_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)),
                     labels = scales::comma) +
  facet_wrap(~ Timepoint) +
  labs(title = "Gene Categories by Timepoint (mashr)",
       x = NULL, y = "Number of Genes") +
  BASE_THEME +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_plot(p2, "02_eGene_reGene_comparison_by_timepoint", w = 9, h = 5)

################################################################################
# PLOT 3 — Effect size scatter: all classified eQTLs (top per gene)
################################################################################

cat("\n--- Plot 3: Effect size scatter (all classifications) ---\n")

scatter_all <- bind_rows(lapply(results, function(r) {
  r$top_eqtl %>% mutate(Timepoint = paste0("T", r$tp),
                         tx_label  = r$tx, ctl_label = r$ctl)
})) %>%
  mutate(classification = factor(classification, levels = c("Shared", "Response")))

# Add non-significant background points from random sample
bg_ids <- sample(rownames(lfsr_all),
                 min(50000, nrow(lfsr_all)), replace = FALSE)
bg_df  <- bind_rows(lapply(results, function(r) {
  data.frame(
    effect_tx      = mean_all[bg_ids, r$tx],
    effect_ctl     = mean_all[bg_ids, r$ctl],
    classification = "None",
    Timepoint      = paste0("T", r$tp),
    stringsAsFactors = FALSE
  )
})) %>% filter(!rownames(.) %in% scatter_all$variant_gene)

scatter_plot_df <- bind_rows(
  bg_df %>% mutate(classification = "None"),
  scatter_all %>% select(effect_tx, effect_ctl, classification, Timepoint)
) %>% mutate(classification = factor(classification,
               levels = c("None", "Shared", "Response")))

p3 <- ggplot(scatter_plot_df,
             aes(x = effect_ctl, y = effect_tx, color = classification)) +
  geom_point(data = filter(scatter_plot_df, classification == "None"),
             size = 0.4, alpha = 0.2) +
  geom_point(data = filter(scatter_plot_df, classification != "None"),
             size = 1.2, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey50", linewidth = 0.3) +
  scale_color_manual(
    values = c("None" = COL_NONE, "Shared" = COL_SHARED, "Response" = COL_RESPONSE),
    name   = "Classification",
    guide  = guide_legend(override.aes = list(size = 3, alpha = 1))
  ) +
  facet_wrap(~ Timepoint) +
  labs(title    = "Posterior Effect Sizes — Top eQTL per Gene",
       subtitle = "EtOH (x) vs MBP (y); diagonal = equal effects",
       x = "Posterior effect size (EtOH)",
       y = "Posterior effect size (MBP)") +
  BASE_THEME

save_plot(p3, "03_effect_size_scatter_all", w = 11, h = 5)

################################################################################
# PLOT 4 — Effect size scatter: reGenes only, labeled
################################################################################

cat("\n--- Plot 4: Effect size scatter (reGenes only) ---\n")

regene_scatter <- bind_rows(lapply(results, function(r) {
  r$top_eqtl %>%
    filter(classification == "Response") %>%
    mutate(Timepoint = paste0("T", r$tp))
}))

# Color by direction: MBP-specific up, MBP-specific down, opposite
regene_scatter <- regene_scatter %>%
  mutate(direction = case_when(
    effect_tx > 0 & effect_ctl < 0  ~ "MBP up / EtOH down",
    effect_tx < 0 & effect_ctl > 0  ~ "MBP down / EtOH up",
    abs(effect_tx) > abs(effect_ctl) * fc_threshold ~ "MBP stronger",
    abs(effect_ctl) > abs(effect_tx) * fc_threshold ~ "EtOH stronger",
    TRUE ~ "Other"
  ))

dir_colors <- c(
  "MBP up / EtOH down"  = "#d6604d",
  "MBP down / EtOH up"  = "#4393c3",
  "MBP stronger"        = "#f4a582",
  "EtOH stronger"       = "#92c5de",
  "Other"               = "#bababa"
)

top_labeled <- regene_scatter %>%
  group_by(Timepoint) %>%
  slice_min(order_by = pmin(lfsr_tx, lfsr_ctl), n = 15, with_ties = FALSE) %>%
  ungroup()

p4 <- ggplot(regene_scatter,
             aes(x = effect_ctl, y = effect_tx, color = direction)) +
  geom_point(size = 1.8, alpha = 0.85) +
  geom_text_repel(data = top_labeled,
                  aes(label = gene), size = 2.8,
                  max.overlaps = 20, segment.color = "grey50",
                  segment.size = 0.3, show.legend = FALSE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey40", linewidth = 0.3) +
  scale_color_manual(values = dir_colors, name = "Direction") +
  facet_wrap(~ Timepoint) +
  labs(title    = "Response eQTL Effect Sizes (reGenes)",
       subtitle = "Top 15 most significant genes labeled per timepoint",
       x = "Posterior effect size (EtOH)",
       y = "Posterior effect size (MBP)") +
  BASE_THEME +
  theme(legend.position = "bottom")

save_plot(p4, "04_effect_size_scatter_reGenes", w = 12, h = 6)

################################################################################
# PLOT 5 — Venn diagram: reGene overlap across timepoints
################################################################################

cat("\n--- Plot 5: Venn diagram reGenes T6 vs T24 ---\n")

rg_t6  <- results[["T6"]]$regenes
rg_t24 <- results[["T24"]]$regenes

venn_file <- file.path(output_dir, paste0(today, "_05_reGene_venn_T6_T24.png"))
png(venn_file, width = 1800, height = 1600, res = 300)
grid.newpage()
venn.plot <- draw.pairwise.venn(
  area1         = length(rg_t6),
  area2         = length(rg_t24),
  cross.area    = length(intersect(rg_t6, rg_t24)),
  category      = c("reGenes T6", "reGenes T24"),
  fill          = c(COL_MBP_T6, COL_MBPT24),
  alpha         = 0.5,
  lty           = "blank",
  cex           = 1.4,
  cat.cex       = 1.3,
  cat.fontface  = "bold",
  cat.col       = c(COL_MBP_T6, COL_MBPT24),
  cat.dist      = 0.05,
  euler.d       = TRUE,
  scaled        = TRUE
)
grid.draw(venn.plot)
dev.off()
cat("Saved:", basename(venn_file), "\n")

################################################################################
# PLOT 6 — LFSR distribution (mashr shrinkage diagnostic)
################################################################################

cat("\n--- Plot 6: LFSR distribution ---\n")

lfsr_long <- bind_rows(lapply(cols, function(cond) {
  data.frame(
    lfsr      = lfsr_all[[cond]],
    Condition = cond
  )
})) %>%
  mutate(Condition = factor(Condition, levels = cols))

p6 <- ggplot(lfsr_long, aes(x = lfsr, fill = Condition)) +
  geom_histogram(bins = 60, color = "black", linewidth = 0.2) +
  geom_vline(xintercept = lfsr_threshold, linetype = "dashed",
             color = "black", linewidth = 0.6) +
  scale_fill_manual(values = COND_COLORS, guide = "none") +
  scale_y_continuous(labels = scales::comma) +
  facet_wrap(~ Condition, scales = "free_y") +
  labs(title    = "LFSR Distribution per Condition",
       subtitle = paste0("Dashed line = LFSR threshold (", lfsr_threshold, ")"),
       x = "Local False Sign Rate (LFSR)", y = "Count") +
  BASE_THEME

save_plot(p6, "06_lfsr_distribution", w = 10, h = 6)

################################################################################
# PLOT 7 — Posterior effect size correlation between conditions (pairs)
################################################################################

cat("\n--- Plot 7: Posterior effect size correlation heatmap ---\n")

# Sample for speed
samp <- sample(nrow(mean_all), min(100000, nrow(mean_all)))
cor_mat <- cor(mean_all[samp, ], method = "pearson")

cor_df <- as.data.frame(as.table(cor_mat)) %>%
  rename(Cond1 = Var1, Cond2 = Var2, Correlation = Freq) %>%
  mutate(Cond1 = factor(Cond1, levels = cols),
         Cond2 = factor(Cond2, levels = cols))

p7 <- ggplot(cor_df, aes(x = Cond1, y = Cond2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = round(Correlation, 3)), size = 4,
            color = "black", fontface = "bold") +
  scale_fill_gradient2(low = "#d6604d", mid = "white", high = "#4393c3",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Pearson r") +
  coord_fixed() +
  labs(title    = "Posterior Effect Size Correlation Across Conditions",
       subtitle = paste0("Based on ", scales::comma(length(samp)), " sampled variant-gene pairs"),
       x = NULL, y = NULL) +
  BASE_THEME +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_plot(p7, "07_effect_correlation_heatmap", w = 6, h = 5)

################################################################################
# PLOT 8 — Effect size vs LFSR (volcano-style) per condition
################################################################################

cat("\n--- Plot 8: Effect size vs LFSR ---\n")

volcano_df <- bind_rows(lapply(cols, function(cond) {
  samp <- sample(nrow(mean_all), min(30000, nrow(mean_all)))
  data.frame(
    effect    = mean_all[samp, cond],
    neg_log_lfsr = -log10(lfsr_all[samp, cond] + 1e-10),
    sig       = lfsr_all[samp, cond] < lfsr_threshold,
    Condition = cond
  )
})) %>%
  mutate(Condition = factor(Condition, levels = cols))

p8 <- ggplot(volcano_df, aes(x = effect, y = neg_log_lfsr,
                              color = sig)) +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_hline(yintercept = -log10(lfsr_threshold), linetype = "dashed",
             color = "black", linewidth = 0.5) +
  scale_color_manual(values = c("FALSE" = COL_NONE, "TRUE" = COL_RESPONSE),
                     labels = c("Not significant", "LFSR < 0.05"),
                     name   = NULL,
                     guide  = guide_legend(
                       override.aes = list(size = 2, alpha = 1))) +
  facet_wrap(~ Condition) +
  labs(title    = "Posterior Effect Size vs Significance",
       subtitle = "Dashed line = LFSR threshold",
       x = "Posterior effect size", y = "-log10(LFSR)") +
  BASE_THEME +
  theme(legend.position = "bottom")

save_plot(p8, "08_effect_vs_lfsr_volcano", w = 10, h = 8)

cat("\n=== All plots saved to:", output_dir, "===\n")