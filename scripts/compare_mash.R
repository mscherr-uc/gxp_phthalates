#!/usr/bin/env Rscript
################################################################################
# compare_mash_runs.R
# Compares mashr classification results between two runs:
#   /mash_results     (new — strand-aware TSS BED)
#   /mash_results_old (old — strand-blind BED)
#
# Comparisons:
#   1. eGene-level class overlap (Venn counts + Jaccard)
#   2. Variant-level class overlap
#   3. LFSR correlation (all 4 conditions, shifted genes vs unshifted)
#   4. Posterior mean correlation
#   5. Delta correlation (delta_T6, delta_T24)
#   6. Lead SNP concordance per eGene
################################################################################

library(data.table)
library(dplyr)
library(ggplot2)
library(ggvenn)      # install if needed: devtools::install_github("yanlinlin82/ggvenn")

# ── Paths ──────────────────────────────────────────────────────────────────────
base_dir    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
new_dir     <- file.path(base_dir, "mash_results")
old_dir     <- file.path(base_dir, "mash_results_old/ASHG")
out_dir     <- file.path(base_dir, "mash_results/comparison")
dir.create(out_dir, showWarnings = FALSE)

# Anchor shift table produced earlier (from the BED diagnostic script)
# Expects columns: ensgene, strand, delta_bp, changed
# If you have per-condition files, load any one — shift is gene-level
shift_file  <- file.path(base_dir,
  "starter_files/anchor_shift_MBP_T6.tsv")   # any condition works

TODAY <- format(Sys.time(), "%m%d%Y")

cat("\n=== mashr run comparison ===\n")

################################################################################
# 1. Load classified outputs
################################################################################

cat("\n--- Loading classified variant-gene pairs ---\n")

new_vg <- fread(list.files(new_dir, pattern = "_mashr_classified.txt.gz",
                            full.names = TRUE)[1])
old_vg <- fread(list.files(old_dir, pattern = "_mashr_classified.txt.gz",
                            full.names = TRUE)[1])

cat("New run pairs:", nrow(new_vg), "\n")
cat("Old run pairs:", nrow(old_vg), "\n")

cat("\n--- Loading eGene classifications ---\n")

new_eg <- fread(list.files(new_dir, pattern = "_mashr_egene_classifications.txt.gz",
                            full.names = TRUE)[1])
old_eg <- fread(list.files(old_dir, pattern = "_mashr_egene_classifications.txt.gz",
                            full.names = TRUE)[1])

cat("New run eGenes:", nrow(new_eg), "\n")
cat("Old run eGenes:", nrow(old_eg), "\n")

################################################################################
# 2. Load anchor shift info
################################################################################

cat("\n--- Loading anchor shift data ---\n")

shift <- fread(shift_file)

# Classify genes by shift magnitude
shift <- shift %>%
  mutate(
    shift_cat = case_when(
      delta_bp == 0          ~ "unshifted",
      delta_bp < 1e5         ~ "shifted_lt100kb",
      delta_bp < 5e5         ~ "shifted_100_500kb",
      TRUE                   ~ "shifted_gt500kb"
    )
  )

cat("Shift category counts:\n")
print(table(shift$shift_cat))

################################################################################
# 3. eGene-level class overlap
################################################################################

cat("\n--- eGene class overlap ---\n")

egene_classes <- c("shared", "response", "time", "RxT")

# Join on gene, keeping all genes present in either run
eg_joined <- full_join(
  new_eg %>% select(gene, egene_class,
                    is_shared_egene, is_response_egene,
                    is_time_egene, is_RxT_egene) %>%
             rename_with(~ paste0("new_", .), -gene),
  old_eg %>% select(gene, egene_class,
                    is_shared_egene, is_response_egene,
                    is_time_egene, is_RxT_egene) %>%
             rename_with(~ paste0("old_", .), -gene),
  by = "gene"
) %>%
  replace(is.na(.), FALSE)

# Per-class overlap table
overlap_summary <- data.frame(
  class    = egene_classes,
  new_only = NA_integer_,
  old_only = NA_integer_,
  both     = NA_integer_,
  jaccard  = NA_real_
)

class_cols <- list(
  shared   = c("new_is_shared_egene",   "old_is_shared_egene"),
  response = c("new_is_response_egene", "old_is_response_egene"),
  time     = c("new_is_time_egene",     "old_is_time_egene"),
  RxT      = c("new_is_RxT_egene",      "old_is_RxT_egene")
)

for (cl in egene_classes) {
  nc <- class_cols[[cl]][1]
  oc <- class_cols[[cl]][2]
  n_new  <- sum(eg_joined[[nc]], na.rm = TRUE)
  n_old  <- sum(eg_joined[[oc]], na.rm = TRUE)
  n_both <- sum(eg_joined[[nc]] & eg_joined[[oc]], na.rm = TRUE)
  n_union <- n_new + n_old - n_both
  overlap_summary[overlap_summary$class == cl, "new_only"] <- n_new - n_both
  overlap_summary[overlap_summary$class == cl, "old_only"] <- n_old - n_both
  overlap_summary[overlap_summary$class == cl, "both"]     <- n_both
  overlap_summary[overlap_summary$class == cl, "jaccard"]  <-
    ifelse(n_union > 0, round(n_both / n_union, 3), NA)
}

cat("\neGene overlap summary:\n")
print(overlap_summary)

write.table(overlap_summary,
            file.path(out_dir, paste0(TODAY, "_egene_overlap_summary.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Venn diagrams per class
for (cl in egene_classes) {
  nc <- class_cols[[cl]][1]
  oc <- class_cols[[cl]][2]
  venn_list <- list(
    new = eg_joined$gene[eg_joined[[nc]]],
    old = eg_joined$gene[eg_joined[[oc]]]
  )
  p <- ggvenn(venn_list, fill_color = c("#378ADD", "#D85A30"),
              stroke_size = 0.4, set_name_size = 4) +
    ggtitle(paste0(cl, " eGenes: new vs old run"))
  ggsave(file.path(out_dir, paste0(TODAY, "_venn_egene_", cl, ".pdf")),
         p, width = 5, height = 4)
}

################################################################################
# 4. Variant-level class overlap (shared variant-gene pairs)
################################################################################

cat("\n--- Variant-level class overlap ---\n")

vg_classes <- c("shared_T6", "shared_T24", "reQTL_T6", "reQTL_T24",
                "time_MBP", "time_EtOH", "RxT")

vg_joined <- full_join(
  new_vg %>% select(variant_gene, all_of(vg_classes)) %>%
             rename_with(~ paste0("new_", .), -variant_gene),
  old_vg %>% select(variant_gene, all_of(vg_classes)) %>%
             rename_with(~ paste0("old_", .), -variant_gene),
  by = "variant_gene"
) %>%
  replace(is.na(.), FALSE)

vg_overlap <- data.frame(
  class    = vg_classes,
  new_only = NA_integer_,
  old_only = NA_integer_,
  both     = NA_integer_,
  jaccard  = NA_real_
)

for (cl in vg_classes) {
  nc <- paste0("new_", cl)
  oc <- paste0("old_", cl)
  n_new  <- sum(vg_joined[[nc]], na.rm = TRUE)
  n_old  <- sum(vg_joined[[oc]], na.rm = TRUE)
  n_both <- sum(vg_joined[[nc]] & vg_joined[[oc]], na.rm = TRUE)
  n_union <- n_new + n_old - n_both
  vg_overlap[vg_overlap$class == cl, "new_only"] <- n_new - n_both
  vg_overlap[vg_overlap$class == cl, "old_only"] <- n_old - n_both
  vg_overlap[vg_overlap$class == cl, "both"]     <- n_both
  vg_overlap[vg_overlap$class == cl, "jaccard"]  <-
    ifelse(n_union > 0, round(n_both / n_union, 3), NA)
}

cat("\nVariant-level overlap summary:\n")
print(vg_overlap)

write.table(vg_overlap,
            file.path(out_dir, paste0(TODAY, "_variant_overlap_summary.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

################################################################################
# 5. LFSR and posterior mean correlations
#    Load raw mashr output files directly for all tested pairs
################################################################################

cat("\n--- Loading raw mashr outputs for correlation ---\n")

load_mash_matrix <- function(dir, fname, cols) {
  f <- file.path(dir, fname)
  dt <- fread(f)
  dt <- as.data.frame(dt)
  rownames(dt) <- dt$variant_gene
  dt <- dt[, -1]
  colnames(dt) <- cols
  dt
}

cols <- c("MBP_T6", "EtOH_T6", "MBP_T24", "EtOH_T24")

new_lfsr <- load_mash_matrix(file.path(base_dir, "mash_results"),
                              "mash_lfsr_combined.txt.gz", cols)
old_lfsr <- load_mash_matrix(file.path(base_dir, "mash_results_old"),
                              "mash_lfsr_combined.txt.gz", cols)

new_mean <- load_mash_matrix(file.path(base_dir, "mash_results"),
                              "mash_posterior_mean_combined.txt.gz", cols)
old_mean <- load_mash_matrix(file.path(base_dir, "mash_results_old"),
                              "mash_posterior_mean_combined.txt.gz", cols)

# Shared variant-gene pairs across both runs
shared_pairs <- intersect(rownames(new_lfsr), rownames(old_lfsr))
cat("Variant-gene pairs in both runs:", length(shared_pairs), "\n")

# Attach shift category to pairs via gene ID
pair_genes   <- sapply(strsplit(shared_pairs, "_"), `[[`, 1)
shift_lookup <- shift %>% select(ensgene, shift_cat, delta_bp)

pair_shift <- data.frame(
  variant_gene = shared_pairs,
  gene         = pair_genes,
  stringsAsFactors = FALSE
) %>%
  left_join(shift_lookup, by = c("gene" = "ensgene")) %>%
  mutate(shift_cat = ifelse(is.na(shift_cat), "unshifted", shift_cat))

# ── Correlation function ──────────────────────────────────────────────────────
cor_by_shift <- function(new_mat, old_mat, pairs, pair_shift, value_label) {
  results <- list()
  conditions <- colnames(new_mat)
  shift_cats <- c("all", "unshifted", "shifted_lt100kb",
                  "shifted_100_500kb", "shifted_gt500kb")

  for (cond in conditions) {
    for (sc in shift_cats) {
      idx <- if (sc == "all") {
        pairs
      } else {
        pairs[pair_shift$shift_cat == sc]
      }
      if (length(idx) < 10) next
      x <- new_mat[idx, cond]
      y <- old_mat[idx, cond]
      r <- cor(x, y, method = "spearman", use = "complete.obs")
      results[[length(results) + 1]] <- data.frame(
        value     = value_label,
        condition = cond,
        shift_cat = sc,
        n_pairs   = length(idx),
        spearman_r = round(r, 4)
      )
    }
  }
  bind_rows(results)
}

cat("\n--- Computing LFSR correlations ---\n")
lfsr_cor <- cor_by_shift(
  new_lfsr[shared_pairs, ], old_lfsr[shared_pairs, ],
  shared_pairs, pair_shift, "LFSR"
)

cat("\n--- Computing posterior mean correlations ---\n")
mean_cor <- cor_by_shift(
  new_mean[shared_pairs, ], old_mean[shared_pairs, ],
  shared_pairs, pair_shift, "posterior_mean"
)

cor_results <- bind_rows(lfsr_cor, mean_cor)
cat("\nCorrelation results:\n")
print(cor_results, n = 40)

write.table(cor_results,
            file.path(out_dir, paste0(TODAY, "_correlation_by_shift.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

################################################################################
# 6. Delta correlation (treatment contrasts)
################################################################################

cat("\n--- Delta correlations ---\n")

new_delta_T6  <- new_mean[shared_pairs, "MBP_T6"]  - new_mean[shared_pairs, "EtOH_T6"]
old_delta_T6  <- old_mean[shared_pairs, "MBP_T6"]  - old_mean[shared_pairs, "EtOH_T6"]
new_delta_T24 <- new_mean[shared_pairs, "MBP_T24"] - new_mean[shared_pairs, "EtOH_T24"]
old_delta_T24 <- old_mean[shared_pairs, "MBP_T24"] - old_mean[shared_pairs, "EtOH_T24"]

delta_df <- data.frame(
  variant_gene  = shared_pairs,
  gene          = pair_genes,
  new_delta_T6  = new_delta_T6,
  old_delta_T6  = old_delta_T6,
  new_delta_T24 = new_delta_T24,
  old_delta_T24 = old_delta_T24
) %>%
  left_join(shift_lookup, by = c("gene" = "ensgene")) %>%
  mutate(shift_cat = ifelse(is.na(shift_cat), "unshifted", shift_cat))

for (sc in c("all", "unshifted", "shifted_lt100kb",
             "shifted_100_500kb", "shifted_gt500kb")) {
  sub <- if (sc == "all") delta_df else delta_df[delta_df$shift_cat == sc, ]
  if (nrow(sub) < 10) next
  r6  <- cor(sub$new_delta_T6,  sub$old_delta_T6,  method = "spearman",
             use = "complete.obs")
  r24 <- cor(sub$new_delta_T24, sub$old_delta_T24, method = "spearman",
             use = "complete.obs")
  cat(sprintf("  shift=%s  n=%d  delta_T6 r=%.4f  delta_T24 r=%.4f\n",
              sc, nrow(sub), r6, r24))
}

################################################################################
# 7. Scatter plots: posterior mean new vs old, faceted by shift category
#    (sampled for speed — 50k pairs max)
################################################################################

cat("\n--- Generating scatter plots ---\n")

set.seed(42)
plot_idx <- sample(nrow(delta_df), min(50000, nrow(delta_df)))
plot_df  <- delta_df[plot_idx, ]

for (tp in c("T6", "T24")) {
  x_col <- paste0("new_delta_", tp)
  y_col <- paste0("old_delta_", tp)

  p <- ggplot(plot_df, aes_string(x = x_col, y = y_col)) +
    geom_point(alpha = 0.15, size = 0.4, color = "#378ADD") +
    geom_abline(slope = 1, intercept = 0, color = "#D85A30",
                linewidth = 0.6, linetype = "dashed") +
    facet_wrap(~ shift_cat, scales = "free") +
    labs(
      x     = paste0("New run delta_", tp),
      y     = paste0("Old run delta_", tp),
      title = paste0("Treatment contrast (delta_", tp, "): new vs old run")
    ) +
    theme_minimal(base_size = 11)

  ggsave(file.path(out_dir,
                   paste0(TODAY, "_scatter_delta_", tp, "_by_shift.pdf")),
         p, width = 10, height = 8)
}

################################################################################
# 8. eGenes that changed class between runs
################################################################################

cat("\n--- eGenes that changed classification ---\n")

class_changes <- eg_joined %>%
  mutate(
    new_class = new_egene_class,
    old_class = old_egene_class,
    changed   = new_class != old_class
  ) %>%
  filter(changed) %>%
  select(gene, old_class, new_class,
         new_is_shared_egene, new_is_response_egene,
         new_is_time_egene, new_is_RxT_egene,
         old_is_shared_egene, old_is_response_egene,
         old_is_time_egene, old_is_RxT_egene) %>%
  left_join(shift_lookup, by = c("gene" = "ensgene"))

cat("eGenes that changed class:", nrow(class_changes), "\n")
cat("\nChange pattern counts:\n")
print(table(paste(class_changes$old_class, "->", class_changes$new_class))[
  order(-table(paste(class_changes$old_class, "->", class_changes$new_class)))
][1:20])

cat("\nShift distribution among changed eGenes:\n")
print(table(class_changes$shift_cat))

write.table(class_changes,
            file.path(out_dir, paste0(TODAY, "_egene_class_changes.txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)
            
################################################################################
# 9b. eGene class bar plot — RxT mutually exclusive
#     Bar 1: RxT only (excl. from all others)
#     Bar 2: response + time (non-RxT)
#     Bar 3: response only (non-RxT)
#     Bar 4: time only (non-RxT)
#     Both runs side by side
################################################################################

cat("\n--- Building eGene class bar plot ---\n")

make_egene_bars <- function(eg, run_label) {
  eg %>%
    mutate(
      is_RxT_excl      = is_RxT_egene,
      is_response_excl = is_response_egene & !is_RxT_egene,
      is_time_excl     = is_time_egene     & !is_RxT_egene,
      is_resp_time     = is_response_egene & is_time_egene & !is_RxT_egene
    ) %>%
    summarise(
      `RxT`               = sum(is_RxT_excl),
      `Response + time`   = sum(is_resp_time),
      `Response`          = sum(is_response_excl & !is_time_excl),
      `Time`              = sum(is_time_excl     & !is_response_excl)
    ) %>%
    tidyr::pivot_longer(everything(), names_to = "class", values_to = "n") %>%
    mutate(
      run   = run_label,
      class = factor(class,
                     levels = c("RxT", "Response + time", "Response", "Time"))
    )
}

bar_new <- make_egene_bars(new_eg, "New (strand-aware TSS)")
bar_old <- make_egene_bars(old_eg, "Old (strand-blind TSS)")

bar_df <- bind_rows(bar_new, bar_old)

p_bar <- ggplot(bar_df, aes(x = class, y = n, fill = run)) +
  geom_col(position = position_dodge(width = 0.65),
           width = 0.55, color = NA) +
  geom_text(aes(label = scales::comma(n)),
            position = position_dodge(width = 0.65),
            vjust = -0.4, size = 3.2,
            color = "grey30") +
  scale_fill_manual(values = c(
    "New (strand-aware TSS)" = "#378ADD",
    "Old (strand-blind TSS)" = "#D85A30"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)),
                     labels = scales::comma) +
  labs(
    x    = NULL,
    y    = "Number of eGenes",
    fill = NULL,
    title = "eGene classifications: new vs old mashr run",
    subtitle = "RxT eGenes excluded from response/time bars"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position   = "top",
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 11)
  )

ggsave(file.path(out_dir, paste0(TODAY, "_egene_class_barplot.pdf")),
       p_bar, width = 7, height = 5)

cat("Counts:\n")
print(bar_df)

################################################################################
# 9. Summary
################################################################################

cat("\n=== COMPARISON SUMMARY ===\n")
cat("eGene Jaccard indices:\n")
print(overlap_summary[, c("class", "jaccard")])
cat("\nVariant Jaccard indices:\n")
print(vg_overlap[, c("class", "jaccard")])
cat("\nAll-pairs LFSR Spearman correlations:\n")
print(lfsr_cor %>% filter(shift_cat == "all") %>%
      select(condition, spearman_r))
cat("\nAll-pairs posterior mean Spearman correlations:\n")
print(mean_cor %>% filter(shift_cat == "all") %>%
      select(condition, spearman_r))

cat("\n=== OUTPUT FILES ===\n")
cat(out_dir, "\n")
cat("  _egene_overlap_summary.txt\n")
cat("  _variant_overlap_summary.txt\n")
cat("  _correlation_by_shift.txt\n")
cat("  _egene_class_changes.txt\n")
cat("  _venn_egene_*.pdf\n")
cat("  _scatter_delta_*.pdf\n")

cat("\n=== COMPLETE ===\n")