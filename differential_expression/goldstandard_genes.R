#!/usr/bin/env Rscript
################################################################################
# endothelial_goldstandard_figures.R
# Visualizes logFC and DEG significance for gold standard endothelial genes
# across T6 and T24 timepoints (MBP vs EtOH)
# Figures:
#   1. Lollipop / barplot (one panel per timepoint)
#   2. Heatmap (genes x timepoint, logFC color, significance asterisks)
#   3. Dot plot (genes x timepoint, dot size = -log10(adjP), color = logFC)
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
  library(grid)
  library(annotables)
})

################################################################################
# CONFIG
################################################################################

BASE_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
DEG_DIR     <- file.path(BASE_DIR, "DEG")
FIGURES_DIR <- file.path(DEG_DIR, "figures", "endothelial")
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

FDR   <- 0.10
TODAY <- format(Sys.time(), "%m%d%Y")

################################################################################
# GOLD STANDARD ENDOTHELIAL GENES
################################################################################

endo_genes <- list(
  "Angiogenesis / VEGF"      = c("VEGFA", "VEGFB", "VEGFC",
                                  "KDR",   "FLT1",  "NRP1", "NRP2"),
  "Endothelial identity"     = c("PECAM1", "CDH5", "TEK",
                                  "ENG",   "MCAM"),
  "Activation / Inflammation"= c("ICAM1",  "VCAM1", "SELE",
                                  "SELP",  "THBD"),
  "Nitric oxide / Vascular"  = c("NOS3",  "EDN1",  "EDNRA", "EDNRB"),
  "Barrier / Tight junctions"= c("CLDN5", "OCLN",  "TJP1")
)

# Flat vector with group membership
endo_flat <- stack(endo_genes) %>%
  rename(symbol = values, group = ind) %>%
  mutate(group = as.character(group))

group_colors <- c(
  "Angiogenesis / VEGF"       = "#B2182B",
  "Endothelial identity"      = "#2166AC",
  "Activation / Inflammation" = "#E6AB02",
  "Nitric oxide / Vascular"   = "#1B7837",
  "Barrier / Tight junctions" = "#762A83"
)

################################################################################
# LOAD DATA
################################################################################

cat("\n=== Loading DEG results ===\n")

load_full <- function(file, timepoint) {
  df <- fread(file, data.table = FALSE)
  colnames(df)[1] <- "Gene"
  df %>%
    mutate(Gene      = sub("\\..*", "", Gene),
           Timepoint = timepoint) %>%
    filter(!is.na(adj.P.Val))
}

res_T6  <- load_full(file.path(DEG_DIR, "04202026_MBP_T6.txt"),  "T6")
res_T24 <- load_full(file.path(DEG_DIR, "04202026_MBP_T24.txt"), "T24")

# Map ensembl -> symbol
anno <- grch38 %>%
  dplyr::select(ensgene, symbol) %>%
  distinct() %>%
  filter(!is.na(symbol), symbol != "")

# Join symbol to results
res_T6  <- res_T6  %>% left_join(anno, by = c("Gene" = "ensgene"))
res_T24 <- res_T24 %>% left_join(anno, by = c("Gene" = "ensgene"))

# Filter to endothelial genes
endo_T6 <- res_T6 %>%
  filter(symbol %in% endo_flat$symbol) %>%
  left_join(endo_flat, by = "symbol")

endo_T24 <- res_T24 %>%
  filter(symbol %in% endo_flat$symbol) %>%
  left_join(endo_flat, by = "symbol")

# Combined long format
endo_long <- bind_rows(endo_T6, endo_T24) %>%
  mutate(
    sig       = adj.P.Val < FDR,
    sig_label = case_when(
      adj.P.Val < 0.001 ~ "***",
      adj.P.Val < 0.01  ~ "**",
      adj.P.Val < 0.10  ~ "*",
      TRUE              ~ ""
    ),
    Timepoint = factor(Timepoint, levels = c("T6", "T24")),
    group     = factor(group, levels = names(endo_genes))
  )

# Report which genes were found
found <- unique(endo_long$symbol)
missing <- setdiff(endo_flat$symbol, found)
cat("Found:", length(found), "of", nrow(endo_flat), "endothelial genes\n")
if (length(missing) > 0)
  cat("Not found in results:", paste(missing, collapse = ", "), "\n")

################################################################################
# SHARED THEME
################################################################################

theme_endo <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 2,
                                   margin = margin(b = 3)),
      plot.subtitle = element_text(color = "grey40", size = base_size - 1,
                                   margin = margin(b = 8)),
      plot.caption  = element_text(color = "grey55", size = base_size - 3,
                                   hjust = 0, margin = margin(t = 6)),
      axis.line     = element_line(color = "grey30", linewidth = 0.5),
      axis.ticks    = element_line(color = "grey50"),
      axis.text     = element_text(color = "grey15"),
      panel.grid.major = element_line(color = "grey93",
                                      linetype = "dashed",
                                      linewidth = 0.4),
      panel.grid.minor = element_blank(),
      legend.title  = element_text(size = base_size - 2, face = "bold"),
      legend.text   = element_text(size = base_size - 3),
      plot.margin   = margin(12, 14, 10, 12)
    )
}

################################################################################
# FIGURE 1: Lollipop / barplot — one panel per timepoint
# Genes on y-axis ordered by group then logFC
# Bars colored by group, faded if not significant
# Significance asterisks at bar end
################################################################################

cat("\n=== Figure 1: Lollipop plot ===\n")

# Gene order: by group then by mean logFC across timepoints
gene_order <- endo_long %>%
  group_by(symbol, group) %>%
  summarise(mean_logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  arrange(group, mean_logFC) %>%
  pull(symbol)

endo_long <- endo_long %>%
  mutate(symbol = factor(symbol, levels = gene_order))

make_lollipop_panel <- function(tp) {
  df <- endo_long %>% filter(Timepoint == tp) %>%
    arrange(symbol)

  x_lim <- max(abs(df$logFC), na.rm = TRUE) * 1.25

  ggplot(df, aes(y = symbol, x = logFC)) +
    # Zero reference
    geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    # Stem
    geom_segment(
      aes(y = symbol, yend = symbol, x = 0, xend = logFC,
          color = group,
          alpha = ifelse(sig, 1, 0.35)),
      linewidth = 0.9
    ) +
    # Head
    geom_point(
      aes(fill  = group,
          alpha = ifelse(sig, 1, 0.35)),
      shape = 21, size = 3, color = "white", stroke = 0.3
    ) +
    # Significance asterisks
    geom_text(
      aes(x     = logFC + ifelse(logFC >= 0, 0.008, -0.008),
          label = sig_label,
          hjust = ifelse(logFC >= 0, 0, 1)),
      size = 3.5, color = "grey20", vjust = 0.75
    ) +
    # Group color strips on right margin
    annotate("rect",
             xmin = x_lim * 0.88, xmax = x_lim * 0.95,
             ymin = -Inf, ymax = Inf,
             fill = NA, color = NA) +
    scale_color_manual(values = group_colors, name = "Gene group",
                       guide = "none") +
    scale_fill_manual(values  = group_colors, name = "Gene group") +
    scale_alpha_identity() +
    scale_x_continuous(
      limits = c(-x_lim, x_lim),
      expand = expansion(mult = c(0.02, 0.12))
    ) +
    # Group facet strip on y
    facet_grid(group ~ ., scales = "free_y", space = "free_y",
               switch = "y") +
    labs(
      title = tp,
      x     = "log₂ Fold Change  (MBP vs EtOH)",
      y     = NULL
    ) +
    theme_endo(base_size = 10) +
    theme(
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text.y.left = element_text(angle = 0, size = 7.5,
                                        face = "bold", color = "grey20",
                                        hjust = 1),
      strip.placement  = "outside",
      axis.text.y      = element_text(size = 9),
      legend.position  = "none",
      panel.spacing    = unit(0.3, "lines")
    )
}

p1_T6  <- make_lollipop_panel("T6")
p1_T24 <- make_lollipop_panel("T24")

# Shared legend from one panel
p1_legend <- ggplot(endo_long %>% filter(Timepoint == "T6"),
                    aes(x = logFC, y = symbol, fill = group)) +
  geom_point(shape = 21, size = 3) +
  scale_fill_manual(values = group_colors, name = "Gene group") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold", size = 9),
    legend.text     = element_text(size = 8.5)
  )

p1_combined <- p1_T6 + p1_T24 +
  plot_layout(ncol = 2) +
  plot_annotation(
    title    = "Endothelial Gold Standard Genes — logFC at T6 and T24",
    subtitle = "MBP vs EtOH  |  * adj.P < 0.10  ** adj.P < 0.01  *** adj.P < 0.001  |  Faded = not significant",
    caption  = "logFC from limma-voom paired model. Genes grouped by endothelial function category.",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13,
                                   margin = margin(b = 3)),
      plot.subtitle = element_text(color = "grey40", size = 9,
                                   margin = margin(b = 6)),
      plot.caption  = element_text(color = "grey55", size = 8, hjust = 0)
    )
  )

ggsave(file.path(FIGURES_DIR,
                 paste0(TODAY, "_endothelial_lollipop.png")),
       p1_combined, width = 14, height = 10, dpi = 300)
cat("  Saved: endothelial_lollipop.png\n")

################################################################################
# FIGURE 2: Heatmap — genes x timepoint, logFC color, significance asterisks
################################################################################

cat("\n=== Figure 2: Heatmap ===\n")

# Build logFC matrix
logfc_mat <- endo_long %>%
  dplyr::select(symbol, Timepoint, logFC) %>%
  pivot_wider(names_from = Timepoint, values_from = logFC) %>%
  tibble::column_to_rownames("symbol") %>%
  as.matrix()

# Build significance matrix for display numbers
sig_mat <- endo_long %>%
  dplyr::select(symbol, Timepoint, sig_label) %>%
  pivot_wider(names_from = Timepoint, values_from = sig_label) %>%
  tibble::column_to_rownames("symbol") %>%
  as.matrix()

# Order rows by group then mean logFC
row_order <- endo_long %>%
  group_by(symbol, group) %>%
  summarise(mean_lfc = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  arrange(group, mean_lfc) %>%
  pull(symbol)

logfc_mat <- logfc_mat[row_order[row_order %in% rownames(logfc_mat)], ,
                       drop = FALSE]
sig_mat   <- sig_mat[rownames(logfc_mat), , drop = FALSE]

# Row annotation: gene group
row_anno <- endo_flat %>%
  filter(symbol %in% rownames(logfc_mat)) %>%
  distinct(symbol, group) %>%
  tibble::column_to_rownames("symbol")
row_anno <- row_anno[rownames(logfc_mat), , drop = FALSE]
colnames(row_anno) <- "Group"

anno_colors <- list(
  Group = group_colors
)

# Symmetric color scale
lfc_max <- max(abs(logfc_mat), na.rm = TRUE)
breaks  <- seq(-lfc_max, lfc_max, length.out = 101)

png(file.path(FIGURES_DIR,
              paste0(TODAY, "_endothelial_heatmap.png")),
    width = 7, height = 10, units = "in", res = 300)

pheatmap(
  logfc_mat,
  color             = colorRampPalette(
    rev(brewer.pal(11, "RdBu")))(100),
  breaks            = breaks,
  cluster_rows      = FALSE,
  cluster_cols      = FALSE,
  annotation_row    = row_anno,
  annotation_colors = anno_colors,
  display_numbers   = sig_mat,
  number_color      = "grey15",
  fontsize_number   = 11,
  fontsize_row      = 10,
  fontsize_col      = 12,
  fontsize          = 10,
  border_color      = "white",
  angle_col         = 0,
  gaps_row          = cumsum(table(row_anno$Group)[names(endo_genes)]),
  main              = "Endothelial Gold Standard Genes — log₂ FC (MBP vs EtOH)"
)

grid.text(
  "* adj.P < 0.10   ** adj.P < 0.01   *** adj.P < 0.001",
  x = 0.02, y = 0.01, just = c("left", "bottom"),
  gp = gpar(fontsize = 8, col = "grey50")
)

dev.off()
cat("  Saved: endothelial_heatmap.png\n")

################################################################################
# FIGURE 3: Dot plot — genes x timepoint
# Dot size = -log10(adj.P.Val), color = logFC, shape = significance
################################################################################

cat("\n=== Figure 3: Dot plot ===\n")

endo_dot <- endo_long %>%
  mutate(
    neg_log10_p = -log10(adj.P.Val + 1e-10),
    symbol      = factor(symbol, levels = rev(gene_order))
  )

# logFC color scale: symmetric around 0
lfc_lim <- max(abs(endo_dot$logFC), na.rm = TRUE)

p3 <- ggplot(endo_dot,
             aes(x = Timepoint, y = symbol)) +
  # Background tile for non-sig genes (subtle)
  geom_tile(
    data   = endo_dot %>% filter(!sig),
    fill   = "grey97", color = "grey88", linewidth = 0.3,
    width  = 0.95, height = 0.95
  ) +
  # Dot: size = significance, color = logFC direction/magnitude
  geom_point(
    aes(size  = neg_log10_p,
        fill  = logFC,
        shape = sig),
    color = "grey20", stroke = 0.3
  ) +
  # Significance label inside dot
  geom_text(
    data   = endo_dot %>% filter(sig),
    aes(label = sig_label),
    size   = 2.8, color = "white", fontface = "bold"
  ) +
  scale_fill_gradient2(
    low      = "#2166AC",
    mid      = "white",
    high     = "#B2182B",
    midpoint = 0,
    limits   = c(-lfc_lim, lfc_lim),
    name     = "log₂ FC",
    guide    = guide_colorbar(barwidth = 0.7, barheight = 6,
                               title.hjust = 0)
  ) +
  scale_size_continuous(
    name   = "-log₁₀(adj.P)",
    range  = c(1.5, 8),
    breaks = c(1, 2, 3, 4),
    labels = c("0.1", "0.01", "0.001", "0.0001")
  ) +
  scale_shape_manual(
    values = c("FALSE" = 21, "TRUE" = 21),
    guide  = "none"
  ) +
  # Group facet strips
  facet_grid(group ~ ., scales = "free_y", space = "free_y",
             switch = "y") +
  labs(
    title    = "Endothelial Gold Standard Genes — MBP vs EtOH",
    subtitle = "Dot size = significance  |  Dot color = log₂ FC direction  |  Asterisks = FDR threshold",
    caption  = "* adj.P < 0.10   ** adj.P < 0.01   *** adj.P < 0.001\nGrey tiles = not significant (adj.P ≥ 0.10)",
    x = NULL,
    y = NULL
  ) +
  theme_endo(base_size = 11) +
  theme(
    strip.background  = element_rect(fill = "grey95", color = "grey70"),
    strip.text.y.left = element_text(angle = 0, size = 8, face = "bold",
                                      color = "grey20", hjust = 1),
    strip.placement   = "outside",
    axis.text.x       = element_text(size = 11, face = "bold"),
    axis.text.y       = element_text(size = 9.5),
    axis.line         = element_blank(),
    axis.ticks        = element_blank(),
    panel.border      = element_rect(color = "grey80", fill = NA,
                                     linewidth = 0.4),
    panel.spacing     = unit(0.3, "lines"),
    legend.position   = "right",
    legend.box        = "vertical",
    legend.spacing.y  = unit(0.4, "cm")
  )

ggsave(file.path(FIGURES_DIR,
                 paste0(TODAY, "_endothelial_dotplot.png")),
       p3, width = 7, height = 11, dpi = 300)
cat("  Saved: endothelial_dotplot.png\n")

################################################################################
# SUMMARY
################################################################################

cat("\n=== Significant endothelial DEGs ===\n")
endo_long %>%
  filter(sig) %>%
  dplyr::select(symbol, group, Timepoint, logFC, adj.P.Val) %>%
  arrange(group, symbol, Timepoint) %>%
  print(n = 50)

cat("\nOutput directory:", FIGURES_DIR, "\n")
cat("\n=== COMPLETE ===\n")