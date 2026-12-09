#!/usr/bin/env Rscript
################################################################################
# DEG_quadrant_GO.R
# Splits DEGs into 4 logFC quadrants (T6 vs T24) and runs GO BP ORA per quadrant
# Two membership definitions:
#   - Union: DEG in either T6 OR T24 (adj.P.Val < 0.10)
#   - Intersection: DEG in both T6 AND T24 (adj.P.Val < 0.10)
# logFC for both timepoints taken from full results files (not just sig rows)
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(annotables)
  library(patchwork)
})

################################################################################
# CONFIG
################################################################################

BASE_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
DEG_DIR     <- file.path(BASE_DIR, "DEG")
OUT_DIR     <- file.path(DEG_DIR, "GO_enrichment", "quadrant")
FIGURES_DIR <- OUT_DIR
dir.create(OUT_DIR,     showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

FDR    <- 0.10
TOP_N  <- 5
TODAY  <- format(Sys.time(), "%m%d%Y")

cat("\n=== DEG Quadrant GO ORA ===\n")

################################################################################
# ANNOTATIONS
################################################################################

anno <- grch38 %>%
  dplyr::select(ensgene, entrez, symbol) %>%
  distinct() %>%
  filter(!is.na(entrez))

################################################################################
# LOAD FULL RESULTS FILES (all tested genes, both timepoints)
################################################################################

cat("\n--- Loading full DEG results ---\n")

load_full <- function(file, timepoint) {
  df <- fread(file, data.table = FALSE)
  # First column is gene ID (no header name in example)
  colnames(df)[1] <- "Gene"
  df %>%
    mutate(
      Gene      = sub("\\..*", "", Gene),   # strip version suffix
      Timepoint = timepoint
    ) %>%
    filter(!is.na(adj.P.Val))
}

res_T6  <- load_full(file.path(DEG_DIR, "04202026_MBP_T6.txt"),  "T6")
res_T24 <- load_full(file.path(DEG_DIR, "04202026_MBP_T24.txt"), "T24")

cat("T6 genes tested: ",  nrow(res_T6),  "\n")
cat("T24 genes tested:", nrow(res_T24), "\n")

# Background = genes tested in both timepoints
background_genes <- intersect(res_T6$Gene, res_T24$Gene)
cat("Background (tested in both):", length(background_genes), "\n")

# Annotate background with entrez
background_entrez <- anno %>%
  filter(ensgene %in% background_genes) %>%
  pull(entrez) %>%
  as.character() %>%
  unique()
cat("Background with entrez IDs:", length(background_entrez), "\n")

################################################################################
# BUILD WIDE TABLE: one row per gene, logFC and sig status at both timepoints
################################################################################

cat("\n--- Building wide logFC table ---\n")

wide <- res_T6 %>%
  dplyr::select(Gene, logFC_T6 = logFC, adjP_T6 = adj.P.Val) %>%
  inner_join(
    res_T24 %>% dplyr::select(Gene, logFC_T24 = logFC, adjP_T24 = adj.P.Val),
    by = "Gene"
  ) %>%
  mutate(
    sig_T6  = adjP_T6  < FDR,
    sig_T24 = adjP_T24 < FDR,
    sig_union        = sig_T6 | sig_T24,
    sig_intersection = sig_T6 & sig_T24
  )

cat("Genes in wide table:", nrow(wide), "\n")
cat("DEGs — Union (either):        ", sum(wide$sig_union),        "\n")
cat("DEGs — Intersection (both):   ", sum(wide$sig_intersection), "\n")

################################################################################
# QUADRANT ASSIGNMENT
# Q1: logFC_T6 > 0 & logFC_T24 > 0  — Persistently Up
# Q2: logFC_T6 > 0 & logFC_T24 < 0  — Early Up / Late Down
# Q3: logFC_T6 < 0 & logFC_T24 < 0  — Persistently Down
# Q4: logFC_T6 < 0 & logFC_T24 > 0  — Early Down / Late Up
################################################################################

wide <- wide %>%
  mutate(
    quadrant = case_when(
      logFC_T6 >= 0 & logFC_T24 >= 0 ~ "Q1: Persistently Up",
      logFC_T6 >= 0 & logFC_T24 <  0 ~ "Q2: Early Up / Late Down",
      logFC_T6 <  0 & logFC_T24 <  0 ~ "Q3: Persistently Down",
      logFC_T6 <  0 & logFC_T24 >= 0 ~ "Q4: Early Down / Late Up"
    )
  )

quadrant_levels <- c(
  "Q1: Persistently Up",
  "Q2: Early Up / Late Down",
  "Q3: Persistently Down",
  "Q4: Early Down / Late Up"
)

# Quadrant colors for plot titles/labels
quadrant_colors <- c(
  "Q1: Persistently Up"      = "#B2182B",
  "Q2: Early Up / Late Down" = "#E6AB02",
  "Q3: Persistently Down"    = "#2166AC",
  "Q4: Early Down / Late Up" = "#4DAC26"
)

# Print quadrant counts per membership definition
for (def in c("union", "intersection")) {
  sig_col <- paste0("sig_", def)
  cat("\n--- Quadrant counts (", def, ") ---\n", sep = "")
  wide %>%
    filter(.data[[sig_col]]) %>%
    count(quadrant) %>%
    print()
}

################################################################################
# SAVE QUADRANT ASSIGNMENTS
################################################################################

fwrite(wide, file.path(OUT_DIR, paste0(TODAY, "_DEG_quadrant_assignments.txt")),
       sep = "\t", quote = FALSE)
cat("\nSaved: DEG_quadrant_assignments.txt\n")

################################################################################
# ENRICHMENT HELPERS
################################################################################

run_go <- function(genes_ensg, bg_entrez, label) {
  # Convert ensembl to entrez
  gene_entrez <- anno %>%
    filter(ensgene %in% genes_ensg) %>%
    pull(entrez) %>%
    as.character() %>%
    unique()

  cat(sprintf("  %s: %d genes -> %d with entrez IDs\n",
              label, length(genes_ensg), length(gene_entrez)))

  if (length(gene_entrez) < 5) {
    cat("  Too few genes — skipping\n")
    return(NULL)
  }

  res <- enrichGO(
    gene        = gene_entrez,
    OrgDb       = org.Hs.eg.db,
    ont         = "BP",
    universe    = bg_entrez,
    readable    = TRUE,
    pAdjustMethod = "BH"
  )

  if (is.null(res) || nrow(res@result) == 0) {
    cat("  No enrichment results\n")
    return(NULL)
  }

  res <- clusterProfiler::simplify(res, cutoff = 0.6, by = "p.adjust")

  result <- as_tibble(res@result) %>%
    filter(qvalue < FDR) %>%
    mutate(
      GeneRatio  = as.numeric(sub("/.*", "", GeneRatio)) /
                   as.numeric(sub(".*/", "", GeneRatio)),
      BgRatio    = as.numeric(sub("/.*", "", BgRatio)) /
                   as.numeric(sub(".*/", "", BgRatio)),
      FoldEnrich = GeneRatio / BgRatio
    )

  cat(sprintf("  Significant GO BP terms: %d\n", nrow(result)))
  result
}

################################################################################
# DOT PLOT HELPER
################################################################################

dot_plot_quadrant <- function(go_list, membership_label) {
  # go_list: named list of GO result data frames, names = quadrant labels
  # Combine all quadrants
  combined <- bind_rows(
    lapply(names(go_list), function(q) {
      df <- go_list[[q]]
      if (is.null(df) || nrow(df) == 0) return(NULL)
      mutate(df, Quadrant = q)
    })
  )

  if (is.null(combined) || nrow(combined) == 0) {
    cat("  No significant terms to plot\n")
    return(NULL)
  }

  combined <- combined %>%
    mutate(
      Quadrant    = factor(Quadrant, levels = quadrant_levels),
      neg_log10_q = -log10(qvalue + 1e-10)
    )

  # Build one panel per quadrant
  plots <- lapply(quadrant_levels, function(q) {
    sub_df <- combined %>%
      filter(Quadrant == q) %>%
      slice_min(order_by = p.adjust, n = TOP_N) %>%
      mutate(Description = str_wrap(Description, width = 40),
             Description = fct_reorder(Description, FoldEnrich))

    if (nrow(sub_df) == 0) {
      # Empty placeholder
      return(
        ggplot() +
          annotate("text", x = 0.5, y = 0.5,
                   label = paste0(q, "\n(no significant terms)"),
                   size = 4, color = "grey50", hjust = 0.5) +
          theme_void() +
          labs(title = q) +
          theme(plot.title = element_text(
            face = "bold", size = 11,
            color = quadrant_colors[q],
            margin = margin(b = 4)))
      )
    }

    ggplot(sub_df, aes(x = FoldEnrich, y = Description,
                       size = Count, color = neg_log10_q)) +
      geom_point() +
      scale_color_gradient(
        low  = "#FEE8C8",
        high = quadrant_colors[q],
        name = expression(-log[10](q))
      ) +
      scale_size_continuous(name = "Gene count", range = c(2, 7)) +
      labs(
        title = q,
        x     = "Fold enrichment",
        y     = NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        plot.title         = element_text(face = "bold", size = 11,
                                          color = quadrant_colors[q],
                                          margin = margin(b = 4)),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.border       = element_rect(color = "grey30"),
        axis.text          = element_text(color = "black", size = 15),
        axis.title.x       = element_text(color = "black", size = 15),
        axis.ticks         = element_line(color = "grey50"),
        legend.text        = element_text(color = "black", size = 10),
        legend.title       = element_text(color = "black", size = 10),
        legend.key.size    = unit(0.4, "cm")
      )
  })

  # Assemble 2x2
  wrap_plots(plots, nrow = 2, ncol = 2) +
    plot_annotation(
      title    = paste0("GO BP Enrichment by logFC Quadrant — MBP vs EtOH\n",
                        "DEG membership: ", membership_label),
      subtitle = paste0("Top ", TOP_N, " terms per quadrant | FDR < ",
                        FDR * 100, "% | Dot size = gene count | ",
                        "Color = -log₁₀(q-value)"),
      caption  = "Background = all genes tested at both timepoints. GO BP terms simplified (cutoff = 0.6).",
      theme    = theme(
        plot.title    = element_text(face = "bold", size = 13,
                                     margin = margin(b = 3)),
        plot.subtitle = element_text(color = "grey40", size = 10,
                                     margin = margin(b = 6)),
        plot.caption  = element_text(color = "grey55", size = 8, hjust = 0)
      )
    )
}

################################################################################
# RUN ENRICHMENT — BOTH MEMBERSHIP DEFINITIONS
################################################################################

for (def in c("union", "intersection")) {
  sig_col <- paste0("sig_", def)
  membership_label <- ifelse(def == "union",
                             "Union (DEG in either T6 or T24)",
                             "Intersection (DEG in both T6 and T24)")

  cat("\n=== Running GO ORA —", membership_label, "===\n")

  go_results <- list()

  for (q in quadrant_levels) {
    cat("\n--", q, "--\n")
    genes_q <- wide %>%
      filter(.data[[sig_col]], quadrant == q) %>%
      pull(Gene)

    go_results[[q]] <- run_go(genes_q, background_entrez, q)

    # Save results table
    if (!is.null(go_results[[q]]) && nrow(go_results[[q]]) > 0) {
      out_file <- file.path(OUT_DIR,
                            paste0(TODAY, "_MBP_", def, "_",
                                   gsub("[^A-Za-z0-9]", "_", q),
                                   "_GO_BP.txt"))
      fwrite(go_results[[q]], out_file, sep = "\t", quote = FALSE)
      cat("  Saved:", basename(out_file), "\n")
    }
  }

  # Plot
  p <- dot_plot_quadrant(go_results, membership_label)

  if (!is.null(p)) {
    plot_file <- file.path(FIGURES_DIR,
                           paste0(TODAY, "_MBP_", def,
                                  "_quadrant_GO_BP_dotplot.png"))
    ggsave(plot_file, p, width = 18, height = 14, dpi = 300)
    cat("\nSaved plot:", basename(plot_file), "\n")
  }
}

################################################################################
# SUMMARY
################################################################################

cat("\n=== SUMMARY ===\n")
cat("Output tables:", OUT_DIR, "\n")
cat("Output plots: ", FIGURES_DIR, "\n")

cat("\nQuadrant gene counts:\n")
wide %>%
  summarise(
    across(c(sig_union, sig_intersection), sum),
    .by = quadrant
  ) %>%
  arrange(quadrant) %>%
  print()

cat("\n=== COMPLETE ===\n")


#!/usr/bin/env Rscript
################################################################################
# DEG_logFC_scatter.R
# Scatter plot of DEG logFC at T6 vs T24
# Background: all tested genes (grey)
# Overlay: union DEGs colored by quadrant, intersection DEGs shown as triangles
# Correlation: overall (union DEGs) + per quadrant, annotated cleanly
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

################################################################################
# CONFIG
################################################################################

BASE_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
DEG_DIR     <- file.path(BASE_DIR, "DEG")
FIGURES_DIR <- file.path(DEG_DIR, "figures", "quadrant")
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

FDR   <- 0.10
TODAY <- format(Sys.time(), "%m%d%Y")

quadrant_levels <- c(
  "Q1: Persistently Up",
  "Q2: Early Up / Late Down",
  "Q3: Persistently Down",
  "Q4: Early Down / Late Up"
)

quadrant_colors <- c(
  "Q1: Persistently Up"      = "#B2182B",
  "Q2: Early Up / Late Down" = "#E6AB02",
  "Q3: Persistently Down"    = "#2166AC",
  "Q4: Early Down / Late Up" = "#4DAC26"
)

quadrant_short <- c(
  "Q1: Persistently Up"      = "Q1",
  "Q2: Early Up / Late Down" = "Q2",
  "Q3: Persistently Down"    = "Q3",
  "Q4: Early Down / Late Up" = "Q4"
)

################################################################################
# LOAD DATA
################################################################################

cat("\n=== Loading DEG results ===\n")

load_full <- function(file, timepoint) {
  df <- fread(file, data.table = FALSE)
  colnames(df)[1] <- "Gene"
  df %>%
    mutate(Gene = sub("\\..*", "", Gene),
           Timepoint = timepoint) %>%
    filter(!is.na(adj.P.Val))
}

res_T6  <- load_full(file.path(DEG_DIR, "04202026_MBP_T6.txt"),  "T6")
res_T24 <- load_full(file.path(DEG_DIR, "04202026_MBP_T24.txt"), "T24")

# Wide table: one row per gene, both timepoints
wide <- res_T6 %>%
  dplyr::select(Gene, logFC_T6 = logFC, adjP_T6 = adj.P.Val) %>%
  inner_join(
    res_T24 %>% dplyr::select(Gene, logFC_T24 = logFC, adjP_T24 = adj.P.Val),
    by = "Gene"
  ) %>%
  mutate(
    sig_T6           = adjP_T6  < FDR,
    sig_T24          = adjP_T24 < FDR,
    sig_union        = sig_T6 | sig_T24,
    sig_intersection = sig_T6 & sig_T24,
    quadrant = case_when(
      logFC_T6 >= 0 & logFC_T24 >= 0 ~ "Q1: Persistently Up",
      logFC_T6 >= 0 & logFC_T24 <  0 ~ "Q2: Early Up / Late Down",
      logFC_T6 <  0 & logFC_T24 <  0 ~ "Q3: Persistently Down",
      logFC_T6 <  0 & logFC_T24 >= 0 ~ "Q4: Early Down / Late Up"
    ),
    quadrant = factor(quadrant, levels = quadrant_levels)
  )

cat("Total genes:", nrow(wide), "\n")
cat("Union DEGs: ", sum(wide$sig_union), "\n")
cat("Intersection DEGs:", sum(wide$sig_intersection), "\n")

################################################################################
# CORRELATION HELPER
################################################################################

cor_label <- function(df, x_col = "logFC_T6", y_col = "logFC_T24") {
  ct <- cor.test(df[[x_col]], df[[y_col]], method = "pearson")
  r  <- round(ct$estimate, 3)
  p  <- ct$p.value
  p_fmt <- ifelse(p < 0.001, "p < 0.001",
                  paste0("p = ", signif(p, 2)))
  list(r = r, p = p, label = paste0("r = ", r, "\n", p_fmt))
}

# Overall correlation on union DEGs
union_degs <- wide %>% filter(sig_union)
overall_cor <- cor_label(union_degs)
cat("\nOverall correlation (union DEGs):",
    overall_cor$label, "\n")

# Per-quadrant correlations
quad_cors <- union_degs %>%
  group_by(quadrant) %>%
  summarise(
    n      = n(),
    r      = cor(logFC_T6, logFC_T24, method = "pearson"),
    p      = tryCatch(
      cor.test(logFC_T6, logFC_T24)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_fmt    = case_when(
      is.na(p)   ~ "",
      p < 0.001  ~ "p < 0.001",
      TRUE       ~ paste0("p = ", signif(p, 2))
    ),
    cor_label = paste0("r = ", round(r, 3), "\n", p_fmt,
                       "\nn = ", format(n, big.mark = ",")),
    # Position label in corner of each quadrant
    x_pos = ifelse(grepl("Up", quadrant) & !grepl("Late Down", quadrant),
                   0.05, -0.05),
    hjust = ifelse(x_pos > 0, 0, 1),
    y_pos = ifelse(grepl("Up$", quadrant) | grepl("Late Up", quadrant),
                   0.95, 0.05),
    vjust = ifelse(y_pos > 0.5, 1, 0)
  )

################################################################################
# AXIS LIMITS — symmetric, exclude extreme outliers
################################################################################

lim_x <- quantile(abs(wide$logFC_T6),  0.995, na.rm = TRUE)
lim_y <- quantile(abs(wide$logFC_T24), 0.995, na.rm = TRUE)
lim   <- max(lim_x, lim_y) * 1.05

# Overall correlation annotation position
cor_x <- lim * 0.97
cor_y <- lim * 0.97

################################################################################
# LAYER DATA
################################################################################

background_dat    <- wide %>% filter(!sig_union)
union_only_dat    <- wide %>% filter(sig_union & !sig_intersection)
intersection_dat  <- wide %>% filter(sig_intersection)

################################################################################
# MAIN SCATTER PLOT
################################################################################

cat("\n=== Building scatter plot ===\n")

# Quadrant count labels for legend
quad_n <- wide %>%
  filter(sig_union) %>%
  count(quadrant) %>%
  mutate(
    label = paste0(quadrant_short[as.character(quadrant)],
                   " (n=", format(n, big.mark = ","), ")")
  )
quad_legend <- setNames(quad_n$label, as.character(quad_n$quadrant))

p_main <- ggplot() +

  # Reference lines
  geom_hline(yintercept = 0, color = "grey30", linewidth = 0.45) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = 0.45) +

  # Background: all non-DEG genes
  geom_point(
    data    = background_dat,
    mapping = aes(x = logFC_T6, y = logFC_T24),
    color   = "grey82", size = 1, alpha = 0.5, shape = 16
  ) +

  # Union-only DEGs (circles), colored by quadrant
  geom_point(
    data    = union_only_dat,
    mapping = aes(x = logFC_T6, y = logFC_T24,
                  fill = quadrant),
    shape = 21, size = 2, alpha = 0.8,
    color = "white", stroke = 0.2
  ) +

  # Intersection DEGs (triangles), colored by quadrant
  geom_point(
    data    = intersection_dat,
    mapping = aes(x = logFC_T6, y = logFC_T24,
                  fill = quadrant),
    shape = 21, size = 2, alpha = 0.8,
    color = "white", stroke = 0.2
  ) +

  scale_fill_manual(
    values = quadrant_colors,
    labels = quad_legend,
    name   = "Quadrant  (union DEGs)",
    guide  = guide_legend(
      override.aes = list(shape = 21, size = 3.5, stroke = 0.4),
      title.hjust  = 0
    )
  ) +

  # Overall correlation annotation (top-left)
  annotate(
    "label",
    x          = -0.5 * 0.97,
    y          = 0.5  * 0.97,
    label      = paste0("", overall_cor$label),
    hjust      = 0, vjust = 1,
    size       = 3.2,
    fill       = "white",
    color      = "grey20",
    label.size = 0.3,
    fontface   = "plain",
    lineheight = 1.1
  ) +

  # Shape legend annotation (manual, bottom-right)
  #annotate("point", x = lim * 0.72, y = -lim * 0.88,
  #         shape = 21, size = 3, fill = "grey50",
  #         color = "white", stroke = 0.4) +
  #annotate("text",  x = lim * 0.76, y = -lim * 0.88,
  #         label = "Union only", hjust = 0, size = 3, color = "grey20") +
  #annotate("point", x = lim * 0.72, y = -lim * 0.95,
  #         shape = 24, size = 3, fill = "grey50",
  #         color = "white", stroke = 0.4) +
  #annotate("text",  x = lim * 0.76, y = -lim * 0.95,
  #         label = "Intersection", hjust = 0, size = 3, color = "grey20") +

  coord_cartesian(xlim = c(-0.5, 0.5), ylim = c(-0.5, 0.5)) +
  labs(
    title    = "DEG logFC: T6 vs T24  (MBP vs EtOH)",
    subtitle = paste0(
      "Background: ", format(nrow(background_dat), big.mark = ","),
      " non-DEG genes (grey)  |  Union DEGs: ",
      format(sum(wide$sig_union), big.mark = ","),
      "  |  Intersection DEGs: ",
      format(sum(wide$sig_intersection), big.mark = ",")
    ),
    caption  = paste0(
      "DEG = adj.P.Val < ", FDR, " in either (union) or both (intersection) timepoints.\n",
      "Circles = union-only DEGs; triangles = intersection DEGs.\n",
      "Overall correlation computed on all union DEGs."
    ),
    x = "log₂ Fold Change at T6  (MBP vs EtOH)",
    y = "log₂ Fold Change at T24  (MBP vs EtOH)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 13,
                                    margin = margin(b = 3)),
    plot.subtitle    = element_text(color = "grey40", size = 9,
                                    margin = margin(b = 8)),
    plot.caption     = element_text(color = "grey55", size = 8,
                                    hjust = 0, margin = margin(t = 6)),
    axis.line        = element_line(color = "grey30", linewidth = 0.5),
    axis.ticks       = element_line(color = "grey50"),
    axis.title       = element_text(size = 11),
    axis.text        = element_text(size = 10, color = "grey20"),
    panel.grid.major = element_line(color = "grey93", linetype = "dashed",
                                    linewidth = 0.4),
    panel.grid.minor = element_blank(),
    legend.position  = "right",
    legend.title     = element_text(size = 9,  face = "bold"),
    legend.text      = element_text(size = 8.5),
    legend.key.size  = unit(0.5, "cm"),
    aspect.ratio     = 1,
    plot.margin      = margin(12, 14, 10, 12)
  )

################################################################################
# PER-QUADRANT CORRELATION INSET PANELS
################################################################################

cat("Building per-quadrant correlation panels...\n")

make_quad_panel <- function(q) {
  q_dat  <- union_degs %>% filter(quadrant == q)
  q_int  <- intersection_dat %>% filter(quadrant == q)
  q_cor  <- quad_cors %>% filter(quadrant == q)
  q_col  <- quadrant_colors[q]

  lim_q  <- max(abs(c(q_dat$logFC_T6, q_dat$logFC_T24)),
                na.rm = TRUE) * 1.1

  ggplot() +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "grey30", linewidth = 0.4) +
    # Smooth fit line
    geom_smooth(
      data    = q_dat,
      mapping = aes(x = logFC_T6, y = logFC_T24),
      method  = "lm", formula = y ~ x, se = TRUE,
      color   = q_col, fill = q_col, alpha = 0.12,
      linewidth = 0.8
    ) +
    # Union-only points
    geom_point(
      data    = q_dat %>% filter(!sig_intersection),
      mapping = aes(x = logFC_T6, y = logFC_T24),
      fill    = q_col, color = "white",
      shape = 21, size = 1.8, alpha = 0.75, stroke = 0.2
    ) +
    # Intersection points
    geom_point(
      data    = q_int,
      mapping = aes(x = logFC_T6, y = logFC_T24),
      fill    = q_col, color = "white",
      shape = 24, size = 2.1, alpha = 0.9, stroke = 0.3
    ) +
    # Correlation annotation
    annotate(
      "label",
      x = Inf, y = Inf,
      label      = q_cor$cor_label,
      hjust      = 1.05, vjust = 1.05,
      size       = 2.8,
      fill       = "white",
      color      = "grey20",
      label.size = 0.25,
      lineheight = 1.05
    ) +
    coord_cartesian(xlim = c(-lim_q, lim_q), ylim = c(-lim_q, lim_q)) +
    labs(
      title = q,
      x     = "logFC T6",
      y     = "logFC T24"
    ) +
    theme_classic(base_size = 9) +
    theme(
      plot.title       = element_text(face = "bold", size = 9.5,
                                      color = q_col,
                                      margin = margin(b = 2)),
      axis.line        = element_line(color = "grey30", linewidth = 0.4),
      axis.ticks       = element_line(color = "grey50"),
      axis.title       = element_text(size = 8),
      axis.text        = element_text(size = 7.5, color = "grey20"),
      panel.grid.major = element_line(color = "grey93", linetype = "dashed",
                                      linewidth = 0.3),
      panel.grid.minor = element_blank(),
      aspect.ratio     = 1,
      plot.margin      = margin(6, 6, 6, 6)
    )
}

quad_panels <- lapply(quadrant_levels, make_quad_panel)
names(quad_panels) <- quadrant_levels

p_quads <- wrap_plots(quad_panels, nrow = 2, ncol = 2) +
  plot_annotation(
    title    = "Per-Quadrant logFC Correlation  (MBP vs EtOH)",
    subtitle = "Union DEGs only | lm fit with 95% CI | Circles = union-only; Triangles = intersection",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 12,
                                   margin = margin(b = 3)),
      plot.subtitle = element_text(color = "grey40", size = 9,
                                   margin = margin(b = 6))
    )
  )

################################################################################
# COMBINED LAYOUT: main scatter + quad panels side by side
################################################################################

p_combined <- p_main + p_quads +
  plot_layout(widths = c(1.1, 1)) +
  plot_annotation(
    theme = theme(plot.margin = margin(8, 8, 8, 8))
  )

################################################################################
# SAVE
################################################################################

# Main scatter only
ggsave(
  file.path(FIGURES_DIR, paste0(TODAY, "_MBP_DEG_logFC_scatter.png")),
  p_main, width = 9, height = 8, dpi = 300
)
cat("Saved: MBP_DEG_logFC_scatter.png\n")

# Per-quadrant panels only
ggsave(
  file.path(FIGURES_DIR, paste0(TODAY, "_MBP_DEG_logFC_quadrant_panels.png")),
  p_quads, width = 10, height = 9, dpi = 300
)
cat("Saved: MBP_DEG_logFC_quadrant_panels.png\n")

# Combined
ggsave(
  file.path(FIGURES_DIR, paste0(TODAY, "_MBP_DEG_logFC_scatter_combined.png")),
  p_combined, width = 18, height = 8, dpi = 300
)
cat("Saved: MBP_DEG_logFC_scatter_combined.png\n")

cat("\n=== COMPLETE ===\n")