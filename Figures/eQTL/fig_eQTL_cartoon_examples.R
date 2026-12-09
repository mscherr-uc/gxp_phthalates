#!/usr/bin/env Rscript
################################################################################
# fig_eQTL_cartoon_examples.R
# Representative mashr eQTL examples for the four context categories
# (Time, Response, Response & Time, RxT), plotted as PM ± SD across the four
# conditions. Two versions: category hue families and uniform condition colours.
#
# Requires: source("00_config_and_load.R") already run in this session
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(svglite)
})

LFSR_THRESH  <- 0.05
DELTA_THRESH <- 0.3    # |delta PM| for response and time eQTLs
RXT_THRESH   <- 0.5    # |delta_T6 - delta_T24| for RxT eQTLs

CATEGORY_LEVELS <- c("Time", "Response", "Response & Time", "RxT")

# Optional manual overrides: set a variant_gene ID to force a choice
EXAMPLE_OVERRIDE <- c(
  "Time"            = NA_character_,
  "Response"        = NA_character_,
  "Response & Time" = NA_character_,
  "RxT"             = NA_character_
)

# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD MASHR POSTERIORS (4 conditions)
# ══════════════════════════════════════════════════════════════════════════════

cat("Loading mashr posteriors...\n")
lfsr_all <- readRDS(PATHS$mash_lfsr)
pm_all   <- readRDS(PATHS$mash_pm)
sd_all   <- readRDS(PATHS$mash_sd)

stopifnot(identical(rownames(pm_all), rownames(sd_all)),
          identical(rownames(pm_all), rownames(lfsr_all)))

cat("  Dimensions:", nrow(lfsr_all), "x", ncol(lfsr_all), "\n")
cat("  Columns:", paste(colnames(lfsr_all), collapse = ", "), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 2. CLASSIFY eQTLs INTO FOUR CARTOON CATEGORIES
#    Same rules as the eQTL classification block / context bar plot:
#      Response — |MBP − EtOH| ≥ 0.3 at either timepoint (sig in that timepoint)
#      Time     — |T24 − T6| ≥ 0.3 within either treatment (sig in that treatment)
#      RxT      — |Δ6h − Δ24h| > 0.5, not shared at either timepoint
#      Response & Time — Response AND Time, not RxT
#    Mutually exclusive, priority RxT > Response & Time > Response > Time
# ══════════════════════════════════════════════════════════════════════════════

CONDITION_COLS <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")

class_dt <- data.table(variant_gene = rownames(pm_all))
for (cn in CONDITION_COLS) {
  set(class_dt, j = paste0("pm_",   cn), value = unname(pm_all[, cn]))
  set(class_dt, j = paste0("sd_",   cn), value = unname(sd_all[, cn]))
  set(class_dt, j = paste0("lfsr_", cn), value = unname(lfsr_all[, cn]))
}

class_dt[, `:=`(
  delta_T6  = pm_MBP_T6   - pm_EtOH_T6,     # response at 6h
  delta_T24 = pm_MBP_T24  - pm_EtOH_T24,    # response at 24h
  time_MBP  = pm_MBP_T24  - pm_MBP_T6,      # time shift under MBP
  time_EtOH = pm_EtOH_T24 - pm_EtOH_T6      # time shift under control
)]

L <- LFSR_THRESH
class_dt[, `:=`(
  sig_T6        = lfsr_MBP_T6  < L | lfsr_EtOH_T6  < L,
  sig_T24       = lfsr_MBP_T24 < L | lfsr_EtOH_T24 < L,
  sig_MBP_time  = lfsr_MBP_T6  < L | lfsr_MBP_T24  < L,
  sig_EtOH_time = lfsr_EtOH_T6 < L | lfsr_EtOH_T24 < L
)]
class_dt[, sig_any := sig_T6 | sig_T24]

class_dt[, `:=`(
  is_response = (sig_T6  & abs(delta_T6)  >= DELTA_THRESH) |
                (sig_T24 & abs(delta_T24) >= DELTA_THRESH),
  is_time     = (sig_MBP_time  & abs(time_MBP)  >= DELTA_THRESH) |
                (sig_EtOH_time & abs(time_EtOH) >= DELTA_THRESH),
  not_shared  = !(sig_T6  & abs(delta_T6)  < DELTA_THRESH) &
                !(sig_T24 & abs(delta_T24) < DELTA_THRESH)
)]
class_dt[, is_rxt := sig_any & not_shared &
           abs(delta_T6 - delta_T24) > RXT_THRESH]

class_dt[, cartoon_class := fcase(
  is_rxt,                  "RxT",
  is_response & is_time,   "Response & Time",
  is_response,             "Response",
  is_time,                 "Time",
  default = NA_character_
)]
class_dt <- class_dt[!is.na(cartoon_class)]

cat("eQTLs per category (should match the context bar plot):\n")
print(class_dt[, .N, by = cartoon_class][match(CATEGORY_LEVELS, cartoon_class)])

# ── Save all context eQTLs (one mutually exclusive category per variant–gene;
#    shared / non-context variants are already excluded above) ───────────────
stopifnot(!anyDuplicated(class_dt$variant_gene))

ctx_out <- class_dt[, .(
  variant_gene,
  gene_id    = sub("_.*", "", variant_gene),
  gene_name  = ID2NAME[sub("\\..*", "", sub("_.*", "", variant_gene))],
  variant_id = sub("^[^_]+_", "", variant_gene),
  context    = factor(cartoon_class, levels = CATEGORY_LEVELS),
  pm_EtOH_T6, pm_MBP_T6, pm_EtOH_T24, pm_MBP_T24,
  sd_EtOH_T6, sd_MBP_T6, sd_EtOH_T24, sd_MBP_T24,
  lfsr_EtOH_T6, lfsr_MBP_T6, lfsr_EtOH_T24, lfsr_MBP_T24,
  delta_T6, delta_T24,                    # MBP − EtOH at each timepoint
  time_EtOH, time_MBP,                    # T24 − T6 within each treatment
  rxt_diff = delta_T6 - delta_T24         # interaction (RxT threshold on |rxt_diff|)
)]
setorder(ctx_out, context, gene_id, variant_id)

fwrite(ctx_out, file.path(FIG_DIR, "eQTL_context_eQTLs.txt"), sep = "\t")
cat(sprintf("Saved: eQTL_context_eQTLs.txt (%d context eQTLs, %d eGenes)\n",
            nrow(ctx_out), uniqueN(ctx_out$gene_id)))

# ══════════════════════════════════════════════════════════════════════════════
# 3. PICK REPRESENTATIVE EXAMPLES
#    Each category is scored on how cleanly it shows its archetype, in units of
#    posterior SD (so error bars visibly separate):
#      Time            — same-direction time shift in BOTH treatments,
#                        minimal MBP response at either timepoint
#      Response        — same-direction MBP response at BOTH timepoints,
#                        minimal time shift in either treatment
#      Response & Time — consistent response at both timepoints AND a
#                        same-direction time shift in both treatments
#                        (score = the weaker of the two effects)
#      RxT             — response that differs between timepoints
#                        (|Δ6h − Δ24h|), with at least one Δ ≥ threshold
#    Candidates must have a named protein-coding-style gene symbol and be
#    significant (LFSR < 0.05) in ≥ 2 of the 4 conditions. One gene per
#    category; no gene reused across categories.
# ══════════════════════════════════════════════════════════════════════════════

cat("\nSelecting representative examples...\n")

class_dt[, gene_id    := sub("_.*", "", variant_gene)]
class_dt[, gene_clean := sub("\\..*", "", gene_id)]
class_dt[, gene_name  := ID2NAME[gene_clean]]
class_dt[, has_name   := !is.na(gene_name) & gene_name != "" &
           !grepl("^AL[0-9]|^AC[0-9]|^LINC|^LOC|^C[0-9]+orf", gene_name)]

class_dt[, max_abs_pm := pmax(abs(pm_EtOH_T6), abs(pm_MBP_T6),
                              abs(pm_EtOH_T24), abs(pm_MBP_T24))]
class_dt[, mean_sd := (sd_EtOH_T6 + sd_MBP_T6 + sd_EtOH_T24 + sd_MBP_T24) / 4]
class_dt[, n_sig := (lfsr_EtOH_T6 < L) + (lfsr_MBP_T6 < L) +
                    (lfsr_EtOH_T24 < L) + (lfsr_MBP_T24 < L)]

class_dt[, `:=`(
  min_resp = pmin(abs(delta_T6), abs(delta_T24)),
  max_resp = pmax(abs(delta_T6), abs(delta_T24)),
  min_time = pmin(abs(time_MBP), abs(time_EtOH)),
  max_time = pmax(abs(time_MBP), abs(time_EtOH))
)]

class_dt[, `:=`(score = NA_real_, archetype_ok = FALSE)]

class_dt[cartoon_class == "Time", `:=`(
  archetype_ok = sign(time_MBP) == sign(time_EtOH),
  score        = (min_time - max_resp) / mean_sd)]

class_dt[cartoon_class == "Response", `:=`(
  archetype_ok = sign(delta_T6) == sign(delta_T24),
  score        = (min_resp - max_time) / mean_sd)]

class_dt[cartoon_class == "Response & Time", `:=`(
  archetype_ok = sign(delta_T6) == sign(delta_T24) &
                 sign(time_MBP) == sign(time_EtOH),
  score        = pmin(min_resp, min_time) / mean_sd)]

class_dt[cartoon_class == "RxT", `:=`(
  archetype_ok = max_resp >= DELTA_THRESH,
  score        = abs(delta_T6 - delta_T24) / mean_sd)]

pick_example <- function(dt, category, exclude_genes = character(0), n = 10) {
  candidates <- dt[cartoon_class == category & has_name == TRUE &
                   archetype_ok == TRUE & n_sig >= 2 &
                   !(gene_clean %in% exclude_genes)
                  ][order(-score)]
  # Best variant per gene
  candidates <- candidates[, .SD[1], by = gene_clean]

  cat(sprintf("\n  %s — top candidates (%d eligible genes):\n",
              category, nrow(candidates)))
  print(candidates[1:min(n, .N),
                   .(variant_gene, gene_name,
                     delta_T6  = round(delta_T6, 3),
                     delta_T24 = round(delta_T24, 3),
                     time_EtOH = round(time_EtOH, 3),
                     time_MBP  = round(time_MBP, 3),
                     mean_sd   = round(mean_sd, 3),
                     score     = round(score, 2),
                     n_sig)])

  override <- EXAMPLE_OVERRIDE[[category]]
  if (!is.na(override)) {
    hit <- dt[variant_gene == override]
    if (nrow(hit) == 1) {
      cat("    Using override:", override, "\n"); return(hit)
    }
    cat("    Override not found in this category, using top candidate\n")
  }
  if (nrow(candidates) == 0) stop("No eligible candidates for ", category)
  candidates[1]
}

examples <- data.table()
for (cc in CATEGORY_LEVELS) {
  ex <- pick_example(class_dt, cc, exclude_genes = examples$gene_clean)
  examples <- rbind(examples, ex, fill = TRUE)
}

cat("\nSelected examples:\n")
print(examples[, .(cartoon_class, gene_name, variant_gene,
                   delta_T6 = round(delta_T6, 3),
                   delta_T24 = round(delta_T24, 3),
                   time_EtOH = round(time_EtOH, 3),
                   time_MBP = round(time_MBP, 3),
                   score = round(score, 2))])

# ══════════════════════════════════════════════════════════════════════════════
# 4. BUILD PLOT DATA FROM MASHR POSTERIORS
# ══════════════════════════════════════════════════════════════════════════════

cat("\nBuilding plot data from mashr posteriors...\n")

CONDITION_LEVELS <- c("EtOH\n6h", "MBP\n6h", "EtOH\n24h", "MBP\n24h")

plot_data <- rbindlist(lapply(seq_len(nrow(examples)), function(i) {
  vg   <- examples$variant_gene[i]
  cat_class <- examples$cartoon_class[i]
  gname <- examples$gene_name[i]

  rbindlist(lapply(seq_along(CONDITION_COLS), function(j) {
    data.table(
      variant_gene  = vg,
      cartoon_class = cat_class,
      gene_name     = gname,
      condition     = CONDITION_LEVELS[j],
      pm            = pm_all[vg,  CONDITION_COLS[j]],
      sd            = sd_all[vg,  CONDITION_COLS[j]]
    )
  }))
}))

plot_data[, condition := factor(condition, levels = CONDITION_LEVELS)]
plot_data[, cartoon_class := factor(cartoon_class, levels = CATEGORY_LEVELS)]

cat("Plot data:\n")
print(plot_data[, .(cartoon_class, gene_name, condition,
                    pm = round(pm, 3), sd = round(sd, 3))])

# ══════════════════════════════════════════════════════════════════════════════
# 5. COLOR PALETTES
#    Each category has its own hue family matching the schematic.
#    Lighter = Control (EtOH), darker = MBP; shade shifts between timepoints.
# ══════════════════════════════════════════════════════════════════════════════

# Time: purple family (matches placeholder in the context bar plot)
COL_TIME <- c(
  "EtOH\n6h"  = "#D3CCE8",
  "MBP\n6h"   = "#B3A6D9",
  "EtOH\n24h" = "#8E7CC3",
  "MBP\n24h"  = "#6A55A8"
)

COL_RESPONSE <- c(
  "EtOH\n6h"  = "#B3D4F0",
  "MBP\n6h"   = "#7BA7D7",
  "EtOH\n24h" = "#A0C8E8",
  "MBP\n24h"  = "#4A7FB5"
)

COL_RESP_TIME <- c(
  "EtOH\n6h"  = "#C5D9A3",
  "MBP\n6h"   = "#A8C47A",
  "EtOH\n24h" = "#5EA664",
  "MBP\n24h"  = "#C5B43C"
)

COL_RXT <- c(
  "EtOH\n6h"  = "#E8A49A",
  "MBP\n6h"   = "#D4A054",
  "EtOH\n24h" = "#C46B6B",
  "MBP\n24h"  = "#B47432"
)

COL_MAP <- list(
  "Time"            = COL_TIME,
  "Response"        = COL_RESPONSE,
  "Response & Time" = COL_RESP_TIME,
  "RxT"             = COL_RXT
)

TITLE_COL <- c(
  "Time"            = "#8E7CC3",
  "Response"        = "#4A7FB5",
  "Response & Time" = "#5EA664",
  "RxT"             = "#C46B6B"
)

# ══════════════════════════════════════════════════════════════════════════════
# 6. PLOT — POINT + ERROR BAR (PM ± SD)
# ══════════════════════════════════════════════════════════════════════════════

cat("\nGenerating plots...\n")

make_panel <- function(dt, category) {
  gene_label <- dt[, unique(gene_name)]
  var_label  <- sub("^[^_]+_", "", dt[, unique(variant_gene)])
  cols       <- COL_MAP[[category]]

  p <- ggplot(dt, aes(x = condition, y = pm, fill = condition)) +
    # Error bars: PM ± SD
    geom_errorbar(aes(ymin = pm - sd, ymax = pm + sd),
                  width = 0.25, linewidth = 0.4, colour = "grey30") +
    # Point for posterior mean
    geom_point(size = 3.5, shape = 21, colour = "black", stroke = 0.4) +
    # Zero reference line
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey60",
               linetype = "dashed") +
    # Timepoint divider
    geom_vline(xintercept = 2.5, linetype = "dotted",
               linewidth = 0.5, colour = "grey30") +
    # Timepoint labels
    annotate("text", x = 1.5, y = -Inf, label = "6h",
             vjust = -0.5, size = 2.5, family = FONT_FAMILY,
             fontface = "bold") +
    annotate("text", x = 3.5, y = -Inf, label = "24h",
             vjust = -0.5, size = 2.5, family = FONT_FAMILY,
             fontface = "bold") +
    scale_fill_manual(values = cols, guide = "none") +
    labs(title    = paste0(category, " eQTL"),
         subtitle = paste0(gene_label, "  |  ", var_label),
         x = NULL,
         y = "Effect size") +
    scale_x_discrete(labels = rep(c("Control", "MBP"), 2)) +
    NATURE_THEME +
    theme(
      plot.title    = element_text(size = 8, face = "bold",
                                    colour = TITLE_COL[category],
                                    hjust = 0.5, family = FONT_FAMILY),
      plot.subtitle = element_text(size = FONT_SIZE_PT, face = "italic",
                                    hjust = 0.5, family = FONT_FAMILY),
      axis.text.x   = element_text(size = FONT_SIZE_PT),
      plot.margin    = margin(5, 10, 15, 10)
    )

  p
}

panels <- lapply(levels(plot_data$cartoon_class), function(cat_class) {
  make_panel(plot_data[cartoon_class == cat_class], cat_class)
})

p_combined <- wrap_plots(panels, ncol = 1) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PANEL_LABEL, face = "bold",
                                family = FONT_FAMILY))

svglite(file.path(FIG_DIR, "eQTL_cartoon_examples.svg"),
        width = 3.5, height = 12,
        system_fonts = list(sans = "Nimbus Sans"))
print(p_combined)
dev.off()
cat("Saved: eQTL_cartoon_examples.svg\n")

# Also save individual panels
for (i in seq_along(panels)) {
  cat_name <- gsub(" & ", "_", gsub(" ", "_", levels(plot_data$cartoon_class)[i]))
  svglite(file.path(FIG_DIR, paste0("eQTL_cartoon_", cat_name, ".svg")),
          width = 3.5, height = 3,
          system_fonts = list(sans = "Nimbus Sans"))
  print(panels[[i]])
  dev.off()
  cat(sprintf("Saved: eQTL_cartoon_%s.svg\n", cat_name))
}

# ══════════════════════════════════════════════════════════════════════════════
# 7. UNIFORM COLOR VERSION (MASH_COLS — matches other figures)
# ══════════════════════════════════════════════════════════════════════════════

cat("\nGenerating uniform-color versions...\n")

# Map condition labels to MASH_COLS keys
COL_UNIFORM <- c(
  "EtOH\n6h"  = unname(COL_COND["EtOH_T6"]),
  "MBP\n6h"   = unname(COL_COND["MBP_T6"]),
  "EtOH\n24h" = unname(COL_COND["EtOH_T24"]),
  "MBP\n24h"  = unname(COL_COND["MBP_T24"])
)

make_panel_uniform <- function(dt, category) {
  gene_label <- dt[, unique(gene_name)]
  var_label  <- sub("^[^_]+_", "", dt[, unique(variant_gene)])

  p <- ggplot(dt, aes(x = condition, y = pm, fill = condition)) +
    geom_errorbar(aes(ymin = pm - sd, ymax = pm + sd),
                  width = 0.25, linewidth = 0.4, colour = "grey30") +
    geom_point(size = 3.5, shape = 21, colour = "black", stroke = 0.4) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey60",
               linetype = "dashed") +
    geom_vline(xintercept = 2.5, linetype = "dotted",
               linewidth = 0.5, colour = "grey30") +
    annotate("text", x = 1.5, y = -Inf, label = "6h",
             vjust = -0.5, size = 2.5, family = FONT_FAMILY,
             fontface = "bold") +
    annotate("text", x = 3.5, y = -Inf, label = "24h",
             vjust = -0.5, size = 2.5, family = FONT_FAMILY,
             fontface = "bold") +
    scale_fill_manual(values = COL_UNIFORM, guide = "none") +
    labs(title    = paste0(category, " eQTL"),
         subtitle = paste0(gene_label, "  |  ", var_label),
         x = NULL,
         y = "Effect size") +
    scale_x_discrete(labels = rep(c("Control", "MBP"), 2)) +
    NATURE_THEME +
    theme(
      plot.title    = element_text(size = 8, face = "bold",
                                    hjust = 0.5, family = FONT_FAMILY),
      plot.subtitle = element_text(size = FONT_SIZE_PT, face = "italic",
                                    hjust = 0.5, family = FONT_FAMILY),
      axis.text.x   = element_text(size = FONT_SIZE_PT),
      plot.margin    = margin(5, 10, 15, 10)
    )

  p
}

panels_uniform <- lapply(levels(plot_data$cartoon_class), function(cat_class) {
  make_panel_uniform(plot_data[cartoon_class == cat_class], cat_class)
})

p_combined_uniform <- wrap_plots(panels_uniform, ncol = 1) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PANEL_LABEL, face = "bold",
                                family = FONT_FAMILY))

svglite(file.path(FIG_DIR, "eQTL_cartoon_examples_uniform.svg"),
        width = 3.5, height = 12,
        system_fonts = list(sans = "Nimbus Sans"))
print(p_combined_uniform)
dev.off()
cat("Saved: eQTL_cartoon_examples_uniform.svg\n")

for (i in seq_along(panels_uniform)) {
  cat_name <- gsub(" & ", "_", gsub(" ", "_", levels(plot_data$cartoon_class)[i]))
  svglite(file.path(FIG_DIR, paste0("eQTL_cartoon_", cat_name, "_uniform.svg")),
          width = 3.5, height = 3,
          system_fonts = list(sans = "Nimbus Sans"))
  print(panels_uniform[[i]])
  dev.off()
  cat(sprintf("Saved: eQTL_cartoon_%s_uniform.svg\n", cat_name))
}

# ══════════════════════════════════════════════════════════════════════════════
# 8. SAVE EXAMPLE INFO
# ══════════════════════════════════════════════════════════════════════════════

write.table(
  examples[, .(cartoon_class, gene_name, variant_gene,
               pm_EtOH_T6  = round(pm_EtOH_T6,  3),
               pm_MBP_T6   = round(pm_MBP_T6,    3),
               pm_EtOH_T24 = round(pm_EtOH_T24,  3),
               pm_MBP_T24  = round(pm_MBP_T24,   3),
               delta_T6    = round(delta_T6,      3),
               delta_T24   = round(delta_T24,     3),
               time_EtOH   = round(time_EtOH,     3),
               time_MBP    = round(time_MBP,      3),
               mean_sd     = round(mean_sd,       3),
               score       = round(score,         2),
               n_sig)],
  file.path(FIG_DIR, "eQTL_cartoon_examples.txt"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
cat("Saved: eQTL_cartoon_examples.txt\n")

cat("\nDone: eQTL cartoon figures saved to", FIG_DIR, "\n")
