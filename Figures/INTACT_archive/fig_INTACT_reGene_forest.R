#!/usr/bin/env Rscript
################################################################################
# fig_INTACT_reGene_forest.R
# Response / RxT eGenes that are INTACT-prioritized (SBP, DBP, PP).
#
#   1. Full eGene context per gene (mutually exclusive, as in the context bar
#      plot) is kept for reference in `egene_context_full`.
#   2. INTACT overlap is TIMEPOINT-MATCHED (same rule as the poster summary):
#        RxT eGene      — any RxT eQTL; counts at either INTACT timepoint
#        Response eGene — not RxT, with a response eQTL AT THE INTACT
#                         timepoint (6h INTACT needs a 6h response, etc.)
#      INTACT FDR < 0.05 in MBP_T6 / MBP_T24 for any BP trait. "INTACT time"
#      lists only the matched timepoints.
#   3. Table: every context eQTL of the overlapping genes (same columns as
#      eQTL_context_eQTLs.txt) + gene context, INTACT timing/traits, DEG
#      status, lead flag.
#   4. Lead eQTL per gene, context-matched:
#        RxT gene:      RxT eQTLs, ranked by |Δ6h − Δ24h| / SD
#        Response gene: eQTLs that are response eQTLs at a matched timepoint
#                       (Response context preferred over Response & Time),
#                       ranked by the largest matched-timepoint |Δ| / SD(Δ)
#      ties broken by smallest LFSR across conditions.
#   5. One forest plot per gene (mashr PM ± CrI in the 4 conditions), titled
#      with gene + variant, with a small info table beside it.
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R),
#           eQTL_context_eQTLs.txt (fig_eQTL_cartoon_examples.R)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

INTACT_BASE    <- PATHS$intact_base
TRAITS         <- c("SBP", "DBP", "PP")
INTACT_CONDS   <- c(T6 = "MBP_T6", T24 = "MBP_T24")
INTACT_FDR_SIG <- 0.05

LFSR_THRESH  <- 0.05
DELTA_THRESH <- 0.3
RXT_THRESH   <- 0.5

EGENE_CONTEXTS <- c("Response", "RxT")
CI_MULT        <- 1.96                   # 1.96 = 95% CrI; 1.645 = 90% (matches LFSR < 0.05); 1 = ± SD
FOREST_DIR     <- file.path(FIG_DIR, "INTACT_forest")
FOREST_W       <- 4.2                    # inches (forest + info table)
FOREST_H       <- 1.9

CONDS       <- c("EtOH_T6", "MBP_T6", "EtOH_T24", "MBP_T24")
COND_LABELS <- c(EtOH_T6 = "Ctrl 6h", MBP_T6 = "MBP 6h",
                 EtOH_T24 = "Ctrl 24h", MBP_T24 = "MBP 24h")

# ══════════════════════════════════════════════════════════════════════════════
# 2. LOAD CONTEXT eQTLs AND DERIVE GENE-LEVEL CONTEXT
# ══════════════════════════════════════════════════════════════════════════════

ctx <- fread(file.path(FIG_DIR, "eQTL_context_eQTLs.txt"))
ctx[, gene_clean := sub("\\..*", "", gene_id)]
cat(sprintf("Context eQTLs: %d | eGenes: %d\n", nrow(ctx), uniqueN(ctx$gene_clean)))

# Re-derive the (overlapping) flags per eQTL from the saved values
L <- LFSR_THRESH
ctx[, `:=`(
  sig_T6        = lfsr_MBP_T6  < L | lfsr_EtOH_T6  < L,
  sig_T24       = lfsr_MBP_T24 < L | lfsr_EtOH_T24 < L,
  sig_MBP_time  = lfsr_MBP_T6  < L | lfsr_MBP_T24  < L,
  sig_EtOH_time = lfsr_EtOH_T6 < L | lfsr_EtOH_T24 < L
)]
ctx[, `:=`(
  is_response = (sig_T6  & abs(delta_T6)  >= DELTA_THRESH) |
                (sig_T24 & abs(delta_T24) >= DELTA_THRESH),
  is_time     = (sig_MBP_time  & abs(time_MBP)  >= DELTA_THRESH) |
                (sig_EtOH_time & abs(time_EtOH) >= DELTA_THRESH),
  is_rxt      = context == "RxT"
)]

gene_ctx <- ctx[, .(any_rxt = any(is_rxt), any_resp = any(is_response),
                    any_time = any(is_time)), by = gene_clean]
gene_ctx[, egene_context_full := fcase(
  any_rxt,               "RxT",
  any_resp & any_time,   "Response & Time",
  any_resp,              "Response",
  any_time,              "Time"
)]
cat("eGenes per gene-level context (mutually exclusive):\n")
print(gene_ctx[, .N, by = egene_context_full])

# Timepoint-specific response flags per gene (any response eQTL at that timepoint)
gene_tp <- ctx[, .(resp_T6  = any(sig_T6  & abs(delta_T6)  >= DELTA_THRESH),
                   resp_T24 = any(sig_T24 & abs(delta_T24) >= DELTA_THRESH)),
               by = gene_clean]
gene_ctx <- merge(gene_ctx, gene_tp, by = "gene_clean")

# ══════════════════════════════════════════════════════════════════════════════
# 3. INTACT AND DEG ANNOTATION
# ══════════════════════════════════════════════════════════════════════════════

load_intact_tp <- function(trait, cond) {
  f <- file.path(INTACT_BASE, paste0("intact_output_", trait), trait,
                 paste0(cond, "_intact.txt"))
  if (!file.exists(f)) { cat("  Missing:", f, "\n"); return(NULL) }
  d <- fread(f)
  d[FDR_intact < INTACT_FDR_SIG,
    .(gene_clean = sub("\\..*", "", Gene), FDR_intact, trait = trait)]
}

intact_sig <- rbindlist(lapply(TRAITS, function(tr) rbindlist(lapply(
  names(INTACT_CONDS), function(tp) {
    d <- load_intact_tp(tr, INTACT_CONDS[[tp]])
    if (!is.null(d)) d[, timepoint := tp]
    d
  }))))

# Timepoint-matched hits: one row per gene × trait × timepoint
hits <- merge(intact_sig, gene_ctx, by = "gene_clean")
hits[, gene_context := fcase(
  any_rxt,                         "RxT",
  timepoint == "T6"  & resp_T6,    "Response",
  timepoint == "T24" & resp_T24,   "Response",
  default = NA_character_
)]
hits <- hits[gene_context %in% EGENE_CONTEXTS]

cat("\nMatched INTACT hits per trait (gene × trait rows — comparable to poster bars):\n")
print(dcast(hits[, .N, by = .(trait, timepoint, gene_context)],
            trait + gene_context ~ timepoint, value.var = "N", fill = 0))
cat("Unique genes per timepoint:\n")
print(dcast(hits[, .(N = uniqueN(gene_clean)), by = .(timepoint, gene_context)],
            gene_context ~ timepoint, value.var = "N", fill = 0))

intact_gene <- hits[, .(
  gene_context    = gene_context[1],      # constant within a gene
  intact_T6       = any(timepoint == "T6"),
  intact_T24      = any(timepoint == "T24"),
  intact_traits   = paste(sort(unique(trait)), collapse = "/"),
  best_FDR_intact = min(FDR_intact)
), by = gene_clean]
intact_gene[, intact_when := fcase(intact_T6 & intact_T24, "6h & 24h",
                                   intact_T6,              "6h",
                                   intact_T24,             "24h")]

deg_gene <- merged[, .(gene_clean,
                       deg_T6  = lfsr_T6  < LFSR_THRESH,
                       deg_T24 = lfsr_T24 < LFSR_THRESH,
                       temporal_class = as.character(temporal_class))]
deg_gene[, is_DEG   := deg_T6 | deg_T24]
deg_gene[, deg_when := fcase(deg_T6 & deg_T24, "6h & 24h", deg_T6, "6h",
                             deg_T24, "24h", default = "No")]
deg_gene[is_DEG == FALSE, temporal_class := NA_character_]
deg_gene[temporal_class == "Reversed", temporal_class := "Opposite"]

# ══════════════════════════════════════════════════════════════════════════════
# 4. OVERLAP AND ANNOTATED eQTL TABLE
# ══════════════════════════════════════════════════════════════════════════════

ov_genes <- merge(intact_gene,
                  gene_ctx[, .(gene_clean, egene_context_full)], by = "gene_clean")
ov_genes <- merge(ov_genes, deg_gene, by = "gene_clean", all.x = TRUE)
ov_genes[is.na(is_DEG), `:=`(is_DEG = FALSE, deg_when = "No")]

cat(sprintf("\nINTACT-prioritized (timepoint-matched) %s eGenes: %d\n",
            paste(EGENE_CONTEXTS, collapse = "/"), nrow(ov_genes)))
print(dcast(ov_genes[, .N, by = .(gene_context, intact_when)],
            gene_context ~ intact_when, value.var = "N", fill = 0))

ov_eqtl <- merge(ctx, ov_genes, by = "gene_clean")

# Context-defining contrast z-scores (SD of a difference ≈ sqrt of summed variances)
ov_eqtl[, `:=`(
  z_resp_T6  = abs(delta_T6)  / sqrt(sd_MBP_T6^2  + sd_EtOH_T6^2),
  z_resp_T24 = abs(delta_T24) / sqrt(sd_MBP_T24^2 + sd_EtOH_T24^2),
  z_rxt      = abs(rxt_diff)  / sqrt(sd_MBP_T6^2 + sd_EtOH_T6^2 +
                                     sd_MBP_T24^2 + sd_EtOH_T24^2),
  min_lfsr   = pmin(lfsr_EtOH_T6, lfsr_MBP_T6, lfsr_EtOH_T24, lfsr_MBP_T24),
  resp_at_T6  = sig_T6  & abs(delta_T6)  >= DELTA_THRESH,
  resp_at_T24 = sig_T24 & abs(delta_T24) >= DELTA_THRESH
)]

# Response eQTL at a timepoint where the gene is INTACT-prioritized
ov_eqtl[, resp_matched := (intact_T6 & resp_at_T6) | (intact_T24 & resp_at_T24)]

ov_eqtl[, lead_eligible := fifelse(gene_context == "RxT",
                                   context == "RxT",
                                   resp_matched & context != "RxT")]
ov_eqtl[, lead_score := fifelse(
  gene_context == "RxT", z_rxt,
  pmax(fifelse(intact_T6  & resp_at_T6,  z_resp_T6,  0),
       fifelse(intact_T24 & resp_at_T24, z_resp_T24, 0)))]
# Prefer pure Response-context eQTLs for Response genes
ov_eqtl[, ctx_pref := fifelse(gene_context == "Response" & context == "Response", 1L, 0L)]

setorder(ov_eqtl, gene_clean, -lead_eligible, -ctx_pref, -lead_score, min_lfsr)
ov_eqtl[, is_lead := lead_eligible & seq_len(.N) == 1L, by = gene_clean]

n_no_lead <- ov_eqtl[, !any(is_lead), by = gene_clean][V1 == TRUE, .N]
if (n_no_lead > 0) cat(sprintf("  WARNING: %d genes with no context-matched eQTL\n", n_no_lead))

out_cols <- c("variant_gene", "gene_id", "gene_name", "variant_id",
              "context", "gene_context", "egene_context_full",
              paste0("pm_", CONDS), paste0("sd_", CONDS), paste0("lfsr_", CONDS),
              "delta_T6", "delta_T24", "time_EtOH", "time_MBP", "rxt_diff",
              "lead_score", "is_lead",
              "intact_when", "intact_traits", "best_FDR_intact",
              "is_DEG", "deg_when", "temporal_class")
out <- ov_eqtl[, ..out_cols]
setorder(out, gene_context, -is_lead, gene_name, -lead_score)

fwrite(out, file.path(FIG_DIR, "INTACT_reGene_eQTLs.txt"), sep = "\t")
fwrite(out[is_lead == TRUE], file.path(FIG_DIR, "INTACT_reGene_lead_eQTLs.txt"), sep = "\t")
cat(sprintf("Saved: INTACT_reGene_eQTLs.txt (%d eQTLs) and INTACT_reGene_lead_eQTLs.txt (%d genes)\n",
            nrow(out), out[is_lead == TRUE, .N]))

# ══════════════════════════════════════════════════════════════════════════════
# 5. FOREST PLOTS — one figure per gene (lead eQTL, PM ± CrI, info table)
# ══════════════════════════════════════════════════════════════════════════════

lead <- out[is_lead == TRUE]
lead[, gene_name := fifelse(is.na(gene_name) | gene_name == "", gene_id, gene_name)]

forest_dt <- rbindlist(lapply(CONDS, function(cn) lead[, .(
  variant_gene, gene_name, variant_id, gene_context, intact_when, is_DEG,
  deg_when, lead_score,
  condition = cn,
  pm   = get(paste0("pm_", cn)),
  sd   = get(paste0("sd_", cn)),
  lfsr = get(paste0("lfsr_", cn)))]))

forest_dt[, condition := factor(condition, levels = rev(CONDS))]   # Ctrl 6h on top
forest_dt[, sig := factor(fifelse(lfsr < LFSR_THRESH, "LFSR < 0.05", "n.s."),
                          levels = c("LFSR < 0.05", "n.s."))]

COL_FOREST <- setNames(unname(COL_COND[CONDS]), CONDS)

# Interval label follows CI_MULT (1.96 → 95% CrI, 1.645 → 90% CrI, 1 → ± SD)
CI_LABEL <- if (CI_MULT == 1) "\u00B1 SD" else
  sprintf("%d%% CrI", round(100 * (2 * pnorm(CI_MULT) - 1)))

make_forest <- function(dt) {
  ggplot(dt, aes(x = pm, y = condition)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_hline(yintercept = 2.5, linewidth = 0.3, colour = "grey70", linetype = "dotted") +
    geom_linerange(aes(xmin = pm - CI_MULT * sd, xmax = pm + CI_MULT * sd,
                       colour = condition), linewidth = 0.6) +
    geom_point(aes(fill = condition, alpha = sig), shape = 21, size = 2.2,
               colour = "black", stroke = 0.3) +
    scale_colour_manual(values = COL_FOREST, guide = "none") +
    scale_fill_manual(values = COL_FOREST, guide = "none") +
    scale_alpha_manual(values = c("LFSR < 0.05" = 1, "n.s." = 0.3),
                       name = NULL, drop = FALSE) +
    scale_y_discrete(labels = COND_LABELS) +
    labs(x = paste0("eQTL effect (mashr PM ", CI_LABEL, ")"), y = NULL) +
    NATURE_THEME +
    theme(axis.text.y     = element_text(size = FONT_SIZE_PT, colour = "black"),
          legend.position = "bottom",
          legend.margin   = margin(0, 0, 0, 0),
          legend.key.size = unit(3, "mm")) +
    guides(alpha = guide_legend(override.aes = list(fill = "grey40", size = 2)))
}

make_info_table <- function(row) {
  info <- data.table(
    field = c("eGene class", "INTACT trait", "INTACT time", "DEG time"),
    value = c(row$gene_context, row$intact_traits, row$intact_when,
              ifelse(row$deg_when == "No", "Not DEG", row$deg_when))
  )
  info[, y := rev(seq_len(.N))]
  ggplot(info, aes(y = y)) +
    geom_text(aes(x = 0, label = field), hjust = 0, fontface = "bold",
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    geom_text(aes(x = 1.05, label = value), hjust = 0,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    annotate("segment", x = -0.05, xend = 2.1, y = 0.45, yend = 0.45,
             linewidth = 0.3, colour = "grey60") +
    annotate("segment", x = -0.05, xend = 2.1, y = nrow(info) + 0.55,
             yend = nrow(info) + 0.55, linewidth = 0.3, colour = "grey60") +
    scale_x_continuous(limits = c(-0.05, 2.2), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.3, nrow(info) + 0.7), expand = c(0, 0)) +
    theme_void()
}

dir.create(FOREST_DIR, showWarnings = FALSE)

for (i in seq_len(nrow(lead))) {
  row <- lead[i]
  dt  <- forest_dt[variant_gene == row$variant_gene]

  p <- (make_forest(dt) | make_info_table(row)) +
    plot_layout(widths = c(2.2, 1)) +
    plot_annotation(
      title    = row$gene_name,
      subtitle = row$variant_id,
      theme = theme(
        plot.title    = element_text(size = FONT_SIZE_PT + 2, face = "bold.italic",
                                     family = FONT_FAMILY),
        plot.subtitle = element_text(size = FONT_SIZE_PT, colour = "grey30",
                                     family = FONT_FAMILY)
      )
    )

  fname <- sprintf("INTACT_forest_%s_%s_%s",
                   gsub("[^A-Za-z]", "", row$gene_context),
                   gsub("[^A-Za-z0-9]", "_", row$gene_name),
                   gsub("[^A-Za-z0-9]", "_", row$variant_id))
  save_fig(p, fname, width = FOREST_W, height = FOREST_H, dir = FOREST_DIR)
}

cat(sprintf("\nSaved %d forest plots to: %s\n", nrow(lead), FOREST_DIR))
cat("\nDone.\n")
