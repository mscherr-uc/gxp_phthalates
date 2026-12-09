#!/usr/bin/env Rscript
################################################################################
# fig_TWAS_vs_Keaton.R
# Direction-of-effect comparison: HUVEC single-instrument TWAS (ALT-corrected)
# vs Keaton et al. GTEx TWAS (Supplementary Table 18, same BP GWAS).
#
# Our TWAS z (per gene × trait × timepoint, best cluster):
#     z_TWAS = (−zscore_gwas) × sign(pm_tx)     [post-hoc ALT-allele correction]
#   Imputed-proxy instruments excluded (sign unreliable).
# Keaton z: `Z-score` column — positive = higher predicted expression ↔ higher BP,
#   the same meaning as our z_TWAS.
#
# Subsets (per trait × timepoint):
#   TWAS tested   — every gene in our TWAS files
#   TWAS FDR<0.05 — our TWAS FDR_gene < 0.05
#   INTACT        — INTACT FDR < 0.05
#   INTACT DEG    — INTACT FDR < 0.05 and DEG (LFSR < 0.05) at that timepoint
# Tissue scope:   all GTEx tissues | artery (Aorta + Tibial)
# Matching:       gene–trait (Keaton trait == our trait) | gene only (any trait)
# Keaton sign used per gene: its most significant row (lowest P) within scope;
#   also reported: % of in-scope Keaton rows agreeing, and Keaton's own
#   cross-tissue sign consistency.
# Tests: % concordant, binomial vs 50%, Fisher 2×2 (sign ours × sign Keaton).
# "All traits" rows pool traits with each gene counted once (lowest our p).
#
# Novel findings: INTACT / INTACT-DEG genes absent from Supp. 18 (any tissue,
# same trait, artery). Supp. 18 lists only GTEx TWAS associations reported in
# the paper, so "absent" = not reported there (not modelled or not significant).
#
# Requires: source("00_config_and_load.R"), merged (fig_temporal_DEGs.R)
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIG
# ══════════════════════════════════════════════════════════════════════════════

KEATON_FILE <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Keaton_supp18.txt"
INTACT_BASE <- PATHS$intact_base
GWAS_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/gwas"

TRAITS     <- c("SBP", "DBP", "PP")
TIMEPOINTS <- c(T6 = "MBP_T6", T24 = "MBP_T24")
TP_LABEL   <- c(T6 = "6h", T24 = "24h")
ARTERY     <- c("Artery_Aorta", "Artery_Tibial")

INTACT_FDR_SIG  <- 0.05
TWAS_FDR_SIG    <- 0.05
LFSR_SIG        <- 0.05
SIGN_FIX        <- -1
EXCLUDE_IMPUTED <- TRUE

SUBSETS <- c("TWAS tested", "TWAS FDR<0.05", "INTACT", "INTACT DEG")
SCOPES  <- c("All tissues", "Artery")
MATCHES <- c("Gene-trait", "Gene only")

OUT_DIR <- file.path(FIG_DIR, "TWAS_vs_Keaton")
dir.create(OUT_DIR, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 2. KEATON SUPP. 18 — map gene symbols to Ensembl
# ══════════════════════════════════════════════════════════════════════════════

kt <- fread(KEATON_FILE, na.strings = c("-", "NA", ""))
setnames(kt, c("Tissue", "Gene", "Trait", "Z-score", "P-value"),
         c("k_tissue", "k_symbol", "k_trait", "k_z", "k_p"))
kt[, `:=`(k_z = as.numeric(k_z), k_p = as.numeric(k_p))]
kt <- kt[!is.na(k_z) & k_trait %in% TRAITS]
cat(sprintf("Keaton rows: %d | genes: %d | tissues: %d\n",
            nrow(kt), uniqueN(kt$k_symbol), uniqueN(kt$k_tissue)))
print(kt[, .N, by = k_trait])

sym_map <- unique(data.table(gene_clean = names(ID2NAME), k_symbol = unname(ID2NAME)))
sym_map <- sym_map[!is.na(k_symbol) & k_symbol != ""]
kt <- merge(kt, sym_map, by = "k_symbol", all.x = TRUE, allow.cartesian = TRUE)
n_unmapped <- kt[is.na(gene_clean), uniqueN(k_symbol)]
cat(sprintf("  Keaton symbols not mapped to Ensembl: %d of %d (e.g. %s)\n",
            n_unmapped, uniqueN(kt$k_symbol),
            paste(head(unique(kt[is.na(gene_clean), k_symbol]), 5), collapse = ", ")))
kt <- kt[!is.na(gene_clean)]

# Keaton's own cross-tissue sign consistency per gene × trait (all tissues)
k_consist <- kt[, .(k_n_tissues = .N,
                    k_pct_pos = round(100 * mean(k_z > 0), 1)), by = .(gene_clean, k_trait)]

# ══════════════════════════════════════════════════════════════════════════════
# 3. OUR TWAS (sign-corrected), INTACT, DEG
# ══════════════════════════════════════════════════════════════════════════════

imputed_ids <- lapply(setNames(TRAITS, TRAITS), function(tr) {
  fs <- list.files(file.path(GWAS_DIR, paste0(tr, "_imputed_chunks")),
                   pattern = "_imputed\\.txt\\.gz$", full.names = TRUE)
  if (length(fs) == 0) return(character(0))
  unique(rbindlist(lapply(fs, fread, select = "id_b38"))$id_b38)
})

deg_tp <- merged[, .(gene_clean,
                     deg_T6 = lfsr_T6 < LFSR_SIG, deg_T24 = lfsr_T24 < LFSR_SIG,
                     temporal_class = as.character(temporal_class))]

ours_list <- list(); attr_list <- list()
for (tr in TRAITS) for (tp in names(TIMEPOINTS)) {
  cond <- TIMEPOINTS[[tp]]
  tf <- file.path(INTACT_BASE, paste0("SMR_", tr), "2_summary_twas", cond,
                  paste0(tr, "_", cond, "_twas.txt"))
  itf <- file.path(INTACT_BASE, paste0("intact_output_", tr), tr,
                   paste0(cond, "_intact.txt"))
  if (!file.exists(tf)) { cat("  Missing:", tf, "\n"); next }

  tw <- fread(tf, fill = TRUE)
  tw[, gene_clean := sub("\\..*", "", phenotype_id)]
  genes_in_file <- unique(tw$gene_clean)                  # for attrition table
  tw <- tw[!is.na(pval_gwas) & !is.na(zscore_gwas) & !is.na(pm_tx)]
  setorder(tw, gene_clean, pval_gwas)
  tw <- tw[, .SD[1], by = gene_clean]
  tw <- tw[, .(gene_clean, SNP_ID, our_p = pval_gwas, FDR_gene,
               twas_z  = SIGN_FIX * zscore_gwas * sign(pm_tx),
               imputed = SNP_ID %in% imputed_ids[[tr]])]

  it <- if (file.exists(itf)) unique(fread(itf)[, .(gene_clean = sub("\\..*", "", Gene),
                                                    FDR_intact)]) else data.table(gene_clean = character(), FDR_intact = numeric())
  tw <- merge(tw, it, by = "gene_clean", all.x = TRUE)
  tw <- merge(tw, deg_tp, by = "gene_clean", all.x = TRUE)
  tw[, `:=`(trait = tr, timepoint = tp,
            intact_sig = !is.na(FDR_intact) & FDR_intact < INTACT_FDR_SIG,
            deg_sig_tp = if (tp == "T6") deg_T6 %in% TRUE else deg_T24 %in% TRUE)]
  ours_list[[paste(tr, tp)]] <- tw

  # ── Attrition bookkeeping: every gene in the TWAS file or INTACT-significant ──
  it_sig <- it[FDR_intact < INTACT_FDR_SIG, unique(gene_clean)]
  deg_genes <- deg_tp[(if (tp == "T6") deg_T6 else deg_T24) %in% TRUE, gene_clean]
  base <- data.table(gene_clean = union(genes_in_file, it_sig))
  base[, `:=`(
    trait = tr, timepoint = tp,
    in_twas_file = gene_clean %in% genes_in_file,
    twas_valid   = gene_clean %in% tw$gene_clean,
    imputed      = gene_clean %in% tw[imputed == TRUE, gene_clean],
    twas_fdr_sig = gene_clean %in% tw[FDR_gene < TWAS_FDR_SIG, gene_clean],
    intact_sig   = gene_clean %in% it_sig,
    deg_sig_tp   = gene_clean %in% deg_genes,
    has_symbol   = !is.na(ID2NAME[gene_clean]) & ID2NAME[gene_clean] != "",
    k_trait_any    = gene_clean %in% kt[k_trait == tr, gene_clean],
    k_trait_artery = gene_clean %in% kt[k_trait == tr & k_tissue %in% ARTERY, gene_clean],
    k_any_any      = gene_clean %in% kt$gene_clean,
    k_any_artery   = gene_clean %in% kt[k_tissue %in% ARTERY, gene_clean]
  )]
  attr_list[[paste(tr, tp)]] <- base
}

# ══════════════════════════════════════════════════════════════════════════════
# 3b. ATTRITION TABLE — genes lost at each step, per subset × trait × timepoint
#     Steps are cumulative; the four Keaton columns each start from n_analysed.
#     n_analysed equals n_genes in the concordance summary for the matching
#     scope/matching rows.
# ══════════════════════════════════════════════════════════════════════════════

attr_base <- rbindlist(attr_list)
attr_subsets <- list(
  "TWAS tested"   = quote(in_twas_file == TRUE),
  "TWAS FDR<0.05" = quote(twas_fdr_sig == TRUE),
  "INTACT"        = quote(intact_sig == TRUE),
  "INTACT DEG"    = quote(intact_sig == TRUE & deg_sig_tp == TRUE)
)

attrition <- rbindlist(lapply(names(attr_subsets), function(nm) {
  attr_base[eval(attr_subsets[[nm]]), {
    v  <- twas_valid
    k  <- v & (!imputed | !EXCLUDE_IMPUTED)
    a  <- k & has_symbol
    .(subset = nm,
      n_in_subset          = .N,
      lost_no_twas_z       = sum(!v),               # missing GWAS z / p / mashr PM
      lost_imputed_instr   = if (EXCLUDE_IMPUTED) sum(v & imputed) else 0L,
      lost_no_symbol       = sum(k & !has_symbol),
      n_analysed           = sum(a),
      in_keaton_trait_all_tissues  = sum(a & k_trait_any),
      in_keaton_trait_artery       = sum(a & k_trait_artery),
      in_keaton_anytrait_all_tissues = sum(a & k_any_any),
      in_keaton_anytrait_artery      = sum(a & k_any_artery))
  }, by = .(trait, timepoint)]
}))
attrition[, timepoint := TP_LABEL[timepoint]]
setcolorder(attrition, c("subset", "trait", "timepoint"))
attrition[, subset := factor(subset, levels = names(attr_subsets))]
setorder(attrition, subset, timepoint, trait)

cat("\n=== Attrition (genes per step) ===\n")
print(attrition)

keaton_attr <- data.table(
  step  = c("Keaton rows used (BP traits, non-missing z, symbol mapped)", "Keaton genes (symbols)",
            "Keaton symbols not mapped to Ensembl", "Keaton genes mapped"),
  n     = c(nrow(kt) , uniqueN(kt$k_symbol) + n_unmapped, n_unmapped, uniqueN(kt$gene_clean)))
print(keaton_attr)

fwrite(attrition,   file.path(OUT_DIR, "TWAS_vs_Keaton_attrition.txt"), sep = "\t")
fwrite(keaton_attr, file.path(OUT_DIR, "TWAS_vs_Keaton_attrition_keaton_side.txt"), sep = "\t")
ours <- rbindlist(ours_list, fill = TRUE)
if (EXCLUDE_IMPUTED) {
  cat(sprintf("Excluding %d gene × trait × timepoint rows with imputed instruments\n",
              ours[imputed == TRUE, .N]))
  ours <- ours[imputed == FALSE]
}
ours[, gene_name := ID2NAME[gene_clean]]

subset_rows <- function(s) switch(s,
  "TWAS tested"   = ours,
  "TWAS FDR<0.05" = ours[FDR_gene < TWAS_FDR_SIG],
  "INTACT"        = ours[intact_sig == TRUE],
  "INTACT DEG"    = ours[intact_sig == TRUE & deg_sig_tp == TRUE])

# ══════════════════════════════════════════════════════════════════════════════
# 4. COMPARE DIRECTIONS
# ══════════════════════════════════════════════════════════════════════════════

compare_one <- function(o, scope, match) {
  k <- if (scope == "Artery") kt[k_tissue %in% ARTERY] else kt
  j <- if (match == "Gene-trait") {
    merge(o, k, by.x = c("gene_clean", "trait"), by.y = c("gene_clean", "k_trait"),
          allow.cartesian = TRUE)
  } else {
    merge(o, k, by = "gene_clean", allow.cartesian = TRUE)
  }
  if (nrow(j) == 0) return(NULL)
  j[, agree := sign(twas_z) == sign(k_z)]
  setorder(j, trait, timepoint, gene_clean, k_p)
  j[, .(gene_name = gene_name[1], twas_z = twas_z[1], our_p = our_p[1],
        k_best_tissue = k_tissue[1], k_best_trait = if (match == "Gene-trait") trait[1] else k_trait[1],
        k_z_best = k_z[1], k_p_best = k_p[1],
        k_n_rows = .N, pct_rows_agree = round(100 * mean(agree), 1),
        concordant = agree[1]),
    by = .(trait, timepoint, gene_clean)]
}

dir_tests <- function(d) {
  n <- nrow(d); k <- sum(d$concordant)
  tab <- table(factor(d$twas_z > 0, levels = c(TRUE, FALSE)),
               factor(d$k_z_best > 0, levels = c(TRUE, FALSE)))
  ft <- tryCatch(fisher.test(tab), error = function(e) NULL)
  data.table(n_genes = n, n_concordant = k,
             pct_concordant = if (n > 0) round(100 * k / n, 1) else NA_real_,
             mean_pct_rows_agree = round(mean(d$pct_rows_agree), 1),
             binom_p   = if (n > 0) signif(binom.test(k, n, 0.5)$p.value, 3) else NA_real_,
             fisher_OR = if (is.null(ft)) NA_real_ else round(unname(ft$estimate), 2),
             fisher_p  = if (is.null(ft)) NA_real_ else signif(ft$p.value, 3))
}

res_list <- list(); gene_list <- list()
for (s in SUBSETS) for (sc in SCOPES) for (mt in MATCHES) {
  cmp <- compare_one(subset_rows(s), sc, mt)
  if (is.null(cmp)) next
  cmp[, `:=`(subset = s, scope = sc, matching = mt)]
  gene_list[[paste(s, sc, mt)]] <- cmp

  for (tp in names(TIMEPOINTS)) {
    for (tr in c(TRAITS, "All traits")) {
      d <- if (tr == "All traits") {
        x <- cmp[timepoint == tp]; setorder(x, gene_clean, our_p); x[, .SD[1], by = gene_clean]
      } else cmp[timepoint == tp & trait == tr]
      if (nrow(d) == 0) next
      res_list[[length(res_list) + 1]] <-
        cbind(data.table(subset = s, scope = sc, matching = mt,
                         trait = tr, timepoint = TP_LABEL[[tp]]), dir_tests(d))
    }
  }
}
res   <- rbindlist(res_list)
genes <- rbindlist(gene_list)
genes <- merge(genes, k_consist, by.x = c("gene_clean", "k_best_trait"),
               by.y = c("gene_clean", "k_trait"), all.x = TRUE)

cat("\n=== Direction concordance: our HUVEC TWAS vs Keaton GTEx TWAS ===\n")
print(res[, .(subset, scope, matching, trait, timepoint, n_genes, pct_concordant,
              binom_p, fisher_OR, fisher_p)])

fwrite(res,   file.path(OUT_DIR, "TWAS_vs_Keaton_concordance_summary.txt"), sep = "\t")
fwrite(genes, file.path(OUT_DIR, "TWAS_vs_Keaton_gene_comparisons.txt"), sep = "\t")

# ── Summary figure ────────────────────────────────────────────────────────────
pd <- copy(res)
pd[, subset   := factor(subset, levels = SUBSETS)]
pd[, trait    := factor(trait, levels = c(TRAITS, "All traits"))]
pd[, facet_lab := factor(paste(scope, matching, sep = " | "),
                         levels = c(outer(SCOPES, MATCHES, paste, sep = " | ")))]

p_sum <- ggplot(pd, aes(x = subset, y = pct_concordant, colour = trait)) +
  geom_hline(yintercept = 50, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
  geom_point(aes(size = n_genes), position = position_dodge(width = 0.6), alpha = 0.85) +
  facet_grid(timepoint ~ facet_lab) +
  scale_colour_manual(values = c(SBP = OI$vermil, DBP = OI$blue, PP = OI$green,
                                 "All traits" = "black"), name = NULL) +
  scale_size_area(max_size = 4, name = "Genes") +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = NULL, y = "% same direction as Keaton GTEx TWAS") +
  NATURE_THEME +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "right")
save_fig(p_sum, "TWAS_vs_Keaton_concordance", width = FIG_WIDTH, height = 3.8, dir = OUT_DIR)

# ══════════════════════════════════════════════════════════════════════════════
# 4b. SCATTER PLOTS — our TWAS z vs Keaton z (best in-scope row)
#     One figure per subset × scope × matching; panels = timepoint × trait,
#     titled with n and Spearman ρ; corners show concordant/discordant counts.
#     Colouring by subset:
#       TWAS tested / FDR<0.05 — gene status (INTACT DEG / INTACT / DEG / other)
#       INTACT                 — DEG at that timepoint or not
#       INTACT DEG             — temporal class (same-timepoint DEGs only)
#     Shape (all-tissue scope): Keaton best tissue artery vs other.
# ══════════════════════════════════════════════════════════════════════════════

PLOT_MATCHES <- c("Gene-trait")   # add "Gene only" for the trait-agnostic versions
N_LABEL_SC   <- 5

COL_STATUS <- c("INTACT DEG" = OI$vermil, "INTACT" = OI$orange,
                "DEG" = OI$blue, "Other" = "grey80")
COL_INTACT_DEG <- c("DEG at timepoint" = OI$vermil, "Not DEG" = OI$skyblue)
COL_TEMP <- if (exists("COL_TEMPORAL") &&
                all(c("Sustained", "Transient", "Delayed", "Reversed") %in% names(COL_TEMPORAL))) {
  c(Sustained = COL_TEMPORAL[["Sustained"]], Transient = COL_TEMPORAL[["Transient"]],
    Delayed = COL_TEMPORAL[["Delayed"]], Opposite = COL_TEMPORAL[["Reversed"]])
} else c(Sustained = "#F0E442", Transient = "#D55E00", Delayed = "#0072B2", Opposite = "#CC79A7")
COL_TEMP <- c(COL_TEMP, Unclassified = "grey70")

COLOUR_SPEC <- list(
  "TWAS tested"   = list(col = "status",        pal = COL_STATUS,     title = "Gene status"),
  "TWAS FDR<0.05" = list(col = "status",        pal = COL_STATUS,     title = "Gene status"),
  "INTACT"        = list(col = "intact_deg",    pal = COL_INTACT_DEG, title = NULL),
  "INTACT DEG"    = list(col = "temporal_plot", pal = COL_TEMP,       title = "Temporal class")
)

sc_dt <- merge(genes,
               ours[, .(trait, timepoint, gene_clean, intact_sig, deg_sig_tp, temporal_class)],
               by = c("trait", "timepoint", "gene_clean"), all.x = TRUE)
sc_dt[, status := fcase(intact_sig & deg_sig_tp, "INTACT DEG",
                        intact_sig,              "INTACT",
                        deg_sig_tp,              "DEG",
                        default = "Other")]
sc_dt[, intact_deg := fifelse(deg_sig_tp, "DEG at timepoint", "Not DEG")]
sc_dt[, temporal_plot := fcase(temporal_class == "Reversed", "Opposite",
                               temporal_class %in% c("Sustained", "Transient", "Delayed"), temporal_class,
                               default = "Unclassified")]
sc_dt[, tissue_grp := fifelse(k_best_tissue %in% ARTERY, "Artery", "Other tissue")]
sc_dt[, quadrant := fcase(twas_z > 0 & k_z_best > 0, "I",  twas_z < 0 & k_z_best > 0, "II",
                          twas_z < 0 & k_z_best < 0, "III", twas_z > 0 & k_z_best < 0, "IV")]
sc_dt[is.na(gene_name) | gene_name == "", gene_name := gene_clean]

# DEG log2FC at the timepoint and whether it matches the HUVEC TWAS direction
sc_dt <- merge(sc_dt, merged[, .(gene_clean, pm_T6, pm_T24)], by = "gene_clean", all.x = TRUE)
sc_dt[, deg_pm := fifelse(timepoint == "T6", pm_T6, pm_T24)]
sc_dt[, huvec_dir := fcase(
  deg_sig_tp != TRUE,                     "Not DEG",
  sign(deg_pm) == sign(twas_z),           "DEG matches HUVEC TWAS",
  default =                               "DEG opposite HUVEC TWAS")]
COL_HUVEC_DIR <- c("DEG matches HUVEC TWAS"  = OI$vermil,
                   "DEG opposite HUVEC TWAS" = OI$blue,
                   "Not DEG"                 = "grey80")

quad_pos <- data.table(
  quadrant = c("I", "II", "III", "IV"),
  x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
  hjust = c(1.05, -0.05, -0.05, 1.05), vjust = c(1.3, 1.3, -0.4, -0.4),
  type = c("Same", "Opposite", "Same", "Opposite"))

plot_keaton <- function(s, sc, mt, spec, suffix = "") {
  d <- copy(sc_dt[subset == s & scope == sc & matching == mt & !is.na(quadrant)])
  if (nrow(d) < 3) return(invisible(NULL))

  d[, tp_lab := TP_LABEL[timepoint]]
  pstat <- d[, .(n = .N, rho = suppressWarnings(cor(twas_z, k_z_best, method = "spearman"))),
             by = .(timepoint, tp_lab, trait)]
  pstat[, panel := sprintf("%s \u00B7 %s (n = %d, \u03C1 = %.2f)", trait, tp_lab, n, rho)]
  pstat[, ord := match(timepoint, names(TP_LABEL)) * 10 + match(trait, TRAITS)]
  pstat[, panel := factor(panel, levels = panel[order(ord)])]
  d <- merge(d, pstat[, .(timepoint, trait, panel)], by = c("timepoint", "trait"))

  ql <- d[, .N, by = .(panel, quadrant)]
  ql <- merge(CJ(panel = unique(d$panel), quadrant = c("I", "II", "III", "IV")),
              ql, by = c("panel", "quadrant"), all.x = TRUE)
  ql[is.na(N), N := 0L]
  ql <- merge(ql, quad_pos, by = "quadrant")
  ql[, label := sprintf("%s\nn = %d", type, N)]

  d[, colour_var := factor(get(spec$col), levels = names(spec$pal))]
  setorder(d, -colour_var)                                 # grey "Other" drawn first
  many <- nrow(d) > 300
  lab_dt <- if (s %in% c("INTACT", "INTACT DEG"))
    d[order(-abs(twas_z))][, head(.SD, N_LABEL_SC), by = panel] else d[0]

  p <- ggplot(d, aes(x = twas_z, y = k_z_best)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50", linetype = "dashed") +
    geom_text(data = ql, inherit.aes = FALSE,
              aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
              size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY,
              colour = "grey40", lineheight = 0.9) +
    geom_point(aes(fill = colour_var, shape = tissue_grp),
               size = if (many) 1 else 1.8, colour = "grey25", stroke = 0.2,
               alpha = if (many) 0.7 else 0.9) +
    geom_text_repel(data = lab_dt, aes(label = gene_name),
                    size = (FONT_SIZE_PT - 1) / .pt, family = FONT_FAMILY,
                    fontface = "italic", segment.size = 0.2, box.padding = 0.3,
                    min.segment.length = 0, max.overlaps = Inf, seed = 42) +
    facet_wrap(~ panel, ncol = length(TRAITS), scales = "free") +
    scale_fill_manual(values = spec$pal, name = spec$title, drop = TRUE) +
    scale_shape_manual(values = c(Artery = 24, "Other tissue" = 21),
                       name = "Keaton tissue",
                       guide = if (sc == "Artery") "none" else "legend") +
    scale_x_continuous(expand = expansion(mult = 0.12)) +
    scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(x = "HUVEC TWAS z (MBP eQTL, ALT-corrected)",
         y = "Keaton GTEx TWAS z",
         title = sprintf("%s \u2014 %s, %s matching", s, sc, tolower(mt))) +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT + 1, face = "bold"),
          strip.background = element_blank(),
          strip.text = element_text(size = FONT_SIZE_PT - 0.5, face = "bold"),
          legend.position = "right",
          legend.key.size = unit(FONT_SIZE_PT * 0.5, "pt")) +
    guides(fill  = guide_legend(override.aes = list(shape = 21, size = 2.5), order = 1),
           shape = guide_legend(override.aes = list(fill = "grey60", size = 2.5), order = 2))

  fname <- sprintf("TWAS_vs_Keaton_scatter_%s_%s_%s%s",
                   gsub("[^A-Za-z0-9]", "", s), gsub("[^A-Za-z]", "", sc),
                   gsub("[^A-Za-z]", "", mt), suffix)
  save_fig(p, fname, width = FIG_WIDTH, height = 4.8, dir = OUT_DIR)
}

for (s in SUBSETS) for (sc in SCOPES) for (mt in PLOT_MATCHES)
  plot_keaton(s, sc, mt, COLOUR_SPEC[[s]])

# INTACT subsets in artery, coloured by whether the DEG direction (log2FC at
# the timepoint) matches the HUVEC TWAS direction
for (s in c("INTACT", "INTACT DEG"))
  plot_keaton(s, "Artery", "Gene-trait",
              list(col = "huvec_dir", pal = COL_HUVEC_DIR, title = "MBP effect vs HUVEC TWAS"),
              suffix = "_HUVECdir")

# ══════════════════════════════════════════════════════════════════════════════
# 4c. FULL CONCORDANCE — INTACT DEGs where all three directions agree
#     sign(MBP log2FC at timepoint) == sign(HUVEC TWAS z) == sign(Keaton z)
#     i.e. MBP moves expression in the direction BOTH TWAS predict raises BP.
#     With three signs there are four exhaustive patterns:
#       All three agree
#       HUVEC & Keaton agree, DEG opposite   (TWAS replicate; MBP lowers risk)
#       DEG & HUVEC agree, Keaton opposite   (HUVEC-specific direction)
#       DEG & Keaton agree, HUVEC opposite   (HUVEC eQTL direction differs)
#     Gene–trait matching; all-tissue and artery scopes. "All traits" rows count
#     each gene once (lowest HUVEC TWAS p).
# ══════════════════════════════════════════════════════════════════════════════

PATTERNS <- c("All three agree",
              "HUVEC & Keaton agree, DEG opposite",
              "DEG & HUVEC agree, Keaton opposite",
              "DEG & Keaton agree, HUVEC opposite")

tc <- copy(sc_dt[subset == "INTACT DEG" & matching == "Gene-trait" & !is.na(deg_pm)])
tc[, `:=`(s_deg = sign(deg_pm), s_huvec = sign(twas_z), s_keaton = sign(k_z_best))]
tc[, pattern := fcase(
  s_deg == s_huvec & s_huvec == s_keaton, PATTERNS[1],
  s_huvec == s_keaton,                    PATTERNS[2],
  s_deg == s_huvec,                       PATTERNS[3],
  default =                               PATTERNS[4])]
tc[, pattern := factor(pattern, levels = PATTERNS)]

summ_tc <- rbindlist(lapply(SCOPES, function(sc) rbindlist(lapply(names(TIMEPOINTS), function(tp) {
  rbindlist(lapply(c(TRAITS, "All traits"), function(tr) {
    d <- if (tr == "All traits") {
      x <- tc[scope == sc & timepoint == tp]; setorder(x, gene_clean, our_p); x[, .SD[1], by = gene_clean]
    } else tc[scope == sc & timepoint == tp & trait == tr]
    if (nrow(d) == 0) return(NULL)
    cnt <- d[, .N, by = pattern]
    cnt <- merge(data.table(pattern = factor(PATTERNS, levels = PATTERNS)), cnt,
                 by = "pattern", all.x = TRUE)[is.na(N), N := 0L]
    w <- as.data.table(as.list(setNames(cnt$N, as.character(cnt$pattern))))
    cbind(data.table(scope = sc, trait = tr, timepoint = TP_LABEL[[tp]], n_genes = nrow(d)),
          w, data.table(pct_all_agree = round(100 * mean(d$pattern == PATTERNS[1]), 1),
                        pct_deg_matches_keaton = round(100 * mean(d$s_deg == d$s_keaton), 1)))
  }))
}))))

cat("\n=== INTACT DEGs: direction patterns (DEG / HUVEC TWAS / Keaton TWAS) ===\n")
print(summ_tc)
fwrite(summ_tc, file.path(OUT_DIR, "INTACT_DEG_full_concordance_summary.txt"), sep = "\t")

full_genes <- tc[pattern == PATTERNS[1],
                 .(scope, trait, timepoint = TP_LABEL[timepoint], gene_clean, gene_name,
                   temporal_class, deg_pm = round(deg_pm, 3),
                   huvec_twas_z = round(twas_z, 2), keaton_z = k_z_best,
                   keaton_tissue = k_best_tissue, keaton_pct_rows_agree = pct_rows_agree,
                   bp_direction = fifelse(s_deg > 0, "MBP up, higher expr \u2192 higher BP",
                                          "MBP down, lower expr \u2192 higher BP"))]
setorder(full_genes, scope, gene_name, trait, timepoint)
fwrite(tc[, .(scope, trait, timepoint = TP_LABEL[timepoint], gene_clean, gene_name,
              temporal_class, deg_pm, twas_z, k_z_best, k_best_tissue,
              pct_rows_agree, pattern)],
       file.path(OUT_DIR, "INTACT_DEG_direction_patterns_genes.txt"), sep = "\t")
fwrite(full_genes, file.path(OUT_DIR, "INTACT_DEG_full_concordance_genes.txt"), sep = "\t")

cat("\nFully concordant INTACT DEGs — artery:\n")
print(full_genes[scope == "Artery", .(gene_name, trait, timepoint, temporal_class,
                                      deg_pm, huvec_twas_z, keaton_z, keaton_tissue)])
cat(sprintf("\nUnique fully concordant genes: all tissues = %d | artery = %d\n",
            full_genes[scope == "All tissues", uniqueN(gene_clean)],
            full_genes[scope == "Artery", uniqueN(gene_clean)]))

# ══════════════════════════════════════════════════════════════════════════════
# 5. NOVEL FINDINGS — INTACT genes not reported in Keaton Supp. 18
# ══════════════════════════════════════════════════════════════════════════════

k_any         <- unique(kt$gene_clean)
k_artery      <- unique(kt[k_tissue %in% ARTERY, gene_clean])
k_trait       <- unique(kt[, .(gene_clean, trait = k_trait)])
k_artery_trait <- unique(kt[k_tissue %in% ARTERY, .(gene_clean, trait = k_trait)])

nov <- ours[intact_sig == TRUE,
            .(gene_name = gene_name[1],
              traits     = paste(sort(unique(trait)), collapse = "/"),
              timepoints = paste(TP_LABEL[intersect(names(TP_LABEL), unique(timepoint))], collapse = "/"),
              DEG_at_INTACT_tp = any(deg_sig_tp),
              temporal_class = temporal_class[1],
              best_FDR_intact = min(FDR_intact)),
            by = gene_clean]
nov[, in_keaton_any    := gene_clean %in% k_any]
nov[, in_keaton_artery := gene_clean %in% k_artery]
# same-trait presence: TRUE if reported for ANY of the traits this gene is INTACT for
it_pairs <- unique(ours[intact_sig == TRUE, .(gene_clean, trait)])
nov <- merge(nov,
  it_pairs[, .(in_keaton_same_trait = any(paste(gene_clean, trait) %in%
                                            k_trait[, paste(gene_clean, trait)]),
               in_keaton_artery_same_trait = any(paste(gene_clean, trait) %in%
                                                   k_artery_trait[, paste(gene_clean, trait)])),
           by = gene_clean], by = "gene_clean")
nov[, novelty := fcase(!in_keaton_any,               "Not in Keaton (any tissue/trait)",
                       !in_keaton_same_trait,        "In Keaton, other trait only",
                       !in_keaton_artery,            "In Keaton, non-artery only",
                       default =                     "In Keaton artery")]
setorder(nov, novelty, -DEG_at_INTACT_tp, best_FDR_intact)

cat("\n=== INTACT genes vs Keaton Supp. 18 ===\n")
print(dcast(nov[, .N, by = .(novelty, DEG = fifelse(DEG_at_INTACT_tp, "INTACT DEG", "INTACT non-DEG"))],
            novelty ~ DEG, value.var = "N", fill = 0))
cat("\nINTACT DEGs not reported in any GTEx tissue:\n")
print(nov[novelty == "Not in Keaton (any tissue/trait)" & DEG_at_INTACT_tp == TRUE,
          .(gene_name, traits, timepoints, temporal_class, best_FDR_intact)])

fwrite(nov, file.path(OUT_DIR, "INTACT_genes_novelty_vs_Keaton.txt"), sep = "\t")
cat("\nOutputs in:", OUT_DIR, "\n")
