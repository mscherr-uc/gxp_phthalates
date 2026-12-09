#!/usr/bin/env Rscript
################################################################################
# fig_SMR_DEG_enrichment.R
# SMR × eQTL context × DEG enrichment, organized by research question.
#
# Base (per BP trait): one LFSR-selected instrument per eGene, one SMR test per
#   gene × trait. SMR hit: Wald p adjusted across genes within the trait
#   (SMR_ADJUST = "BH" or "bonferroni") < 0.05. The correction is used ONLY to
#   call SMR hits; every enrichment test reports an unadjusted Fisher p.
# Universe (U): eGenes tested in SMR for the trait and present in the DE results.
# eQTL context (from the instrument selection): RxT eGene, Response eGene
#   (incl. Response & Time), Context = RxT ∪ Response.
# DEG (mashr): LFSR < 0.05 at 6h or 24h. Temporal class (mashr) for DEGs only.
#
# Every test is a 2×2 Fisher test within the stated background; OR > 1 means
# the two properties co-occur more than expected.
#
#   Q1  Are RxT / Response / Context eGenes enriched for SMR hits?
#         background U:   context eGene vs not  ×  SMR hit vs not
#   Q2  Are DEGs enriched for SMR hits?
#         background U:   DEG vs not  ×  SMR hit vs not
#   Q3a Are temporal classes enriched among SMR hits?
#         background U:   class X DEG vs all other genes  ×  SMR hit vs not
#   Q3b ... among SMR hits that are DEGs?
#         background DEGs in U:  class X vs other classes  ×  SMR hit vs not
#   Q4a Are DEGs enriched for RxT / Response / Context SMR hits?
#         background U:   DEG vs not  ×  context SMR hit vs all other genes
#   Q4b ... relative to SMR hits from other categories only?
#         background SMR hits in U:  DEG vs not  ×  context SMR hit vs other SMR hits
#         (RxT vs Response + Other; Response vs RxT + Other; Context vs Other)
#   Q5a Are temporal classes enriched among RxT / Response / Context SMR hits?
#         background U:   class X DEG vs all other genes  ×  context SMR hit vs not
#   Q5b ... among those hits that are DEGs?
#         background DEGs in U:  class X vs other classes  ×  context SMR hit vs not
#
# Q1, Q4a, Q4b, Q5a and Q5b are each split into three subparts (separate tables and
# figures): _RxT, _Response, _Context (RxT + Response).
#
# Requires: source("00_config_and_load.R"), merged, SMR_lfsr_results_all.txt
################################################################################

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
if (!exists("merged")) stop("merged not found — source fig_temporal_DEGs.R first")

SMR_DIR    <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
FDR_SIG    <- 0.05
SMR_ADJUST <- "bonferroni"   # "BH" (FDR) or "bonferroni" — used ONLY to call SMR hits
LFSR_SIG   <- 0.05
EXACT_ONLY <- FALSE       # TRUE: only genes whose SNP is exact in that trait's GWAS
TRAITS     <- c("SBP", "DBP", "PP")
TC_LEVELS  <- c("Sustained", "Transient", "Delayed", "Opposite")
GROUP_LEVELS <- c("RxT", "Response", "Context (RxT + Response)")

OUT_DIR <- file.path(FIG_DIR, "Response-SMR",
                     if (SMR_ADJUST == "BH") "enrichment" else paste0("enrichment_", SMR_ADJUST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ══════════════════════════════════════════════════════════════════════════════
# DATA — one row per gene × trait
# ══════════════════════════════════════════════════════════════════════════════

RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all_combined.txt")   # all traits (BP + thrombosis/CAD)
if (!file.exists(RES_FILE)) RES_FILE <- file.path(SMR_DIR, "SMR_lfsr_results_all.txt")
mr <- fread(RES_FILE)
mr <- mr[condition == selected_condition & !is.na(p_wald)]
if (EXACT_ONLY) mr <- mr[gwas_status == "exact"]
mr[, gene_clean := sub("\\..*", "", gene_id)]

deg <- merged[, .(gene_clean, lfsr_T6, lfsr_T24,
                  temporal_class = as.character(temporal_class))]
deg[, deg_any := (lfsr_T6 < LFSR_SIG) | (lfsr_T24 < LFSR_SIG)]
deg[temporal_class == "Reversed", temporal_class := "Opposite"]
deg[!(deg_any %in% TRUE) | !(temporal_class %in% TC_LEVELS), temporal_class := NA_character_]

mr <- merge(mr, deg[, .(gene_clean, deg_any, temporal_class)], by = "gene_clean")
mr[, deg_any := deg_any %in% TRUE]
mr[, smr := p.adjust(p_wald, SMR_ADJUST) < FDR_SIG, by = trait]
mr[, `:=`(ctx_RxT      = sel_category == "RxT eGene",
          ctx_Response = sel_category == "Response eGene")]
mr[, ctx_Context := ctx_RxT | ctx_Response]

cat("Per trait: tested eGenes / SMR hits / DEGs / SMR DEGs / RxT SMR / Response SMR\n")
print(mr[, .(tested = .N, SMR = sum(smr), DEGs = sum(deg_any), SMR_DEGs = sum(smr & deg_any),
             RxT_SMR = sum(smr & ctx_RxT), Response_SMR = sum(smr & ctx_Response)), by = trait])

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════

# 2×2: rows = x (TRUE/FALSE), cols = y (TRUE/FALSE)
fisher_2x2 <- function(x, y) {
  a <- sum(x & y); b <- sum(x & !y); c0 <- sum(!x & y); d <- sum(!x & !y)
  ft <- fisher.test(matrix(c(a, b, c0, d), 2, byrow = TRUE))
  data.table(n_background = length(x), a = a, b = b, c = c0, d = d,
             pct_y_given_x = 100 * a / (a + b), pct_y_given_not_x = 100 * c0 / (c0 + d),
             OR = unname(ft$estimate), CI_lo = ft$conf.int[1], CI_hi = ft$conf.int[2],
             p = ft$p.value)
}
grp_vec <- function(d, g) switch(g, "RxT" = d$ctx_RxT, "Response" = d$ctx_Response,
                                 "Context (RxT + Response)" = d$ctx_Context)

tests <- list()
add <- function(question, trait, background, group, feature, x, y, x_lab, y_lab) {
  tests[[length(tests) + 1]] <<- cbind(
    data.table(question = question, trait = trait, background = background,
               group = group, feature = feature, x = x_lab, y = y_lab),
    fisher_2x2(x, y))
}

# ══════════════════════════════════════════════════════════════════════════════
# TESTS
# ══════════════════════════════════════════════════════════════════════════════

for (tr in TRAITS) {
  U  <- mr[trait == tr]
  UD <- U[deg_any & !is.na(temporal_class)]

  for (g in GROUP_LEVELS) {
    # Q1
    add("Q1", tr, "All tested eGenes", g, paste(g, "eGene"),
        grp_vec(U, g), U$smr, paste(g, "eGene"), "SMR hit")
  }
  # Q2
  add("Q2", tr, "All tested eGenes", "All", "DEG", U$deg_any, U$smr, "DEG", "SMR hit")

  for (cl in TC_LEVELS) {
    # Q3a / Q3b
    add("Q3a", tr, "All tested eGenes", "All", cl,
        U$temporal_class %in% cl, U$smr, paste(cl, "DEG"), "SMR hit")
    add("Q3b", tr, "Tested DEGs", "All", cl,
        UD$temporal_class == cl, UD$smr, paste(cl, "(vs other classes)"), "SMR hit")
  }

  for (g in GROUP_LEVELS) {
    hitU  <- U$smr  & grp_vec(U, g)
    hitUD <- UD$smr & grp_vec(UD, g)
    # Q4a — background: all tested eGenes
    add("Q4a", tr, "All tested eGenes", g, "DEG", U$deg_any, hitU,
        "DEG", paste(g, "SMR hit"))
    # Q4b — background: SMR hits only (group vs SMR hits from other categories)
    S <- U[smr == TRUE]
    add("Q4b", tr, "SMR hits", g, "DEG", S$deg_any, grp_vec(S, g),
        "DEG", paste(g, "SMR hit vs other SMR hits"))
    for (cl in TC_LEVELS) {
      # Q5a / Q5b
      add("Q5a", tr, "All tested eGenes", g, cl, U$temporal_class %in% cl, hitU,
          paste(cl, "DEG"), paste(g, "SMR hit"))
      add("Q5b", tr, "Tested DEGs", g, cl, UD$temporal_class == cl, hitUD,
          paste(cl, "(vs other classes)"), paste(g, "SMR hit"))
    }
  }
}
res <- rbindlist(tests)

# ── Question IDs: split Q1 / Q4 / Q5a / Q5b by group ──────────────────────────
GROUP_SHORT <- c("RxT" = "RxT", "Response" = "Response", "Context (RxT + Response)" = "Context")
res[, question_id := fifelse(question %in% c("Q1", "Q4a", "Q4b", "Q5a", "Q5b"),
                             paste0(question, "_", GROUP_SHORT[group]), question)]

grp_title <- function(g) c(RxT = "RxT", Response = "Response",
                           Context = "Context (RxT + Response)")[[g]]
QUESTION_TITLE <- c(
  Q2  = "Q2. Are DEGs enriched for SMR hits?",
  Q3a = "Q3a. Temporal classes among SMR hits (background: all tested eGenes)",
  Q3b = "Q3b. Temporal classes among SMR hits that are DEGs (background: tested DEGs)")
for (g in GROUP_SHORT) {
  G <- grp_title(g)
  QUESTION_TITLE[paste0("Q1_",  g)] <- sprintf("Q1 (%s). Are %s eGenes enriched for SMR hits?", g, G)
  QUESTION_TITLE[paste0("Q4a_", g)] <- sprintf("Q4a (%s). Are DEGs enriched for %s SMR hits? (background: all tested eGenes)", g, G)
  QUESTION_TITLE[paste0("Q4b_", g)] <- sprintf("Q4b (%s). Are DEGs enriched for %s SMR hits vs other-category SMR hits? (background: SMR hits)", g, G)
  QUESTION_TITLE[paste0("Q5a_", g)] <- sprintf("Q5a (%s). Temporal classes among %s SMR hits (background: all tested eGenes)", g, G)
  QUESTION_TITLE[paste0("Q5b_", g)] <- sprintf("Q5b (%s). Temporal classes among %s SMR hits that are DEGs (background: tested DEGs)", g, G)
}
Q_ORDER <- c(paste0("Q1_", GROUP_SHORT), "Q2", "Q3a", "Q3b",
             paste0("Q4a_", GROUP_SHORT), paste0("Q4b_", GROUP_SHORT),
             paste0("Q5a_", GROUP_SHORT), paste0("Q5b_", GROUP_SHORT))
res[, question_title := QUESTION_TITLE[question_id]]

out <- copy(res)[, `:=`(pct_y_given_x = round(pct_y_given_x, 1),
                        pct_y_given_not_x = round(pct_y_given_not_x, 1),
                        OR = round(OR, 2), CI_lo = round(CI_lo, 2), CI_hi = round(CI_hi, 2),
                        p = signif(p, 3))]
out[, question_id := factor(question_id, levels = Q_ORDER)]
setorder(out, question_id, trait)
for (q in Q_ORDER) {
  cat("\n", QUESTION_TITLE[[q]], "\n", sep = "")
  print(out[question_id == q, .(trait, feature, n_background, a, b, c, d,
                                pct_y_given_x, pct_y_given_not_x, OR, CI_lo, CI_hi, p)])
}
fwrite(out, file.path(OUT_DIR, "SMR_enrichment_by_question.txt"), sep = "\t")

# ══════════════════════════════════════════════════════════════════════════════
# FOREST PLOTS — one per question / subpart; log2 OR ± 95% CI; panels = trait
# ══════════════════════════════════════════════════════════════════════════════

LMAX <- 4
fp <- copy(res)
fp[, `:=`(lor    = pmin(pmax(log2(OR),    -LMAX), LMAX),
          lor_lo = pmin(pmax(log2(CI_lo), -LMAX), LMAX),
          lor_hi = pmin(pmax(log2(CI_hi), -LMAX), LMAX))]
fp[, stars := fcase(p < 0.001, "***", p < 0.01, "**", p < 0.05, "*", default = "")]
fp[, trait := factor(trait, levels = TRAITS)]

forest <- function(d, title) {
  d <- copy(d)
  y_levels <- if (all(d$feature %in% TC_LEVELS)) TC_LEVELS else unique(d$feature)
  d[, feature := factor(feature, levels = rev(y_levels))]
  ggplot(d, aes(x = lor, y = feature)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(xmin = lor_lo, xmax = lor_hi), width = 0.2, linewidth = 0.5,
                  orientation = "y", colour = "black") +
    geom_point(size = 2, colour = "black") +
    geom_text(aes(x = LMAX + 0.3, label = stars), hjust = 0,
              size = FONT_SIZE_PT / .pt, family = FONT_FAMILY) +
    facet_wrap(~ trait, nrow = 1) +
    scale_x_continuous(limits = c(-LMAX, LMAX + 1.2), breaks = seq(-LMAX, LMAX, 2)) +
    labs(x = expression(log[2]~"odds ratio (95% CI)"), y = NULL, title = title,
         caption = "Stars: Fisher p < 0.05 / 0.01 / 0.001 (unadjusted)") +
    coord_cartesian(clip = "off") +
    NATURE_THEME +
    theme(plot.title = element_text(size = FONT_SIZE_PT + 0.5, face = "bold"),
          plot.caption = element_text(size = FONT_SIZE_PT - 1.5, colour = "grey40"),
          strip.background = element_blank(), strip.text = element_text(face = "bold"))
}

for (q in Q_ORDER) {
  d <- fp[question_id == q]
  h <- 1.2 + 0.25 * uniqueN(d$feature)
  save_fig(forest(d, QUESTION_TITLE[[q]]), paste0(q, "_forest"),
           width = FIG_WIDTH, height = h, dir = OUT_DIR)
}

cat("\nOutputs in:", OUT_DIR, "\n")
