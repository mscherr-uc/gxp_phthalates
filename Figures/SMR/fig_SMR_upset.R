#!/usr/bin/env Rscript
################################################################################
# fig_SMR_upset.R
# UpSet plots of SMR hits shared across traits, separately for
#   (1) SMR hits that are DEGs (mashr LFSR < 0.05 at 6h or 24h)
#   (2) SMR hits that are context eGenes (RxT + Response)
# Two versions of each:
#   "all"       — every intersection (top N_INTERSECT by size)
#   "TCinvolved"— only genes hit in ≥1 thrombosis/CAD trait (the sharing of
#                 interest; BP-only intersections removed)
# Set bars: blue = blood pressure, orange = thrombosis/CAD.
# Highlighted intersections (vermilion) span BP and thrombosis/CAD.
#
# Requires: source("00_config_and_load.R"); UpSetR; directionality table
################################################################################

suppressPackageStartupMessages({ library(data.table); library(UpSetR); library(svglite); library(grid) })

SMR_DIR     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates/INTACT/Response-SMR"
OUT_DIR     <- file.path(FIG_DIR, "Response-SMR", "paper")
SMR_ADJUST  <- "BH"
N_INTERSECT <- 30
# Set labels (no spaces — UpSetR uses them as column names):
#   VTE_CG = VTE (Cell Genomics), VTE_Sci = VTE (Science), DVT_Sci = DVT (Science)
BP <- c(SBP = "SBP", DBP = "DBP", PP = "PP")
TC <- c(VTE = "VTE_CG", thrombosis = "VTE_Sci", DVT = "DVT_Sci", CAD = "CAD")
LABEL <- c(BP, TC)
COL_BP <- OI$blue; COL_TC <- OI$orange; COL_X <- OI$vermil
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

dt  <- fread(file.path(SMR_DIR, "SMR_eGene_directionality_table.txt"))
pre <- if (SMR_ADJUST == "BH") "smr_BH_" else "smr_bonf_"
traits <- intersect(names(LABEL), sub(pre, "", grep(paste0("^", pre), names(dt), value = TRUE)))
dt[, ctx := egene_status %in% c("RxT eGene", "Response eGene")]

GENE_SETS <- list(DEGs = dt[is_DEG %in% TRUE], `Context eGenes` = dt[ctx == TRUE])

make_upset <- function(d, set_name, version) {
  sets <- lapply(setNames(traits, LABEL[traits]), function(tr) d[get(paste0(pre, tr)) %in% TRUE, gene_clean])
  if (version == "TCinvolved") {
    tc_genes <- unique(unlist(sets[LABEL[intersect(names(TC), traits)]]))
    sets <- lapply(sets, function(s) intersect(s, tc_genes))
  }
  sets <- sets[lengths(sets) > 0]
  if (length(sets) < 2) { cat("  Too few non-empty sets for", set_name, version, "\n"); return(invisible(NULL)) }
  cat(sprintf("  %s (%s): set sizes %s\n", set_name, version,
              paste(sprintf("%s=%d", names(sets), lengths(sets)), collapse = ", ")))

  bin <- fromList(sets)
  set_order <- intersect(LABEL[traits], names(sets))
  bar_cols  <- ifelse(set_order %in% BP, COL_BP, COL_TC)

  # Highlight every observed intersection containing ≥1 BP and ≥1 thrombosis/CAD set
  keys   <- apply(bin[, set_order, drop = FALSE], 1, function(r) paste(set_order[r == 1], collapse = "|"))
  combos <- unique(keys)
  cross_all <- Filter(function(cmb) { s <- strsplit(cmb, "\\|")[[1]]; any(s %in% BP) && any(s %in% TC) }, combos)
  # UpSetR errors if a query targets an intersection that is not drawn: keep
  # only intersections guaranteed to be within the top N_INTERSECT by size
  sz <- sort(table(keys), decreasing = TRUE)
  shown <- if (length(sz) > N_INTERSECT) names(sz)[sz > sz[N_INTERSECT + 1]] else names(sz)
  cross <- intersect(cross_all, shown)
  if (length(cross) < length(cross_all))
    cat(sprintf("    %d cross-group intersections not among the top %d (not highlighted; see table)\n",
                length(cross_all) - length(cross), N_INTERSECT))
  fwrite(data.table(intersection = names(sz), n_genes = as.integer(sz),
                    cross_group = names(sz) %in% cross_all),
         file.path(OUT_DIR, sprintf("SMR_upset_%s_%s_%s_intersections.txt",
                                    gsub(" ", "", set_name), version, SMR_ADJUST)), sep = "\t")
  queries <- lapply(cross, function(cmb) list(query = intersects, params = as.list(strsplit(cmb, "\\|")[[1]]),
                                             color = COL_X, active = TRUE))
  cat(sprintf("    cross-group intersections: %d\n", length(cross)))

  fname <- file.path(OUT_DIR, sprintf("SMR_upset_%s_%s_%s", gsub(" ", "", set_name), version, SMR_ADJUST))
  draw <- function() {
    print(upset(bin, sets = rev(set_order), keep.order = TRUE, order.by = "freq",
                nintersects = N_INTERSECT, queries = if (length(queries)) queries else NULL,
                main.bar.color = "grey30", sets.bar.color = rev(bar_cols),
                matrix.color = "black", shade.color = "grey92",
                point.size = 2.2, line.size = 0.6, mb.ratio = c(0.6, 0.4),
                text.scale = c(1.1, 1, 1, 1, 1.1, 0.9),
                mainbar.y.label = sprintf("SMR %s (shared)", tolower(set_name)),
                sets.x.label = "SMR hits"))
    grid.text(sprintf("%s — SMR hits (%s)%s", set_name, if (SMR_ADJUST == "BH") "FDR < 0.05" else "Bonferroni",
                      if (version == "TCinvolved") ", genes hit in \u22651 thrombosis/CAD trait" else ""),
              x = 0.62, y = 0.97, gp = gpar(fontsize = 9, fontface = "bold", fontfamily = FONT_FAMILY))
  }
  svglite(paste0(fname, ".svg"), width = 7.2, height = 4.2, system_fonts = list(sans = "Nimbus Sans"))
  draw(); dev.off()
  ok_png <- tryCatch({ png(paste0(fname, ".png"), width = 7.2, height = 4.2, units = "in", res = 300)
                       draw(); dev.off(); TRUE }, error = function(e) { try(dev.off(), silent = TRUE); FALSE })
  if (!ok_png) cat("    (PNG device unavailable — SVG only)\n")
  cat("    Saved:", basename(fname), "(.svg/.png)\n")
}

for (nm in names(GENE_SETS)) for (v in c("all", "TCinvolved")) make_upset(GENE_SETS[[nm]], nm, v)
