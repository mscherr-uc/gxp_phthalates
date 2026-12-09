#!/usr/bin/env Rscript
################################################################################
# interaction_model_reqtl_combined.R
# Parallelized genotype x treatment interaction model for reQTL calling.
#
# Usage: Rscript interaction_model_reqtl_combined.R <STRATEGY> <TP> <NCORES>
#   STRATEGY: "daps" or "tensor"
#   TP:       "6", "24", or "pooled"
#   NCORES:   number of cores for mclapply (default 4)
#
# Both strategies write to the same output directory:
#   interaction_results_daps_T6.txt.gz
#   interaction_results_tensor_pooled.txt.gz  etc.
#
# Submit all 6 jobs via: bash submit_interaction_model.sh
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(parallel)
  library(annotables)
})

###############################################################################
# Parse command-line arguments
###############################################################################

args     <- commandArgs(trailingOnly = TRUE)
STRATEGY <- if (length(args) >= 1) args[1] else stop("Usage: script.R <daps|tensor> <6|24|pooled> [ncores]")
TP_ARG   <- if (length(args) >= 2) args[2] else stop("Usage: script.R <daps|tensor> <6|24|pooled> [ncores]")
NCORES   <- if (length(args) >= 3) as.integer(args[3]) else 4L

if (!STRATEGY %in% c("daps","tensor")) stop("STRATEGY must be 'daps' or 'tensor'")
if (!TP_ARG   %in% c("6","24","pooled")) stop("TP must be '6', '24', or 'pooled'")

cat(sprintf("Strategy: %s | Timepoint: %s | Cores: %d\n", STRATEGY, TP_ARG, NCORES))
today <- format(Sys.time(), "%m%d%Y")

###############################################################################
# CONFIG
###############################################################################

base_dir     <- "/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
alt_dir      <- file.path(base_dir, "ALT_ANALYSIS")
sv_dir       <- file.path(alt_dir, "SVs")
mash_dir     <- file.path(base_dir, "mash_results")
tensor_dir   <- file.path(base_dir, "ALT_ANALYSIS/tensor_cis/PC1-15")
daps_dir     <- file.path(base_dir, "INTACT/daps_output/open_chromatin")
vcf_file     <- file.path(base_dir, "starter_files/GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr.vcf.gz")
geno_pc_file <- file.path(base_dir, "starter_files/genotype_pcs_tensorqtl.txt")
meta_file    <- file.path(base_dir, "starter_files/GxP_SamplesRemoved_01182026.RData")
output_dir   <- file.path(base_dir, "interaction_model")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

N_GENO_PCS  <- 3
N_SVS       <- 15
TIMEPOINTS  <- c(6, 24)
TREATMENTS  <- c("EtOH", "MBP_500nM")
QVAL_THRESH <- 0.10
ALPHA       <- 0.05
lfsr_threshold <- 0.05; fc_threshold <- 2; min_effect <- 0.1

###############################################################################
# QQ helpers
###############################################################################

get_qq_data <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0 & pvals <= 1]
  n <- length(pvals)
  data.frame(expected = -log10(seq_len(n)/(n+1)), observed = -log10(sort(pvals)))
}
calc_lambda <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0 & pvals <= 1]
  round(median(qchisq(1-pvals, df=1)) / qchisq(0.5, 1), 3)
}
plot_qq <- function(pvals, title, subtitle=NULL, outfile) {
  qq  <- get_qq_data(pvals); lam <- calc_lambda(pvals)
  sub <- paste0(if(!is.null(subtitle)) paste0(subtitle," | ") else "",
                sprintf("n = %d  |  \u03bb = %.3f", length(pvals), lam))
  p <- ggplot(qq, aes(x=expected, y=observed)) +
    geom_abline(intercept=0, slope=1, linetype="dashed", color="black", linewidth=0.8) +
    geom_line(color="red", linewidth=1.5) +
    labs(title=title, subtitle=sub, x="Expected -log10(p)", y="Observed -log10(p)") +
    theme_bw(base_size=14) +
    theme(panel.border=element_rect(color="black"),
          axis.text=element_text(color="black"), axis.title=element_text(color="black"),
          axis.ticks=element_line(color="black"),
          plot.title=element_text(face="bold", size=16, color="black"),
          plot.subtitle=element_text(size=12, color="black"))
  ggsave(outfile, p, width=10, height=10, dpi=300)
  cat("  QQ saved:", basename(outfile), "| lambda =", lam, "\n")
  invisible(lam)
}

###############################################################################
# Load shared data
###############################################################################

cat("Loading metadata...\n")
load(meta_file)
meta <- c2 %>%
  filter(Treatment %in% TREATMENTS) %>%
  dplyr::select(sample_id=dbGaP_ID, Treatment, Timepoint) %>%
  mutate(Treatment=factor(Treatment, levels=TREATMENTS),
         Timepoint=factor(as.character(Timepoint), levels=as.character(TIMEPOINTS)),
         tx_bin=ifelse(Treatment=="MBP_500nM", 1L, 0L)) %>%
  distinct()
cat("Samples:", nrow(meta), "\n")

cat("Loading mashr...\n")
lfsr_all <- readRDS(file.path(mash_dir, "mash_lfsr_combined.rds"))
mean_all <- readRDS(file.path(mash_dir, "mash_posterior_mean_combined.rds"))

classify <- function(tx, ctl) {
  sig  <- lfsr_all[[tx]] < lfsr_threshold | lfsr_all[[ctl]] < lfsr_threshold
  ss   <- (mean_all[[tx]] >= min_effect & mean_all[[ctl]] >= min_effect) |
          (mean_all[[tx]] <= -min_effect & mean_all[[ctl]] <= -min_effect)
  fc   <- abs(mean_all[[tx]] / mean_all[[ctl]]); fc[!is.finite(fc)] <- 1
  sm   <- fc <= fc_threshold & fc >= 1/fc_threshold
  isSh <- sig & ss & sm
  isRe <- sig & (abs(mean_all[[tx]]) > min_effect | abs(mean_all[[ctl]]) > min_effect) &
          (sign(mean_all[[tx]]) != sign(mean_all[[ctl]]) |
           fc > fc_threshold | fc < 1/fc_threshold) & !isSh
  list(
    egenes  = unique(sapply(strsplit(rownames(lfsr_all)[sig],  "_"), `[`, 1)),
    regenes = setdiff(unique(sapply(strsplit(rownames(lfsr_all)[isRe],"_"),`[`,1)),
                      unique(sapply(strsplit(rownames(lfsr_all)[isSh],"_"),`[`,1)))
  )
}
cls <- list(T6=classify("MBP_T6","EtOH_T6"), T24=classify("MBP_T24","EtOH_T24"))
all_egenes <- unique(c(cls$T6$egenes, cls$T24$egenes))
cat("eGenes:", length(all_egenes), "| reGenes T6:", length(cls$T6$regenes),
    "T24:", length(cls$T24$regenes), "\n")

cat("Loading genotype PCs...\n")
geno_pcs_raw <- fread(geno_pc_file, header=TRUE, data.table=FALSE)
rownames(geno_pcs_raw) <- geno_pcs_raw[[1]]
geno_pcs_raw <- geno_pcs_raw[,-1,drop=FALSE]

###############################################################################
# read_genotypes
###############################################################################

read_genotypes <- function(snp_ids, samples) {
  regions <- unique(snp_ids)

  # Write regions to temp file — avoids shell command line length limits with ~10K SNPs
  # bcftools -R expects tab-separated chr/start/end, one region per line
  regions_parsed <- do.call(rbind, strsplit(regions, ":"))
  region_file <- tempfile(fileext = ".bed")
  write.table(
    data.frame(chr   = regions_parsed[, 1],
               start = as.integer(regions_parsed[, 2]) - 1L,
               end   = regions_parsed[, 2],
               stringsAsFactors = FALSE),
    region_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
  )

  tmp <- tempfile(fileext = ".vcf.gz")
  ret <- system(sprintf("bcftools view -R %s %s -Oz -o %s 2>/dev/null",
                        region_file, vcf_file, tmp))
  unlink(region_file)
  if (ret != 0 || !file.exists(tmp) || file.info(tmp)$size == 0) return(NULL)
  vcf_info  <- system(sprintf("bcftools query -f '%%CHROM\t%%POS\t%%REF\t%%ALT\t[%%GT\t]\n' %s", tmp), intern=TRUE)
  vcf_samps <- system(sprintf("bcftools query -l %s", tmp), intern=TRUE)
  unlink(tmp)
  if (length(vcf_info)==0) return(NULL)
  vcf_mat    <- do.call(rbind, strsplit(vcf_info,"\t"))
  snp_id_col <- paste(vcf_mat[,1],vcf_mat[,2],vcf_mat[,3],vcf_mat[,4],sep=":")
  gt_mat     <- vcf_mat[,5:ncol(vcf_mat),drop=FALSE]
  colnames(gt_mat) <- vcf_samps[seq_len(ncol(gt_mat))]
  dosage_mat <- apply(gt_mat, 2, function(x) {
    x <- sub("\\|","/",x)
    sapply(strsplit(x,"/"), function(g) {
      g <- suppressWarnings(as.integer(g))
      if (any(is.na(g))) NA_real_ else sum(g)
    })
  })
  rownames(dosage_mat) <- snp_id_col
  dosage_mat[, intersect(colnames(dosage_mat), samples), drop=FALSE]
}

###############################################################################
# run_one_model — self-contained, safe for mclapply
###############################################################################

# Pre-extract per-gene data from large matrices — avoids mclapply fork copying
# each large matrix into every worker process (causes OOM with many cores)
preextract_gene_data <- function(top_snps, expr_mat, meta_sub, sv_mat,
                                  geno_pc_mat, geno_cache, pooled) {
  lapply(seq_len(nrow(top_snps)), function(i) {
    gid <- top_snps$gene[i]
    sid <- top_snps$variant_id[i]
    if (!gid %in% rownames(expr_mat))   return(NULL)
    if (!sid %in% rownames(geno_cache)) return(NULL)
    geno  <- geno_cache[sid, ]
    samps <- Reduce(intersect, list(
      names(geno), colnames(expr_mat),
      meta_sub$sample_id, colnames(sv_mat),
      rownames(geno_pc_mat)
    ))
    if (length(samps) < 20) return(NULL)
    g <- as.numeric(geno[samps])
    if (var(g, na.rm = TRUE) == 0) return(NULL)
    m <- meta_sub[match(samps, meta_sub$sample_id), ]
    list(
      gene_id  = gid,
      snp_id   = sid,
      y        = as.numeric(expr_mat[gid, samps]),
      g        = g,
      tx       = m$tx_bin,
      tp       = if (pooled) as.integer(as.character(m$Timepoint)) else NULL,
      sv       = t(sv_mat[, samps, drop = FALSE]),
      pc       = as.matrix(geno_pc_mat[samps, , drop = FALSE]),
      n_samps  = length(samps)
    )
  })
}

# Fit model on pre-extracted per-gene data object — only small objects in each fork
run_one_model <- function(d, pooled = FALSE) {
  if (is.null(d)) return(NULL)
  sv <- d$sv; pc <- d$pc; g <- d$g; tx <- d$tx; y <- d$y
  if (pooled) {
    tp_bin <- ifelse(d$tp == min(d$tp), 0L, 1L)
    X <- cbind(1, g, tx, tp_bin, g*tx, g*tp_bin, sv, pc)
    colnames(X) <- c("intercept","geno","treatment","timepoint",
                     "geno_x_treatment","geno_x_timepoint",
                     paste0("SV",    seq_len(ncol(sv))),
                     paste0("genoPC",seq_len(ncol(pc))))
  } else {
    X <- cbind(1, g, tx, g*tx, sv, pc)
    colnames(X) <- c("intercept","geno","treatment","geno_x_treatment",
                     paste0("SV",    seq_len(ncol(sv))),
                     paste0("genoPC",seq_len(ncol(pc))))
  }
  keep <- apply(X, 2, function(v) var(v, na.rm = TRUE) > 0)
  X    <- X[, keep, drop = FALSE]
  tryCatch({
    cf  <- summary(lm(y ~ X - 1))$coefficients
    int <- "Xgeno_x_treatment"
    if (!int %in% rownames(cf)) return(NULL)
    data.frame(
      gene             = d$gene_id,
      SNP_ID           = d$snp_id,
      n_samples        = d$n_samps,
      beta_geno        = cf["Xgeno",      "Estimate"],
      beta_treatment   = cf["Xtreatment", "Estimate"],
      beta_interaction = cf[int,          "Estimate"],
      se_interaction   = cf[int,          "Std. Error"],
      t_interaction    = cf[int,          "t value"],
      pval_interaction = cf[int,          "Pr(>|t|)"],
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)
}

###############################################################################
# stack_data
###############################################################################

stack_data <- function(tp) {
  meta_tp <- meta %>% filter(Timepoint==as.character(tp))
  expr_list <- lapply(c("MBP","EtOH"), function(cond) {
    f   <- file.path(alt_dir, paste0("GxP-eQTL_",cond,"_T",tp,"_int.bed.gz"))
    bed <- fread(f, header=TRUE, data.table=FALSE)
    rownames(bed) <- sub("\\..*","",bed$gene_id); bed[,-(1:4),drop=FALSE]
  })
  shared <- Reduce(intersect, list(colnames(expr_list[[1]]),
                                    colnames(expr_list[[2]]), meta_tp$sample_id))
  e_mbp <- expr_list[[1]][,shared,drop=FALSE]; colnames(e_mbp) <- paste0(shared,"_MBP")
  e_eth <- expr_list[[2]][,shared,drop=FALSE]; colnames(e_eth) <- paste0(shared,"_EtOH")
  m_mbp <- meta_tp %>% filter(sample_id %in% shared, Treatment=="MBP_500nM") %>%
    mutate(sample_id=paste0(sample_id,"_MBP"))
  m_eth <- meta_tp %>% filter(sample_id %in% shared, Treatment=="EtOH") %>%
    mutate(sample_id=paste0(sample_id,"_EtOH"))
  load_sv <- function(lbl, sfx) {
    d <- fread(file.path(sv_dir, paste0("SV_",lbl,"_T",tp,"_T",tp,".txt")),
               header=TRUE, data.table=FALSE)
    rownames(d) <- d[[1]]; d <- d[,-1,drop=FALSE]
    d <- d[, intersect(shared,colnames(d)), drop=FALSE]
    colnames(d) <- paste0(colnames(d),sfx); d
  }
  sv_mbp <- load_sv("MBP","_MBP"); sv_eth <- load_sv("EtOH","_EtOH")
  sv_rows <- intersect(rownames(sv_mbp), rownames(sv_eth))
  if (!is.null(N_SVS)) sv_rows <- sv_rows[seq_len(min(N_SVS,length(sv_rows)))]
  pc_raw <- geno_pcs_raw[seq_len(N_GENO_PCS), intersect(shared,colnames(geno_pcs_raw)), drop=FALSE]
  pc_samps <- colnames(pc_raw)
  pc_mbp <- t(pc_raw); rownames(pc_mbp) <- paste0(pc_samps,"_MBP")
  pc_eth <- t(pc_raw); rownames(pc_eth)  <- paste0(pc_samps,"_EtOH")
  list(expr=cbind(e_mbp,e_eth), meta=bind_rows(m_mbp,m_eth),
       sv=cbind(sv_mbp[sv_rows,,drop=FALSE], sv_eth[sv_rows,,drop=FALSE]),
       pc=rbind(pc_mbp,pc_eth), shared_donors=shared)
}

replicate_geno <- function(geno_base, stacked_cols) {
  out <- matrix(NA, nrow(geno_base), length(stacked_cols),
                dimnames=list(rownames(geno_base), stacked_cols))
  for (col in stacked_cols) {
    base <- sub("_MBP$|_EtOH$|_MBP_T\\d+$|_EtOH_T\\d+$","",col)
    if (base %in% colnames(geno_base)) out[,col] <- geno_base[,base]
  }
  out
}

###############################################################################
# run_analysis — one strategy x one tp_arg
###############################################################################

run_analysis <- function(strategy, tp_arg) {
  label   <- toupper(strategy)
  is_pool <- tp_arg == "pooled"
  cat(sprintf("\n==== %s | %s ====\n", label, tp_arg))

  # SNP selection
  if (strategy == "daps") {
    pip_all <- rbindlist(lapply(c("MBP_T6","MBP_T24","EtOH_T6","EtOH_T24"), function(cond) {
      x <- fread(file.path(daps_dir, paste0(cond,"_daps_pips.txt.gz")), header=TRUE)
      setnames(x, c("gene","SC_ID","SNP_ID","PIP")); x[,condition:=cond]; x
    }))
    top_snps <- pip_all[!is.na(SC_ID) & SC_ID!="",
                         .(top_PIP=max(PIP), variant_id=SNP_ID[which.max(PIP)]), by=gene]
    top_snps[, gene := sub("\\..*","",gene)]
    top_snps <- top_snps[gene %in% all_egenes]
    cat("DAP-S candidates:", nrow(top_snps), "\n")
  } else {
    load_cis <- function(cond) {
      d <- fread(file.path(tensor_dir, paste0(cond,"_cis.cis_qtl.txt.gz")), header=TRUE)
      d[,condition:=cond][,gene:=sub("\\..*","",phenotype_id)]
    }
    tensor_all <- rbindlist(lapply(c("MBP_T6","MBP_T24","EtOH_T6","EtOH_T24"), load_cis), fill=TRUE)
    if (is_pool) {
      sig      <- tensor_all[qval < QVAL_THRESH, unique(gene)]
      top_snps <- tensor_all[gene %in% sig][,.SD[which.min(pval_beta)],by=gene][,
        .(gene, variant_id, slope, pval_beta, qval, condition_source=condition)]
    } else {
      tp  <- as.integer(tp_arg)
      sub <- tensor_all[grepl(paste0("T",tp), condition)]
      sig <- sub[qval < QVAL_THRESH, unique(gene)]
      top_snps <- sub[gene %in% sig][,.SD[which.min(pval_beta)],by=gene][,
        .(gene, variant_id, slope, pval_beta, qval, condition_source=condition)]
    }
    cat("TensorQTL candidates:", nrow(top_snps), "\n")
  }

  # Build data matrices
  if (is_pool) {
    d_list       <- setNames(lapply(TIMEPOINTS, stack_data), paste0("T",TIMEPOINTS))
    common_genes <- Reduce(intersect, lapply(d_list, function(d) rownames(d$expr)))
    shared_all   <- Reduce(intersect, lapply(d_list, `[[`, "shared_donors"))
    expr_mat     <- do.call(cbind, lapply(d_list, function(d) d$expr[common_genes,,drop=FALSE]))
    meta_sub     <- bind_rows(lapply(d_list, `[[`, "meta"))
    sv_rows      <- Reduce(intersect, lapply(d_list, function(d) rownames(d$sv)))
    if (!is.null(N_SVS)) sv_rows <- sv_rows[seq_len(min(N_SVS,length(sv_rows)))]
    sv_mat       <- do.call(cbind, lapply(d_list, function(d) d$sv[sv_rows,,drop=FALSE]))
    pc_mat       <- do.call(rbind, lapply(d_list, `[[`, "pc"))
    pc_mat       <- pc_mat[!duplicated(rownames(pc_mat)),,drop=FALSE]
    donor_samps  <- shared_all
  } else {
    tp      <- as.integer(tp_arg)
    d       <- stack_data(tp)
    expr_mat <- d$expr; meta_sub <- d$meta
    sv_rows  <- rownames(d$sv)
    if (!is.null(N_SVS)) sv_rows <- sv_rows[seq_len(min(N_SVS,length(sv_rows)))]
    sv_mat   <- d$sv[sv_rows,,drop=FALSE]; pc_mat <- d$pc
    donor_samps <- d$shared_donors
  }

  # Fetch genotypes
  snp_ids <- unique(top_snps$variant_id)
  cat("Fetching genotypes for", length(snp_ids), "SNPs...\n")
  t_geno <- system.time({ geno_base <- read_genotypes(snp_ids, donor_samps) })
  cat(sprintf("  Done in %.1f sec\n", t_geno["elapsed"]))
  if (is.null(geno_base) || nrow(geno_base)==0) { cat("No genotypes\n"); return(invisible(NULL)) }
  geno_cache <- replicate_geno(geno_base, colnames(expr_mat))

  # Run models in parallel
  cat(sprintf("Pre-extracting data for %d genes...\n", nrow(top_snps)))
  gene_data_list <- preextract_gene_data(
    top_snps, expr_mat, meta_sub, sv_mat, pc_mat, geno_cache, is_pool
  )
  n_valid <- sum(!sapply(gene_data_list, is.null))
  cat(sprintf("  Valid gene-SNP pairs: %d\n", n_valid))

  cat(sprintf("Running %d models on %d cores...\n", n_valid, NCORES))
  t_mod <- system.time({
    res_list <- mclapply(gene_data_list, run_one_model,
                         pooled = is_pool,
                         mc.cores = NCORES)
  })
  cat(sprintf("  Done in %.1f sec\n", t_mod["elapsed"]))

  results <- rbindlist(res_list, fill=TRUE)
  if (is.null(results) || nrow(results)==0) { cat("No results\n"); return(invisible(NULL)) }

  results[, pval_adj := p.adjust(pval_interaction, method="BH")]
  if (is_pool) {
    results[, is_regene_T6     := gene %in% cls$T6$regenes]
    results[, is_regene_T24    := gene %in% cls$T24$regenes]
    results[, is_regene_either := is_regene_T6 | is_regene_T24]
    n_re <- sum(results$is_regene_either)
  } else {
    results[, is_regene_mashr := gene %in% cls[[paste0("T",tp_arg)]]$regenes]
    n_re <- sum(results$is_regene_mashr)
  }
  if (strategy=="tensor" && "pval_beta" %in% names(top_snps))
    results <- merge(results,
                     top_snps[,.(gene,variant_id,slope,pval_beta,qval)],
                     by.x=c("gene","SNP_ID"), by.y=c("gene","variant_id"), all.x=TRUE)

  setorder(results, pval_interaction)
  cat(sprintf("  n=%d | p<0.05: %d | FDR<0.10: %d | reGenes: %d\n",
              nrow(results),
              sum(results$pval_interaction < ALPHA, na.rm=TRUE),
              sum(results$pval_adj < 0.10, na.rm=TRUE), n_re))

  suffix   <- if (is_pool) "pooled" else paste0("T", tp_arg)
  out_file <- file.path(output_dir, paste0("interaction_results_",strategy,"_",suffix,".txt.gz"))
  fwrite(results, out_file, sep="\t", quote=FALSE)
  cat("  Saved:", basename(out_file), "\n")

  plot_qq(
    pvals   = results$pval_interaction,
    title   = sprintf("MBP vs EtOH %s — %s Interaction QQ",
                      if(is_pool)"Pooled T6+T24" else paste0("T",tp_arg), label),
    subtitle = paste0(n_re, " mashr reGenes annotated"),
    outfile = file.path(output_dir, paste0(today,"_interaction_",strategy,"_",suffix,"_QQ.png"))
  )
  cat(sprintf("  Wall time: %.1f sec\n", t_geno["elapsed"]+t_mod["elapsed"]))
  invisible(results)
}

run_analysis(STRATEGY, TP_ARG)
cat("\n=== COMPLETE ===\n")
cat("Output directory:", output_dir, "\n")