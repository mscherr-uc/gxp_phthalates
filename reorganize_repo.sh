#!/usr/bin/env bash
# One-time reorganisation of scripts/ into the analysis / Figures layout.
# Run from the repository root (after unzipping the new files on top):
#   bash reorganize_repo.sh && git status
# Uses git mv so each file keeps its history. Files marked "CHECK" are best
# guesses — move them elsewhere if they belong to a different step.
set -e
mvf () { mkdir -p "$2"; [ -f "scripts/$1" ] && git mv "scripts/$1" "$2/$1" || echo "  not found: scripts/$1"; }

# ── differential expression
for f in Filter_expression.R Limma.R Limma_permutations.R DEG_summary.R GO_ORA.R GO_time.R compare_logFC.R; do mvf $f differential_expression; done
mvf goldstandard_genes.R differential_expression          # CHECK
mvf DEG_visualization.R  Figures/DEG

# ── genotypes + eQTL mapping (tensorQTL)
for f in Prep_genotypes.R 01_tensorQTL.sh 02_tensorQTL.sbatch tensorQTL_analysis.R tensor_combine_cis.sh tensor_failed.sh convert_parquet.py combine_txt.py; do mvf $f eQTL_mapping; done
mvf QQ.R eQTL_mapping                                       # CHECK

# ── mashr (eQTL)
for f in check_mash_requirements.R mashr_prep.R mashr_fit_model.R mashr_compute_posterior_chunks.R mashr_combine_chunks.R \
         mashr_posterior_samples.R mashr_posterior_analyze.R save_mash_rds.R run_mash_pipeline.sh submit_posterior_chunks.sh \
         submit_posterior_validation.sh check_mashr_enrichment.R compare_mash.R; do mvf $f mashr; done

# ── eQTL context classification
for f in classify_eQTLs_and_genes.R classify_time_eQTLs.R select_rxt.R select_top_reQTLs.R; do mvf $f eQTL_context; done

# ── genotype × treatment interaction models (alternative reQTL test)
for f in gxe_interaction_chunk.R gxe_combine_and_analyze.R interaction_model_reqtl_combined.R submit_gxe_interaction.sh \
         submit_interaction_model.sh compare_int.R compare_int_mash.R; do mvf $f eQTL_interaction; done

# ── eQTL figures
for f in mashr_visualization.R reQTL_visualization.R; do mvf $f Figures/eQTL; done
mvf forest_plot.R Figures/eQTL                              # CHECK

# Old README → keep its text in the new README, then remove
[ -f READ.ME ] && git mv READ.ME notes_old_README.txt
rmdir scripts 2>/dev/null && echo "scripts/ now empty and removed" || { echo "Left in scripts/:"; ls scripts; }
