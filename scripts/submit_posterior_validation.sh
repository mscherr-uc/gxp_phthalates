#!/bin/bash
################################################################################
# submit_posterior_validation.sh
# Submit posterior sampling job, then analysis + visualization as dependencies
#
# Usage: bash submit_posterior_validation.sh
################################################################################

BASE_DIR="/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
SCRIPT_DIR="${BASE_DIR}/scripts"
LOG_DIR="${BASE_DIR}/mash_results/posterior_validation/logs"
mkdir -p "${LOG_DIR}"

echo "=== Submitting posterior validation pipeline ==="
echo ""

###############################################################################
# Step 1: Compute posterior samples (memory-intensive, ~2-4hr)
###############################################################################

SAMPLE_JOB=$(sbatch \
  -q primary \
  --job-name=mash_posterior_samples \
  -N 1-1 -n 4 \
  --mem=120G \
  --time=6:00:00 \
  --output="${LOG_DIR}/slurm_posterior_samples.out" \
  --parsable \
  --wrap="module purge && module load R && Rscript ${SCRIPT_DIR}/mashr_posterior_samples.R")

echo "Posterior sampling job ID: ${SAMPLE_JOB}"

###############################################################################
# Step 2: Analysis + visualization (depends on Step 1)
###############################################################################

ANALYZE_JOB=$(sbatch \
  -q primary \
  --job-name=mash_posterior_analyze \
  -N 1-1 -n 2 \
  --mem=64G \
  --time=2:00:00 \
  --output="${LOG_DIR}/slurm_posterior_analyze.out" \
  --dependency=afterok:${SAMPLE_JOB} \
  --parsable \
  --wrap="module purge && module load R && Rscript ${SCRIPT_DIR}/mashr_posterior_analyze.R")

echo "Analysis job ID: ${ANALYZE_JOB}"
echo ""
echo "Monitor: squeue -u \$USER | grep mash_post"
echo "Logs:    ${LOG_DIR}/"