#!/usr/bin/env bash
################################################################################
# mashr_pipeline.sh
# Run mashr pipeline: prep all conditions together, fit model, compute
# posteriors in chunks, then combine
################################################################################

BASE_DIR="/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
MASH_DIR="${BASE_DIR}/mash_results"
NCHUNKS=500

echo "=== Starting Mash Pipeline ==="
echo "Base directory: ${BASE_DIR}"
echo ""

################################################################################
# Step 1: Prep data for all conditions combined
################################################################################

echo "=== Step 1: Submitting data prep job ==="

prep_job_id=$(sbatch -q highmem -N1 -n1 --mem=256G -t 24:00:00 \
  --job-name=mashr_prep \
  --parsable \
  --wrap="module purge && module load R && Rscript ${BASE_DIR}/scripts/mashr_prep.R")

echo "Prep job ID: ${prep_job_id}"
echo ""

################################################################################
# Step 2: Fit model (depends on prep completing)
################################################################################

echo "=== Step 2: Submitting model fitting job ==="

fit_job_id=$(sbatch -q highmem -N1 -n20 --mem=256G -t 24:00:00 \
  --job-name=mashr_fit \
  --dependency=afterok:${prep_job_id} \
  --parsable \
  --wrap="module purge && module load R && cd ${MASH_DIR} && Rscript ${BASE_DIR}/scripts/mashr_fit_model.R 10")

echo "Fit job ID: ${fit_job_id}"
echo ""

################################################################################
# Step 3: Compute posteriors in chunks (depends on fit completing)
################################################################################

echo "=== Step 3: Submitting posterior computation jobs ==="

chunk_job_ids=()

for i in $(seq 1 ${NCHUNKS}); do
  job_id=$(sbatch -q express -N1 -n1 --mem=24G -t 2:00:00 \
    --job-name=mashr_chunk_${i} \
    --parsable \
    --constraint=avx2 \
    --wrap="module purge && module load R && cd ${MASH_DIR} && Rscript ${BASE_DIR}/scripts/mashr_compute_posterior_chunks.R ${i} ${NCHUNKS}")

  chunk_job_ids+=($job_id)

  if (( i % 50 == 0 )); then
    echo "  Submitted ${i}/${NCHUNKS} chunks"
  fi

  sleep 0.1
done

chunk_deps=$(IFS=:; echo "${chunk_job_ids[*]}")
echo "All ${NCHUNKS} chunk jobs submitted"
echo ""

################################################################################
# Step 4: Combine chunks (depends on all chunks completing)
################################################################################

echo "=== Step 4: Submitting combine job ==="

combine_job_id=$(sbatch -q primary -N1 -n1 --mem=32G -t 04:00:00 \
  --job-name=mashr_combine \
  --dependency=afterok:${chunk_deps} \
  --parsable \
  --wrap="module purge && module load R && cd ${MASH_DIR} && Rscript ${BASE_DIR}/scripts/mashr_combine_chunks.R ${NCHUNKS}")

echo "Combine job ID: ${combine_job_id}"
echo ""

################################################################################
# Summary
################################################################################

echo "==================================================================="
echo "All jobs submitted!"
echo "==================================================================="
echo ""
echo "Pipeline structure:"
echo "  Step 1: Data prep        (1 job)"
echo "  Step 2: Model fitting    (1 job,          depends on Step 1)"
echo "  Step 3: Posteriors       (${NCHUNKS} jobs, depends on Step 2)"
echo "  Step 4: Combine results  (1 job,          depends on Step 3)"
echo ""
echo "Job IDs:"
echo "  Prep   : ${prep_job_id}"
echo "  Fit    : ${fit_job_id}"
echo "  Chunks : ${chunk_job_ids[0]}...${chunk_job_ids[-1]}"
echo "  Combine: ${combine_job_id}"
echo ""
echo "Monitor progress:"
echo "  squeue -u $USER"
echo "  squeue -u $USER | grep mashr"
echo ""
echo "Output directory: ${MASH_DIR}"
echo "==================================================================="