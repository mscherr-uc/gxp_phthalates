#!/bin/bash
################################################################################
# submit_gxe_interaction.sh
# Submit GxE interaction model jobs for both SNP selection strategies
# and both timepoints.
#
# Usage: bash submit_gxe_interaction.sh
#
# Submits:
#   - NCHUNKS chunk jobs per strategy x timepoint combination (4 arrays)
#   - 1 combine + analyze job per combination, depending on all chunks
################################################################################

SCRIPT_DIR="/rs/rs_grp_gxp/RNAseq_analysis/phthalates/scripts"
LOG_DIR="/rs/rs_grp_gxp/RNAseq_analysis/phthalates/GxE_interaction/logs"
NCHUNKS=50

mkdir -p "${LOG_DIR}"

echo "=== Submitting GxE interaction pipeline ==="
echo "Chunks per analysis: ${NCHUNKS}"
echo ""

for STRATEGY in daps tensor; do
  for TP in 6 24; do

    LABEL="${STRATEGY}_T${TP}"
    echo "--- ${LABEL} ---"

    CHUNK_JOB_IDS=()

    for CHUNK in $(seq 1 ${NCHUNKS}); do
      JID=$(sbatch \
        -q primary \
        --job-name="gxe_${LABEL}_c${CHUNK}" \
        -N 1-1 -n 1 \
        --mem=32G \
        --time=2:00:00 \
        --constraint=avx2 \
        --output="${LOG_DIR}/slurm_${LABEL}_chunk${CHUNK}.out" \
        --parsable \
        --wrap="module purge && module load gnu9/9.1.0 htslib/1.19 bcftools/1.19 R/4.5.1 && \
          Rscript ${SCRIPT_DIR}/gxe_interaction_chunk.R \
          ${STRATEGY} ${TP} ${CHUNK} ${NCHUNKS}")

      CHUNK_JOB_IDS+=($JID)

      if (( CHUNK % 10 == 0 )); then
        echo "  Submitted ${CHUNK}/${NCHUNKS} chunks"
      fi
      sleep 0.1
    done

    CHUNK_DEPS=$(IFS=:; echo "${CHUNK_JOB_IDS[*]}")
    echo "  All ${NCHUNKS} chunk jobs submitted"

    # Combine + analyze job — depends on all chunks
    COMBINE_JID=$(sbatch \
      -q primary \
      --job-name="gxe_combine_${LABEL}" \
      -N 1-1 -n 2 \
      --mem=32G \
      --time=1:00:00 \
      --constraint=avx2 \
      --output="${LOG_DIR}/slurm_combine_${LABEL}.out" \
      --dependency=afterok:${CHUNK_DEPS} \
      --parsable \
      --wrap="module purge && module load gnu9/9.1.0 htslib/1.19 bcftools/1.19 R/4.5.1 && \
        Rscript ${SCRIPT_DIR}/gxe_combine_and_analyze.R \
        ${STRATEGY} ${TP} ${NCHUNKS}")

    echo "  Combine job ID: ${COMBINE_JID}"
    echo ""

  done
done

echo "All jobs submitted."
echo "Monitor: squeue -u \$USER | grep gxe"
echo "Logs:    ${LOG_DIR}/"
echo ""
echo "Expected outputs:"
for STRATEGY in daps tensor; do
  for TP in 6 24; do
    echo "  /rs/rs_grp_gxp/RNAseq_analysis/phthalates/GxE_interaction/${STRATEGY}_T${TP}/"
  done
done