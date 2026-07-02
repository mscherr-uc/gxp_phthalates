#!/bin/bash
################################################################################
# submit_interaction_model.sh
# Submit all 6 interaction model jobs as independent sbatch jobs.
# Each job: one strategy (daps/tensor) x one timepoint (6/24/pooled)
#
# Usage: bash submit_interaction_model.sh
#
# Outputs all results to:
#   /rs/rs_grp_gxp/RNAseq_analysis/phthalates/interaction_model/
################################################################################

SCRIPT="/rs/rs_grp_gxp/RNAseq_analysis/phthalates/scripts/interaction_model_reqtl_combined.R"
LOGDIR="/rs/rs_grp_gxp/RNAseq_analysis/phthalates/interaction_model/logs"
NCORES=8
MEM="64G"
TIME="4:00:00"

mkdir -p "${LOGDIR}"

for STRATEGY in daps tensor; do
  for TP in 6 24 pooled; do

    JOB_NAME="interact_${STRATEGY}_${TP}"

    sbatch \
      -q primary \
      --job-name="${JOB_NAME}" \
      -N 1-1 -n "${NCORES}" \
      --mem="${MEM}" \
      --time="${TIME}" \
      --output="${LOGDIR}/slurm_${JOB_NAME}.out" \
      --wrap="Rscript ${SCRIPT} ${STRATEGY} ${TP} ${NCORES}"

    echo "Submitted: ${JOB_NAME}"
    sleep 0.3
  done
done

echo ""
echo "All 6 jobs submitted."
echo "Monitor: squeue -u \$USER | grep interact"
echo "Logs:    ${LOGDIR}/"
echo ""
echo "Expected outputs in: /rs/rs_grp_gxp/RNAseq_analysis/phthalates/interaction_model/"
echo "  interaction_results_daps_T6.txt.gz"
echo "  interaction_results_daps_T24.txt.gz"
echo "  interaction_results_daps_pooled.txt.gz"
echo "  interaction_results_tensor_T6.txt.gz"
echo "  interaction_results_tensor_T24.txt.gz"
echo "  interaction_results_tensor_pooled.txt.gz"