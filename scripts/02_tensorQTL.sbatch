#!/usr/bin/env bash
#SBATCH -J tQTL_cis
#SBATCH -q express
#SBATCH -n 4
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH -o %x.%A_%a.out
#SBATCH -e %x.%A_%a.err

set -euo pipefail

################################################################################
# 02_tensorQTL.sbatch
# Purpose: Run tensorQTL cis-eQTL analysis for one condition
# Date: 06/01/26
################################################################################

## SET USER PATHS
BASE="/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
PLINK_PREFIX="${BASE}/starter_files/GxP-eQTL_DNA_genotypes_filtered_SNPs_noChr"

# These are passed via --export from 01_tensorQTL.sh:
# COND_TSV - path to condition table for this PCA iteration
# ITER_DIR - output directory for this PCA iteration
# PC_LABEL - label for this iteration (e.g., PC0, PC1-5, etc.)

## LOAD ENVIRONMENT
module purge
module load plink/2.0
module load gnu7/7.3.0
source /wsu/el7/pre-compiled/python/3.7/etc/profile.d/conda.sh
conda activate tensorqtl_p3.11_env
export LD_LIBRARY_PATH=/wsu/el7/groups/piquelab/R/4.3.2/lib64/R/lib:$LD_LIBRARY_PATH

python3 -m tensorqtl --help >/dev/null 2>&1 || { echo "tensorQTL not on PATH"; exit 1; }

## ARRAYED TASK
line=$(awk -v n="${SLURM_ARRAY_TASK_ID}" 'NR==1{next} NR==n+1{print; exit}' "${COND_TSV}") || true

if [[ -z "${line:-}" ]]; then
  echo "No line for task ${SLURM_ARRAY_TASK_ID} in ${COND_TSV}" >&2
  exit 0
fi

IFS=$'\t' read -r CONDITION PHENO_BED COV_FILE CHR <<< "${line}"
#IFS=$'\t' read -r CONDITION PHENO_BED COV_FILE <<< "${line}"


## OUTPUTS
OUT_PREFIX="${CONDITION}_${PC_LABEL}"

echo "[$(date)] Starting tensorQTL cis for ${PC_LABEL}"
echo "PCA iteration: ${PC_LABEL}"
echo "Condition    : ${CONDITION}"
echo "Chromosome   : ${CHR}"
echo "Genotypes    : ${PLINK_PREFIX}.[pgen|pvar|psam]"
echo "Phenotypes   : ${PHENO_BED}"
echo "Covariates   : ${COV_FILE}"
echo "Out dir      : ${ITER_DIR}"
echo "Out prefix   : ${OUT_PREFIX}"

# Filter BED to chromosome
CHR=$(echo "${CHR}" | tr -d '[:space:]')
CHR_BED="${ITER_DIR}/${CONDITION}_chr${CHR}.bed.gz"
(zcat "${PHENO_BED}" | grep "^#"; zcat "${PHENO_BED}" | grep -v "^#" | awk -v chr="${CHR}" '$1 == chr') | bgzip > "${CHR_BED}"
tabix -p bed "${CHR_BED}"

## RUN
python3 -m tensorqtl \
  "${PLINK_PREFIX}" \
  "${CHR_BED}" \
  "${OUT_PREFIX}" \
  --covariates "${COV_FILE}" \
  --mode cis \
  --window 100000 \
  -o "${ITER_DIR}"