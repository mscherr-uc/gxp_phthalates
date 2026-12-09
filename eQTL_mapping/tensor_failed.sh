#!/bin/bash
################################################################################
# resubmit_failed.sh
# Purpose: Resubmit the 15 incomplete tensorQTL runs
# Date: 06/03/26
################################################################################

BASE="/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
TENSOR_DIR="${BASE}/tensor_cis"

# Hardcoded failed runs: (PC_LABEL, CONDITION)
declare -A fails
fails["PC1-3"]="EtOH_T6_chr21"
fails["PC1-5"]="EtOH_T6_chr21"
fails["PC1-6"]="EtOH_T6_chr21 MBP_T24_chr18"
fails["PC1-8"]="EtOH_T24_chr21"
fails["PC1-10"]="EtOH_T24_chr21"
fails["PC1-11"]="EtOH_T24_chr21"
fails["PC1-12"]="EtOH_T24_chr21"
fails["PC1-13"]="EtOH_T24_chr21"
fails["PC1-14"]="EtOH_T24_chr21"
fails["PC1-15"]="MBP_T24_chr21"
fails["PC1-21"]="EtOH_T6_chr21"
fails["PC1-22"]="EtOH_T6_chr21"
fails["PC1-23"]="EtOH_T6_chr21"
fails["PC1-30"]="MBP_T24_chr13"
# Note: PC1-6 has two failures, handled by space-separated values above

echo "=== Resubmitting 15 failed tensorQTL runs ==="
echo ""

for pc_label in "${!fails[@]}"; do
    ITER_DIR="${TENSOR_DIR}/${pc_label}"
    COND_TSV="${ITER_DIR}/tensorqtl_conditions.tsv"

    if [[ ! -f "$COND_TSV" ]]; then
        echo "ERROR: Missing condition table for ${pc_label}: $COND_TSV"
        continue
    fi

    for condition in ${fails[$pc_label]}; do
        # Find the line number of this condition in the TSV (accounting for header)
        line=$(grep -n "^${condition}" "$COND_TSV" | cut -d: -f1)

        if [[ -z "$line" ]]; then
            echo "ERROR: Could not find '${condition}' in $COND_TSV"
            continue
        fi

        # Subtract 1 for header to get array index
        array_idx=$(( line - 1 ))

        echo "Submitting: ${pc_label} | ${condition} | array index ${array_idx}"
        sbatch --array=${array_idx} \
               --constraint=avx2 \
               --export=ALL,COND_TSV="${COND_TSV}",ITER_DIR="${ITER_DIR}",PC_LABEL="${pc_label}" \
               scripts/02_tensorQTL.sbatch
    done
done

echo ""
echo "=== Done ==="