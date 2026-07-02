#!/bin/bash
################################################################################
# 01_tensorQTL.sh
# Purpose: Prepare covariate files and condition tables for iterative PCA analysis
# Date: 06/01/26
################################################################################

BASE="/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
TENSOR_DIR="${BASE}/tensor"
COV_BASE_DIR="${TENSOR_DIR}/covariates"

mkdir -p "${TENSOR_DIR}" "${COV_BASE_DIR}"

# Configuration
TIMEPOINTS=(6 24)
CONDITIONS=(MBP EtOH)
MAX_PCS=15
GENO_PCS="${BASE}/starter_files/genotype_pcs_tensorqtl.txt"
PC_DIR="${BASE}/starter_files/PCs"

################################################################################
# Sort and index BED files if needed
################################################################################

echo "Sorting and indexing BED files..."

for bed in "${BASE}/starter_files"/GxP-eQTL_*_int.bed.gz; do
  if [[ ! -f "$bed" ]]; then
    echo "No BED files found"
    exit 1
  fi
  
  fname=$(basename "${bed}")
  cond="${fname#GxP-eQTL_}"
  cond="${cond%_int.bed.gz}"
  
  sorted_bed="${BASE}/GxP-eQTL_${cond}_int.sorted.bed.gz"
  
  if [[ ! -s "$sorted_bed" ]]; then
    echo "Creating sorted BED for ${cond}..."
    (zcat "$bed" | head -1; zcat "$bed" | tail -n +2 | sort -k1,1 -k2,2n) | bgzip > "$sorted_bed"
    tabix -p bed "$sorted_bed"
  fi
done

################################################################################
# Create covariate files and condition tables for each PCA iteration
################################################################################

echo "Creating covariate files and condition tables..."

#for n_pc in $(seq 21 $MAX_PCS); do
#  if [[ $n_pc -eq 0 ]]; then
#    pc_label="PC0"
#  else
#    pc_label="PC1-${n_pc}"
#  fi
  
  n_pc=$MAX_PCS
  pc_label="PC1-${n_pc}"
  
  echo ""
  echo "=== Processing ${pc_label} ==="
  
  # Create directories for this iteration
  ITER_DIR="${TENSOR_DIR}/${pc_label}"
  COV_DIR="${COV_BASE_DIR}/${pc_label}"
  mkdir -p "${ITER_DIR}" "${COV_DIR}"
  
  # Create condition table for this iteration
  COND_TSV="${ITER_DIR}/tensorqtl_conditions.tsv"
  echo -e "condition\tbed\tcovariates\tchr" > "${COND_TSV}"
  
  # Process each condition-timepoint combination
for tp in "${TIMEPOINTS[@]}"; do
    for cond in "${CONDITIONS[@]}"; do
      
      echo "  Processing ${cond}_T${tp}..."
      
      BED_FILE="${BASE}/GxP-eQTL_${cond}_T${tp}_int.sorted.bed.gz"
      PC_FILE="${PC_DIR}/PC_${cond}_T${tp}.txt"
      
      if [[ ! -f "$BED_FILE" ]]; then
        echo "    WARNING: Missing BED file: $BED_FILE"
        continue
      fi
      
      if [[ ! -f "$PC_FILE" ]]; then
        echo "    WARNING: Missing PC file: $PC_FILE"
        continue
      fi
      
      COV_FILE="${COV_DIR}/covariates_${cond}_T${tp}.txt"
      
      # Create covariate file once per condition-timepoint
      Rscript - <<EOF
geno_pcs <- read.table("${GENO_PCS}", header = TRUE, sep = "\t", 
                       row.names = 1, check.names = FALSE)
pcs <- read.table("${PC_FILE}", header = TRUE, sep = "\t", 
                  row.names = 1, check.names = FALSE)
bed_samples <- system("zcat ${BED_FILE} | head -1 | cut -f5-", intern = TRUE)
bed_samples <- unlist(strsplit(bed_samples, "\t"))
geno_pcs_filt <- geno_pcs[1:3, bed_samples, drop = FALSE]
if ($n_pc == 0) {
  cov_combined <- geno_pcs_filt
} else {
  pcs_filt <- pcs[1:${n_pc}, bed_samples, drop = FALSE]
  cov_combined <- rbind(geno_pcs_filt, pcs_filt)
}
cov_out <- data.frame(id = rownames(cov_combined), cov_combined, check.names = FALSE)
write.table(cov_out, "${COV_FILE}", sep = "\t", quote = FALSE, row.names = FALSE)
cat("    Covariates:", nrow(cov_out), "x", ncol(cov_out) - 1, "\n")
EOF

      # Add one row per chromosome
      for chr in $(seq 1 22); do
        echo -e "${cond}_T${tp}_chr${chr}\t${BED_FILE}\t${COV_FILE}\t${chr}" >> "${COND_TSV}"
      done

    done
  done
  
  # Count conditions for this iteration
  N=$(( $(wc -l < "${COND_TSV}") - 1 ))
  echo "  Condition table: ${COND_TSV} (${N} conditions)"
  
  # Submit job array for this iteration
  if [[ $N -gt 0 ]]; then
    echo "  Submitting job array for ${pc_label}..."
    sbatch --array=1-"$N" --export=ALL,COND_TSV="${COND_TSV}",ITER_DIR="${ITER_DIR}",PC_LABEL="${pc_label}" scripts/02_tensorQTL.sbatch
  else
    echo "  WARNING: No conditions to process for ${pc_label}"
  fi
  
# done

echo ""
echo "=== Complete ==="
echo "Generated covariate files and submitted jobs for PCA iterations 0-${MAX_PCS}"