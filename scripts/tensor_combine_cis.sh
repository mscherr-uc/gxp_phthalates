#!/usr/bin/env bash
################################################################################
# 03_combine_cis.sh
# Purpose: Combine per-chromosome tensorQTL cis output into one file per
#          condition-timepoint and PC iteration
# Date: 06/01/26
################################################################################

BASE="/rs/rs_grp_gxp/RNAseq_analysis/phthalates"
TENSOR_DIR="${BASE}/tensor_cis"
MAX_PCS=30

for n_pc in $(seq 0 $MAX_PCS); do
  if [[ $n_pc -eq 0 ]]; then
    pc_label="PC0"
  else
    pc_label="PC1-${n_pc}"
  fi

  ITER_DIR="${TENSOR_DIR}/${pc_label}"

  if [[ ! -d "$ITER_DIR" ]]; then
    echo "Skipping ${pc_label} — directory not found"
    continue
  fi

  echo "=== Combining ${pc_label} ==="

  # Get unique condition-timepoints from filenames (e.g. EtOH_T24)
  conditions=$(ls "${ITER_DIR}"/*.cis_qtl.txt.gz 2>/dev/null \
    | xargs -n1 basename \
    | sed 's/_chr[0-9]*_'"${pc_label}"'\.cis_qtl\.txt\.gz//' \
    | sort -u)

  if [[ -z "$conditions" ]]; then
    echo "  No .cis_qtl.txt.gz files found in ${ITER_DIR}, skipping"
    continue
  fi

  for cond in $conditions; do
    OUT="${ITER_DIR}/${cond}_cis.cis_qtl.txt.gz"

    if [[ -f "$OUT" ]]; then
      echo "  Already exists, skipping: $(basename $OUT)"
      continue
    fi

    echo "  Combining ${cond}..."

    # Collect all chr files in order
    chr_files=()
    for chr in $(seq 1 22); do
      f="${ITER_DIR}/${cond}_chr${chr}_${pc_label}.cis_qtl.txt.gz"
      if [[ -f "$f" ]]; then
        chr_files+=("$f")
      else
        echo "    WARNING: Missing chr${chr} for ${cond}"
      fi
    done

    if [[ ${#chr_files[@]} -eq 0 ]]; then
      echo "  No files found for ${cond}, skipping"
      continue
    fi

    # Write header once, then all data rows
    (
      zcat "${chr_files[0]}" | head -1
      for f in "${chr_files[@]}"; do
        zcat "$f" | tail -n +2
      done
    ) | bgzip > "$OUT"

    n=$(zcat "$OUT" | tail -n +2 | wc -l)
    echo "  Saved: $(basename $OUT) | ${#chr_files[@]} chrs | ${n} QTL rows"
  done

done

echo ""
echo "=== Done ==="