#!/bin/bash
pair=$1
tp=$2
nchunks=$3
base_dir=$4

chunk_job_ids=()

for i in $(seq 1 $nchunks); do
  job_id=$(sbatch -q express -N1 -n1 --mem=10G -t 1000 \
    --job-name=chunk_${i}_${pair}_T${tp} \
    --parsable \
    --wrap="module purge && module load R && cd ${base_dir}/mash_results_1Mb_pairs/${pair}_T${tp} && Rscript ${base_dir}/mashr_compute_posterior_chunks.R ${i} ${nchunks}")
  
  chunk_job_ids+=($job_id)
  
  # Print progress every 50 chunks
  if (( i % 50 == 0 )); then
    echo "  Submitted ${i}/${nchunks} chunks for ${pair} T${tp}"
  fi
  
  sleep 0.1
done

# Save chunk job IDs for this pair-timepoint
chunk_deps=$(IFS=:; echo "${chunk_job_ids[*]}")
echo "${pair}_T${tp}:${chunk_deps}" >> ${base_dir}/chunk_job_ids.txt
