# eQTL_mapping

| Script | Does |
|---|---|
| `Prep_genotypes.R` | Genotype preparation |
| `01_tensorQTL.sh`, `02_tensorQTL.sbatch` | tensorQTL cis-eQTL mapping per condition (15 expression PCs) |
| `tensor_combine_cis.sh`, `tensor_failed.sh` | Combine chunks / re-run failed jobs |
| `convert_parquet.py`, `combine_txt.py` | Convert / combine tensorQTL output |
| `tensorQTL_analysis.R` | Summaries of tensorQTL results |
| `QQ.R` | *(check: placement)* |
