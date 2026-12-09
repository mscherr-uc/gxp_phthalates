# eQTL_interaction

Genotype × treatment interaction models (linear-model reQTL test), an alternative
to the mashr-based response classification.

| Script | Does |
|---|---|
| `gxe_interaction_chunk.R`, `submit_gxe_interaction.sh` | Chunked G×E model |
| `gxe_combine_and_analyze.R` | Combine and summarise |
| `interaction_model_reqtl_combined.R`, `submit_interaction_model.sh` | Interaction model on reQTLs |
| `compare_int.R`, `compare_int_mash.R` | Compare interaction results with each other / with mashr |
