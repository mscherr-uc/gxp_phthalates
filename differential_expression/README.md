# differential_expression

| Script | Does |
|---|---|
| `Filter_expression.R` | Expression filtering (CPM ≥ 0.1 in ≥ 20% of samples) |
| `Limma.R` | limma-voom MBP vs vehicle at 6 h and 24 h |
| `Limma_permutations.R` | Permutation calibration of the limma model |
| `DEG_summary.R` | DEG counts / summaries |
| `GO_ORA.R`, `GO_time.R` | GO over-representation per temporal category × direction |
| `compare_logFC.R` | Compare log2FC across timepoints / methods |
| `goldstandard_genes.R` | *(check: placement)* |

**Missing:** the step that runs **mashr on the DE estimates**, assigns **temporal
categories** and builds the `merged` table used across the repository
(`gene_clean`, `pm_T6`, `sd_T6`, `lfsr_T6`, `pm_T24`, `sd_T24`, `lfsr_T24`,
`temporal_class`), and the **rrvgo** reduction that writes `GO_BP_all_rrvgo.txt`.
DEGs throughout the repository: mashr LFSR < 0.05 at 6 h or 24 h.
