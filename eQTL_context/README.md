# eQTL_context

Context-dependent eQTLs from the mashr posteriors (definitions in the root README).

| Script | Does |
|---|---|
| `classify_eQTLs_and_genes.R` | Response / shared classification of eQTLs and eGenes |
| `classify_time_eQTLs.R` | Time eQTLs |
| `select_rxt.R` | RxT eQTLs / eGenes |
| `select_top_reQTLs.R` | Top response eQTL per gene |
| `summarize_RxT_deltas.R` | One lead RxT eQTL per RxT eGene; Δ6 h / Δ24 h summaries |
| `eQTL_context_DEG_overlap.R` | Overlap of context eGenes with DEGs |

**Check:** which script writes `eQTL_context_eQTLs.txt` (read by several figure
scripts), and that the thresholds match the root README. The main eQTL figure
(`Figures/eQTL/fig_eQTL_main.R`) re-derives the classes with those thresholds.
