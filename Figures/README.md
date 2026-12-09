# Figures

Scripts that draw panels from the results produced in the analysis folders. Each
saves panels individually via `save_fig()` under `FIG_DIR`.

## DEG/
| Script | Panels |
|---|---|
| `fig_GO_DEG_combined.R` | GO BP dot plot across the 8 temporal × direction gene sets (rrvgo selection, full-GO values) |
| `fig_GO_poster.R` | Poster version of selected GO terms |
| *(missing)* `fig_temporal_DEGs.R` | DEG counts / temporal categories — also builds `merged` |

## eQTL/
| Script | Panels |
|---|---|
| `fig_eQTL_main.R` | **Main eQTL figure**: schematic, shared vs context eGenes, Ctrl vs MBP scatter, time eQTLs, RxT trajectories, examples, DEG enrichment forest |
| `fig_RxT_temporal_DEG.R` | RxT × DEG temporal-category enrichment |
| `fig_eQTL_context_barplot.R`, `fig_eQTL_cartoon_examples.R` | Earlier context summaries |
| `plot_gene_genotype_boxplots.R` | Per-gene genotype boxplots (CPM, INT) |

## SMR/
| Script | Panels |
|---|---|
| `fig_SMR_paper_summary.R` | SMR genes per trait (context × DEG) + odds of SMR hit |
| `fig_SMR_PI_figures.R` | **Fig. 4/5 versions**: totals per trait, unique genes by category, per-trait enrichment forests, log2FC vs TWAS z, context modulation plots |
| `fig_SMR_calibration.R` | QQ plots / λ |
| `fig_SMR_directionality.R` | Direction-of-effect analyses (Findley et al. Fig. 4/6 analogues; paper-style Fig. 6) |
| `fig_SMR_direction_reference.R` | Baseline vs most-significant-condition TWAS reference comparison |
| `fig_SMR_upset.R` | Sharing across traits (DEGs, context eGenes) |
| `fig_SMR_DEG_enrichment.R`, `fig_SMR_hits_quickplots.R`, `fig_SMR_lfsr_summary.R`, `fig_SMR_hits_presentation.R` | Exploratory / presentation |

## SMR/example_genes/
| Script | Panels |
|---|---|
| `fig_example_gene_panels.R` | **Paper example panels** (locus zoom + risk-allele eQTL forest + DE forest), one per gene × trait |
| `plot_locus_zoom_SMR.R` | Original locus-zoom layout |
| `plot_forest_single_gene.R` | Wide eQTL / DE forest for one gene |

## INTACT_archive/
Figures from the earlier INTACT / fine-mapped TWAS analysis.
