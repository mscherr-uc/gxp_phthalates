# smr

SMR with **one LFSR-selected instrument per eGene** (no fine-mapping), tested
against blood pressure (SBP, DBP, PP), VTE, DVT and CAD GWAS.

## gwas_prep/ — harmonise each GWAS once

| Script | Use for |
|---|---|
| `prep_gwas_for_SMR.R` | GWAS Catalog files (raw hg19 or harmonised hg38; OR → log-OR; SE from CI or p) |
| `prep_gambit_gwas_for_SMR.R` | GAMBIT / GTEx-harmonised files (used for CAD, CARDIoGRAMplusC4D) |
| `prep_imputed_gwas_for_SMR.R` | Old-pipeline imputed files (not used for the final CAD run) |
| `check_allele_harmonization.R` | Allele-orientation / frequency checks |

Each writes `INTACT/gwas/<TRAIT>_source_hg38.txt.gz` (id = chr:pos:EFFECT:OTHER,
z per effect allele) and, where available, `<ACC>.tsv.gz` with beta / SE.

## run/

| Script | Does | Output (`INTACT/Response-SMR/`) |
|---|---|---|
| `run_SMR_lfsr_selection.R` | Instrument selection + SMR for every trait in `STUDIES` | `SMR_lfsr_selected_SNPs.txt`, `SMR_lfsr_results_all.txt`, summaries |
| `save_SMR_directionality_table.R` | One row per eGene: alleles, GWAS z per trait, eQTL β/LFSR per condition, Δ, DE log2FC | `SMR_eGene_directionality_table.txt` |

## downstream/

| Script | Does |
|---|---|
| `find_shared_SMR_genes.R` | DEG / context SMR hits shared within thrombosis/CAD or across BP and thrombosis/CAD |
| `find_BP_concordant_genes.R` | Genes where MBP and the risk allele both shift expression toward higher BP |
| `run_SMR_GO.R` | GO enrichment of DEG / context SMR subsets |

Run order: `gwas_prep` (once per GWAS) → `run_SMR_lfsr_selection.R` →
`save_SMR_directionality_table.R` (needs `merged`) → `downstream/` and `Figures/SMR/`.
