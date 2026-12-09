# TODO — missing pieces and things to check

## 1. Missing scripts (add these)

| Needed | Where | Why |
|---|---|---|
| `00_config_and_load.R` | `config/` | Sourced by ~30 scripts. Defines `PATHS` (`mash_pm`, `mash_sd`, `mash_lfsr`, `intact_base`), `FIG_DIR`, `ID2NAME`, `save_fig()`, `NATURE_THEME`, `OI`, `COL_COND`, `COL_TEMPORAL`, `FIG_WIDTH`, `FONT_SIZE_PT`, `FONT_FAMILY`, `PANEL_LABEL` |
| DE mashr + temporal categories → `merged` (e.g. `fig_temporal_DEGs.R`) | `differential_expression/` (+ plots in `Figures/DEG/`) | `merged` is required by 16 scripts. Check whether `DEG_summary.R` already does this |
| rrvgo reduction → `GO_BP_all_rrvgo.txt` | `differential_expression/` | Input to `Figures/DEG/fig_GO_DEG_combined.R` |
| Alignment / counting | `preprocessing/` | Copy from `GxP-code/Generic`, `GxP-code/gxp1` |
| Script writing `eQTL_context_eQTLs.txt` | `eQTL_context/` | Probably `classify_eQTLs_and_genes.R` — confirm |
| INTACT / TORUS / fastENLOC / fine-mapped TWAS pipeline | `intact_archive/` | Only the figure scripts are here; add if it stays in the paper |

## 1b. Placement to confirm

`goldstandard_genes.R` (→ `differential_expression/`), `QQ.R` (→ `eQTL_mapping/`),
`forest_plot.R` (→ `Figures/eQTL/`) were placed by name only.

## 2. Corrections to check

- [ ] **Re-run `smr/run/run_SMR_lfsr_selection.R` once with all seven traits** in `STUDIES`
  (SBP, DBP, PP, VTE, DVT, thrombosis, CAD). Currently the BP and thrombosis/CAD runs
  are in separate files (`SMR_lfsr_results_all_BP.txt`, `SMR_lfsr_results_all.txt`,
  combined by hand into `SMR_lfsr_results_all_combined.txt`), and
  `SMR_lfsr_selected_SNPs.txt` only holds the last run's `gwas_status_*` columns.
- [ ] **Trait names**: `VTE` = GCST90399745 (Cell Genomics), `DVT` = GCST90480220
  (Science), `thrombosis` = GCST90480221 (VTE, Science). Consider renaming
  `thrombosis` → `VTE_SCI` (and `VTE` → `VTE_CG`) in the next full run.
- [ ] Raw GWAS files had a trailing space in their names (`"GCST90399745 .tsv.gz"`);
  confirm they were renamed, otherwise those traits run z-only.
- [ ] `run_SMR_lfsr_selection.R`: `OUT_DIR` is `INTACT/Response-SMR`; a full re-run
  overwrites the results files — keep a copy of the current ones.
- [ ] **SMR figure scripts now read `SMR_lfsr_results_all_combined.txt`** (falling back
  to `SMR_lfsr_results_all.txt`): `fig_SMR_calibration.R`, `fig_SMR_DEG_enrichment.R`,
  `fig_SMR_hits_quickplots.R`, `fig_SMR_hits_presentation.R`, `fig_SMR_lfsr_summary.R`,
  `run_SMR_GO.R`. Check each still filters to the intended traits.
- [ ] Old output folders `FIG_DIR/SMR_lfsr/` and `INTACT/SMR_lfsr/` were renamed to
  `Response-SMR` in all scripts — move or delete the old outputs so they aren't
  confused with current ones.
- [ ] Your local `directionality_fixed/` output folder (used for the paper Fig. 5/6
  tables) differs from the scripts' default `directionality/` — pick one and set
  `OUT_DIR` in `fig_SMR_directionality.R` accordingly.
- [ ] RxT trajectory counts in the text (opposite 92 / delayed 149 / transient 252;
  magnitude change 0) come from `Figures/eQTL/fig_eQTL_main.R`; older numbers
  (374/25/23/16) came from a different classification — keep one definition.
- [ ] `deg_mbp` (limma FDR) vs mashr LFSR DEG definitions: scripts using `deg_mbp`
  (`plot_gene_genotype_boxplots.R`, `eQTL_context_DEG_overlap.R`, two INTACT figure
  scripts) may not match the mashr DEG numbers in the paper.
- [ ] `Figures/SMR/fig_SMR_PI_figures.R` plots 3–4: the Group 1/3 vs 2/4 split is
  determined by the instrument's selection condition (see the script header) —
  state this in the methods.

## 3. Possible clean-ups

- `Figures/SMR/fig_SMR_hits_presentation.R` and `fig_SMR_lfsr_summary.R` are
  exploratory / presentation versions; the paper versions are
  `fig_SMR_paper_summary.R` and `fig_SMR_PI_figures.R`. Move to an `exploratory/`
  subfolder or delete.
- `Figures/SMR/fig_SMR_directionality.R` contains several superseded Fig. 6
  variants (control-reference, hollow-point, Keaton); the paper version is the
  paper-style section. Could be split.
- Several scripts hard-code `/rs/rs_grp_gxp/...` paths at the top; moving them into
  `config/00_config_and_load.R` (`PATHS$smr_dir`, `PATHS$gwas_dir`) would make the
  repository portable.
