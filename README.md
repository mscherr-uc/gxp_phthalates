# gxp_phthalates

Gene × environment analysis of the endothelial response to the phthalate
metabolite **MBP** (mono-n-butyl phthalate). HUVECs from 103 genotyped donors
were treated with MBP or vehicle (EtOH) and profiled by RNA-seq at 6 and 24 h.
The pipeline identifies MBP-responsive genes, maps cis-eQTLs in each
treatment × timepoint condition, models effects jointly with mashr to find
context-dependent eQTLs (response, time, RxT), and links them to blood pressure,
venous thromboembolism and coronary artery disease by SMR.

> Working repository. Scripts are being consolidated here before moving to the
> lab repository. See **[TODO.md](TODO.md)** for missing pieces and known issues.

## Layout

Analysis folders hold the scripts that produce results; `Figures/` mirrors them
with the scripts that draw panels from those results.

| Folder | Contents |
|---|---|
| `config/` | Shared paths, colours, theme and loaders (`00_config_and_load.R`) — sourced by almost every script |
| `preprocessing/` | Alignment, QC and read counting |
| `differential_expression/` | limma-voom + mashr DE, temporal categories, GO enrichment |
| `eQTL_mapping/` | tensorQTL cis-eQTL mapping per condition |
| `mashr/` | Joint modelling of eQTL effects across the four conditions |
| `eQTL_interaction/` | Genotype × treatment interaction models (alternative reQTL test) |
| `eQTL_context/` | Context eQTL / eGene classification and summaries (response, time, RxT) |
| `smr/gwas_prep/` | Harmonising GWAS summary statistics for SMR |
| `smr/run/` | Instrument selection (mashr LFSR) and SMR for all traits; per-gene direction table |
| `smr/downstream/` | Gene-level follow-up: shared genes, concordant genes, GO of SMR subsets |
| `intact_archive/` | Earlier fine-mapping / INTACT pipeline (superseded by `smr/`) |
| `Figures/DEG/` | DEG and GO figures |
| `Figures/eQTL/` | eQTL context figures (main eQTL figure, RxT trajectories, examples) |
| `Figures/SMR/` | SMR summary, calibration, enrichment and direction-of-effect figures |
| `Figures/SMR/example_genes/` | Locus zooms and per-gene forest panels |
| `Figures/INTACT_archive/` | Figures from the earlier INTACT analysis |

## Run order

```
config/00_config_and_load.R           # every session
differential_expression/…            # creates `merged` (DE results + temporal category)
eQTL_mapping/ → mashr/                # mashr posteriors (PATHS$mash_pm / mash_sd / mash_lfsr)
eQTL_context/                         # context classification summaries
smr/gwas_prep/ → smr/run/ → smr/downstream/
Figures/…                             # any order once the inputs above exist
```

## Key definitions (used throughout)

| Term | Definition |
|---|---|
| DEG | mashr local false sign rate (LFSR) < 0.05 at 6 h or 24 h |
| Significant eQTL | LFSR < 0.05 in ≥ 1 condition (Ctrl/MBP × 6 h/24 h) |
| Response eQTL | significant at a timepoint & \|β_MBP − β_Ctrl\| ≥ 0.3 at that timepoint |
| Time eQTL | significant & \|β_24h − β_6h\| ≥ 0.3 within a treatment |
| RxT eQTL | significant, not shared at either timepoint, \|Δ6h − Δ24h\| > 0.5 |
| Context eGene | ≥ 1 response eQTL (includes all RxT eGenes) |
| SMR instrument | one per eGene: RxT eQTL (RxT eGenes) → response eQTL (response eGenes) → any eQTL; smallest LFSR; eQTL data only |
| SMR hit | Wald test, Bonferroni (or BH) p < 0.05 within trait |
| TWAS direction | sign(z_GWAS) × sign(eQTL effect in the instrument's most significant condition), both per ALT allele |

## Data locations (HPC)

Results live under `/rs/rs_grp_gxp/RNAseq_analysis/phthalates/` — key folders:
`mash_results/`, `INTACT/gwas/` (harmonised GWAS), `INTACT/Response-SMR/` (SMR
results), `figures/` (`FIG_DIR`). Paths are set in `config/00_config_and_load.R`
(`PATHS`, `FIG_DIR`) or at the top of each script.
