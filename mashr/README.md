# mashr (eQTL)

Joint model of eQTL effects across Ctrl/MBP × 6 h/24 h.

| Order | Script |
|---|---|
| 0 | `check_mash_requirements.R` |
| 1 | `mashr_prep.R` |
| 2 | `mashr_fit_model.R` |
| 3 | `mashr_compute_posterior_chunks.R` (`submit_posterior_chunks.sh`) |
| 4 | `mashr_combine_chunks.R`, `save_mash_rds.R` |
| — | `run_mash_pipeline.sh` (wrapper) |
| checks | `mashr_posterior_samples.R`, `submit_posterior_validation.sh`, `mashr_posterior_analyze.R`, `check_mashr_enrichment.R`, `compare_mash.R` |

Outputs used downstream (`PATHS` in config): `mash_pm`, `mash_sd`, `mash_lfsr`
(rows `ENSG…_chr:pos:ref:alt`; columns `EtOH_T6`, `MBP_T6`, `EtOH_T24`, `MBP_T24`).
