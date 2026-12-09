# config

**Missing — add `00_config_and_load.R` here.** It is sourced at the start of almost
every script and must define:

- `PATHS` — at least `mash_pm`, `mash_sd`, `mash_lfsr` (mashr eQTL posteriors) and `intact_base`
- `FIG_DIR` — figure output root
- `ID2NAME` — named vector, Ensembl gene ID (no version) → gene symbol
- `save_fig(plot, name, width, height, dir)` — writes SVG/PNG
- Style: `NATURE_THEME`, `OI` (Okabe–Ito palette), `COL_COND`, `COL_TEMPORAL`,
  `FIG_WIDTH`, `FONT_SIZE_PT`, `FONT_FAMILY`, `PANEL_LABEL`
