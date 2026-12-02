# LZ_figures — reproducible figure book

Quarto book reproducing all manuscript figures from `../data_for_paper/`.

## Render

```bash
# Quarto CLI (no standalone install; use RStudio's bundled binary)
QUARTO="/c/Users/dracm/AppData/Local/Programs/RStudio/resources/app/bin/quarto/bin/quarto.exe"

"$QUARTO" render                    # whole book -> _book/ (freeze: auto)
"$QUARTO" render figures/fig1.qmd   # single chapter
```

In RStudio: open `LZ_figures` as a project, use the Build/Render pane.

## Environment

- R 4.6.2 at `C:\Program Files\R\R-4.6.2\bin\Rscript.exe` (4.6.1 still present; remove manually if wanted)
- Packages install to user lib `~/AppData/Local/R/win-library/4.6`
- Required pkgs: tidyverse, cowplot, emmeans, magick, here, MetBrewer,
  DescTools, gggenes, patchwork, ragg, svglite, multcomp (+ knitr/rmarkdown)

## Conventions

- `R/_setup.R` sourced by every chapter's setup chunk — libraries, paths
  (`lz_data()`, `lz_img()`, `PROJ_OUT`), `theme_set(theme_lz())`,
  `set.seed(20251126)`.
- `R/theme_lz.R` — shared ggplot theme (theme_bw, 10pt, no minor grid).
- `R/palettes.R` — `c9Palette`, `recipient_cols`, `rm_fills()`, `fluo_cols`.
- `R/stats_helpers.R` — `emmeans_pairs()`, `sig_brackets()`,
  `sig_bracket_geoms()`, `p_to_label()`.
- `R/image_panels.R` — `prep_image()`, `merge_channels()`, `image_panel()`
  (scale bars), `save_fig()` -> pdf + png 300dpi + tiff 600dpi LZW.
- `R/model.R` — R port of the metacommunity model (EvoEpiLab/
  defence-diversity `model.py`). `steady_state_profile()`,
  `run_sweep()`, `row_cost_matrix()`. Exploratory only — figures read
  the published CSVs.
- Per chapter: data → configure → stats → one chunk per plot → cowplot
  assembly. Knit panel figures land in `output/figures/knitr/`.
- Stats reported in prose must be inline-computed (`r ` expressions),
  never hand-typed.
- Detection limit floor: 500 cells/uL on transconjugant densities.

## Data

Raw data stays in `../data_for_paper/` (read-only input). Figure 5 /
figS11 read the published model sweep CSVs from
`../data_for_paper/5_model/` (which also mirrors the reference
`model.py`/`metrics.py` from EvoEpiLab/defence-diversity). The
native-R port for new sweeps is `R/model.R`, documented and validated
in `figures/model.qmd`.
