# Preface {.unnumbered}

This book reproduces all figures for the lethal zygosis manuscript from the
raw data in `data_for_paper/`. Each chapter is self-contained: data loading,
tidying, statistics and panel assembly for one figure, ending in a
`cowplot`-assembled figure exported as PDF + PNG (300 dpi) + TIFF (600 dpi,
LZW) to `output/figures/`.

## Conventions

- **Seed**: `set.seed(20251126)` is set once in `R/_setup.R`, sourced by
  every chapter. Any chunk introducing resampling should re-set it locally
  and note why.
- **Stats**: models are fit with `lm()`/`aov()`, post-hoc contrasts with
  `emmeans` (Tukey unless stated), Dunnett tests where a single control
  group is referenced. Reported statistics in captions/results text are
  computed inline — never hand-typed.
- **Microscopy panels**: `.tif` frames from `microscopy_used/` are embedded
  programmatically via `magick` + `cowplot::draw_image()` (see
  `R/image_panels.R`), replacing the previous PowerPoint step.
- **Detection limits**: transconjugant densities are floored at
  500 cells/µL where noted (1 colony = 1000 CFU, half-colony assumption).

## Rebuilding

```bash
quarto render                 # whole book (freeze: auto skips unchanged)
quarto render figures/fig1.qmd  # one chapter while troubleshooting
```

Dependencies: see `session.qmd` for `sessionInfo()` of the build
environment. Package restoration script: `R/install_deps.R`.

## Chapter status

| Chapter | Manuscript item | Source data | Status |
|---|---|---|---|
| fig1 | Fig 1 — RP4/EcoRV lethal zygosis | `1_RP4_controls/` | stub |
| fig2 | Fig 2 — plasmid panel transfer/defence | `2_wt_plm/` | stub |
| fig3 | Fig 3 — RM × plasmid screen | `3_screenRM/` | stub |
| fig4 | Fig 4 — natural isolates | `4_nat_isolates/` | stub |
| fig5 | Fig 5 — metacommunity model | *reimplemented in R* | stub |
| figS1–S11 | SI figures | various | stub |
