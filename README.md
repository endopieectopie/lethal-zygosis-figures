# Costs of immunity against plasmids are high and variable, driving a sparse distribution of defence systems in bacteria

Reproducible analysis code, figures and statistics for the manuscript —
a Quarto book that regenerates every figure from raw data.

## What this is

This repository contains a self-contained, reproducible analysis pipeline
for the lethal zygosis / plasmid-immunity manuscript. Every main and
supplementary figure is produced by documented, self-contained code —
including the figure panels that were originally composited by hand in
PowerPoint (microscopy images, schematics and assay diagrams are now
assembled programmatically with **cowplot**, **patchwork** and **magick**).

Best-practice conventions throughout:

- fixed random seed (`set.seed(20251126)`) and shared theme/palettes
- statistics quoted in text are computed inline, never hand-typed
- each chapter reads raw data, runs its own stats, and assembles panels
- rendered figures export automatically as PDF, 300-dpi PNG and
  600-dpi LZW TIFF

## Layout

```
LZ_figures/            the Quarto book (source of truth)
  _quarto.yml          book config — chapter list, theme, freeze
  index.qmd            landing page
  figures/             one .qmd chapter per figure:
                       fig1–fig5, figS1–figS11, model
  tables.qmd           tables chapter
  session.qmd          sessionInfo / reproducibility chapter
  R/                   shared helpers:
                       _setup.R        libraries, paths, seed, theme
                       theme_lz.R      shared ggplot theme
                       palettes.R      colour palettes
                       stats_helpers.R emmeans/Dunnett + sig brackets
                       image_panels.R  image prep, scale bars, save_fig()
                       schematic_helpers.R  cell/plasmid/pilus artwork
                       model.R         R port of the metacommunity model
                       make_s*.R       grid/header builders for SI panels
  assets/              raster artwork, css, graph data
  data_derived/        cached intermediates
  output/figures/      exported panel figures (pdf/png/tiff)
  _book/               rendered HTML book (gitignored)

data_for_paper/        raw input data + original standalone analysis
                       scripts, grouped by experiment:
                       1_RP4_controls, 2_wt_plm, 3_screenRM,
                       4_nat_isolates, 5_model, 5_opp_costs
```

## Build it

Requires R (>= 4.5) and Quarto (the copy bundled with RStudio works):

```bash
cd LZ_figures
quarto render                    # whole book -> _book/
quarto render figures/fig4.qmd   # single chapter
```

R packages: `tidyverse cowplot patchwork emmeans magick here MetBrewer
DescTools gggenes ragg svglite multcomp knitr rmarkdown`

Chapters use Quarto's `freeze: auto`, so only chapters whose code or
data changed are re-rendered.

## Data flow

`data_for_paper/` is the read-only raw input (plate-reader, microscopy
ROI, conjugation counts, genomic and model-sweep outputs). Figure 5 and
figS11 consume the published model sweep CSVs in `5_model/`; `R/model.R`
is a validated native-R port of the reference `model.py` for new sweeps.
Detection-limit floor: 500 cells/uL on transconjugant densities.
