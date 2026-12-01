# _setup.R — sourced at the top of every chapter's setup chunk.
# Central place for libraries, paths, theme defaults and the master seed.

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
  library(emmeans)
  library(here)
})

# ---- paths ---------------------------------------------------------------
# here() anchors at LZ_figures/ (contains .here / LZ_figures.Rproj)
DATA_ROOT <- file.path(here(), "..", "data_for_paper")
IMG_ROOT  <- file.path(DATA_ROOT, "microscopy_used")
PROJ_OUT  <- file.path(here(), "output")

lz_data <- function(...) file.path(DATA_ROOT, ...)
lz_img  <- function(...) file.path(IMG_ROOT, ...)

# ---- helpers -------------------------------------------------------------
source(here("R", "theme_lz.R"))
source(here("R", "palettes.R"))
source(here("R", "stats_helpers.R"))
source(here("R", "image_panels.R"))
source(here("R", "model_metrics.R"))
source(here("R", "schematic_helpers.R"))

# ---- reproducibility -----------------------------------------------------
SEED <- 20251126L
set.seed(SEED)
theme_set(theme_lz_nature())

dir.create(file.path(PROJ_OUT, "figures", "knitr"),
           recursive = TRUE, showWarnings = FALSE)
knitr::opts_chunk$set(
  # relative to each chapter's render dir (figures/) — absolute Windows
  # paths get sanitised by quarto into a mangled "C-/..." tree
  fig.path = file.path("..", "output", "figures", "knitr") |>
    paste0("/"),
  dev = c("png", "pdf")
)
