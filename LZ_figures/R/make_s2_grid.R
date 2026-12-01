.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
setwd(here::here())
# Build assets/s2_grid.png — composite for Fig S2A.
# Layout follows data_for_paper/figs_assembly/FigS2.pptx:
#   header: supplied schematic (marked recipients top, donor cells bottom)
#           with the 4 donor cells centred over the 4 image columns
#   grid : cols donor -RP4 | +RP4 | -RP4 | +RP4   rows 3h / 5h
#           left pair = rfp ref x gfp-EcoRV, right pair = reciprocal
library(magick)
cells  <- "assets/s2_cells"
g      <- 10            # white gutter px
cw     <- 700 + 2 * g   # cell pitch (700px frames)
lab_r  <- 90            # right label column
rows   <- c("h3", "h5")
cols   <- c("mRP4", "pRP4", "mRP4r", "pRP4r")

grid_rows <- lapply(rows, function(r) {
  imgs <- lapply(cols, function(col)
    image_border(image_read(sprintf("%s/%s_%s.png", cells, r, col)),
                 "white", sprintf("%dx%d", g, g)))
  image_append(do.call(c, imgs))
})
grid <- image_append(do.call(c, grid_rows), stack = TRUE)   # 2880 x 1440
W <- image_info(grid)$width; H <- image_info(grid)$height

# ---- header: schematic scaled so donor cells land on column centres ----
# donor-cell centres in source (measured): 73.5, 479, 859.5, 1263 px
# column centres in grid:                 360, 1080, 1800, 2520 px
# x' = a*x + b  ->  a = 2160/1189.5 = 1.816 ; b = 360 - a*73.5 = 227
sch   <- image_read("assets/schematic figS2 head.png")   # 1340 x 482

# strip text labels (rfp/gfp/EcoRV/donor +-RP4) — redrawn as editable
# draw_text in figS2.qmd. Rects in source coords (x0,y0,w,h), measured
# from dark-pixel cluster scans; icon bottoms are at ~y110 (top cells)
# and ~y380 (donor cells) so rects stay clear of them.
txt_rects <- list(
  c(150,  88,  82,  52),   # rfp (left pair)
  c(270, 120, 140,  85),   # gfp + EcoRV (left pair)
  c(830,  78, 205,  62),   # rfp (right pair)
  c(835, 142, 205,  63),   # EcoRV (right pair)
  c(1040, 118, 135,  52),  # gfp (right pair)
  c(  0, 385, 1340, 96)    # donor +-RP4 strip (all four columns)
)
for (r in txt_rects)
  sch <- image_composite(
    sch, image_blank(r[3], r[4], color = "white"),
    offset = sprintf("+%d+%d", r[1], r[2]))

sch_s <- image_scale(sch, "2434x")                        # 1340*1.816 -> 2434 x 875
head_h <- image_info(sch_s)$height + 30                    # + slight margin

comp <- image_blank(W + lab_r, H + head_h, color = "white") |>
  image_composite(sch_s, offset = "+227+15") |>
  image_composite(grid, offset = sprintf("+%d+%d", 0, head_h))

image_write(comp, "assets/s2_grid.png")
print(image_info(comp))
