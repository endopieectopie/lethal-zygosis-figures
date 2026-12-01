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
sch_s <- image_scale(sch, "2434x")                        # 1340*1.816 -> 2434 x 875
head_h <- image_info(sch_s)$height + 30                    # + slight margin

comp <- image_blank(W + lab_r, H + head_h, color = "white") |>
  image_composite(sch_s, offset = "+227+15") |>
  image_composite(grid, offset = sprintf("+0+%d", head_h))

# row labels on the right (3h / 5h)
for (i in 0:1) {
  cy <- head_h + (i + 0.5) * (H / 2)
  comp <- image_annotate(comp, c("3h", "5h")[i + 1], size = 64,
                         weight = 700, color = "black",
                         location = sprintf("+%d+%d", W + 20, round(cy - 35)))
}
image_write(comp, "assets/s2_grid.png")
print(image_info(comp))
