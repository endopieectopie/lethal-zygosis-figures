.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
library(magick)
conds    <- c("mRP4_mEcoRV", "mRP4_pEcoRV", "pRP4_mEcoRV", "pRP4_pEcoRV")
row_labs <- c("-RP4\n-EcoRV", "-RP4\n+EcoRV", "+RP4\n-EcoRV", "+RP4\n+EcoRV")
channels <- c("GFP", "PI", "merge")
g <- 8  # gutter px
cell_w <- 327 + 2*g; cell_h <- 210 + 2*g
rows <- lapply(conds, function(cond) {
  imgs <- lapply(channels, function(ch)
    image_border(image_read(sprintf("assets/s1_cells/%s_%s.png", cond, ch)),
                 "white", sprintf("%dx%d", g, g)))
  image_append(do.call(c, imgs))
})
grid <- image_append(do.call(c, rows), stack = TRUE)   # 1031 x 872
info <- image_info(grid); cat("grid:", info$width, "x", info$height, "\n")
# header strip + left label strip
W <- info$width; H <- info$height
lab_w <- 120; head_h <- 56
comp <- image_blank(W + lab_w, H + head_h, color = "white") |>
  image_composite(grid, offset = sprintf("+%d+%d", lab_w, head_h))
# channel headers centred over each column
for (i in seq_along(channels)) {
  cx <- lab_w + (i - 0.5) * (W / 3)
  comp <- image_annotate(comp, channels[i], size = 34, weight = 700,
                         color = "black",
                         location = sprintf("+%d+%d", round(cx - 60), 8))
}
# row labels centred on each row (2 lines, right-aligned feel via offset)
for (i in seq_along(row_labs)) {
  cy <- head_h + (i - 0.5) * (H / 4)
  comp <- image_annotate(comp, row_labs[i], size = 30,
                         color = "black",
                         location = sprintf("+%d+%d", 2, round(cy - 38)))
}
image_write(comp, "assets/s1_grid.png")
print(image_info(comp))
