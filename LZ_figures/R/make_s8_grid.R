.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
setwd(here::here())
# Build assets/s8_grid.png — composite for Fig S8A microscopy.
# Layout follows data_for_paper/figs_assembly/FigS8.pptx:
#   rows GFP / PI / merge; cols -RP4 R1.9 | -RP4 R1.3 | +RP4 R1.9 | +RP4 R1.3
# Column x-positions match the facet panels of the PI-intensity plot in
# panel B (measured from a probe render at 7in width):
#   panels at fractions 0.0976-0.2886 | 0.2986-0.4890 | 0.4995-0.6900 |
#   0.7005-0.8910 of the drawing width; right margin reserved for the
#   row-label strip (panel B carries an equal right plot.margin).
library(magick)
srcdir <- "C:/Users/dracm/Desktop/LZ_paper/extract/pptx/FigS8"
cells  <- "assets/s8_cells"
dir.create(cells, showWarnings = FALSE, recursive = TRUE)

W     <- 3200
l_ab  <- 64            # annotation px (~10pt at 7in display width)
m_top <- 30
gut   <- 32            # gap between rows ~ panel spacing of facets
chans <- c("GFP", "PI", "merge")
cols  <- c("mRP4_R19", "mRP4_R13", "pRP4_R19", "pRP4_R13")
col_labs <- c("-RP4 R1.9", "-RP4 R1.3", "+RP4 R1.9", "+RP4 R1.3")
xf <- list(c(0.0976, 0.2886), c(0.2986, 0.4890),
           c(0.4995, 0.6900), c(0.7005, 0.8910))
xs <- lapply(xf, function(f) round(f * W))
cw <- xs[[1]][2] - xs[[1]][1]          # ~612 px square cells
grid_h <- 3 * cw + 2 * gut
H <- m_top + grid_h + 110              # + bottom column-label strip

map <- data.frame(
  ch  = rep(chans, each = 4),
  col = rep(cols, 3),
  file = c("image2.tif","image3.tif","image4.tif","image5.tif",
           "image6.tif","image7.tif","image8.tif","image9.tif",
           "image2.tif","image10.tif","image11.tif","image12.tif"))

for (i in seq_len(nrow(map))) {
  out <- sprintf("%s/%s_%s.png", cells, map$ch[i], map$col[i])
  image_write(image_scale(image_read(file.path(srcdir, map$file[i])),
                          as.character(cw)), out)
}

comp <- image_blank(W, H, color = "white")
for (r in 0:2)
  for (cl in 1:4)
    comp <- image_composite(
      comp,
      image_read(sprintf("%s/%s_%s.png", cells, chans[r + 1], cols[cl])),
      offset = sprintf("+%d+%d", xs[[cl]][1], m_top + r * (cw + gut)))

# channel labels right of last column, centered on each row
lab_x <- xs[[4]][2] + 25
for (r in 0:2) {
  cy <- m_top + r * (cw + gut) + cw / 2
  comp <- image_annotate(comp, chans[r + 1], size = l_ab, weight = 700,
                         color = "black",
                         location = sprintf("+%d+%d", lab_x,
                                            round(cy - l_ab / 2)))
}
# column labels underneath, centered on each column
for (cl in 1:4) {
  lbl <- image_blank(cw, 90, color = "white") |>
    image_annotate(col_labs[cl], size = l_ab, weight = 700,
                   color = "black", gravity = "center")
  comp <- image_composite(comp, lbl,
                          offset = sprintf("+%d+%d", xs[[cl]][1],
                                           m_top + grid_h + 15))
}
image_write(comp, "assets/s8_grid.png")
print(image_info(comp))
