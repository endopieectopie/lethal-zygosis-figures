library(magick)
img <- image_read("assets/image for fig S1 A.png")
cols <- list(c(25,351), c(386,712), c(802,1129), c(1161,1487))
rows <- list(GFP = c(23,232), PI = c(242,447), merge = c(453,659))
conds <- c("mRP4_mEcoRV", "mRP4_pEcoRV", "pRP4_mEcoRV", "pRP4_pEcoRV")
for (ch in names(rows)) {
  for (i in 1:4) {
    x <- cols[[i]]; y <- rows[[ch]]
    geo <- sprintf("%dx%d+%d+%d", x[2]-x[1]+1, y[2]-y[1]+1, x[1]-1, y[1]-1)
    image_write(image_crop(img, geo), sprintf("assets/s1_cells/%s_%s.png", conds[i], ch))
  }
}
sch <- image_crop(img, "634x770+1780+0") |> image_trim()
image_write(sch, "assets/s1_schematic.png")
cat("schematic:", image_info(sch)$width, "x", image_info(sch)$height, "\n")
