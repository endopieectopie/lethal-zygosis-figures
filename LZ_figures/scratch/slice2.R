library(magick)
img <- image_convert(image_read("assets/image for fig S1 A.png"), colorspace = "sRGB", depth = 8)
d <- image_data(img, "rgb")
px <- t(matrix(as.integer(d[1,,]) > 245 & as.integer(d[2,,]) > 245 & as.integer(d[3,,]) > 245, nrow = 2414))
rowfrac <- rowMeans(px)
# boundary between PI and merge rows: scan rows 300-560
mid <- which.min(rowfrac[300:560]) + 299
cat("min-white row in 300-560:", mid, "frac:", rowfrac[mid], "\n")
for (r in seq(mid-4, mid+4)) cat(r, round(rowfrac[r],3), "\n")
