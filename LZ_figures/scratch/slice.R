library(magick)
img <- image_convert(image_read("assets/image for fig S1 A.png"), colorspace = "sRGB", depth = 8)
ii <- image_info(img); W <- ii$width; H <- ii$height
cat("composite:", W, "x", H, "\n")
d <- image_data(img, "rgb")          # 3 x W x H, values 0-255 raw
white <- colSums(matrix(as.integer(d), nrow = 3)) > 3*245
m <- matrix(white, nrow = H, ncol = W)   # image_data is channel-major? verify below
# image_data returns dim c(3, W, H): flatten gives all of ch1 (W*H) then... safer: per channel
d1 <- as.integer(d[1,,]); d2 <- as.integer(d[2,,]); d3 <- as.integer(d[3,,])
mw <- matrix(d1 > 245 & d2 > 245 & d3 > 245, nrow = W, ncol = H)  # W x H
colfrac <- colMeans(mw)   # fraction of white pixels per column? wait: mw[col,row]
# mw[c, r] = pixel at x=c, y=r. colMeans gives per y. Transpose for clarity:
px <- t(mw)  # rows=y, cols=x
colfrac <- colMeans(px); rowfrac <- rowMeans(px)
runs <- rle(colfrac > 0.97); idx <- 1
cat("col runs:\n")
for (k in seq_along(runs$lengths)) {
  cat(ifelse(runs$values[k], "white", "content"), idx, "-", idx+runs$lengths[k]-1, "len", runs$lengths[k], "\n"); idx <- idx + runs$lengths[k]
}
runs <- rle(rowfrac > 0.97); idx <- 1
cat("row runs:\n")
for (k in seq_along(runs$lengths)) {
  cat(ifelse(runs$values[k], "white", "content"), idx, "-", idx+runs$lengths[k]-1, "len", runs$lengths[k], "\n"); idx <- idx + runs$lengths[k]
}
