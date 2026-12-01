.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
library(magick)
img <- image_read("extract/pptx/FigS10/fs10_hi.png")  # 2732x1689
# schematic strip ~ top 22% ; two headers side by side
# find dark-pixel bounding rows in top third
raw <- image_data(img, "RGB")
r <- matrix(strtoi(raw[1,,],16L), nrow=dim(raw)[2])
g <- matrix(strtoi(raw[2,,],16L), nrow=dim(raw)[2])
b <- matrix(strtoi(raw[3,,],16L), nrow=dim(raw)[2])
dark <- r<80 & g<80 & b<80
colf <- rowMeans(dark[, 1:350])   # x-fraction darkness in top 350px? rows are x
# actually find y range of header: rows of image are y — need colMeans
rowf <- colMeans(dark[1:900,])    # darkness per y in left 900px
cat("y dark fractions (left):\n"); print(which(rowf>0.005))
