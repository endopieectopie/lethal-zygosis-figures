.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
library(magick)
img <- image_read("extract/pptx/FigS10/fs10_hi.png")  # 2732x1689
hB <- image_crop(img, "1200x340+1450+15")
image_write(hB, "extract/pptx/FigS10/hB.png")
