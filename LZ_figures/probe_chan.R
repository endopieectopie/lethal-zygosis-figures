library(magick)
f <- "C:/Users/dracm/Desktop/LZ_paper/data_for_paper/microscopy_used/K9-K10 day1 _t4/t4+2x30mins_twice6images_ImageProcessing.FastMaxProjectionFilter_SubVolume008.tif"
img <- image_read(f)
print(image_info(img))
# try channel separation
for (ch in c("R","G","B","1","2")) {
  tryCatch({
    i2 <- image_channel(img, ch)
    cat("channel", ch, "->", image_info(i2)$width, image_info(i2)$colorspace, "\n")
  }, error = function(e) cat("channel", ch, "failed:", conditionMessage(e), "\n"))
}
