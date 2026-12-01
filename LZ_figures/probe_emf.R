library(magick)
for (i in 1:5) {
  f <- sprintf("assets/docx_media/word/media/image%d.emf", i)
  img <- image_read(f, density = 200)
  image_write(image_resize(img, "1400x"),
              sprintf("assets/docx_fig%d.png", i))
  cat(i, image_info(img)$width, image_info(img)$height, "\n")
}
