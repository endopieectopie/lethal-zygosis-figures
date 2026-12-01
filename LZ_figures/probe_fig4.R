library(magick)
dir.create("assets/fig4c_frames", showWarnings = FALSE)
fs <- list.files("C:/Users/dracm/Desktop/LZ_paper/data_for_paper/microscopy_used/K9-K10 day1 _t4",
                 full.names = TRUE)
for (f in sort(fs)) {
  img <- image_read(f) |> image_resize("800x")
  sv <- regmatches(basename(f), regexpr("SubVolume[0-9]+", basename(f)))
  image_write(img, file.path("assets/fig4c_frames", paste0(sv, ".png")))
  cat(sv, "\n")
}
