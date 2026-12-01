library(magick)
dir.create("assets/fig4c_frames_mag", showWarnings = FALSE)
fs <- sort(list.files("C:/Users/dracm/Desktop/LZ_paper/data_for_paper/microscopy_used/K9-K10 day1 _t4",
                      full.names = TRUE))
for (f in fs) {
  img <- image_read(f)
  r  <- image_channel(img, "R")
  comp <- NULL
  for (op in c("copyblue", "CopyBlue")) {
    comp <- tryCatch(image_composite(img, r, operator = op), error = function(e) NULL)
    if (!is.null(comp)) break
  }
  if (is.null(comp)) {
    # fallback: raw array surgery, blue <- red
    d <- image_data(img, "rgb")
    cat("array dims:", paste(dim(d), collapse="x"), class(d), "\n")
    stop("no composite op worked")
  }
  sv <- regmatches(basename(f), regexpr("SubVolume[0-9]+", basename(f)))
  image_write(image_resize(comp, "800x"),
              file.path("assets/fig4c_frames_mag", paste0(sv, ".png")))
  cat(sv, "converted with", op, "\n")
}
