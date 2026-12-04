# image_panels.R — microscopy image handling.
# Replaces the manual PowerPoint step: .tif frames are normalised, optionally
# merged (e.g. GFP+RFP overlay channels), and embedded as figure panels via
# cowplot::ggdraw/draw_image.

library(magick)
library(cowplot)

# Read a .tif (or any image) and normalise to 8-bit for embedding.
# Use `channels` to pick a channel, `normalize` for contrast stretch,
# and `resize` e.g. "800x" to cap width (keeps output PDFs small).
prep_image <- function(path, channel = NULL, normalize = TRUE,
                       enhance = FALSE, resize = NULL) {
  img <- image_read(path)
  if (!is.null(channel)) img <- image_channel(img, channel)
  if (normalize) img <- image_normalize(img)
  if (enhance)   img <- image_contrast(img, sharpen = 1)
  if (!is.null(resize)) img <- image_resize(img, resize)
  image_convert(img, format = "png", depth = 8)
}

# Merge two channel tifs (e.g. ch00 GFP + ch01 RFP) into an RGB overlay.
merge_channels <- function(ch0_path, ch1_path,
                           ch0_color = "green", ch1_color = "magenta") {
  g <- image_read(ch0_path) |> image_normalize()
  m <- image_read(ch1_path) |> image_normalize()
  g <- image_colorize(g, opacity = 100, color = ch0_color)
  m <- image_colorize(m, opacity = 100, color = ch1_color)
  image_composite(g, m, operator = "blend", compose_args = "50") |>
    image_convert(format = "png", depth = 8)
}

# Wrap an image as a cowplot panel, optionally with a scale bar.
# scale_px / scale_um: bar length in pixels and its real-world length in µm.
image_panel <- function(img, scale_px = NULL, scale_um = NULL,
                        scale_label = NULL, bar_width = 3,
                        label_colour = "white", corner = c(0.05, 0.08)) {
  ggdraw() +
    draw_image(img, scale = 1) +
    {
      if (!is.null(scale_px))
        list(
          draw_line(x = c(corner[1], corner[1] + scale_px / image_info(img)$width),
                    y = rep(corner[2], 2),
                    colour = label_colour, linewidth = bar_width),
          draw_label(label = scale_label %||% paste0(scale_um, " um"),
                     x = corner[1] + scale_px / image_info(img)$width / 2,
                     y = corner[2] + 0.04, colour = label_colour,
                     size = 9, fontface = "bold")
        )
    }
}

# Save a finished figure in all manuscript formats.
# PDF for the docx/press, TIFF 600 dpi LZW + PNG 300 dpi for journals.
save_fig <- function(plot, name, width_in, height_in,
                     dir = file.path(PROJ_OUT, "figures")) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  save_plot(file.path(dir, paste0(name, ".pdf")),  plot,
            base_width = width_in, base_height = height_in)
  save_plot(file.path(dir, paste0(name, ".png")),  plot,
            base_width = width_in, base_height = height_in, dpi = 300,
            bg = "white")
  ggsave(file.path(dir, paste0(name, ".tiff")), plot,
         width = width_in, height = height_in,
         dpi = 600, compression = "lzw", device = "tiff", bg = "white")
  invisible(plot)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
