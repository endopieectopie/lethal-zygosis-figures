# schematic_helpers.R — vector primitives for rebuilding PowerPoint-style
# figure schematics natively (editable text, no baked labels).
# All helpers return layers/grobs for a ggplot drawn in the source slide's
# EMU coordinate space (914400 EMU = 1 inch), with scale_y_reverse() so
# slide y (top-down) maps naturally.

library(grid)

# rounded-rectangle cell, placed by top-left corner + size
rr <- function(x, y, w, h, fill = NA, col = "grey20", lw = 0.8, r = 0.16)
  annotation_custom(
    roundrectGrob(gp = gpar(fill = fill, col = col, lwd = lw),
                  r = unit(r, "snpc")),
    xmin = x, xmax = x + w, ymin = y, ymax = y + h)

# same but by centre (preferred when aligning over data columns)
rr_c <- function(cx, cy, w, h, ...) rr(cx - w / 2, cy - h / 2, w, h, ...)

# ellipse outline as a polygon data frame (for geom_polygon)
ell <- function(cx, cy, rx, ry, n = 60)
  data.frame(x = cx + rx * cos(seq(0, 2 * pi, length.out = n)),
             y = cy + ry * sin(seq(0, 2 * pi, length.out = n)))

# raster placed by top-left corner + size
img_grob <- function(img, x, y, w, h, size = NULL) {
  if (!is.null(size)) img <- image_resize(img, size)
  annotation_custom(rasterGrob(img, interpolate = TRUE),
                    xmin = x, xmax = x + w, ymin = y, ymax = y + h)
}

# raster placed by centre (keeps alignment when upscaling frames)
img_grob_c <- function(img, cx, cy, w, h, ...)
  img_grob(img, cx - w / 2, cy - h / 2, w, h, ...)
