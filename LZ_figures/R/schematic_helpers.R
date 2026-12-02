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

# ---- shared schematic components ------------------------------------------
navy_schem <- "#0b1e31"   # cell outline navy used across schematics
plg        <- "#595959"   # plasmid grey

# plasmid ring + pilus inside a donor cell: thick grey donut centred at
# (cx, cy) with a bar leaving the ring edge at `angle` degrees — in
# scale_y_reverse() space positive y is down, so angle > 0 points
# down-right like the reference glyph.
plasmid_pilus <- function(cx, cy, r_out, r_in = 0.55 * r_out,
                          len = 2 * r_out, width = 0.45 * r_out,
                          angle = 28, col = plg) {
  a  <- angle * pi / 180
  ca <- cos(a); sa <- sin(a)
  s0 <- 0.3 * r_out; s1 <- s0 + len     # inner end buried in the ring
  dx <- -sa * width / 2; dy <- ca * width / 2   # perpendicular half-width
  bar <- data.frame(
    x = cx + c(s0 * ca + dx, s1 * ca + dx, s1 * ca - dx, s0 * ca - dx),
    y = cy + c(s0 * sa + dy, s1 * sa + dy, s1 * sa - dy, s0 * sa - dy))
  list(
    geom_polygon(data = ell(cx, cy, r_out, r_out), aes(x, y), fill = col),
    geom_polygon(data = ell(cx, cy, r_in,  r_in),  aes(x, y),
                 fill = "white"),
    geom_polygon(data = bar, aes(x, y), fill = col))
}

# donor cell (white, navy outline) + plasmid ring & protruding pilus
donor_glyph <- function(x, y, w = 280, h = 190) {
  s <- w / 280          # scale factor vs the 280x190 reference cell
  list(
    rr(x, y, w, h, fill = "white", col = navy_schem, lw = 2.5),
    plasmid_pilus(x + 0.63 * w, y + 0.50 * h,
                  r_out = 52 * s, len = 130 * s, width = 24 * s)
  )
}

# the competition-assay schematic shared by fig1 panel A and the figS10
# header: donor +/- RP4 + Rref + Rtest (50/25/25) -> 3h agar mating.
# 2388x447 px canvas; brace and flask are cropped rasters (art only).
schem_lz_assay <- function() {
  brace <- image_read(here("assets", "s10_braceA.png"))
  flask <- image_read(here("assets", "s10_flaskA.png"))
  ggplot() +
    donor_glyph(77, 47) +
    rr(748, 47, 280, 190, fill = "#8B0000", col = navy_schem, lw = 2.5) +
    rr(1408, 47, 280, 190, fill = "#FFA500", col = navy_schem, lw = 2.5) +
    geom_text(data = data.frame(t = c("50%", "25%", "25%"),
                                x = c(525, 1155, 1790), y = 160),
              aes(x, y, label = t), size = 2.8) +
    geom_text(data = data.frame(t = "donor ± RP4", x = 217, y = 345),
              aes(x, y, label = t), size = 2.8) +
    geom_text(data = data.frame(t = c('italic(R)["ref"]',
                                      'italic(R)["test"]'),
                                x = c(888, 1548), y = 345),
              aes(x, y, label = t), size = 2.8, parse = TRUE,
              fontface = "bold") +
    img_grob(brace, 1890, 0, 225, 447) +
    img_grob(flask, 2145, 5, 243, 280) +
    geom_text(data = data.frame(t = "3h agar\nmating", x = 2265, y = 360),
              aes(x, y, label = t), size = 2.8, lineheight = 0.95) +
    scale_y_reverse() +
    coord_fixed(xlim = c(0, 2388), ylim = c(447, 0), clip = "off") +
    theme_void()
}
