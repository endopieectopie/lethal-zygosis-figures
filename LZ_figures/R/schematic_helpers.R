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

# plasmid + pilus raster overlay (assets/plasmid_pilus.png, 953x437,
# trimmed, transparent). Placed by ring centre (cx, cy) and ring
# diameter in plot units; the pilus bar reaches the crop's bottom-right
# corner, i.e. ~0.76 of drawn width right and ~0.49 of height below
# the ring centre, so it protrudes past a cell's right edge when the
# ring sits right-of-centre.
.plasmid_img <- NULL
plasmid_img <- function(cx, cy, ring_dia) {
  if (is.null(.plasmid_img))
    .plasmid_img <<- image_read(here("assets", "plasmid_pilus.png"))
  k  <- ring_dia / 447          # ring is ~447 px in the 953-px crop
  W  <- 953 * k; H <- 437 * k
  img_grob(.plasmid_img, x = cx - 0.238 * W, y = cy - 0.499 * H,
           w = W, h = H)
}

# donor cell (white, navy outline) + plasmid ring & protruding pilus
donor_glyph <- function(x, y, w = 280, h = 190) {
  s <- w / 280          # scale factor vs the 280x190 reference cell
  list(
    rr(x, y, w, h, fill = "white", col = navy_schem, lw = 2.5),
    plasmid_img(x + 0.677 * w, y + 0.50 * h, ring_dia = 104 * s)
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
