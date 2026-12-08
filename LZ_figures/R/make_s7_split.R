.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
setwd(here::here())
# Build assets/s7_pangenome.png — two-row version of the pangenome
# neighbourhood graph (source: assets/s6_pangenome.png, 2672x1048).
# Splitting the linear graph into two stacked rows ~1.5x enlarges
# the apparent text vs a single full-width row.
# Cut at x=1660: the column crosses ONLY the two horizontal edges
# (top chain y~451-456, bottom detour y~646-651) — no nodes, no
# labels — verified by a column scan. (x=1720 is also edge-only but
# shaves the left edge of the ichO node; x=1660 keeps it whole on
# row 2.) The dangling cut edges read naturally as "path continues
# on the next row".
library(magick)

src   <- image_read("assets/s6_pangenome.png")   # 2672 x 1048
cut   <- 1660
# tight vertical bounds per row (content measured by pixel scan,
# ~35px margin each side); legend band excluded and re-placed below
r1_y0 <- 70;  r1_y1 <- 855    # row 1 content: y104-827
r2_y0 <- 322; r2_y1 <- 760    # row 2 content: y348-727

# row 1: source x 20-1720 (left of cut); row 2: x 1720-2665
left  <- image_crop(src, sprintf("%dx%d+20+%d",
                    cut - 20, r1_y1 - r1_y0, r1_y0))
right <- image_crop(src, sprintf("%dx%d+%d+%d",
                    2665 - cut, r2_y1 - r2_y0, cut, r2_y0))
leg   <- image_crop(src, "810x85+940+958")

wl <- image_info(left)$width;  hl <- image_info(left)$height
wr <- image_info(right)$width; hr <- image_info(right)$height
W  <- max(wl, wr)
gap <- 38
H  <- hl + hr + image_info(leg)$height + 2 * gap

# left-align both rows so the wrapped path reads like text lines
comp <- image_blank(W, H, color = "white") |>
  image_composite(left,  offset = "+0+0") |>
  image_composite(right, offset = sprintf("+0+%d", hl + gap)) |>
  image_composite(leg,   offset = sprintf("+%d+%d",
                  (W - image_info(leg)$width) %/% 2, hl + hr + 2 * gap))
image_write(comp, "assets/s7_pangenome.png")
print(image_info(comp))
