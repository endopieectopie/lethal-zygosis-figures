.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
setwd(here::here())
# Build assets/s10_headA.png + s10_headB.png — per-panel protocol
# schematics for Fig S10. Each PNG is a canvas matching its panel
# cell's aspect so draw_image fills the cell; the schematic is scaled
# so rendered text height matches across the two schematics.
#
# Text basis (measured from the source PNGs):
#   A "donor +- RP4" line ~51px on a 2388px-wide image
#   B "donor" line       ~34px on a 980px-wide image
# A spans its panel at full width -> caps common text height; B is
# scaled to the same rendered text size (~68% of its panel width,
# centred).
library(magick)

srcA <- image_read("assets/schematic_A_trimmed.png")   # 2388 x 447
srcB <- image_read("assets/schematic fig210B.png")     #  980 x 314

# cell aspect ~ panel width : header height (panels rel_widths 1.1:1)
# canvas A: 1690x430, canvas B: 1520x430  (same height -> same text scale)
WA <- 1690; WB <- 1520; H <- 430
# A is drawn at 0.84 cell width in the chapter (spanning the plot
# boundary) -> effective text scale drops; B is scaled so its text
# renders at the same size: A text = 51*(0.84*WA)/2388 ~ 51*0.84*WA/2388
# canvas px equivalent -> B content width target ~0.58*WB
B_w <- round(0.58 * WB)

A <- image_scale(srcA, sprintf("%dx", WA))            # fills width
B <- image_scale(srcB, sprintf("%dx", B_w))           # match text size

paste_c <- function(img, W, H) {
  w <- image_info(img)$width; h <- image_info(img)$height
  image_blank(W, H, color = "white") |>
    image_composite(img,
                    offset = sprintf("+%d+%d", (W - w) %/% 2, (H - h) %/% 2))
}
image_write(paste_c(A, WA, H), "assets/s10_headA.png")
image_write(paste_c(B, WB, H), "assets/s10_headB.png")
cat("A:", WA, "x", H, " B content width:",
    image_info(B)$width, "of", WB, "\n")
