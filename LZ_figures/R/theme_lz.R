# theme_lz.R — shared ggplot2 theme matching the manuscript figure style.
# All panels in the draft use theme_bw() with minor gridlines off and 10 pt text.

library(ggplot2)

theme_lz <- function(base_size = 10, base_family = "") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = base_size),
      axis.text  = element_text(size = base_size),
      legend.title = element_text(size = base_size),
      legend.text  = element_text(size = base_size)
    )
}

# variant used for fluorescence/time-course panels (drops major x grid too)
theme_lz_fluo <- function(base_size = 10) {
  theme_lz(base_size) +
    theme(panel.grid.major.x = element_blank())
}

# Nature-family style: sans-serif ~8pt, minimal chrome.
# Use for per-figure compliance passes; theme_lz() stays the default so
# chapters only change where explicitly opted in.
theme_lz_nature <- function(base_size = 8, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.3),
      axis.title = element_text(size = base_size),
      axis.text  = element_text(size = base_size),
      legend.title = element_text(size = base_size),
      legend.text  = element_text(size = base_size),
      strip.text = element_text(size = base_size)
    )
}
