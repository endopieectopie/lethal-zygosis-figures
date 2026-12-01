# palettes.R — colour definitions used across the manuscript figures.

# Okabe-Ito + extras, as used throughout the original scripts (c9Palette)
c9Palette <- c(
  "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7", "darkred", "#E69F00",
  "#56B4E9", "#D55E00", "#F0E442"
)

# reference vs test recipient colours (transconjugant / recipient density panels)
recipient_cols <- c(ref = "darkred", test = "orange")

# RM-in-recipient fills (boxplot fills; white = no defence, grey = RM+)
rm_fills <- function(alpha = 0.6) scales::alpha(c("white", "gray"), alpha)

# GFP / RFP channel colours for microscopy quantification panels
fluo_cols <- c(gfp = "#009E73", rfp = "#CC79A7", pi = "darkred")

# Wes Anderson trial — consistent plasmid colours across Fig 2 (11 plasmids)
# and Fig 3 (subset of 6). none stays black; FantasticFox1 interpolated to 10.
plasmid_levels_wa <- c("none", "pCF12", "R1", "pOXA48", "R388", "pRK100",
                       "pOX38", "pCU1", "RIP113", "RP4", "pB10")
plasmid_cols <- c(
  none = "#000000",
  setNames(wesanderson::wes_palette("FantasticFox1", 10, type = "continuous"),
           plasmid_levels_wa[-1])
)

# RM carriage colours (Fig 3 recipients): Darjeeling1 (5) interpolated to 6
rm_carriage_cols <- setNames(
  wesanderson::wes_palette("Darjeeling1", 6, type = "continuous"),
  c("none", "EcoRI", "EcoRV", "EcoVIII", "EcoP15", "EcoBI")
)

# text colour (black/white) for a given fill colour, by relative luminance
contrast_text <- function(hex) {
  lum <- apply(col2rgb(hex) / 255, 2,
               \(c) 0.299 * c[1] + 0.587 * c[2] + 0.114 * c[3])
  ifelse(lum > 0.6, "black", "white")
}
