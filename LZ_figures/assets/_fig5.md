# Figure 5 — Metacommunity model {#sec-fig5}

> **Working caption** (revise with manuscript): (A) Schematic of the
> model: three defence systems (D1–D3), each protecting against one
> phage; eight genotypes per community (presence/absence of each
> defence); eight communities linked by migration, each with its own
> cost per defence. (B) Proportion of genotypes at equilibrium that
> carry a defence system vs that defence's average cost across
> communities. (C) Number of genotypes coexisting at equilibrium vs the
> variability in costs between communities (mean pairwise Euclidean
> distance between community cost profiles). Each point is one of
> 10,000 simulated cost configurations (continuous sweep; see Fig. S10
> for the binary parametrisation).



## Data

Simulation output from the model repository
(`github.com/EvoEpiLab/defence-diversity`, `results/`). One row per
cost configuration: per-community costs (`community_j_cD`), the
genotypes present at equilibrium and their abundances. No
resimulation needed — derived metrics are recomputed below exactly as
in `metrics.py`.


``` r
sweep <- read.csv(lz_data("fig5", "fig5_continuous_sweep.csv"),
                  colClasses = c(genotypes_present = "character"))
```

## Wrangle


``` r
sweep <- add_model_metrics(sweep)   # R/model_metrics.R — ports metrics.py
```

## Panels


``` r
# schematic redrawn in R (no usable source file was available; the
# manuscript version is a low-res embedded image)

def_cols  <- scales::alpha(
  c(D1 = "#7f93d9", D2 = "#86b873", D3 = "#f3a35c"), 0.85)
def_lines <- c(D1 = "#5f74bb", D2 = "#5f9650", D3 = "#d8893f")
lbl_col   <- "black"
net_col   <- "#bdbdbd"          # light grey network edges
node_fill <- "#f2e1f2"; node_col <- "#bb8cbb"

# ---------- helpers ---------------------------------------------------
circle_df <- function(cx, cy, r, n = 60, rot = 0) {
  t <- seq(0, 2 * pi, length.out = n) + rot
  data.frame(x = cx + r * cos(t), y = cy + r * sin(t))
}

# rounded rectangle outline as a polygon (corner arcs)
roundrect_df <- function(xmin, xmax, ymin, ymax, r = 2, n = 12) {
  cxs <- c(xmax - r, xmin + r, xmin + r, xmax - r)
  cys <- c(ymax - r, ymax - r, ymin + r, ymin + r)
  ang <- list(seq(0, pi/2, length.out = n),
              seq(pi/2, pi, length.out = n),
              seq(pi, 3*pi/2, length.out = n),
              seq(3*pi/2, 2*pi, length.out = n))
  do.call(rbind, Map(function(cx, cy, a)
    data.frame(x = cx + r * cos(a), y = cy + r * sin(a)),
    cxs, cys, ang))
}

# phage glyphs: rendered bacteriophage (Phage.avif) tinted per defence
phage_imgs <- lapply(
  here::here("assets", sprintf("phage_%s.png", names(def_cols))),
  png::readPNG)

# ---------- panel content ---------------------------------------------
pd <- ggplot() + coord_equal(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(4, 4, 4, 4))

# equal-size rounded frames around the left and middle
# sub-illustrations (26 x 28 each)
pd <- pd +
  geom_polygon(data = roundrect_df(2, 28, 18, 46), aes(x, y),
               fill = NA, colour = "#dbc0db", linewidth = 0.8) +
  geom_polygon(data = roundrect_df(38, 64, 18, 46), aes(x, y),
               fill = NA, colour = "#dbc0db", linewidth = 0.8)

# ---- left block: D1/D2/D3 -> phages ----
bx <- c(6.5, 15, 23.5)         # square x centres
sq <- data.frame(
  xmin = bx - 1.9, xmax = bx + 1.9,
  ymin = 38.2, ymax = 41.8,
  fill = names(def_cols)
)
pd <- pd +
  annotate("text", x = 15, y = 54.5, label = "Each defense system\ndefends against a single\nphage type",
           colour = lbl_col, size = 3.2, lineheight = 1.15, fontface = "bold") +
  geom_rect(data = sq, aes(xmin = xmin, xmax = xmax,
                           ymin = ymin, ymax = ymax, fill = fill),
            colour = "grey40", linewidth = 0.4) +
  scale_fill_manual(values = def_cols, guide = "none") +
  annotate("text", x = bx, y = 43.6, label = names(def_cols),
           colour = lbl_col, size = 2.6, fontface = "bold") +
  # blunt-ended (inhibition) connectors: each defence blocks its own
  # phage, drawn in the defence's line colour
  geom_segment(data = data.frame(x = bx, y = 38.2, yend = 34.8),
               aes(x = x, y = y, xend = x, yend = yend),
               colour = def_lines, linewidth = 0.6) +
  geom_segment(data = data.frame(x = bx - 1.0, xend = bx + 1.0,
                                 y = 34.8, yend = 34.8),
               aes(x = x, y = y, xend = xend, yend = yend),
               colour = def_lines, linewidth = 0.6)
# tinted phage images below each defence square (rect keeps the
# 1202x1471 image aspect: w/h = 0.817)
for (i in seq_along(bx))
  pd <- pd + annotation_raster(phage_imgs[[i]],
                               xmin = bx[i] - 3.68, xmax = bx[i] + 3.68,
                               ymin = 23.6, ymax = 32.6,
                               interpolate = TRUE)
# ---- middle block: 8 genotypes x 3 defence boxes ----
geno_rows <- c("000", "100", "010", "001", "110", "101", "011", "111")
gy <- seq(41.3, 20.3, length.out = 8)
gb <- do.call(rbind, lapply(seq_along(geno_rows), \(i) {
  bits <- as.integer(strsplit(geno_rows[i], "")[[1]])
  data.frame(
    xmin = 47.7 + c(0, 4.4, 8.8), xmax = 47.7 + c(3.4, 7.8, 12.2),
    ymin = gy[i] - 1.35, ymax = gy[i] + 1.35,
    fill = ifelse(bits == 1, names(def_cols), NA),
    stringsAsFactors = FALSE
  )
}))
pd <- pd +
  annotate("text", x = 51, y = 58.5,
           label = "8 possible genotypes per\ncommunity",
           colour = lbl_col, size = 3.2, lineheight = 1.15,
           fontface = "bold") +
  annotate("text", x = 47.7 + c(1.7, 6.1, 10.5), y = 44.6,
           label = names(def_cols), colour = lbl_col, size = 2.6,
           fontface = "bold") +
  annotate("text", x = 45.6, y = gy, label = geno_rows,
           colour = lbl_col, size = 2.8, hjust = 1, fontface = "bold") +
  geom_rect(data = gb, aes(xmin = xmin, xmax = xmax, ymin = ymin,
                           ymax = ymax, fill = fill),
            colour = "grey45", linewidth = 0.45, na.rm = TRUE) +
  scale_fill_manual(values = def_cols, guide = "none", na.value = "white")
```

```
## Scale for fill is already present.
## Adding another scale for fill, which will replace the existing scale.
```

``` r
# dashed link between middle and right blocks
pd <- pd + annotate("segment", x = 65, xend = 71, y = 31, yend = 31,
                    colour = "grey50", linetype = "dashed",
                    linewidth = 0.7)

# ---- right block: 8-node community network with mini bar charts ----
# nodes on a circle of radius 18: adjacent centres are ~13.8 apart,
# so r = 8 (top) + 4.6 (others) leaves clear gaps like the original
ang <- seq(pi / 2, pi / 2 - 2 * pi, length.out = 9)[1:8]
nx <- 93 + 18 * cos(ang)
ny <- 31 + 18 * sin(ang)

edges <- do.call(rbind, lapply(combn(8, 2, simplify = FALSE), \(p)
                               data.frame(x = nx[p[1]], xend = nx[p[2]],
                                          y = ny[p[1]], yend = ny[p[2]])))

# mini bar heights per node (deterministic, on the 0..0.4 cost grid feel)
bar_h <- matrix(c(0.6, 1.0, 0.75,   0.5, 0.8, 1.0,
                  1.0, 0.9, 0.55,   0.9, 0.6, 0.8,
                  0.7, 1.0, 0.5,    0.85, 0.65, 0.9,
                  0.95, 0.55, 0.75,  0.5, 0.95, 0.7),
                ncol = 3, byrow = TRUE)

nodes <- do.call(rbind, lapply(seq_along(nx), \(i)
                               cbind(circle_df(nx[i], ny[i], 4.6), node = i)))
bars <- do.call(rbind, lapply(seq_along(nx), \(i) {
  data.frame(
    xmin = nx[i] + c(-2.8, -0.9, 0.9), xmax = nx[i] + c(-1.1, 0.7, 2.7),
    ymin = ny[i] - 2.2, ymax = ny[i] - 2.2 + 4.4 * bar_h[i, ],
    fill = names(def_cols)
  )
}))

pd <- pd +
  annotate("text", x = 93, y = 63,
           label = "Costs of the three defense\nsystems vary among the eight\ncommunities",
           colour = lbl_col, size = 3.2, lineheight = 1.15,
           fontface = "bold") +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend),
               colour = net_col, linewidth = 0.35) +
  geom_polygon(data = nodes, aes(x, y, group = node),
               fill = node_fill, colour = node_col, linewidth = 0.9) +
  geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin,
                             ymax = ymax, fill = fill),
            colour = "grey50", linewidth = 0.25) +
  scale_fill_manual(values = def_cols, guide = "none",
                    na.value = "white")
```

```
## Scale for fill is already present.
## Adding another scale for fill, which will replace the existing scale.
```

``` r
# enlarged top node: drawn after the shared bars layer (covers the
# generic bars inside it), so re-draw its bars, then tiny cost axes +
# D1 D2 D3 labels
top <- which.max(ny)
top_bars <- data.frame(
  xmin = nx[top] + c(-4.2, -1.6, 1.2), xmax = nx[top] + c(-1.8, 0.4, 3.8),
  ymin = ny[top] - 4.4, ymax = ny[top] - 4.4 + 6.8 * bar_h[top, ],
  fill = names(def_cols)
)
pd <- pd +
  geom_polygon(data = circle_df(nx[top], ny[top], 8),
               aes(x, y), fill = node_fill, colour = node_col,
               linewidth = 1.0) +
  geom_rect(data = top_bars, aes(xmin = xmin, xmax = xmax, ymin = ymin,
                                 ymax = ymax, fill = fill),
            colour = "grey50", linewidth = 0.25) +
  geom_segment(data = data.frame(x = nx[top] - 5.2, y = ny[top] - 4.4,
                                 xend = nx[top] + 5.8, yend = ny[top] - 4.4),
               aes(x = x, y = y, xend = xend, yend = yend),
               colour = "#a06a32", linewidth = 0.6,
               arrow = arrow(length = unit(0.1, "cm"))) +
  geom_segment(data = data.frame(x = nx[top] - 5.2, y = ny[top] - 4.4,
                                 xend = nx[top] - 5.2, yend = ny[top] + 3.2),
               aes(x = x, y = y, xend = xend, yend = yend),
               colour = "#a06a32", linewidth = 0.6,
               arrow = arrow(length = unit(0.1, "cm"))) +
  annotate("text", x = nx[top] - 6.4, y = ny[top] - 0.4, label = "cost",
           colour = "black", size = 2.4, angle = 90) +
  annotate("text", x = nx[top] + c(-3.0, -0.6, 2.0), y = ny[top] - 5.9,
           label = names(def_cols), colour = "black", size = 2.4)

pd <- pd + expand_limits(x = c(0, 118), y = c(14, 66))
pA <- pd
pA
```

![plot of chunk fig5A](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig5A-1.png)


``` r
# jitter +-0.01 on both axes, as in plot_avg_cost.py
pB <- ggplot(sweep, aes(c1, prop_d1)) +
  geom_point(shape = 21, size = 1.8, stroke = 0.3,
             colour = "white", fill = "#1f77b4", alpha = 0.9,
             position = position_jitter(width = 0.02, height = 0.02,
                                        seed = 0)) +
  labs(x = "Average cost of a given defense system",
       y = "Proportion of genotypes carrying a\ngiven defense system") +
  theme_lz()
pB
```

![plot of chunk fig5B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig5B-1.png)


``` r
# y jitter +-0.20, xlim as in plot_genotype_vs_euc.py (continuous mode)
pC <- ggplot(sweep, aes(euc, num_genotypes_equilibrium)) +
  geom_point(shape = 21, size = 1.8, stroke = 0.3,
             colour = "white", fill = "#1f77b4", alpha = 0.9,
             position = position_jitter(width = 0, height = 0.4,
                                        seed = 0)) +
  scale_y_continuous(breaks = 1:8) +
  coord_cartesian(xlim = c(-0.015, 0.5)) +
  labs(x = "Variability in costs between communities",
       y = "Number of genotypes at equilibrium") +
  theme_lz()
pC
```

![plot of chunk fig5C](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig5C-1.png)

## Assembly


``` r
fig5 <- plot_grid(
  ggdraw() + draw_label("A", x = 0.01, y = 0.98, hjust = 0, vjust = 1,
                        fontface = "bold", size = 14),
  pA,
  plot_grid(pB, pC, nrow = 1, labels = c("B", "C"), label_size = 14),
  ncol = 1,
  rel_heights = c(0.06, 0.75, 1),
  align = "v"
) +
  theme(plot.margin = margin(6, 6, 6, 6))
fig5
```

![plot of chunk fig5-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig5-assembly-1.png)

``` r
# save_fig(fig5, "fig5", width_in = 9, height_in = 8)
```
