# Figure S7 — Pangenome neighbourhood of the defence hotspot {#sec-figS7}

> **Working caption** (revise with SI draft): Pangenome neighbourhood of
> the defence hotspot in the R1.9 and R3.1 genomes. Nodes are pangenome
> gene clusters in genomic order; edges connect adjacent clusters in each
> genome. Orange = R1.9-only clusters, blue = R3.1-only, grey = shared;
> square = tRNA.



## Data

The neighbourhood graph was produced by an external pangenome pipeline
(no underlying adjacency table in `data_for_paper/`). Node order,
colour class, shape and edge topology were transcribed from the source
figure into `assets/s7_nodes.csv` / `assets/s7_edges.csv` (names
cross-checked against `pangenome_compare/*.tsv`) and the graph is
redrawn as a compact vertical layout.


``` r
nodes <- read.csv(here("assets", "s7_nodes.csv"))
edges <- read.csv(here("assets", "s7_edges.csv"))
```

## Panel


``` r
cls_cols <- c(R19only = "#E66100", R31only = "#0072B2",
              shared = "grey50")

n0 <- nodes[match(edges$from, nodes$name), ]
n1 <- nodes[match(edges$to, nodes$name), ]
seg <- data.frame(x0 = n0$col, y0 = n0$row,
                  x1 = n1$col, y1 = n1$row, cls = edges$cls)

ggplot(nodes, aes(col, row)) +
  geom_segment(data = seg,
               aes(x = x0, y = y0, xend = x1, yend = y1,
                   colour = cls), linewidth = 1.1,
               inherit.aes = FALSE) +
  geom_point(aes(fill = cls, shape = shape),
             size = 3, stroke = 0.5, colour = "grey20") +
  # labels left of the centre line (backbone + orange R19 arm)
  geom_text(data = ~ filter(., col <= 0),
            aes(label = name), hjust = 1, nudge_x = -0.25,
            size = 2.8, fontface = "italic") +
  # labels right of the centre line (blue R31 arms)
  geom_text(data = ~ filter(., col > 0),
            aes(label = name), hjust = 0, nudge_x = 0.25,
            size = 2.8, fontface = "italic") +
  scale_y_reverse() +
  scale_x_continuous(limits = c(-2.95, 2.95), expand = c(0, 0)) +
  scale_fill_manual(values = cls_cols,
                    labels = c(R19only = "R19 only",
                               R31only = "R31 only",
                               shared = "shared"),
                    name = NULL) +
  scale_colour_manual(values = cls_cols, guide = "none") +
  scale_shape_manual(values = c(circle = 21, square = 22),
                     labels = c(circle = "gene cluster",
                                square = "tRNA"),
                     name = NULL) +
  coord_cartesian(clip = "off") +
  theme_void(base_size = 10) +
  theme(legend.position = "bottom",
        legend.box = "horizontal",
        plot.margin = margin(6, 6, 6, 6)) +
  guides(fill = guide_legend(override.aes = list(shape = 21)),
         shape = guide_legend(override.aes = list(fill = "grey50")))
```

![plot of chunk figS7-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS7-assembly-1.png)

``` r
figS7 <- last_plot()
figS7
```

![plot of chunk figS7-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS7-assembly-2.png)

``` r
save_fig(figS7, "figS7", width_in = 5.2, height_in = 9.5)
```
