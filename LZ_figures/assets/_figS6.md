# Figure S6 — RP4 effect on cell death in natural isolates {#sec-figS6}

> **Working caption** (revise with SI draft): RP4 effect on cell death in
> natural isolates. (A) Confocal microscopy images of GFP-marked
> recipients (green fluorescence) after propidium iodide (PI) staining
> (red fluorescence), depending on RP4 presence in donors and recipient
> identity, at 3 h. (B) Intensity of PI fluorescence from 0 to 5 h; grey
> points are individual regions of interest, black points and bars show
> mean ± s.e.m. per replicate.



## Data


``` r
fluo <- read.csv(lz_data("figS6", "figS6_roi_intensities.csv"))
```

## Wrangle


``` r
fluo <- fluo |>
  filter(!Recipient %in% c("EcoRVg", "Dlacg")) |>
  mutate(across(c(timepoint, treatment, replicate, pair, Donor,
                  Recipient), factor)) |>
  droplevels() |>
  mutate(facet = interaction(Donor, Recipient, sep = " ",
                             lex.order = TRUE))

fluo_reps <- fluo |>
  summarise(mean = mean(red_mean, na.rm = TRUE),
            sd   = sd(red_mean, na.rm = TRUE),
            se   = sd / sqrt(n()),
            .by  = c(Time.point, treatment, replicate, Donor, Recipient,
                     facet))
```

## Panels

### A — confocal microscopy, GFP / PI / merge

The 12 frames (2048×2048) were taken from the supplied figure assembly
(`figs_assembly/FigS6.pptx`), downscaled into `assets/s6_cells/` and
composited (label-free) into `assets/s6_grid.png` by
`R/make_s6_grid.R` — rows GFP / PI / merge; columns −RP4 R1.9,
−RP4 R1.3, +RP4 R1.9, +RP4 R1.3. Labels are drawn as editable text.


``` r
# s6_grid.png is 3200x2040 (aspect 1.5686); the chunk is sized to the same
# aspect so the image fills the panel exactly and draw_text coordinates map
# 1:1 to pixel fractions. Labels are editable text, not baked pixels.
# cells shifted left 1.5% inside s6_grid.png so columns sit over panel B's
# facets; labels use the matching canvas fractions
col_x <- c(0.1781, 0.3788, 0.5798, 0.7808)   # column centres
row_y <- c(0.8353, 0.5196, 0.2039)           # GFP / PI / merge centres
pA <- ggdraw() +
  draw_image(here("assets", "s6_grid.png")) +
  draw_text(c("GFP", "PI", "merge"), x = 0.068, y = row_y,
            size = 9, fontface = "bold", hjust = 1) +
  draw_text(c("-RP4 R1.9", "-RP4 R1.3", "+RP4 R1.9", "+RP4 R1.3"),
            x = col_x, y = 0.028, size = 9, fontface = "bold")
pA
```

![plot of chunk figS6A-images](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS6A-images-1.png)

### B — PI fluorescence intensity over time


``` r
pB <- ggplot() +
  geom_jitter(data = fluo,
              aes(as.factor(Time.point), red_mean),
              width = 0.15, height = 0, size = 0.3, col = "gray") +
  geom_point(data = fluo_reps,
             aes(as.factor(Time.point), mean), size = 1.2) +
  geom_segment(data = fluo_reps,
               aes(x = as.factor(Time.point), xend = as.factor(Time.point),
                   y = mean - se, yend = mean + se)) +
  facet_wrap(~ facet, nrow = 1) +
  theme_lz_nature() +
  theme(panel.grid.major.x = element_blank(),
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = margin(5.5, 55, 5.5, 10)) +
  labs(x = "time (h)", y = "PI intensity")
pB
```

![plot of chunk figS6B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS6B-1.png)

## Assembly


``` r
figS6 <- plot_grid(pA, pB, ncol = 1, rel_heights = c(1.7, 1),
                   labels = c("A", "B"), label_size = 14)
figS6
```

![plot of chunk figS6-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS6-assembly-1.png)

``` r
save_fig(figS6, "figS6", width_in = 7, height_in = 7.5)
# per-panel exports (NatRev: each panel as a separate file)
save_fig(pA, "figS6_A", width_in = 7, height_in = 4.46)
save_fig(pB, "figS6_B", width_in = 6.5, height_in = 2.5)
```
