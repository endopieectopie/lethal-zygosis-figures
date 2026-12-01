# Figure S8 — RP4 effect on cell death in natural isolates {#sec-figS8}

> **Working caption** (revise with SI draft): RP4 effect on cell death in
> natural isolates. (A) Confocal microscopy images of GFP-marked
> recipients (green fluorescence) after propidium iodide (PI) staining
> (red fluorescence), depending on RP4 presence in donors and recipient
> identity, at 3 h. (B) Intensity of PI fluorescence from 0 to 5 h; grey
> points are individual regions of interest, black points and bars show
> mean ± s.e.m. per replicate.



## Data


``` r
fluo <- read.csv(lz_data("4_nat_isolates", "PIstain_roi_intensities.csv"))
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
(`figs_assembly/FigS8.pptx`), downscaled into `assets/s8_cells/` and
composited with labels into `assets/s8_grid.png` by
`R/make_s8_grid.R` — rows GFP / PI / merge; columns −RP4 R1.9,
−RP4 R1.3, +RP4 R1.9, +RP4 R1.3.


``` r
pA <- ggdraw() +
  draw_image(here("assets", "s8_grid.png"))
pA
```

![plot of chunk figS8A-images](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS8A-images-1.png)

### B — PI fluorescence intensity over time


``` r
pB <- ggplot() +
  geom_jitter(data = fluo,
              aes(as.factor(Time.point), red_mean),
              width = 0.15, height = 0, size = 0.1, col = "gray") +
  geom_point(data = fluo_reps,
             aes(as.factor(Time.point), mean), size = 0.5) +
  geom_segment(data = fluo_reps,
               aes(x = as.factor(Time.point), xend = as.factor(Time.point),
                   y = mean - se, yend = mean + se)) +
  facet_wrap(~ facet, nrow = 1) +
  theme_lz() +
  theme(panel.grid.major.x = element_blank(),
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = margin(5.5, 55, 5.5, 5.5)) +
  labs(x = "time (h)", y = "PI\nintensity")
pB
```

![plot of chunk figS8B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS8B-1.png)

## Assembly


``` r
figS8 <- plot_grid(pA, pB, ncol = 1, rel_heights = c(1.7, 1),
                   labels = c("A", "B"), label_size = 14)
figS8
```

![plot of chunk figS8-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS8-assembly-1.png)

``` r
save_fig(figS8, "figS8", width_in = 7, height_in = 7.5)
```
