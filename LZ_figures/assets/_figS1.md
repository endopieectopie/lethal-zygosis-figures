# Figure S1 — Competition microscopy and density controls {#sec-figS1}

> **Working caption** (revise with SI draft): (A) Confocal microscopy of
> competition between RM− and RM+ strains (GFP-marked recipients, PI stain
> red) at colony edges after 3 h — frames from `microscopy_used/stain_t3_*`.
> (B) Change in Rtest proportion for the RP4+pEcoRV donor condition (same
> experiment as Fig 1B). (C) Transconjugant density and (D) recipient
> density for Rref (dark red) and Rtest (orange) across donor plasmids.
> Boxplot centre = median, boxes = Q1–Q3, whiskers = 1.5×IQR, dots =
> replicates (n = 6).



## Data


``` r
counts <- read.csv(lz_data("1_RP4_controls", "1_S2B_data_dtime.csv"))
```

## Wrangle


``` r
counts <- counts |>
  mutate(
    recipient = recode(recipient, K2 = "A6.1"),
    across(c(expt, treatment, donor, plasmid, recipient), factor),
    change_rec      = freq_white - freq_white_t0,
    dens_trans_red  = dens_trans * (1 - freq_white_trans),
    dens_trans_white = dens_trans * freq_white_trans,
    dens_rec_white  = dens_rec * freq_white,
    dens_rec_red    = dens_rec * (1 - freq_white)
  )

counts_1 <- counts |>
  filter(recipient %in% c("MGdlac ", "MGdlac pEcoRVc"),
         plasmid   %in% c("none", "RP4", "RP4 pEcoRV")) |>
  droplevels()

# RP4+pEcoRV proportion panel (the group removed from Fig 1B)
counts_S1 <- counts_1 |> filter(plasmid == "RP4 pEcoRV") |> droplevels()

counts_long <- counts_1 |>
  pivot_longer(c(dens_trans_white, dens_trans_red,
                 dens_rec_white, dens_rec_red),
               names_to = c("measure", "strain"),
               names_pattern = "dens_(trans|rec)_(white|red)",
               values_to = "value") |>
  mutate(
    recipient = recode(recipient, "MGdlac " = "none", "MGdlac pEcoRVc" = "EcoRV"),
    strain    = recode(strain, white = "test", red = "ref"),
    strain    = factor(strain, levels = c("ref", "test"))
  )

trans <- counts_long |> filter(measure == "trans") |>
  mutate(dens_trans_lim = pmax(value, 500))  # detection limit floor
recip <- counts_long |> filter(measure == "rec")
```

## Statistics


``` r
lm_B <- lm(change_rec ~ recipient, data = counts_S1)
summary(lm_B)
```

```
## 
## Call:
## lm(formula = change_rec ~ recipient, data = counts_S1)
## 
## Residuals:
##      Min       1Q   Median       3Q      Max 
## -0.06801 -0.03863 -0.01125  0.02608  0.15206 
## 
## Coefficients:
##                         Estimate Std. Error t value Pr(>|t|)   
## (Intercept)              0.06661    0.02561   2.601  0.02644 * 
## recipientMGdlac pEcoRVc -0.16519    0.03622  -4.561  0.00104 **
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Residual standard error: 0.06273 on 10 degrees of freedom
## Multiple R-squared:  0.6754,	Adjusted R-squared:  0.6429 
## F-statistic: 20.81 on 1 and 10 DF,  p-value: 0.00104
```

``` r
posthoc_B <- emmeans_pairs(lm_B, ~ recipient) |>
  separate(contrast, c("rec1", "rec2"), sep = " - ") |>
  mutate(x1 = 1, x2 = 1,
         by = "RP4 pEcoRV")

ylim_B <- counts_S1 |>
  summarise(y_max = max(change_rec), y_min = min(change_rec),
            by = "RP4 pEcoRV") |>
  mutate(y_range = pmax(y_max - y_min, 0.01), y_start = y_max + 0.08 * y_range)
posthoc_B <- posthoc_B |> left_join(ylim_B, by = "by") |>
  mutate(y = y_start, y_text = y + 0.025 * y_range,
         y_bottom = y - 0.035 * y_range,
         x_left = x1 - 0.15, x_right = x2 + 0.15)

lm_C  <- lm(log10(dens_trans_lim) ~ plasmid * recipient, data = trans)
lm_Cb <- lm(log10(dens_trans_lim) ~ plasmid * strain,
            data = filter(trans, recipient == "EcoRV"))
summary(aov(lm_C)); summary(aov(lm_Cb))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1 11.208  11.208  44.185 3.77e-08 ***
## recipient          1  2.366   2.366   9.326  0.00383 ** 
## plasmid:recipient  1  1.861   1.861   7.335  0.00960 ** 
## Residuals         44 11.161   0.254                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 24 observations deleted due to missingness
```

```
##                Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid         1 11.101  11.101  205.19 5.61e-12 ***
## strain          1  4.338   4.338   80.17 1.96e-08 ***
## plasmid:strain  1  3.488   3.488   64.47 1.10e-07 ***
## Residuals      20  1.082   0.054                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 12 observations deleted due to missingness
```

``` r
lm_D <- lm(log10(value) ~ plasmid * strain,
           data = filter(recip, recipient == "EcoRV"))
summary(aov(lm_D))
```

```
##                Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid         2  4.261  2.1304   36.00 1.07e-08 ***
## strain          1  1.556  1.5556   26.29 1.63e-05 ***
## plasmid:strain  2  2.443  1.2213   20.64 2.31e-06 ***
## Residuals      30  1.775  0.0592                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Panels

### A — schematic + microscopy

The 12 cells were sliced from the supplied composite
(`assets/image for fig S1 A.png`; columns −RP4, −RP4, +RP4, +RP4;
rows GFP, PI, merge) into `assets/s1_cells/` and are re-assembled here
as 4 condition rows × 3 channel columns under the `donor / Rtest-gfp`
schematic (`assets/s1_schematic.png`, cropped from the same composite).


``` r
# 12 cells pre-composited into one raster with uniform cells, white
# gutters and baked row/column labels (R/make_s1_grid.R) — nested
# plot_grid collapsed the last row, so the grid is drawn as a unit.
micro_grid <- ggdraw() +
  draw_image(here("assets", "s1_grid.png"))

schemA <- ggdraw() +
  draw_image(here("assets", "s1_schematic.png"), width = 0.62,
             x = 0.225, y = -0.12) +
  draw_label("PI staining of single recipient strains",
             x = 0.5, y = 0.99, hjust = 0.5, vjust = 1,
             size = 9, fontface = "bold")

pA <- plot_grid(
  schemA,
  micro_grid,
  ncol = 1, rel_heights = c(0.34, 1)
)
pA
```

![plot of chunk figS1A-images](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS1A-images-1.png)

### B — change in Rtest proportion, RP4+pEcoRV donor


``` r
pB <- ggplot(counts_S1, aes(plasmid, change_rec, fill = recipient)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_dodge(0.75)) +
  sig_bracket_geoms(posthoc_B) +
  scale_fill_manual(values = rm_fills()) +
  theme_lz() + theme(legend.position = "none") +
  labs(x = "plasmid in donor strain", y = "change in\nRtest proportion",
       fill = "RM in recipient")
pB
```

![plot of chunk figS1B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS1B-1.png)

### C — transconjugant density


``` r
pC <- ggplot(trans, aes(plasmid, value, fill = recipient, col = strain)) +
  geom_boxplot(outlier.shape = NA, show.legend = c(colour = FALSE)) +
  geom_jitter(position = position_jitterdodge(jitter.height = 0,
                                              jitter.width = 0.16,
                                              dodge.width = 0.75),
              seed = SEED) +
  scale_fill_manual(values = rm_fills(), name = "RM in test\nrecipient",
                    labels = c("none", "EcoRV")) +
  scale_y_log10() +
  scale_color_manual(values = recipient_cols, name = "Recipient",
                     labels = c("ref", "test")) +
  theme_lz() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.035, 0.07),
        legend.justification = c(0, 0),
        legend.box = "horizontal",
        legend.background = element_blank(),
        legend.box.background = element_rect(colour = "black",
                                             linewidth = 0.3, fill = "white"),
        legend.box.margin = margin(3, 6, 3, 6),
        legend.title = element_text(size = 9, hjust = 0),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.9, "lines"),
        legend.margin = margin(4, 8, 4, 8)) +
  labs(x = "plasmids in donor strain", y = "transconjugants\n(cells/uL)")
```

```
## Warning in geom_jitter(position = position_jitterdodge(jitter.height = 0, :
## Ignoring unknown parameters: `seed`
```

``` r
pC
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
```

```
## Warning: Removed 28 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 24 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

![plot of chunk figS1C](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS1C-1.png)

### D — recipient density


``` r
pD <- ggplot(recip, aes(plasmid, value, fill = recipient, col = strain)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_jitterdodge(jitter.height = 0,
                                              jitter.width = 0.16,
                                              dodge.width = 0.75),
              seed = SEED) +
  scale_fill_manual(values = rm_fills()) +
  scale_y_log10() +
  scale_color_manual(values = recipient_cols) +
  theme_lz() + theme(legend.position = "none") +
  labs(x = "plasmids in donor strain", y = "recipients\n(cells/uL)")
```

```
## Warning in geom_jitter(position = position_jitterdodge(jitter.height = 0, :
## Ignoring unknown parameters: `seed`
```

``` r
pD
```

![plot of chunk figS1D](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS1D-1.png)

## Assembly


``` r
# A + B portrait side by side on top; C, D stacked below
figS1 <- plot_grid(
  plot_grid(pA, pB, nrow = 1, rel_widths = c(1.35, 1)),
  pC,
  pD,
  ncol = 1,
  rel_heights = c(2.6, 1, 1)
) + theme(plot.margin = margin(6, 6, 6, 16))
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
## log-10 transformation introduced infinite values.
```

```
## Warning: Removed 28 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 24 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

``` r
# row boundaries (top-down): top 1→0.435 | C 0.435→0.217 | D 0.217→0
# panel letters all drawn here for consistent vertical alignment
letter <- function(lbl, x, y)
  draw_label(lbl, x = x, y = y, hjust = 0, vjust = 1,
             fontface = "bold", size = 14)
figS1 <- ggdraw(figS1) +
  letter("A", 0.004, 0.995) +
  letter("B", 0.574, 0.995) +
  letter("C", 0.004, 0.43) +
  letter("D", 0.004, 0.212)
figS1
```

![plot of chunk figS1-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS1-assembly-1.png)

``` r
save_fig(figS1, "figS1", width_in = 7, height_in = 9)
```
