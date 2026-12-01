# Figure S3 — Effect of RP4 knockout mutants on lethal zygosis {#sec-figS3}

> **Working caption** (revise with SI draft): Effect of RP4 knockout
> mutants (doriT, dtrbC, dtrbK) on lethal zygosis. (A) Change in Rtest
> proportion for donor RP4 variants. (B) Transconjugant and (C) recipient
> densities for Rref (dark red) and Rtest (orange) across donor plasmids.
> Boxplot centre = median, boxes = Q1–Q3, whiskers = 1.5×IQR, dots =
> replicates.



## Data

`S2/1_S2A_dtime.csv` — competition counts for the RP4 knockout mutants.


``` r
counts <- read.csv(lz_data("1_RP4_controls", "S2", "1_S2A_dtime.csv"))
```

## Wrangle


``` r
counts <- counts |>
  mutate(
    recipient = recode(recipient, EcoRVk = "EcoRV", RMneg = "none"),
    across(c(expt, treatment, donor, plasmid, recipient), factor),
    change_rec       = freq_white - freq_white_t0,
    dens_trans_red   = dens_trans * (1 - freq_white_trans),
    dens_trans_white = dens_trans * freq_white_trans,
    dens_rec_white   = dens_rec * freq_white,
    dens_rec_red     = dens_rec * (1 - freq_white)
  )

counts$recipient <- factor(counts$recipient, levels = c("none", "EcoRV"))

counts_long <- counts |>
  pivot_longer(c(dens_trans_white, dens_trans_red,
                 dens_rec_white, dens_rec_red),
               names_to = c("measure", "strain"),
               names_pattern = "dens_(trans|rec)_(white|red)",
               values_to = "value") |>
  mutate(strain = recode(strain, white = "test", red = "ref"),
         strain = factor(strain, levels = c("ref", "test")))

trans <- counts_long |> filter(measure == "trans") |>
  mutate(dens_trans_lim = pmax(value, 500))  # detection limit floor
recip <- counts_long |> filter(measure == "rec")
```

## Statistics


``` r
lm_A <- lm(change_rec ~ plasmid * recipient, data = counts)
summary(aov(lm_A))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            4 0.2999  0.0750   6.430 0.000296 ***
## recipient          1 0.4556  0.4556  39.078 8.89e-08 ***
## plasmid:recipient  4 0.3726  0.0931   7.989 4.64e-05 ***
## Residuals         50 0.5830  0.0117                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
posthoc_A <- emmeans_pairs(lm_A, ~ recipient | plasmid) |>
  filter(p.value <= 0.05) |>
  separate(contrast, c("rec1", "rec2"), sep = " - ") |>
  mutate(x1 = match(plasmid, levels(counts$plasmid)),
         x2 = match(plasmid, levels(counts$plasmid)))

ylim_A <- group_y_limits(counts, plasmid, change_rec)
posthoc_A <- sig_brackets(posthoc_A, ylim_A, by = "plasmid")

lm_B  <- lm(log10(dens_trans_lim) ~ plasmid * recipient, data = trans)
lm_Bb <- lm(log10(dens_trans_lim) ~ plasmid * strain,
            data = filter(trans, recipient == "EcoRV"))
summary(aov(lm_B)); summary(aov(lm_Bb))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1 21.561  21.561  62.193 5.88e-10 ***
## recipient          1  7.400   7.400  21.345 3.34e-05 ***
## plasmid:recipient  1  2.339   2.339   6.746   0.0127 *  
## Residuals         44 15.254   0.347                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 72 observations deleted due to missingness
```

```
##                Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid         1  4.849   4.849   241.4 1.25e-12 ***
## strain          1  9.277   9.277   461.9 2.72e-15 ***
## plasmid:strain  1  4.849   4.849   241.4 1.25e-12 ***
## Residuals      20  0.402   0.020                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 36 observations deleted due to missingness
```

## Panels

### A — change in Rtest proportion by RP4 variant


``` r
pA <- ggplot(counts, aes(plasmid, change_rec, fill = recipient)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_dodge(0.75)) +
  sig_bracket_geoms(posthoc_A) +
  scale_fill_manual(values = rm_fills()) +
  theme_lz() + theme(legend.position = "none") +
  labs(x = "RP4 variant", y = "change in\nRtest proportion",
       fill = "RM in recipient")
pA
```

![plot of chunk figS3A](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS3A-1.png)

### B — transconjugant density


``` r
pB <- ggplot(trans, aes(plasmid, value, fill = recipient, col = strain)) +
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
  theme_lz() + theme(legend.position = "none") +
  labs(x = "RP4 variant", y = "transconjugants\n(cells/uL)")
```

```
## Warning in geom_jitter(position = position_jitterdodge(jitter.height = 0, :
## Ignoring unknown parameters: `seed`
```

``` r
pB
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
```

```
## Warning: Removed 83 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 72 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

![plot of chunk figS3B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS3B-1.png)

### C — recipient density


``` r
pC <- ggplot(recip, aes(plasmid, value, fill = recipient, col = strain)) +
  geom_boxplot(outlier.shape = NA, show.legend = c(colour = FALSE)) +
  geom_jitter(position = position_jitterdodge(jitter.height = 0,
                                              jitter.width = 0.16,
                                              dodge.width = 0.75),
              seed = SEED) +
  scale_fill_manual(values = rm_fills()) +
  scale_y_log10() +
  scale_color_manual(values = recipient_cols) +
  theme_lz() + theme(legend.position = "none") +
  labs(x = "RP4 variant", y = "recipients\n(cells/uL)")
```

```
## Warning in geom_jitter(position = position_jitterdodge(jitter.height = 0, :
## Ignoring unknown parameters: `seed`
```

``` r
pC
```

![plot of chunk figS3C](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS3C-1.png)

## Assembly

Shared legend (RM fill + ref/test colours) is drawn above the panels,
as in the manuscript figure.


``` r
leg_fill <- get_legend(
  pA + theme(legend.position = "top",
             legend.title = element_text(size = 9),
             legend.text = element_text(size = 9),
             legend.box.margin = margin(0, 0, 0, 0)) +
    guides(fill = guide_legend(title = "RM in test\nrecipient",
                               title.position = "left",
                               label.position = "right")))
leg_col <- get_legend(
  ggplot(trans, aes(plasmid, value, col = strain)) +
    geom_boxplot() +
    scale_color_manual(values = recipient_cols, name = "Recipient",
                       labels = c("ref", "test")) +
    theme_lz() +
    theme(legend.position = "top",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.box.margin = margin(0, 0, 0, 0)) +
    guides(colour = guide_legend(title.position = "left",
                                 label.position = "right")))
```

```
## Warning: Removed 72 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

``` r
legends <- plot_grid(leg_fill, leg_col, nrow = 1,
                     rel_widths = c(1.35, 1), align = "h")

figS3 <- plot_grid(legends, pA, pB, pC, ncol = 1,
                   rel_heights = c(0.14, 1, 1, 1),
                   labels = c("", "A", "B", "C"), label_size = 14)
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
```

```
## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
```

```
## Warning: Removed 83 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 72 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

``` r
figS3
```

![plot of chunk figS3-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS3-assembly-1.png)
