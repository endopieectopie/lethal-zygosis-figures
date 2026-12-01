# Figure 3 — RM systems shield recipients from plasmid cost {#sec-fig3}

> **Working caption** (revise with manuscript): Plasmid effect on
> recipient cell density (ratio of recipient density with vs without the
> plasmid in the donor, log10 scale) for each RM system carried by the
> test recipient, faceted by donor plasmid. Brackets: Dunnett contrasts
> of each RM recipient against the RM− control (`none`) within each
> plasmid, p < 0.05 only.



## Data


``` r
df <- read.csv(lz_data("3_screenRM", "counts_clean2.csv"))
```

## Wrangle


``` r
plot_df <- df |>
  mutate(
    date = factor(date),
    # facet order = Fig 2 x-axis rank order (subset to plasmids present)
    plasmid = factor(plasmid,
                     levels = plasmid_levels_wa[plasmid_levels_wa %in% plasmid]),
    recipient = recode(as.character(recipient), MGdlac = "none"),
    recipient = factor(recipient,
                       levels = c("none",
                                  setdiff(unique(recipient), "none"))),
    plm_effect = dens_rec / dens_rec_nop
  ) |>
  filter(is.finite(plm_effect), plm_effect > 0)

# RM carriage palette (Wes Anderson trial): Darjeeling1 interpolated
recipient_colors <- rm_carriage_cols[levels(plot_df$recipient)]

# facet strip fills keyed to the shared plasmid palette
strip_fill  <- unname(plasmid_cols[levels(plot_df$plasmid)])
strip_label <- contrast_text(strip_fill)
```

## Statistics


``` r
lm1 <- lm(log10(plm_effect) ~ plasmid * recipient, data = plot_df)
summary(aov(lm1))
```

```
##                    Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid             5 11.007  2.2015  41.786  < 2e-16 ***
## recipient           5  4.826  0.9651  18.318 3.02e-14 ***
## plasmid:recipient  25  8.374  0.3350   6.358 8.22e-14 ***
## Residuals         154  8.113  0.0527                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
dunnett_df <- emmeans(lm1, ~ recipient | plasmid) |>
  contrast(method = "trt.vs.ctrl", ref = 1, adjust = "dunnett") |>
  as.data.frame() |>
  filter(!is.na(p.value), p.value < 0.05) |>
  mutate(
    recipient = sub(" - none$", "", contrast),
    p_label = p_to_label(p.value)
  ) |>
  left_join(
    plot_df |>
      group_by(plasmid) |>
      summarise(y_max = max(plm_effect, na.rm = TRUE), .groups = "drop"),
    by = "plasmid"
  ) |>
  group_by(plasmid) |>
  arrange(recipient) |>
  mutate(
    x_start = 1,
    x_end = match(recipient, levels(plot_df$recipient)),
    y = y_max * 10^(0.12 * row_number()),
    y_text = y * 1.08
  ) |>
  ungroup()
dunnett_df
```

```
## # A tibble: 9 × 14
##   contrast plasmid estimate    SE    df t.ratio  p.value recipient p_label y_max
##   <fct>    <fct>      <dbl> <dbl> <dbl>   <dbl>    <dbl> <chr>     <chr>   <dbl>
## 1 EcoBI -… pOX38     -0.707 0.154   154   -4.59 4.42e- 5 EcoBI     ***     0.893
## 2 EcoBI -… RP4       -0.395 0.133   154   -2.98 1.52e- 2 EcoBI     *       1.1  
## 3 EcoP15 … pB10      -0.922 0.145   154   -6.35 1.16e- 8 EcoP15    ***     0.733
## 4 EcoRI -… pB10      -0.394 0.145   154   -2.71 3.26e- 2 EcoRI     *       0.733
## 5 EcoRV -… pOX38     -0.435 0.154   154   -2.83 2.38e- 2 EcoRV     *       0.893
## 6 EcoRV -… pCU1      -0.773 0.154   154   -5.02 6.92e- 6 EcoRV     ***     1.26 
## 7 EcoRV -… RP4       -1.08  0.133   154   -8.15 6.12e-13 EcoRV     ***     1.1  
## 8 EcoRV -… pB10      -0.772 0.145   154   -5.32 1.81e- 6 EcoRV     ***     0.733
## 9 EcoVIII… pB10      -0.657 0.139   154   -4.73 2.49e- 5 EcoVIII   ***     0.733
## # ℹ 4 more variables: x_start <dbl>, x_end <int>, y <dbl>, y_text <dbl>
```

## Panel — plasmid effect by recipient RM carriage


``` r
p3 <- ggplot(plot_df,
             aes(recipient, plm_effect,
                 colour = recipient, fill = recipient)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1, seed = SEED,
              show.legend = FALSE) +
  facet_grid2(~ plasmid,
              strip = strip_themed(
                background_x = elem_list_rect(fill = strip_fill),
                text_x = elem_list_text(colour = strip_label,
                                        face = "bold"))) +
  geom_segment(data = dunnett_df, inherit.aes = FALSE,
               aes(x = x_start, xend = x_end, y = y, yend = y)) +
  geom_segment(data = dunnett_df, inherit.aes = FALSE,
               aes(x = x_start, xend = x_start, y = y * 0.96, yend = y)) +
  geom_segment(data = dunnett_df, inherit.aes = FALSE,
               aes(x = x_end, xend = x_end, y = y * 0.96, yend = y)) +
  geom_text(data = dunnett_df, inherit.aes = FALSE, colour = "black",
            size = 4,
            aes(x = (x_start + x_end) / 2, y = y_text, label = p_label)) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.12))) +
  scale_color_manual(values = recipient_colors, drop = FALSE,
                     name = "RM carriage") +
  scale_fill_manual(values = scales::alpha(recipient_colors, 0.3),
                    drop = FALSE, name = "RM carriage") +
  theme_lz() +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  labs(x = "plasmid", y = "plasmid effect on cell density")
```

```
## Warning in geom_jitter(width = 0.2, height = 0, size = 1, seed = SEED,
## show.legend = FALSE): Ignoring unknown parameters: `seed`
```

``` r
p3
```

![plot of chunk fig3A](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig3A-1.png)

## Assembly


``` r
fig3 <- p3 + theme(plot.margin = margin(6, 6, 6, 6))
fig3
```

![plot of chunk fig3-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig3-assembly-1.png)

``` r
# save_fig(fig3, "fig3", width_in = 9, height_in = 4.5)
```
