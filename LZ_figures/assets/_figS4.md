# Figure S4 — Effect of RP4 carriage in recipients on lethal zygosis {#sec-figS4}

> **Working caption** (revise with SI draft): Effect of RP4 carriage in
> recipients on lethal zygosis. Change in Rtest proportion in competition
> with a donor carrying no plasmid (salmon) or RP4v2 (teal), for test
> recipients carrying no defence (none), EcoRV, or EcoRV plus a resident
> RP4. Boxplot centre = median, boxes = Q1–Q3, whiskers = 1.5×IQR, dots =
> replicates (n = 6). Brackets: emmeans pairwise contrasts of donor
> plasmid within each recipient (\*** p < 0.001).



## Data


``` r
counts <- read.csv(lz_data("1_RP4_controls", "1_S2B_data_dtime.csv"))
```

## Wrangle


``` r
counts_S4 <- counts |>
  filter(plasmid %in% c("none", "RP4v2"),
         recipient %in% c("MGdlac ", "MGdlac pEcoRVc",
                          "MGdlac pEcoRVc RP4")) |>
  mutate(
    change_rec = freq_white - freq_white_t0,
    plasmid   = factor(plasmid, levels = c("none", "RP4v2")),
    recipient = factor(recipient,
                       levels = c("MGdlac ", "MGdlac pEcoRVc",
                                  "MGdlac pEcoRVc RP4"),
                       labels = c("none", "EcoRV", "EcoRV+RP4"))
  )
```

## Statistics


``` r
lm_A <- lm(change_rec ~ plasmid * recipient, data = counts_S4)
summary(aov(lm_A))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1 0.1870  0.1870   64.06 6.21e-09 ***
## recipient          2 1.0712  0.5356  183.45  < 2e-16 ***
## plasmid:recipient  2 0.2567  0.1283   43.96 1.21e-09 ***
## Residuals         30 0.0876  0.0029                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
posthoc_A <- emmeans_pairs(lm_A, ~ plasmid | recipient) |>
  filter(p_label != "ns") |>
  mutate(by = recipient,
         x1 = as.numeric(recipient) - 0.2,
         x2 = as.numeric(recipient) + 0.2,
         x_left = x1, x_right = x2)

ylim_A <- counts_S4 |>
  summarise(y_max = max(change_rec), y_min = min(change_rec),
            .by = recipient) |>
  mutate(y_range = pmax(y_max - y_min, 0.01),
         y_start = y_max + 0.12 * y_range)
posthoc_A <- posthoc_A |>
  left_join(ylim_A, by = c("by" = "recipient")) |>
  mutate(y = y_start, y_text = y + 0.03 * y_range,
         y_bottom = y - 0.04 * y_range)
```

## Panel

### A — change in Rtest proportion by recipient and donor plasmid


``` r
figS4 <- ggplot(counts_S4,
                aes(recipient, change_rec, fill = plasmid)) +
  geom_boxplot(outlier.shape = NA,
               position = position_dodge(0.75), width = 0.65) +
  geom_point(position = position_dodge(0.75)) +
  sig_bracket_geoms(posthoc_A) +
  scale_fill_manual(values = c(none = "#F8766D", RP4v2 = "#00BFC4"),
                    name = "Plasmid in donor") +
  theme_lz() +
  labs(x = "Test recipient", y = "change in Rtest proportion")
figS4
```

![plot of chunk figS4-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS4-assembly-1.png)

``` r
save_fig(figS4, "figS4", width_in = 5, height_in = 4)
```
