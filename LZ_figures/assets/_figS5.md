# Figure S5 — Lethal zygosis is frequency dependent {#sec-figS5}

> **Working caption** (revise with SI draft): Change in the proportion of
> the RM recipient after competition against an RP4 donor, across
> starting donor frequencies. Boxplot centre = median, boxes = Q1–Q3,
> whiskers = 1.5×IQR, dots = replicates.



## Data

`S4_fdpdce/counts_time.csv` — competition counts across a gradient of
initial donor proportions.


``` r
counts_all <- read.csv(lz_data("1_RP4_controls", "S4_fdpdce",
                               "counts_time.csv"))
```

## Wrangle


``` r
counts_all <- counts_all |>
  mutate(
    across(c(treatment, donor, plasmid, recipient, rep, date), factor),
    prop_don = factor(prop_don / 100)
  )

counts_fd <- counts_all |> filter(treatment != "")
```

## Panel


``` r
figS5 <- ggplot(counts_fd,
                aes(prop_don, prop_rec_w - prop_rec_w_t0)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(height = 0, width = 0.16, seed = SEED) +
  theme_lz() +
  labs(x = "initial proportion of donors",
       y = "change in proportion RM recipient")
```

```
## Warning in geom_jitter(height = 0, width = 0.16, seed = SEED): Ignoring unknown
## parameters: `seed`
```

``` r
figS5
```

```
## Warning: Removed 1 row containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 1 row containing missing values or values outside the scale range
## (`geom_point()`).
```

![plot of chunk figS5-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS5-assembly-1.png)
