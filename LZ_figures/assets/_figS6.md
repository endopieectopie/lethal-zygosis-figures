# Figure S6 — RP4 does not cause lethal zygosis in liquid conditions {#sec-figS6}

> **Working caption** (revise with SI draft): Competitions carried out in
> liquid medium. (A) Change in Rtest proportion by recipient RM carriage
> and donor plasmid. (B) Transconjugant/recipient ratio on the same
> pairings. Boxplot centre = median, boxes = Q1–Q3, whiskers = 1.5×IQR,
> dots = replicates.



## Data

`S5_liquid/20260806_RP4.csv` — competition counts for liquid-medium
pairings.


``` r
df <- read.csv(lz_data("1_RP4_controls", "S5_liquid", "20260806_RP4.csv"))
```

## Wrangle


``` r
df <- df |>
  mutate(
    recipient_RM = recode(recipient_RM,
                          `MGdlac pEcoRVa` = "EcoRV",
                          `MGdlac `        = "none"),
    treatment = recode(treatment, `shaking` = "liquid"),
    across(c(expt, treatment, plasmid, recipient_RM), factor),
    change_rec = freq_white - freq_white_t0,
    dens_trans_lim = if_else(dens_trans == 0, 50, dens_trans)
  )

df$recipient_RM <- factor(df$recipient_RM, levels = c("none", "EcoRV"))

df_liquid <- df |> filter(treatment == "liquid")
```

## Statistics


``` r
lm1 <- lm(change_rec ~ recipient_RM * plasmid, data = df)
summary(aov(lm1))
```

```
##                      Df  Sum Sq Mean Sq F value  Pr(>F)   
## recipient_RM          1 0.04778 0.04778   8.553 0.00992 **
## plasmid               1 0.01872 0.01872   3.352 0.08581 . 
## recipient_RM:plasmid  1 0.00003 0.00003   0.005 0.94254   
## Residuals            16 0.08937 0.00559                   
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 4 observations deleted due to missingness
```

## Panels


``` r
pA <- ggplot(df_liquid, aes(recipient_RM, change_rec)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(height = 0, width = 0.16, seed = SEED) +
  facet_grid(~ plasmid) +
  theme_lz() +
  labs(x = "RM in test recipient", y = "change in Rt proportion")
```

```
## Warning in geom_jitter(height = 0, width = 0.16, seed = SEED): Ignoring unknown
## parameters: `seed`
```

``` r
pB <- ggplot(df, aes(recipient_RM, dens_trans_lim / dens_rec)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(height = 0, width = 0.16, seed = SEED) +
  facet_grid(~ plasmid) +
  scale_y_log10() +
  theme_lz() +
  labs(x = "RM in test recipient", y = "T/R ratio")
```

```
## Warning in geom_jitter(height = 0, width = 0.16, seed = SEED): Ignoring unknown
## parameters: `seed`
```

``` r
figS6 <- plot_grid(pA, pB, nrow = 2, rel_heights = c(1, 1),
                   align = "v", axis = "l", labels = c("A", "B"))
```

```
## Warning: Removed 4 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 4 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

```
## Warning: Removed 12 rows containing non-finite outside the scale range
## (`stat_boxplot()`).
```

```
## Warning: Removed 12 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

``` r
figS6
```

![plot of chunk figS6-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS6-assembly-1.png)
