# Figure 2 — Defence-associated death across plasmid types {#sec-fig2}

> **Working caption** (revise with manuscript): (A) Change in Rtest
> proportion after competition with donors carrying each of 11 plasmids,
> for RM− (white) and RM+ EcoRV (grey) test recipients, across agar
> treatments. Brackets: emmeans pairwise contrasts of recipient_RM within
> each plasmid × treatment, Tukey-adjusted, p < 0.05 only.
> (B, C) For EcoRV recipients: change in Rtest proportion against
> (B) log10 transfer efficiency into the reference recipient and
> (C) restriction efficiency (bias in transfer against Rtest). Points
> coloured by donor plasmid.



## Data


``` r
counts <- read.csv(lz_data("2_wt_plm", "counts_fig2_wIncF.csv"))
```

## Wrangle


``` r
counts <- counts |>
  mutate(
    recipient_RM = recode(recipient_RM, K2 = "A6.1"),
    across(c(expt, plasmid, recipient_RM, treatment), factor),
    change_rec = freq_white - freq_white_t0,
    # pCF12 transconjugants: nothing on round plates; 10^-4 dil, 100 uL ->
    # assume half a colony => 50 per uL
    dens_trans_lim = ifelse(dens_trans == 0, 50, dens_trans),
    plasmid = factor(plasmid,
                     levels(plasmid)[c(1, 3, 8, 6, 9, 7, 5, 4, 10, 11, 2)]),
    recipient_RM = factor(recipient_RM,
                          levels(recipient_RM)[c(2, 1)])
  )

counts_agar <- counts |>
  filter(treatment != "shaking") |>
  mutate(
    dens_red_trans     = dens_trans_lim * (1 - freq_white_trans),
    dens_red_trans_lim = case_when(plasmid %in% c("pCF12", "pRK100") ~ 50,
                                   TRUE ~ dens_red_trans),
    invasion_red = dens_red_trans_lim / dens_rec / (1 - freq_white)
  )

counts_eco <- counts_agar |> filter(recipient_RM == "EcoRV")
```

## Statistics


``` r
lm3_all <- lm(change_rec ~ plasmid * treatment * recipient_RM,
              data = counts_agar)
summary(aov(lm3_all))
```

```
##                                 Df Sum Sq Mean Sq F value Pr(>F)    
## plasmid                         10 1.4047  0.1405  14.033 <2e-16 ***
## treatment                        1 0.0567  0.0567   5.660 0.0180 *  
## recipient_RM                     1 1.0816  1.0816 108.056 <2e-16 ***
## plasmid:treatment                8 0.1682  0.0210   2.100 0.0360 *  
## plasmid:recipient_RM            10 2.4983  0.2498  24.959 <2e-16 ***
## treatment:recipient_RM           1 0.0006  0.0006   0.065 0.7996    
## plasmid:treatment:recipient_RM   8 0.1887  0.0236   2.357 0.0182 *  
## Residuals                      272 2.7226  0.0100                   
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
posthoc_all <- emmeans_pairs(lm3_all, ~ recipient_RM | plasmid * treatment) |>
  filter(p.value <= 0.05) |>
  separate(contrast, c("rec1", "rec2"), sep = " - ") |>
  mutate(
    x1 = match(plasmid, levels(counts_agar$plasmid)),
    x2 = match(plasmid, levels(counts_agar$plasmid))
  ) |>
  left_join(group_y_limits(counts_agar, treatment, change_rec),
            by = c("treatment" = "by")) |>
  mutate(
    by = treatment,
    y = y_start, y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range,
    x_left = x1 - 0.15, x_right = x2 + 0.15
  )

# scatter-panel regressions (EcoRV recipients only)
lm_invb <- lm(change_rec ~ log10(invasion_red), data = counts_eco)
summary(lm_invb)
```

```
## 
## Call:
## lm(formula = change_rec ~ log10(invasion_red), data = counts_eco)
## 
## Residuals:
##      Min       1Q   Median       3Q      Max 
## -0.47747 -0.12441  0.01021  0.12732  0.35888 
## 
## Coefficients:
##                     Estimate Std. Error t value Pr(>|t|)    
## (Intercept)         -0.22184    0.02085 -10.641  < 2e-16 ***
## log10(invasion_red) -0.06145    0.01292  -4.755 6.28e-06 ***
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Residual standard error: 0.1745 on 106 degrees of freedom
##   (48 observations deleted due to missingness)
## Multiple R-squared:  0.1758,	Adjusted R-squared:  0.168 
## F-statistic: 22.61 on 1 and 106 DF,  p-value: 6.279e-06
```

``` r
lm_RMb <- lm(change_rec ~ freq_white_trans, data = counts_eco)
summary(lm_RMb)
```

```
## 
## Call:
## lm(formula = change_rec ~ freq_white_trans, data = counts_eco)
## 
## Residuals:
##      Min       1Q   Median       3Q      Max 
## -0.45362 -0.13819  0.01667  0.13429  0.39068 
## 
## Coefficients:
##                  Estimate Std. Error t value Pr(>|t|)    
## (Intercept)      -0.23059    0.02596  -8.883 7.14e-14 ***
## freq_white_trans  0.41605    0.14719   2.827  0.00582 ** 
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
## 
## Residual standard error: 0.1879 on 88 degrees of freedom
##   (66 observations deleted due to missingness)
## Multiple R-squared:  0.08323,	Adjusted R-squared:  0.07282 
## F-statistic: 7.989 on 1 and 88 DF,  p-value: 0.005823
```

## Panels

### A — change in Rtest proportion by plasmid × treatment


``` r
pA <- ggplot(counts_agar,
             aes(plasmid, change_rec, col = plasmid, fill = recipient_RM)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_dodge(0.75)) +
  facet_grid(treatment ~ .) +
  sig_bracket_geoms(posthoc_all) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_fill_manual(values = rm_fills(), name = "RM in recipient") +
  scale_color_manual(values = plasmid_cols, name = "Plasmid in donor") +
  guides(col = "none") +
  theme_lz() +
  labs(x = "plasmid", y = "change in\nRtest proportion")
legend_RM <- get_legend(pA)
pA + theme(legend.position = "none")
```

![plot of chunk fig2A](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig2A-1.png)

### B — change vs log10 transfer efficiency


``` r
pB <- ggplot(counts_eco,
             aes(log10(invasion_red), change_rec, col = plasmid)) +
  geom_point(size = 1, alpha = 0.6) +
  scale_color_manual(values = plasmid_cols, name = "Plasmid") +
  theme_lz() +
  labs(x = "log10 transfer efficiency\n(proportion of reference transconjugants)",
       y = "change in\nRtest proportion")
legend_p <- get_legend(pB)
```

```
## Warning: Removed 48 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

``` r
pB + theme(legend.position = "none")
```

```
## Warning: Removed 48 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

![plot of chunk fig2B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig2B-1.png)

### C — change vs restriction efficiency


``` r
pC <- ggplot(counts_eco,
             aes(1 - freq_white_trans, change_rec, col = plasmid)) +
  geom_point(size = 1, alpha = 0.6) +
  scale_color_manual(values = plasmid_cols, name = "Plasmid") +
  theme_lz() + theme(legend.position = "none") +
  labs(x = "restriction efficiency\n(bias in transfer against Rtest)",
       y = "change in\nRtest proportion")
pC
```

```
## Warning: Removed 66 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

![plot of chunk fig2C](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig2C-1.png)

## Assembly


``` r
fig2 <- plot_grid(
  plot_grid(pA + theme(legend.position = "none"), legend_RM,
            nrow = 1, rel_widths = c(2, 0.3), labels = c("A", "")),
  plot_grid(pB + theme(legend.position = "none"), pC, legend_p,
            nrow = 1, rel_widths = c(1, 1, 0.3), labels = c("B", "C", "")),
  nrow = 2, rel_heights = c(1, 1.15)
) + theme(plot.margin = margin(6, 6, 6, 6))
```

```
## Warning: Removed 48 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

```
## Warning: Removed 66 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

``` r
fig2
```

![plot of chunk fig2-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig2-assembly-1.png)

``` r
# save_fig(fig2, "fig2", width_in = 7.5, height_in = 5.5)
```
