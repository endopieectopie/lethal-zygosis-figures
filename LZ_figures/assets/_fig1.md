# Figure 1 — EcoRV carriage leads to death in the presence of RP4

> **Working caption** (revise with draft): EcoRV carriage leads to death in
> the presence of conjugative plasmid RP4 by preventing plasmid
> establishment. (A) Experimental design. (B) Change in proportion of
> Rtest vs Rref recipients with donor carrying no plasmid or RP4.
> (C) PI fluorescence intensity over 5 h by RP4/EcoRV presence. Boxplot
> centre = median, boxes = Q1–Q3, whiskers = 1.5×IQR, dots = replicates
> (n = 6). RP4+pEcoRV donor data, density panels and microscopy images are
> in @sec-figS1.



## Data

`1_S2B_data_dtime.csv` — competition counts (panel B).
`all_roi_intensities.csv` — PI fluorescence quantification (panel C).


``` r
counts <- read.csv(lz_data("1_RP4_controls", "1_S2B_data_dtime.csv"))
fluo   <- read.csv(lz_data("1_RP4_controls", "all_roi_intensities.csv"))
glimpse(counts)
```

```
## Rows: 72
## Columns: 12
## $ expt             <int> 20260806, 20260806, 20260806, 20260806, 20260806, 202…
## $ treatment        <chr> "agar concentrated", "agar concentrated", "agar conce…
## $ donor            <chr> "MGddap", "MGddap", "MGddap", "MGddap", "MGddap", "MG…
## $ plasmid          <chr> "none", "none", "none", "none", "none", "none", "none…
## $ recipient        <chr> "MGdlac ", "MGdlac ", "MGdlac ", "MGdlac ", "MGdlac "…
## $ rep              <int> 1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5, 6,…
## $ dens_rec         <int> 227000, 119000, 255000, 342000, 389000, 434000, 19100…
## $ freq_white       <dbl> 0.6079295, 0.5546218, 0.5686275, 0.5730994, 0.6401028…
## $ freq_white_trans <dbl> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
## $ dens_trans       <int> NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, N…
## $ dens_don         <int> 200000, 90000, 110000, 160000, 200000, 140000, 160000…
## $ freq_white_t0    <dbl> 0.5336323, 0.5294118, 0.5589226, 0.4439462, 0.4956140…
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

# Fig 1 panel B: MGdlac vs pEcoRVc recipients; no-plasmid and RP4 donors.
# RP4+pEcoRV donor data -> Fig S1 (same experiment, same rows).
counts_1 <- counts |>
  filter(recipient %in% c("MGdlac ", "MGdlac pEcoRVc"),
         plasmid   %in% c("none", "RP4")) |>
  droplevels()
```

## Statistics

Change in test-recipient proportion, two-way model `plasmid × recipient`.


``` r
lm_B <- lm(change_rec ~ plasmid * recipient, data = counts_1)
summary(aov(lm_B))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1 0.2809  0.2809   54.59 3.89e-07 ***
## recipient          1 0.7984  0.7984  155.17 7.01e-11 ***
## plasmid:recipient  1 0.1867  0.1867   36.30 6.86e-06 ***
## Residuals         20 0.1029  0.0051                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
posthoc_B <- emmeans_pairs(lm_B, ~ recipient | plasmid) |>
  filter(!p.value > 0.05) |>
  separate(contrast, c("rec1", "rec2"), sep = " - ") |>
  mutate(x1 = match(plasmid, levels(counts_1$plasmid)),
         x2 = match(plasmid, levels(counts_1$plasmid)))

ylim_B <- counts_1 |>
  group_by(by = plasmid) |>
  summarise(y_max = max(change_rec), y_min = min(change_rec), .groups = "drop") |>
  mutate(y_range = pmax(y_max - y_min, 0.01), y_start = y_max + 0.08 * y_range)

posthoc_B <- sig_brackets(posthoc_B, ylim_B, by = "plasmid")
```

PI fluorescence at T5, one-way across imaging replicates.


``` r
fluo <- fluo |>
  mutate(across(c(timepoint, treatment, replicate, pair, Donor, Recipient), factor)) |>
  filter(Recipient %in% c("EcoRVg", "Dlacg")) |>
  droplevels()
# replicate ids -> donor x recipient combinations:
# 4 = -RP4/Dlacg, 2 = -RP4/EcoRVg, 8 = +RP4/Dlacg, 6 = +RP4/EcoRVg
fluo$replicate <- factor(
  fluo$replicate,
  levels = c(4, 2, 8, 6),
  labels = c("-RP4\n-EcoRV", "-RP4\n+EcoRV",
             "+RP4\n-EcoRV", "+RP4\n+EcoRV")
)

lm_C <- lm(red_mean ~ replicate, data = filter(fluo, timepoint == "T5"))
summary(aov(lm_C))
```

```
##             Df Sum Sq Mean Sq F value Pr(>F)    
## replicate    3  33982   11327   59.65 <2e-16 ***
## Residuals   76  14432     190                   
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
TukeyHSD(aov(lm_C))
```

```
##   Tukey multiple comparisons of means
##     95% family-wise confidence level
## 
## Fit: aov(formula = lm_C)
## 
## $replicate
##                                diff        lwr      upr     p adj
## -RP4\n+EcoRV--RP4\n-EcoRV  3.593142 -7.8535715 15.03986 0.8426685
## +RP4\n-EcoRV--RP4\n-EcoRV 11.946651  0.4999373 23.39336 0.0374290
## +RP4\n+EcoRV--RP4\n-EcoRV 51.712679 40.2659651 63.15939 0.0000000
## +RP4\n-EcoRV--RP4\n+EcoRV  8.353509 -3.0932047 19.80022 0.2296355
## +RP4\n+EcoRV--RP4\n+EcoRV 48.119537 36.6728232 59.56625 0.0000000
## +RP4\n+EcoRV-+RP4\n-EcoRV 39.766028 28.3193144 51.21274 0.0000000
```

## Panels

### A — experimental design

Schematic provided as `assets/Competitive lethal zygosis assays.png`.


``` r
pA <- ggdraw() +
  draw_image(here("assets", "schematic_A_trimmed.png"),
             width = 0.96, y = -0.07) +
  draw_label("Competitive lethal zygosis assay", x = 0.5, y = 0.98,
             hjust = 0.5, vjust = 1, size = 11, fontface = "bold")
pA
```

![plot of chunk fig1A](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig1A-1.png)

### B — change in Rtest proportion


``` r
pB <- ggplot(counts_1, aes(plasmid, change_rec, fill = recipient)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_dodge(0.75)) +
  sig_bracket_geoms(posthoc_B) +
  scale_fill_manual(values = rm_fills(),
                    labels = c("none", "EcoRV")) +
  scale_color_manual(values = c9Palette) +
  guides(fill = guide_legend(title = "RM in test\nrecipient",
                             title.position = "top", nrow = 2)) +
  theme_lz() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.02, 0.02),
        legend.justification = c(0, 0),
        legend.background = element_rect(colour = "black", linewidth = 0.3,
                                         fill = "white"),
        legend.title = element_text(size = 9, hjust = 0),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.9, "lines"),
        legend.margin = margin(4, 6, 4, 6)) +
  labs(x = "plasmids in donor strain", y = "change in\nRtest proportion",
       fill = "RM in recipient")
pB
```

![plot of chunk fig1B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig1B-1.png)

### C — PI fluorescence intensity over time


``` r
fluo_reps <- fluo |>
  group_by(Time.point, treatment, replicate, Donor, Recipient) |>
  summarise(mean = mean(red_mean, na.rm = TRUE),
            sd   = sd(red_mean, na.rm = TRUE),
            se   = sd / sqrt(n()), .groups = "drop")

pC <- ggplot() +
  geom_jitter(data = fluo, aes(as.factor(Time.point), red_mean),
              width = 0.15, height = 0, size = 0.1, col = "gray",
              seed = SEED) +
  geom_point(data = fluo_reps, aes(as.factor(Time.point), mean), size = 0.5) +
  geom_segment(data = fluo_reps,
               aes(x = as.factor(Time.point), xend = as.factor(Time.point),
                   y = mean - se, yend = mean + se)) +
  facet_grid(~ replicate) +
  theme_lz_fluo() +
  theme(strip.background = element_rect(fill = "white", colour = "grey50",
                                        linewidth = 0.4)) +
  labs(x = "time (h)", y = "PI\nintensity")
```

```
## Warning in geom_jitter(data = fluo, aes(as.factor(Time.point), red_mean), :
## Ignoring unknown parameters: `seed`
```

``` r
pC
```

![plot of chunk fig1C](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig1C-1.png)

## Assembly


``` r
fig1 <- plot_grid(
  pA, pB, pC,
  nrow = 3, labels = c("A", "B", "C"),
  rel_heights = c(0.65, 1, 0.85)
) + theme(plot.margin = margin(6, 6, 6, 6))
fig1
```

![plot of chunk fig1-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig1-assembly-1.png)

``` r
# save_fig(fig1, "fig1", width_in = 5, height_in = 5)
```
