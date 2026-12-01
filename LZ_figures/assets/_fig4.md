# Figure 4 — Natural isolates and the R1.9 Type II RM locus {#sec-fig4}

> **Working caption** (revise with manuscript): (A) E. coli isolates R1.9
> and R3.1 sampled from grazing cattle in the same field. (B) Change in
> gfp-marked recipient proportion after 3 h agar mating with donor ± RP4;
> marking schemes shown above each facet. (C) Confocal microscopy of the
> mating colonies (GFP green, RFP magenta) and the RFP:GFP fluorescence
> ratio over time (mean ± SE). (D) R1.9 Type II RM locus (EcoO109IM,
> EcoO109IR, EcoO109IREP); left, % 5mC at RGGNCCY sites in R1.9 vs R3.1;
> right, transconjugant/recipient ratio for RP4 and pOX38 in R1.9 vs
> R1.9 dRM recipients. (E) Change in R1.9 proportion vs R3.1 rfp with
> donor ± pOX38 for wt and dRM R1.9 variants.



## Data


``` r
df         <- read.csv(lz_data("4_nat_isolates", "all_cpet_data.csv"))
fluo       <- read.csv(lz_data("4_nat_isolates", "cpet_roi_intensities.csv"))
counts_met <- read.csv(lz_data("4_nat_isolates", "comp_EcoO109M.csv"))
counts_tra <- read.csv(lz_data("4_nat_isolates", "tra_mutant.csv"))
```

## Wrangle


``` r
df <- df |>
  mutate(
    recipient = recode(recipient,
                       `K9-GFP/K10-RFP`  = "R1.9 gfp",
                       `K10-GFP/K9-RFP`  = "R3.1 gfp",
                       `K9 v K10-RFP`    = "wt",
                       `K9dRM v K10-RFP` = "dRM"),
    plasmid = recode(plasmid, `pOX-38` = "pOX38"),
    across(c(date, treatment, donor, plasmid, recipient), factor),
    change_rec = freq_white - freq_white_t0
  )

# panel B: marked strains, none / RP4 donors
counts_4b <- df |>
  filter(recipient %in% c("R1.9 gfp", "R3.1 gfp"),
         plasmid %in% c("none", "RP4")) |>
  droplevels()

# panel E: unmarked R1.9 wt / dRM vs R3.1 rfp (20261106 experiment)
counts_e <- df |>
  filter(date == "20261106") |>
  droplevels() |>
  mutate(recipient = factor(recipient, levels = c("wt", "dRM")))

# panel C: fluorescence ratio per roi, summarised over replicates
fluo <- fluo |>
  mutate(
    Donor = factor(Donor, levels = c("- RP4", "+ RP4", "Donor less")),
    across(c(timepoint, treatment, replicate, pair, Recipient), factor)
  )

fluo_reps <- fluo |>
  group_by(timepoint, Donor, Recipient) |>
  summarise(mean = mean(`ratio.red.green.fluorescence`, na.rm = TRUE),
            sd   = sd(`ratio.red.green.fluorescence`, na.rm = TRUE),
            se   = sd / sqrt(n()),
            .groups = "drop")

# panel D-left: 5mC at RGGNCCY sites, lab strain MG1655 excluded
counts_met <- counts_met |>
  mutate(strain = recode(strain, R19 = "R1.9", R31 = "R3.1"),
         strain = factor(strain, levels = c("R1.9", "R3.1", "MG1655")))

counts_met_plot <- counts_met |>
  filter(strain != "MG1655") |>
  droplevels()

# panel D-right: transconjugant/recipient ratio with detection-limit floor
counts_tra <- counts_tra |>
  mutate(
    recipient = recode(recipient, "R1.9delta" = "R1.9 dRM"),
    plasmid   = recode(plasmid, "pOX-38" = "pOX38"),
    across(c(date, treatment, donor, recipient, rep), factor),
    plasmid   = factor(plasmid, levels = c("RP4", "pOX38")),
    dens_rec   = rec_CFU   * 10^rec_dil   / 10,
    dens_trans = trans_CFU * 10^trans_dil / 10,
    threshold  = factor(if_else(trans_CFU == 0, "yes", "no")),
    dens_trans_lim = if_else(threshold == "yes",
                             0.5 * 10^trans_dil / 0.01 / 1000,
                             dens_trans)
  )
```

## Statistics


``` r
# panel B: plasmid effect within each marked recipient
lm_B <- lm(change_rec ~ plasmid * recipient, data = counts_4b)
summary(aov(lm_B))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1 0.0061  0.0061   0.697    0.414    
## recipient          1 0.5884  0.5884  67.694 7.54e-08 ***
## plasmid:recipient  1 0.4459  0.4459  51.306 6.15e-07 ***
## Residuals         20 0.1738  0.0087                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
posthoc_B <- emmeans_pairs(lm_B, ~ plasmid | recipient) |>
  separate(contrast, c("plasmid1", "plasmid2"), sep = " - ") |>
  filter(plasmid1 == "none" | plasmid2 == "none") |>
  mutate(x1 = match(plasmid1, levels(counts_4b$plasmid)),
         x2 = match(plasmid2, levels(counts_4b$plasmid))) |>
  sig_brackets(group_y_limits(counts_4b, recipient, change_rec),
               by = "recipient")

# panel E: (i) plasmid contrast none vs pOX38 within the wt recipient only;
# (ii) recipient contrast wt vs dRM within pOX38 (the two dodged teal boxes).
# x-axis is recipient, plasmids are dodged at +-0.1875 (dodge.width 0.75)
lm_E <- lm(change_rec ~ plasmid * recipient, data = counts_e)
summary(aov(lm_E))
```

```
##                   Df  Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1 0.12907 0.12907  40.051 3.55e-06 ***
## recipient          1 0.01505 0.01505   4.670   0.0430 *  
## plasmid:recipient  1 0.01486 0.01486   4.612   0.0442 *  
## Residuals         20 0.06445 0.00322                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

``` r
dodge_off <- 0.75 / 4

ph_wt <- emmeans_pairs(lm_E, ~ plasmid | recipient) |>
  filter(recipient == "wt") |>
  separate(contrast, c("plasmid1", "plasmid2"), sep = " - ") |>
  mutate(x_left  = match(recipient, levels(counts_e$recipient)) - dodge_off,
         x_right = match(recipient, levels(counts_e$recipient)) + dodge_off) |>
  left_join(group_y_limits(counts_e, recipient, change_rec),
            by = c("recipient" = "by"))

ph_pox <- emmeans_pairs(lm_E, ~ recipient | plasmid) |>
  filter(plasmid == "pOX38") |>
  separate(contrast, c("strain1", "strain2"), sep = " - ") |>
  mutate(x_left  = match(strain1, levels(counts_e$recipient)) + dodge_off,
         x_right = match(strain2, levels(counts_e$recipient)) + dodge_off,
         # stack in the free space above the wt bracket
         y_max   = max(counts_e$change_rec, na.rm = TRUE),
         y_min   = min(counts_e$change_rec, na.rm = TRUE),
         y_range = pmax(y_max - y_min, 0.01),
         y_start = y_max + 0.2 * y_range)

posthoc_E <- bind_rows(ph_wt, ph_pox) |>
  mutate(x_mid    = (x_left + x_right) / 2,
         y        = y_start,
         y_text   = y + 0.025 * y_range,
         y_bottom = y - 0.035 * y_range)

# panel D-right: plasmid x recipient interaction on T/R ratio (log10)
lm_tra <- lm(log10(dens_trans_lim / dens_rec) ~ plasmid * recipient,
             data = counts_tra)
summary(aov(lm_tra))
```

```
##                   Df Sum Sq Mean Sq F value   Pr(>F)    
## plasmid            1  48.15   48.15  124.18 5.70e-11 ***
## recipient          1   8.53    8.53   21.99 9.15e-05 ***
## plasmid:recipient  1   7.98    7.98   20.57 0.000135 ***
## Residuals         24   9.31    0.39                     
## ---
## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Panels

### A — isolates schematic


``` r
pA <- ggdraw() +
  draw_image(here("assets", "fig4A_schematic.png"),
             width = 0.8, x = 0.14, y = 0.02)
pA
```

![plot of chunk fig4A](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig4A-1.png)

### B — change in gfp proportion vs RP4 donor


``` r
schemB <- ggdraw() +
  draw_image(here("assets", "fig4B_schematic.png"), width = 0.9, x = 0.1)

gB <- ggplot(counts_4b, aes(plasmid, change_rec, col = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1, seed = SEED) +
  sig_bracket_geoms(posthoc_B) +
  facet_grid(~ recipient) +
  scale_color_manual(values = plasmid_cols) +
  coord_cartesian(ylim = c(-0.5, 0.56)) +
  theme_lz() +
  theme(strip.background = element_rect(fill = "white", colour = "grey50"),
        legend.position = "inside",
        legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.8, "lines"),
        legend.background = element_rect(colour = "black", linewidth = 0.3,
                                         fill = "white"),
        legend.margin = margin(3, 6, 3, 6)) +
  labs(x = "plasmid in donor strain", y = "change in gfp proportion",
       colour = "Plasmid")
```

```
## Warning in geom_jitter(width = 0.2, height = 0, size = 1, seed = SEED):
## Ignoring unknown parameters: `seed`
```

``` r
pB <- plot_grid(schemB, gB, ncol = 1, rel_heights = c(0.32, 1))
pB
```

![plot of chunk fig4B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig4B-1.png)

### C — confocal microscopy + RFP:GFP ratio


``` r
# magenta/green versions (red channel -> magenta via CopyBlue); magenta-heavy
# frame second, matching the manuscript arrangement
frame_files <- file.path(
  here("assets", "fig4c_frames_mag"),
  c("SubVolume009.png", "SubVolume008.png",
    "SubVolume013.png", "SubVolume012.png")
)
frames <- lapply(frame_files, \(f) ggdraw() + draw_image(f, scale = 1))
micro_row <- plot_grid(
  plotlist = c(list(NULL), frames[1], list(NULL), frames[2], list(NULL),
               frames[3], list(NULL), frames[4], list(NULL)),
  nrow = 1,
  rel_widths = c(0.556, 1, 0.278, 1, 0.278, 1, 0.278, 1, 0.167)
)

gC <- ggplot(fluo_reps, aes(as.factor(timepoint), mean, col = Donor,
                            group = interaction(Donor, Recipient))) +
  geom_point(size = 0.5) +
  geom_segment(aes(xend = as.factor(timepoint),
                   y = mean - se, yend = mean + se)) +
  geom_line() +
  facet_grid(~ Recipient) +
  scale_color_manual(values = c("black", "darkred", "orange"),
                     labels = c("- RP4", "+ RP4", "Donor less")) +
  coord_cartesian(ylim = c(0, 2.2)) +
  theme_lz() +
  theme(strip.background = element_rect(fill = "white", colour = "grey50"),
        legend.position = "inside",
        legend.position.inside = c(0.76, 0.95),
        legend.justification = c(0.5, 1),
        legend.direction = "vertical",
        legend.box.background = element_rect(colour = "black",
                                             linewidth = 0.3, fill = "white"),
        legend.box.margin = margin(2, 4, 2, 4),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.7, "lines")) +
  guides(colour = guide_legend(nrow = 3, title = "Donor")) +
  labs(x = "time (h)", y = "ratio RFP vs GFP fluorescence")

pC <- plot_grid(micro_row, gC, ncol = 1, rel_heights = c(0.32, 1))
pC
```

![plot of chunk fig4C](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig4C-1.png)

### D — R1.9 Type II RM locus


``` r
# title sits a line below the panel letter; a spacer pushes the whole
# schematic + plot block down slightly
schemD <- plot_grid(
  NULL,
  ggdraw() + draw_label("R1.9 Type II RM locus", x = 0.5, y = 0.4,
                        hjust = 0.5, vjust = 0.5, size = 11,
                        fontface = "bold"),
  ggdraw() + draw_image(here("assets", "fig4D_schematic.png"),
                        width = 0.9, x = 0.05, y = 0),
  ncol = 1, rel_heights = c(0.06, 0.08, 0.86)
)

gcomp <- ggplot(counts_met_plot, aes(I, fill = strain, col = strain)) +
  geom_histogram() +
  scale_fill_manual(values = c("red", "lightblue")) +
  scale_color_manual(values = c("red", "lightblue")) +
  theme_lz() +
  theme(axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "inside",
        legend.position.inside = c(0.97, 0.97),
        legend.justification = c(1, 1),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.8, "lines"),
        legend.background = element_rect(colour = "black", linewidth = 0.3,
                                         fill = "white"),
        legend.margin = margin(3, 6, 3, 6)) +
  labs(x = "% 5mC at RGGNCCY", y = "nb of sites",
       fill = "Strain", colour = "Strain")

g_tra <- ggplot(counts_tra,
                aes(recipient, dens_trans_lim / dens_rec, col = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(aes(shape = threshold, group = plasmid),
             position = position_jitterdodge(jitter.height = 0,
                                             jitter.width = 0.16,
                                             dodge.width = 0.75),
             size = 1, seed = SEED) +
  scale_y_log10(breaks = c(1e-6, 1e-4, 1e-2, 1),
                labels = c("1e-6", "1e-4", "1e-2", "1")) +
  scale_color_manual(values = plasmid_cols) +
  theme_lz() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.8, "lines"),
        legend.background = element_rect(colour = "black", linewidth = 0.3,
                                         fill = "white"),
        legend.margin = margin(3, 6, 3, 6)) +
  guides(shape = "none", colour = guide_legend(title = "Plasmid")) +
  labs(x = "recipient", y = "T/R ratio")
```

```
## Warning in geom_point(aes(shape = threshold, group = plasmid), position =
## position_jitterdodge(jitter.height = 0, : Ignoring unknown parameters: `seed`
```

``` r
pD <- plot_grid(
  schemD,
  plot_grid(gcomp, g_tra, nrow = 1, align = "h", axis = "tb"),
  ncol = 1, rel_heights = c(0.55, 1)
)
```

```
## `stat_bin()` using `bins = 30`. Pick better value `binwidth`.
```

``` r
pD
```

![plot of chunk fig4D](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig4D-1.png)

### E — unmarked R1.9 vs R3.1 rfp


``` r
schemE <- ggdraw() +
  draw_image(here("assets", "fig4E_schematic.png"),
             width = 0.94, x = 0.06, y = 0)

gE <- ggplot(counts_e, aes(recipient, change_rec, col = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.height = 0,
                                             jitter.width = 0.16,
                                             dodge.width = 0.75),
             size = 1, seed = SEED) +
  geom_segment(data = posthoc_E, inherit.aes = FALSE,
               aes(x = x_left, xend = x_right, y = y, yend = y)) +
  geom_segment(data = posthoc_E, inherit.aes = FALSE,
               aes(x = x_left, xend = x_left, y = y_bottom, yend = y)) +
  geom_segment(data = posthoc_E, inherit.aes = FALSE,
               aes(x = x_right, xend = x_right, y = y_bottom, yend = y)) +
  geom_text(data = posthoc_E, inherit.aes = FALSE, size = 3,
            aes(x = x_mid, y = y_text, label = p_label)) +
  scale_color_manual(values = plasmid_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.32))) +
  theme_lz() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.03, 0.97),
        legend.justification = c(0, 1),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.key.size = unit(0.8, "lines"),
        legend.background = element_rect(colour = "black", linewidth = 0.3,
                                         fill = "white"),
        legend.margin = margin(3, 6, 3, 6)) +
  guides(colour = guide_legend(title = "Plasmid")) +
  labs(x = "R1.9 variant", y = "change in R1.9 proportion")
```

```
## Warning in geom_point(position = position_jitterdodge(jitter.height = 0, :
## Ignoring unknown parameters: `seed`
```

``` r
pE <- plot_grid(NULL, schemE, gE, ncol = 1,
                rel_heights = c(0.07, 0.28, 1))
pE
```

![plot of chunk fig4E](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig4E-1.png)

## Assembly


``` r
left_col <- plot_grid(
  pA, pB, pC,
  ncol = 1,
  rel_heights = c(0.55, 1.35, 1.45),
  align = "v"
)

right_col <- plot_grid(
  pD, pE,
  ncol = 1,
  rel_heights = c(1.55, 1.35)
)

fig4 <- plot_grid(left_col, right_col, ncol = 2,
                  rel_widths = c(1.15, 1), align = "v") +
  theme(plot.margin = margin(6, 6, 6, 10))
# all letters drawn manually: left column x = 0.008, right column x = 0.533,
# so C aligns vertically under A/B and E under D; C and E share y = 0.44
fig4 <- ggdraw(fig4) +
  draw_label("A", x = 0.008, y = 0.985, hjust = 0, vjust = 1,
             fontface = "bold", size = 14) +
  draw_label("B", x = 0.008, y = 0.845, hjust = 0, vjust = 1,
             fontface = "bold", size = 14) +
  draw_label("C", x = 0.008, y = 0.44, hjust = 0, vjust = 1,
             fontface = "bold", size = 14) +
  draw_label("D", x = 0.533, y = 0.985, hjust = 0, vjust = 1,
             fontface = "bold", size = 14) +
  draw_label("E", x = 0.533, y = 0.44, hjust = 0, vjust = 1,
             fontface = "bold", size = 14)
fig4
```

![plot of chunk fig4-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/fig4-assembly-1.png)

``` r
# save_fig(fig4, "fig4", width_in = 9, height_in = 9.5)
```
