# Figure S7 — Conjugation efficiency for 3 plasmids into the natural isolate collection {#sec-figS7}

> **Working caption** (revise with SI draft): Transconjugant/recipient
> (T/R) ratio for RP4, pB10 and RIP113 donors conjugated into each
> natural isolate recipient (3 h, high-concentration mating). Detection-
> limit floor applied where no transconjugant colonies were observed
> (triangles). Boxplot centre = median, boxes = Q1–Q3, whiskers =
> 1.5×IQR, dots = replicates.



## Data

`all_Frances_screened.csv` — conjugation assay counts across the
natural isolate collection.


``` r
counts <- read.csv(lz_data("4_nat_isolates", "all_Frances_screened.csv"))
```

## Wrangle


``` r
counts <- counts |>
  mutate(
    recipient = recode(recipient,
                       "MGdlac "           = "none",
                       "MGdlac pEcoRVc"    = "EcoRV",
                       "MGdlac pEcoRVc RP4" = "EcoRV+RP4"),
    across(c(expt, treatment, donor, plasmid, recipient, rep), factor),
    dens_don   = CFU_don   * 10^dil_don   / 10,
    dens_rec   = CFU_rec   * 10^dil_rec   / 10,
    dens_trans = CFU_trans * 10^dil_trans / 10,
    dens_tot   = dens_don + dens_rec,
    threshold  = factor(if_else(CFU_trans == 0, "yes", "no")),
    # detection limit where no transconjugant CFU observed
    dens_trans_lim = if_else(threshold == "yes",
                             0.5 * 10^dil_trans / drop_vol_mL / 1000,
                             dens_trans)
  ) |>
  # pESBL283 contaminated; B and tm8.6 excluded; A6.2/A6.5 redundant
  filter(!plasmid %in% "pESBL283",
         !recipient %in% c("B", "tm8.6", "A6.2", "A6.5")) |>
  droplevels()

# recipient order as in the original script
rec_order <- c("A1.1", "A6.1", "D2.2", "D7.6", "oc1.5", "oc5.6",
               "R1.9", "R3.1", "tm4.1", "wc5.8", "wc6.1", "MG1655")
counts$recipient <- factor(counts$recipient, levels = rec_order)

# 3 h high-concentration matings, the three focus plasmids
counts_high <- counts |>
  filter(time_h == 3,
         plasmid %in% c("RP4", "pB10", "RIP113")) |>
  droplevels()
counts_high$plasmid <- factor(counts_high$plasmid,
                              levels = c("RP4", "pB10", "RIP113"))
```

## Panel


``` r
ctraPalette <- c(RP4 = "#E69F00", pB10 = "#56B4E9", RIP113 = "#009E73")

figS7 <- ggplot(counts_high,
                aes(recipient, dens_trans_lim / dens_rec, col = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(shape = threshold), width = 0.2, height = 0, size = 1,
              seed = SEED) +
  facet_grid(plasmid ~ .) +
  scale_y_log10(breaks = c(1e-6, 1e-4, 1e-2, 1)) +
  scale_color_manual(values = ctraPalette) +
  theme_lz() +
  theme(panel.grid.major.x = element_blank(),
        legend.position = "none") +
  guides(shape = "none") +
  labs(x = "recipient", y = "T/R ratio")
```

```
## Warning in geom_jitter(aes(shape = threshold), width = 0.2, height = 0, :
## Ignoring unknown parameters: `seed`
```

``` r
figS7
```

![plot of chunk figS7-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS7-assembly-1.png)
