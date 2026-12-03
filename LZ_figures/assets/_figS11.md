# Figure S11 — Binary-cost model: cost variability vs coexistence {#sec-figS11}

> **Working caption** (revise with SI draft): In the binary-cost model,
> greater variability of defense costs among communities supports more
> coexisting genotypes. (A) Number of distinct defence-cost profiles
> across the eight communities vs number of genotypes at equilibrium.
> (B) Mean pairwise Euclidean distance between community cost profiles
> vs number of genotypes at equilibrium. Each point is one of 6,435
> model configurations (defence costs drawn from {0.15, 0.25} — below
> and above the phage-mortality threshold).



## Data

`5_model/binary_sweep.csv` — 6,435 configurations of the metacommunity
model with binary defence costs.


``` r
sweep <- read.csv(lz_data("fig5", "fig5_binary_sweep.csv"),
                  colClasses = c(genotypes_present = "character"))
```

## Wrangle


``` r
sweep <- add_model_metrics(sweep)   # R/model_metrics.R — ports metrics.py
```

## Panel


``` r
# y jitter +-0.20, xlim as in plot_genotype_vs_euc.py (binary mode)
pA <- ggplot(sweep, aes(n_profiles, num_genotypes_equilibrium)) +
  geom_point(shape = 21, size = 1.8, stroke = 0.3,
             colour = "white", fill = "#1f77b4", alpha = 0.9,
             position = position_jitter(width = 0.2, height = 0.4,
                                        seed = 0)) +
  scale_x_continuous(breaks = 1:8) +
  scale_y_continuous(breaks = 1:8) +
  labs(x = "Number of distinct cost profiles",
       y = "Number of genotypes at equilibrium") +
  theme_lz()

pB <- ggplot(sweep, aes(euc, num_genotypes_equilibrium)) +
  geom_point(shape = 21, size = 1.8, stroke = 0.3,
             colour = "white", fill = "#1f77b4", alpha = 0.9,
             position = position_jitter(width = 0, height = 0.4,
                                        seed = 0)) +
  scale_y_continuous(breaks = 1:8) +
  coord_cartesian(xlim = c(-0.015, 0.18)) +
  labs(x = "Variability in costs between communities",
       y = "Number of genotypes at equilibrium") +
  theme_lz()

figS11 <- plot_grid(pA, pB, nrow = 1, labels = c("A", "B"),
                    label_size = 14)
figS11
```

![plot of chunk figS11-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS11-assembly-1.png)

``` r
save_fig(figS11, "figS11", width_in = 9, height_in = 4.5)
```
