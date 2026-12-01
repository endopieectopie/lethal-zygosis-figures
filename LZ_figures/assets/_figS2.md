# Figure S2 — Competition microscopy {#sec-figS2}

> **Working caption** (revise with SI draft): Outcome of competition
> between RM− and RM+ strains visualised by confocal microscopy.
> EcoRV-carrying and RM-negative strains reciprocally marked with RFP and
> GFP were competed in the presence of donors with or without RP4
> plasmid. The edge of spots was imaged after 3 h or 5 h at 37 °C. GFP is
> shown in green and RFP in magenta. Graphs at the bottom show the ratio
> of red vs green fluorescence over time, in the absence of donors
> (black), and with donors without (dark red) or with RP4 (orange).
> Error bars indicate s.e.m. over 40 regions of interest.



## Data


``` r
fluo <- read.csv(lz_data("1_RP4_controls", "S1_fluo",
                         "all_roi_intensities.csv"))
```

## Wrangle


``` r
fluo <- fluo |>
  mutate(
    # metadata typo in the original: Dlacg = RM+ gfp, PEcoRVDlacg = RM- gfp
    Recipient = recode(Recipient,
                       Dlacg = "RM+ gfp",
                       PEcoRVDlacg = "RM- gfp"),
    Donor = recode(Donor,
                   `Donor less` = "no donor",
                   `no plasmid` = "- RP4",
                   RP4 = "+ RP4"),
    across(c(timepoint, treatment, replicate, pair, Donor, Recipient),
           factor)
  )
fluo$Recipient <- factor(fluo$Recipient, levels = c("RM+ gfp", "RM- gfp"))
fluo$Donor <- factor(fluo$Donor, levels = c("no donor", "- RP4", "+ RP4"))
fluo$timepoint <- factor(as.numeric(sub("T", "", fluo$timepoint)))

fluo_reps <- fluo |>
  summarise(mean = mean(ratio.red.green.fluorescence, na.rm = TRUE),
            sd   = sd(ratio.red.green.fluorescence, na.rm = TRUE),
            se   = sd / sqrt(n()),
            .by  = c(timepoint, treatment, Donor, Recipient))
```

## Panels

### A — confocal microscopy, 3 h and 5 h

The 8 frames (2048×2048) were taken from the supplied figure assembly
(`figs_assembly/FigS2.pptx`), downscaled into `assets/s2_cells/` and
composited with headers into `assets/s2_grid.png` by
`R/make_s2_grid.R` — left pair: rfp-marked Rref × gfp-marked EcoRV
recipient; right pair: the reciprocal marking. The marking/donor
schematic above the grid is `assets/schematic figS2 head.png` with its
text labels stripped and redrawn as editable `draw_text`; row times
(3 h, 5 h) are likewise editable text.


``` r
# s2_grid.png is 2970x2346 (aspect 1.266); the chunk matches its aspect so
# canvas fractions map 1:1 to pixels. Schematic labels and 3h/5h are
# editable draw_text, not baked pixels (positions mapped from the source
# schematic via its scale/offset in make_s2_grid.R).
pA <- ggdraw() +
  draw_image(here("assets", "s2_grid.png")) +
  # marking labels under the top recipient icons
  draw_text(c("rfp", "gfp", "EcoRV", "rfp", "EcoRV", "gfp"),
            x = c(0.193, 0.284, 0.284, 0.660, 0.648, 0.755),
            y = c(0.905, 0.880, 0.853, 0.888, 0.856, 0.879),
            size = 9, fontface = "bold") +
  # donor labels centred under each donor cell icon
  draw_text(rep("donor", 4),
            x = c(0.121, 0.370, 0.607, 0.850), y = 0.681,
            size = 9, fontface = "bold") +
  draw_text(c("- RP4", "+ RP4", "- RP4", "+ RP4"),
            x = c(0.121, 0.370, 0.607, 0.850), y = 0.647,
            size = 9, fontface = "bold") +
  # row time labels, right edge
  draw_text(c("3h", "5h"), x = 0.976, y = c(0.461, 0.154),
            size = 9, fontface = "bold")
pA
```

![plot of chunk figS2A-images](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS2A-images-1.png)

### B — red : green fluorescence ratio over time


``` r
donor_cols <- c("no donor" = "black", "- RP4" = "darkred",
                "+ RP4" = "orange")
pB <- ggplot() +
  geom_point(data = fluo_reps,
             aes(timepoint, mean, col = Donor), size = 0.5) +
  geom_segment(data = fluo_reps,
               aes(x = timepoint, xend = timepoint,
                   y = mean - se, yend = mean + se, col = Donor)) +
  geom_line(data = fluo_reps,
            aes(timepoint, mean, col = Donor,
                group = interaction(Donor, Recipient))) +
  facet_grid(~ Recipient) +
  scale_color_manual(values = donor_cols, name = "Donor") +
  theme_lz_nature() +
  labs(x = "time (h)", y = "ratio RFP vs GFP")
pB
```

![plot of chunk figS2B](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS2B-1.png)

## Assembly


``` r
figS2 <- plot_grid(pA, pB, ncol = 1, rel_heights = c(1.5, 1))
figS2 <- ggdraw(figS2) +
  draw_label("A", x = 0.004, y = 0.995, hjust = 0, vjust = 1,
             fontface = "bold", size = 14) +
  draw_label("B", x = 0.004, y = 0.40, hjust = 0, vjust = 1,
             fontface = "bold", size = 14)
figS2
```

![plot of chunk figS2-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS2-assembly-1.png)

``` r
save_fig(figS2, "figS2", width_in = 7, height_in = 6.5)
# per-panel exports (NatRev: each panel as a separate file)
save_fig(pA, "figS2_A", width_in = 6.5, height_in = 5.13)
save_fig(pB, "figS2_B", width_in = 6.5, height_in = 2.2)
```
