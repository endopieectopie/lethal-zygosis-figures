# Figure S10 — Comparing lethal zygosis and opportunity costs {#sec-figS10}

> **Working caption** (revise with SI draft): (A) Change in Rtest
> proportion with antibiotic selection vs without, for each plasmid–
> recipient pairing (mean ± SE, n = 6); y = x line shown. (B) Recipient
> proportion at 3 h for pairings that select for the RM system carried
> by the test strain (R1 and pRK100 donors). Boxplot centre = median,
> boxes = Q1–Q3, whiskers = 1.5×IQR, dots = replicates.



## Data

`5_opp_costs/all_cpet_dtime_wo_control.csv` — competition counts
(panel A); `5_opp_costs/pop_dyn_RM_t1.csv` — recipient proportions
under selection (panel B).


``` r
counts  <- read.csv(lz_data("5_opp_costs", "all_cpet_dtime_wo_control.csv"))
counts2 <- read.csv(lz_data("5_opp_costs", "pop_dyn_RM_t1.csv"))
```

## Wrangle


``` r
rm_recode <- c("MGdlac" = "none", "MG_dlac" = "none",
               "MG_dlac pEcoRV" = "EcoRV", "pEcoRV" = "EcoRV",
               "K10" = "R3.1", "K9" = "R1.9", "K2" = "A6.1",
               "K7" = "oc1.5",
               "K9-GFP/K10-RFP"  = "R1.9 v R3.1",
               "K10-GFP/K9-RFP"  = "R3.1 v R1.9")

counts <- counts |>
  filter(plasmid != "pESBL283") |>
  mutate(
    recipient_RM = recode(recipient_RM, !!!rm_recode),
    across(c(expt, treatment, plasmid, recipient_RM), factor),
    change_rec   = freq_white - freq_white_t0,
    change_trans = freq_white_trans - freq_white_t0
  )

counts_summ <- counts |>
  filter(!recipient_RM %in% c("R1.9 v R3.1", "R3.1 v R1.9",
                              "none")) |>
  group_by(plasmid, recipient_RM) |>
  summarise(freq_change        = mean(change_rec),
            freq_change_se     = sd(change_rec) / sqrt(6),
            freq_change_ant    = mean(change_trans),
            freq_change_ant_se = sd(change_trans) / sqrt(6),
            .groups = "drop")

counts2 <- counts2 |>
  mutate(
    RM = recode(RM, !!!rm_recode),
    across(c(RM, plasmid, rep), factor)
  )
counts2$RM <- factor(counts2$RM,
                     levels = c("none", "EcoBI", "EcoP15I", "EcoRI",
                                "EcoRV", "EcoVIII"))
counts2$plasmid <- factor(counts2$plasmid, levels = c("R1", "pRK100"))
```

## Panels


``` r
# panel A: opportunity cost (no selection) vs lethal zygosis (selection)
# Rtest-strain colours: Darjeeling1 (same wes palette family as the
# RM/recipient colours in Fig 3)
rtest_cols <- setNames(
  wesanderson::wes_palette("Darjeeling1",
                           nlevels(counts_summ$recipient_RM),
                           type = "continuous"),
  levels(counts_summ$recipient_RM))

quadrants <- data.frame(
  x = c(-0.22, 0.26, 0.19, -0.13),
  y = c(0.055, 0.055, -0.22, -0.34),
  lab = c("lethal zygosis", "no costs", "opportunity\ncost",
          "opportunity cost\n+ lethal zygosis")
)

# the two top-right points (RP4 ~0.113,0.055 and RIP113 ~0.118,0.053)
# are essentially coincident -> their labels get fixed non-overlapping
# offsets instead of repel (which stacks them on one spot)
counts_summ <- counts_summ |>
  mutate(
    pinned = freq_change_ant > 0.04,
    pinx = case_when(
      plasmid == "RIP113" & pinned ~ freq_change + 0.037,
      TRUE ~ freq_change - 0.013),
    piny = case_when(
      plasmid == "RIP113" & pinned ~ freq_change_ant - 0.021,
      TRUE ~ freq_change_ant + 0.012)
  )

pA <- ggplot(counts_summ) +
  geom_abline(intercept = 0, slope = 1) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_segment(aes(x = freq_change - freq_change_se,
                   xend = freq_change + freq_change_se,
                   y = freq_change_ant, yend = freq_change_ant),
               linewidth = 0.2) +
  geom_segment(aes(x = freq_change, xend = freq_change,
                   y = freq_change_ant - freq_change_ant_se,
                   yend = freq_change_ant + freq_change_ant_se),
               linewidth = 0.2) +
  geom_point(aes(x = freq_change, y = freq_change_ant,
                 col = recipient_RM), size = 2.5) +
  ggrepel::geom_text_repel(
    data = \(d) filter(d, !pinned),
    aes(x = freq_change, y = freq_change_ant,
        col = recipient_RM, label = plasmid),
    size = 3, seed = SEED, max.overlaps = 30, point.padding = 0.35,
    box.padding = 0.2, min.segment.length = 0,
    segment.linewidth = 0.2, show.legend = FALSE) +
  geom_text(data = \(d) filter(d, pinned),
            aes(x = pinx, y = piny, col = recipient_RM,
                label = plasmid),
            size = 3, show.legend = FALSE) +
  geom_text(data = quadrants,
            aes(x = x, y = y, label = lab),
            fontface = "italic", colour = "black", size = 4.3,
            lineheight = 0.9, inherit.aes = FALSE) +
  scale_color_manual(values = rtest_cols) +
  coord_cartesian(ylim = c(-0.78, 0.09)) +
  theme_lz() +
  theme(text = element_text(size = 12),
        legend.position = "inside",
        legend.position.inside = c(0.02, 0.80),
        legend.justification.inside = c(0, 1),
        legend.background = element_rect(colour = "grey40",
                                         fill = scales::alpha("white", 0.9)),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)) +
  labs(x = "change in Rtest proportion in absence of antibiotics",
       y = "change in Rtest proportion with antibiotic selection",
       col = "Rtest strain")
```

```
## Warning in ggrepel::geom_text_repel(data = function(d) filter(d, !pinned), :
## Ignoring unknown parameters: `segment.linewidth`
```

``` r
# panel B: recipient proportion under selection; RM colours as Fig 3
# (EcoP15I labelled EcoP15 in the shared palette)
rm_cols <- rm_carriage_cols
names(rm_cols)[names(rm_cols) == "EcoP15"] <- "EcoP15I"

# facet strip fills keyed to the shared plasmid palette (as Fig 3)
strip_fill  <- unname(plasmid_cols[levels(counts2$plasmid)])
strip_label <- contrast_text(strip_fill)

pB <- ggplot(counts2, aes(RM, prop_w_ant, colour = RM)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1.2, seed = SEED) +
  ggh4x::facet_grid2(plasmid ~ .,
                     strip = ggh4x::strip_themed(
                       background_y = ggh4x::elem_list_rect(
                         fill = strip_fill),
                       text_y = ggh4x::elem_list_text(
                         colour = strip_label, face = "bold"))) +
  scale_color_manual(values = rm_cols) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_lz() +
  theme(text = element_text(size = 12),
        panel.grid.major.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.86, 0.27),
        legend.background = element_rect(colour = "grey40",
                                         fill = scales::alpha("white", 0.9)),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)) +
  labs(x = "Recipient identity", y = "Recipient proportion",
       colour = "RM in recipient")
```

```
## Warning in geom_jitter(width = 0.2, height = 0, size = 1.2, seed = SEED):
## Ignoring unknown parameters: `seed`
```

``` r
# header: one centred schematic per panel (built by
# R/make_s10_header.R; scaled so their text heights match).
# A is drawn at ~84% cell width offset right so it spans the plot
# boundary (panel area) rather than the whole cell incl. axis margins.
header <- plot_grid(
  ggdraw() + draw_image(here("assets", "s10_headA.png"),
                        width = 0.84, x = 0.10),
  ggdraw() + draw_image(here("assets", "s10_headB.png")),
  nrow = 1, rel_widths = c(1.1, 1),
  labels = c("A", "B"), label_size = 14)

panels <- plot_grid(pA, pB, nrow = 1, rel_widths = c(1.1, 1))
```

```
## Warning: Removed 3 rows containing missing values or values outside the scale range
## (`geom_segment()`).
```

```
## Warning: Removed 3 rows containing missing values or values outside the scale range
## (`geom_segment()`).
```

```
## Warning: Removed 3 rows containing missing values or values outside the scale range
## (`geom_point()`).
```

```
## Warning: Removed 1 row containing missing values or values outside the scale range
## (`geom_text_repel()`).
```

``` r
figS10 <- plot_grid(header, panels, ncol = 1,
                    rel_heights = c(0.32, 1))
figS10
```

![plot of chunk figS10-assembly](C:/Users/dracm/Desktop/LZ_paper/LZ_figures/output/figures/knitr/figS10-assembly-1.png)

``` r
save_fig(figS10, "figS10", width_in = 11, height_in = 6.4)
```
