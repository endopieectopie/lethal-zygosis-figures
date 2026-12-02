library(dplyr)
require(cowplot)
library(ggplot2)
library(emmeans)
library(MetBrewer)


df<-read.csv("counts_clean2.csv",header=T,sep=",") #  

plot_df <- df %>%
  mutate(
    date = factor(date),
    plasmid = factor(plasmid),
    recipient = recode(as.character(recipient), MGdlac = "none"),
    recipient = factor(
      recipient,
      levels = c("none", setdiff(unique(recipient), "none"))
    ),
    plm_effect = dens_rec / dens_rec_nop
  ) %>%
  filter(
    is.finite(plm_effect),
    plm_effect > 0
  )

lm1 <- lm(
  log10(plm_effect) ~ plasmid * recipient,
  data = plot_df
)

dunnett_df <- emmeans(
  lm1,
  ~ recipient | plasmid
) %>%
  contrast(
    method = "trt.vs.ctrl",
    ref = 1,
    adjust = "dunnett"
  ) %>%
  as.data.frame() %>%
  filter(
    !is.na(p.value),
    p.value < 0.05
  ) %>%
  mutate(
    recipient = sub(" - none$", "", contrast),
    p_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      TRUE            ~ "*"
    )
  ) %>%
  left_join(
    plot_df %>%
      group_by(plasmid) %>%
      summarise(
        y_max = max(plm_effect, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "plasmid"
  ) %>%
  group_by(plasmid) %>%
  arrange(recipient) %>%
  mutate(
    x_start = 1,
    x_end = match(recipient, levels(plot_df$recipient)),
    y = y_max * 10^(0.12 * row_number()),
    y_text = y * 1.08
  ) %>%
  ungroup()

recipient_colors <- setNames(
  MetBrewer::met.brewer(
    "Isfahan1",
    n = nlevels(plot_df$recipient)
  ),
  levels(plot_df$recipient)
)

g_rec <- ggplot(
  plot_df,
  aes(
    x = recipient,
    y = plm_effect,
    colour = recipient
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.2,
    height = 0,
    size = 1
  ) +
  facet_grid(~ plasmid) +
  geom_segment(
    data = dunnett_df,
    aes(
      x = x_start,
      xend = x_end,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = dunnett_df,
    aes(
      x = x_start,
      xend = x_start,
      y = y * 0.96,
      yend = y
    ),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = dunnett_df,
    aes(
      x = x_end,
      xend = x_end,
      y = y * 0.96,
      yend = y
    ),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = dunnett_df,
    aes(
      x = (x_start + x_end) / 2,
      y = y_text,
      label = p_label
    ),
    inherit.aes = FALSE,
    colour = "black",
    size = 4
  ) +
  scale_y_log10(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_color_manual(
    values = recipient_colors,
    drop = FALSE
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 14),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.title = element_text(size = 14),
    legend.text = element_text(size=12)
  ) +
  labs(
    x = "Plasmid",
    y = "Plasmid effect on cell density",
    col="RM carriage"
  )

g_rec

save_plot("Fig3.pdf", g_rec,base_height=4.5,base_aspect_ratio = 2) # 
