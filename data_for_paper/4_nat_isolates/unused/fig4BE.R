library(tidyverse)
require(cowplot)
library(emmeans)

df<-read.csv("all_cpet_data.csv",header=T,sep=",") #  


c9Palette <- c(
  "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7", "darkred", "#E69F00",
  "#56B4E9", "#D55E00", "#F0E442"
)

df <- df %>%
  mutate(
    recipient = recode(recipient,
      `K9-GFP/K10-RFP` = "R1.9 gfp",
      `K10-GFP/K9-RFP` = "R3.1 gfp",
    `K9 v K10-RFP` = "R1.9 wt",
    `K9dRM v K10-RFP` = "R1.9 dEco109I"),
    across(c(date, treatment, donor, plasmid, recipient), factor),
    change_rec = freq_white - freq_white_t0,
    dens_w = dens_rec * freq_white,
    dens_w_trans = dens_trans * freq_white_trans,
    dens_r = dens_rec * (1 - freq_white),
    dens_r_trans = dens_trans * (1 - freq_white_trans)
  )

# so 20260714 = marked wt strains
# 20261106 = unmarked R1.9  and its KnR EcoO109I mutant against R3.1 red 

#df$plasmid<-factor(df$plasmid,levels(df$plasmid)[c(1,4,2,3)]) 
#df$plasmid<-factor(df$plasmid,levels(df$plasmid)[c(1,4,2,3)]) 

counts_4b <- df %>%
  filter(recipient %in% c("R1.9 gfp", "R3.1 gfp")) %>%
  filter(plasmid %in% c("none", "RP4")) %>%
  droplevels()

lm2 <- lm(change_rec ~ plasmid * recipient, data = counts_4b)

posthoc_c <- emmeans(lm2, ~ plasmid | recipient) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05) %>%
  separate(contrast, c("plasmid1", "plasmid2"), sep = " - ") %>%
  mutate(
    x1 = match(plasmid1, levels(counts_4b$plasmid)),
    x2 = match(plasmid2, levels(counts_4b$plasmid)),
    p_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  )

y_limits_c <- counts_4b %>%
  group_by(recipient) %>%
  summarise(
    y_max = max(change_rec, na.rm = TRUE),
    y_min = min(change_rec, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = pmax(y_max - y_min, 0.01),
    y_start = y_max + 0.08 * y_range
  )

posthoc_c <- posthoc_c %>%
  left_join(y_limits_c, by = "recipient") %>%
  group_by(recipient) %>%
  mutate(
    y = y_start + (row_number() - 1) * 0.14 * y_range,
    y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range
  ) %>%
  ungroup()

posthoc_c<-subset(posthoc_c,plasmid1=="none"|plasmid2=="none")

gb <- ggplot(counts_4b, aes(plasmid, change_rec)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(~ recipient) +
  geom_segment(
    data = posthoc_c,
    aes(x = x1, xend = x2, y = y+0.05, yend = y+0.05),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_c,
    aes(x = x1, xend = x1, y = y_bottom+0.05, yend = y+0.05),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_c,
    aes(x = x2, xend = x2, y = y_bottom+0.05, yend = y+0.05),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_c,
    aes(x = (x1 + x2) / 2, y = y_text+0.05, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  scale_color_manual(values = c9Palette) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  coord_cartesian(clip = "off") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    legend.position="none",
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "plasmid in donor strain",
    y = "Change in \n gfp proportion",
    colour = "Plasmid"
  )

gb

lm2b <- lm(change_rec ~ plasmid, data = subset(counts_4b,recipient=="R1.9g"))
summary(aov(lm2b))
summary(lm2b)

lm2c <- lm(change_rec ~ plasmid, data = subset(counts_4b,recipient=="R3.1g"))
summary(aov(lm2c))
summary(lm2c)

  # 

counts_e <- df %>%
  filter(date %in% c("20261106")) %>%
  droplevels()

counts_e$recipient<-factor(counts_e$recipient,levels(counts_e$recipient)[c(2,1)]) 

lm3 <- lm(change_rec ~ plasmid * recipient, data = counts_e)

posthoc_e <- emmeans(lm3, ~ recipient | plasmid) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05) %>%
  separate(contrast, c("strain1", "strain2"), sep = " - ") %>%
  mutate(
    x1 = match(strain1, levels(counts_e$recipient)),
    x2 = match(strain2, levels(counts_e$recipient)),
    p_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  )

y_limits_e <- counts_e %>%
  group_by(plasmid) %>%
  summarise(
    y_max = max(change_rec, na.rm = TRUE),
    y_min = min(change_rec, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = pmax(y_max - y_min, 0.01),
    y_start = y_max + 0.08 * y_range
  )

posthoc_e <- posthoc_e %>%
  left_join(y_limits_e, by = "plasmid") %>%
  group_by(plasmid) %>%
  mutate(
    y = y_start + (row_number() - 1) * 0.14 * y_range,
    y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range
  ) %>%
  ungroup()

g_e <- ggplot(counts_e, aes(recipient, change_rec)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(~ plasmid) +
  geom_segment(
    data = posthoc_e,
    aes(x = x1, xend = x2, y = y+0.05, yend = y+0.05),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_e,
    aes(x = x1, xend = x1, y = y_bottom+0.05, yend = y+0.05),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_e,
    aes(x = x2, xend = x2, y = y_bottom+0.05, yend = y+0.05),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_e,
    aes(x = (x1 + x2) / 2, y = y_text+0.05, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  scale_color_manual(values = c9Palette) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  coord_cartesian(clip = "off") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    legend.position="none",
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "R1.9 variant",
    y = "Change in \n R1.9 proportion"
  )

g_e

#Fig_all<-plot_grid(Fig_high,g,gb,gc,nrow=4,rel_heights = c(1,1,1,1),labels=c("","B","C","D"))






save_plot("Fig4bits.pdf", gc,base_height=2,base_aspect_ratio = 2.6) # 