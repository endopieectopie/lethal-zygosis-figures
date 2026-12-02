library(tidyverse)
require(cowplot)

countsb1<-read.csv("20260604_cpet_td_dtime.csv",header=T,sep=",") #  
countsb2<-read.csv("20260714_nat_isolates_td_dtime.csv",header=T,sep=",") #  

df<-rbind(countsb1,countsb2)

library(emmeans)

c9Palette <- c(
  "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7", "darkred", "#E69F00",
  "#56B4E9", "#D55E00", "#F0E442"
)

df <- df %>%
  mutate(
    recipient = recode(recipient,
      K2 = "A6.1",
      K7 = "oc1.5",
      K9 = "R1.9",
      K10 = "R3.1",
      `K9-GFP/K10-RFP` = "R1.9g",
      `K10-GFP/K9-RFP` = "R3.1g"),
    across(c(date, treatment, donor, plasmid, recipient), factor),
    change_rec = freq_white - freq_white_t0,
    dens_w = dens_rec * freq_white,
    dens_w_trans = dens_trans * freq_white_trans,
    dens_r = dens_rec * (1 - freq_white),
    dens_r_trans = dens_trans * (1 - freq_white_trans)
  )

df$plasmid<-factor(df$plasmid,levels(df$plasmid)[c(1,4,2,3)]) 


counts_4b <- df %>%
  filter(!recipient %in% c("R1.9g", "R3.1g")) %>%
  droplevels()


counts_4c <- df %>%
  filter(recipient %in% c("R1.9g", "R3.1g")) %>%
  droplevels()

lm1 <- lm(change_rec ~ plasmid * recipient, data = counts_4b)

posthoc_b <- emmeans(lm1, ~ plasmid | recipient) %>%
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

y_limits_b <- counts_4b %>%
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

posthoc_b <- posthoc_b %>%
  left_join(y_limits_b, by = "recipient") %>%
  group_by(recipient) %>%
  mutate(
    y = y_start + (row_number() - 1) * 0.14 * y_range,
    y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range
  ) %>%
  ungroup()

posthoc_b<-subset(posthoc_b,plasmid1=="none"|plasmid2=="none")


gb <- ggplot(counts_4b, aes(plasmid, change_rec, colour = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(~ recipient) +
  geom_segment(
    data = posthoc_b,
    aes(x = x1, xend = x2, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_b,
    aes(x = x1, xend = x1, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_b,
    aes(x = x2, xend = x2, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_b,
    aes(x = (x1 + x2) / 2, y = y_text, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  scale_color_manual(values = c9Palette) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "Recipient",
    y = "Change in recipient \n proportion",
    colour = "Plasmid"
  )

gb




gb2 <- ggplot(counts_4b, aes(plasmid, dens_w, colour = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(~ recipient) +
  scale_y_log10()+
  scale_color_manual(values = c9Palette) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "Recipient",
    y = "Change in recipient \n proportion",
    colour = "Plasmid"
  )

gb2

lm2 <- lm(log10(dens_w+1000) ~ plasmid * recipient, data = counts_4b)

posthoc_b2 <- emmeans(lm2, ~ plasmid | recipient) %>%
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

gtra <- ggplot(counts_4b, aes(plasmid, freq_white_trans, colour = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(~ recipient) +
  scale_color_manual(values = c9Palette,drop=FALSE) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "Recipient",
    y = "Proportion of test \n transconjugants",
    colour = "Plasmid"
  )

gtra


Fig_S7<-plot_grid(gb,gtra,nrow=2,rel_heights = c(1,1), align = 'v', axis = 'r',labels=c("A","B"))

save_plot("FigS7.pdf", Fig_S7,base_height=4.5,base_aspect_ratio = 1.5) # 

