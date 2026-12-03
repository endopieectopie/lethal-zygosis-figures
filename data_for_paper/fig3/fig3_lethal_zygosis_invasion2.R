library(tidyverse)
require(cowplot)
library(emmeans)
library(MetBrewer)


df<-read.csv("counts_clean2.csv",header=T,sep=",") #  

df <- df %>%
  mutate(
    recipient = recode(recipient,
                       `MGdlac` = "none"),
    across(c(date, plasmid, recipient,rep), factor),
    plm_effect = dens_rec/dens_rec_nop 
  )

df$recipient<-factor(df$recipient,levels(df$recipient)[c(6,1,2,3,4,5)])
  
lm1 <- lm(log10(plm_effect) ~ plasmid*recipient, data=df) 
summary(aov(lm1)) #  

posthoc_rec <- emmeans(lm1, specs=trt.vs.ctrl ~ recipient|plasmid)   #  %>%
#  pairs() # %>%
  # as.data.frame()# %>%
  # filter(!is.na(p.value)) %>%
  # filter(!p.value>0.05) %>%
  # separate(contrast, c("plasmid1", "plasmid2"), sep = " - ") %>%
  # mutate(
  #   x1 = match(plasmid1, levels(counts_4b$plasmid)),
  #   x2 = match(plasmid2, levels(counts_4b$plasmid)),
  #   p_label = case_when(
  #     p.value < 0.001 ~ "***",
  #     p.value < 0.01  ~ "**",
  #     p.value < 0.05  ~ "*",
  #     TRUE            ~ "ns"
  #   )
  # )
posthoc_rec

posthoc_b <- emmeans(lm1, ~ recipient | plasmid) %>%
  pairs() %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05)  #%>%
  # separate(contrast, c("plasmid1", "plasmid2"), sep = " - ") %>%
  # mutate(
  #   x1 = match(plasmid1, levels(counts_4b$plasmid)),
  #   x2 = match(plasmid2, levels(counts_4b$plasmid)),
  #   p_label = case_when(
  #     p.value < 0.001 ~ "***",
  #     p.value < 0.01  ~ "**",
  #     p.value < 0.05  ~ "*",
  #     TRUE            ~ "ns"
  #   )
  # )
  # 

posthoc_b <- emmeans(lm1, ~ recipient | plasmid)
  
MetBrewer::colorblind_palettes

g_rec<-ggplot(data=df,aes(x=recipient,y=plm_effect,col=recipient))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(height=0,width=0.2,size=1)+
  facet_grid(~plasmid)+
  scale_y_log10()+
  scale_color_manual(values = met.brewer("Isfahan1",n=6))+
  theme_bw()+  theme(panel.grid.minor = element_blank(),
                     axis.title=element_text(size=12),
                     axis.text.x=element_blank(),
                     axis.ticks.x=element_blank(),panel.grid.major.x = element_blank()
  )+
  labs(x = "plasmid",y="plasmid effect on cell density")  
g_rec 
save_plot("RMvplm.pdf", g_rec,base_height=5,base_aspect_ratio = 1.9) # 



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
  # scale_y_continuous(
  #   expand = expansion(mult = c(0.05, 0.25))
  # ) +
  # coord_cartesian(clip = "off") +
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
    y = "Change in recipient frequency",
    colour = "Plasmid"
  )

gb


library(DescTools)

DunnettTest(x=counts_clean2$plm_effect, g=counts_clean2$recipient,control="none")


subcounts<-subset(counts_clean2,plasmid=="pB10")
subcounts<-subset(counts_clean2,plasmid=="pCU1")
subcounts<-subset(counts_clean2,plasmid=="pOX38")
subcounts<-subset(counts_clean2,plasmid=="R388")
subcounts<-subset(counts_clean2,plasmid=="RIP113")
subcounts<-subset(counts_clean2,plasmid=="RP4")

DunnettTest(x=subcounts$plm_effect, g=subcounts$recipient,control="none")



 