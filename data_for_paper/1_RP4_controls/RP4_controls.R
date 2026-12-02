library(tidyverse)
require(cowplot)
library(emmeans)

counts<-read.csv("1_S2B_data_dtime.csv",header=T,sep=",") #  


counts <- counts %>%
  mutate(
    recipient = recode(recipient,
                       K2 = "A6.1"),
    across(c(expt, treatment, donor,plasmid,recipient), factor),
    change_rec = freq_white - freq_white_t0,
    dens_trans_red = dens_trans*(1-freq_white_trans),
    dens_trans_white = dens_trans*freq_white_trans,
    dens_rec_white=dens_rec*freq_white,
    dens_rec_red=dens_rec*(1-freq_white)
  )
 
# first RP4 and methylation in donor control 

counts_1 <- counts %>%
  filter(recipient %in% c("MGdlac ","MGdlac pEcoRVc")) %>%
  filter(plasmid %in% c("none","RP4","RP4 pEcoRV")) %>%
  droplevels()

# 
# 
# counts_agar$dens_red_trans<-counts_agar$dens_trans_lim*(1-counts_agar$freq_white_trans)
# counts_agar$dens_red_trans_lim<-counts_agar$dens_red_trans
# counts_agar$dens_red_trans_lim[counts_agar$plasmid=="pCF12"]<-50
# 
# counts_agar$invasion_red<-counts_agar$dens_red_trans_lim/counts_agar$dens_rec/(1-counts_agar$freq_white)


c9Palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", 
               "#D55E00", "#CC79A7","darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")


lm1 <- lm(change_rec ~ plasmid*recipient, data = counts_1)
summary(aov(lm1))

posthoc_1 <- emmeans(lm1, ~ recipient | plasmid) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05) %>%
  separate(contrast, c("rec1", "rec2"), sep = " - ") %>%
  mutate(
     x1 = match(plasmid, levels(counts_1$plasmid)),
    x2 = match(plasmid, levels(counts_1$plasmid)),
     p_label = case_when(
       p.value < 0.001 ~ "***",
       p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
       TRUE            ~ "ns"
     )
   )

posthoc_2 <- emmeans(lm1, ~ plasmid | recipient) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05) %>%
  separate(contrast, c("plasmid1", "plasmid2"), sep = " - ") %>%
  mutate(
    x1 = match(recipient, levels(counts_1$recipient)),
    x2 = match(recipient, levels(counts_1$recipient)),
    p_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  )

y_limits_1<- counts_1 %>%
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

# y_limits_2<- counts_1 %>%
#   group_by(recipient) %>%
#   summarise(
#     y_max = max(change_rec, na.rm = TRUE),
#     y_min = min(change_rec, na.rm = TRUE),
#     .groups = "drop"
#   ) %>%
#   mutate(
#     y_range = pmax(y_max - y_min, 0.01),
#     y_start = y_max + 0.08 * y_range
#   )

posthoc_1 <- posthoc_1 %>%
  left_join(y_limits_1, by = "plasmid") %>%
  group_by(plasmid) %>%
  mutate(
    y = y_start + (row_number() - 1) * 0 * y_range,
    y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range,
    x_left = x1-0.15,
    x_right = x2+0.15
  ) %>%
  ungroup()

# posthoc_2 <- posthoc_2 %>%
#   left_join(y_limits_2, by = "recipient") %>%
#   group_by(recipient) %>%
#   mutate(
#     y = y_start + (row_number() - 1) * 0 * y_range,
#     y_text = y + 0.025 * y_range,
#     y_bottom = y - 0.035 * y_range,
#     x_left = x1-0.15,
#     x_right = x2+0.15
#   ) %>%
#   ungroup()


g<-ggplot(counts_1,aes(plasmid,change_rec,col=plasmid,fill=recipient))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position=position_dodge(0.75))+
  facet_grid(treatment~.,)+   
  geom_segment(
    data = posthoc_1,
    aes(x = x_left, xend = x_right, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_1,
    aes(x = x_left, xend = x_left, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_1,
    aes(x = x_right, xend = x_right, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_1,
    aes(x = (x_left+x_right) / 2, y = y_text, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  # 
  # geom_segment(
  #   data = posthoc_2,
  #   aes(x = x_left, xend = x_right, y = y, yend = y),
  #   inherit.aes = FALSE
  # ) +
  # geom_segment(
  #   data = posthoc_2,
  #   aes(x = x_left, xend = x_left, y = y_bottom, yend = y),
  #   inherit.aes = FALSE
  # ) +
  # geom_segment(
  #   data = posthoc_2,
  #   aes(x = x_right, xend = x_right, y = y_bottom, yend = y),
  #   inherit.aes = FALSE
  # ) +
  # geom_text(
  #   data = posthoc_2,
  #   aes(x = (x_left+x_right) / 2, y = y_text, label = p_label),
  #   inherit.aes = FALSE,
  #   colour = "black",
  #   size = 3
  # ) +
  # can't get these right yet, to come back to
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_color_manual(values = c9Palette)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +  guides(col="none")+
  labs(x = "plasmid",y="change in Rt frequency",col="plasmid in donor",fill="RM in recipient")  
g

 
#   how to show only median and not boxplot (because they would overlap)
gb<-ggplot(counts_1)+
  geom_jitter(aes(plasmid,dens_trans_white,fill=recipient),position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75),col="black")+
  geom_jitter(aes(plasmid,dens_trans_red,fill=recipient),position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75),col="red")+
  scale_y_log10()+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +  guides(fill="none")+
  labs(x = "plasmid",y="density transconjugants (cells/uL)")  
gb

gc<-ggplot(counts_1)+
  geom_jitter(aes(plasmid,dens_rec_white,fill=recipient),position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75),col="black")+
  geom_jitter(aes(plasmid,dens_rec_red,fill=recipient),position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75),col="red")+
  scale_y_log10()+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +  guides(fill="none")+
  labs(x = "plasmid",y="density recipients (cells/uL)")  
gc


Fig1<-plot_grid(g,gb,gc,nrow = 3,rel_heights = c(1,1,1),labels = c("A","B","C"))
save_plot("Fig1_start.pdf", Fig1,base_height=6,base_aspect_ratio = 1.5 )
