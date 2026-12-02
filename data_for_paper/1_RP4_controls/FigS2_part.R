library(tidyverse)
require(cowplot)
library(emmeans)
library(reshape2)

counts<-read.csv("1_S2B_data_dtime.csv",header=T,sep=",") #  

counts <- counts %>%
  mutate(
    recipient = recode(recipient,
                       "MGdlac " = "none",
                       "MGdlac pEcoRVc" = "EcoRV",
                       "MGdlac pEcoRVc RP4" = "EcoRV+RP4"),
    across(c(expt, treatment, donor,plasmid,recipient), factor),
    change_rec = freq_white - freq_white_t0,
    dens_trans_red = dens_trans*(1-freq_white_trans),
    dens_trans_white = dens_trans*freq_white_trans,
    dens_rec_white=dens_rec*freq_white,
    dens_rec_red=dens_rec*(1-freq_white)
  )
 

# here - from info file updated - this is pEcoRVc (ChlR)

# first RP4 and methylation in donor control for Fig 1
# then RP4 v2 
counts_2 <- counts %>%
  filter(plasmid %in% c("none","RP4v2")) %>%
  filter(recipient %in% c("none","EcoRV","EcoRV+RP4")) %>%
  droplevels()
# !!! here the transconjugant data are all wrong / irrelevant: Chl used for RP4 v2 but used pEcoRV ChlR anyway .. 

counts_2$recipient<-factor(counts_2$recipient,levels(counts_2$recipient)[c(3,1,2)]) 

summary(counts_2)

c9Palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", 
               "#D55E00", "#CC79A7","darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")

lm1 <- lm(change_rec ~ plasmid*recipient, data = counts_2)
summary(aov(lm1))

posthoc_1 <- emmeans(lm1, ~ plasmid | recipient) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05) %>%
  separate(contrast, c("rec1", "rec2"), sep = " - ") %>%
  mutate(
     x1 = match(recipient, levels(counts_2$recipient)),
    x2 = match(recipient, levels(counts_2$recipient)),
     p_label = case_when(
       p.value < 0.001 ~ "***",
       p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
       TRUE            ~ "ns"
     )
   )

y_limits_1<- counts_2 %>%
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
 

posthoc_1 <- posthoc_1 %>%
  left_join(y_limits_1, by = "recipient") %>%
  group_by(recipient) %>%
  mutate(
    y = y_start + (row_number() - 1) * 0 * y_range,
    y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range,
    x_left = x1-0.15,
    x_right = x2+0.15
  ) %>%
  ungroup()

g<-ggplot(counts_2,aes(recipient,change_rec,fill=plasmid))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position=position_dodge(0.75))+
  scale_color_manual(values = c9Palette)+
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
    aes(x = (x1 + x2) / 2, y = y_text, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +  
  labs(x = "test recipient",y="change in Rtest proportion",fill="plasmid in donor")  
g

save_plot("FigS3.pdf", g,base_height=4,base_aspect_ratio = 1.8 )


counts_1l_tra<-melt(counts_2,id.vars=c("expt","treatment","donor","plasmid","recipient","rep"),measure.vars = c("dens_trans_white","dens_trans_red"))

counts_1l_tra$recipient<-factor(counts_1l_tra$recipient,levels(counts_1l_tra$recipient)[c(1,2)])
counts_1l_tra$variable<-factor(counts_1l_tra$variable,levels(counts_1l_tra$variable)[c(2,1)])

counts_1l_tra <- counts_1l_tra %>%
  mutate(
    recipient = recode(recipient,
                       "MGdlac " = "none",
                       "MGdlac pEcoRVc"= "EcoRV"),
    variable = recode(variable,
                      dens_trans_red = "ref",
                      dens_trans_white= "test")
  )

gb<-ggplot(counts_2,aes(recipient,dens_trans_white,col=plasmid))+
  geom_point()+
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_y_log10()+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 10),legend.position = "bottom"
  ) +   
  labs(x = "plasmids in donor strain",y="transconjugants \n (cells/uL)",col="recipient",fill="RM in test \n recipient")  
gb


gb<-ggplot(counts_1l_tra,aes(plasmid,value,fill=recipient,col=variable))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75))+
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_y_log10()+
  scale_color_manual(values = c("darkred","orange"))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 10),legend.position = "bottom"
  ) +   
  labs(x = "plasmids in donor strain",y="transconjugants \n (cells/uL)",col="recipient",fill="RM in test \n recipient")  
gb

# lim detection here 1 colony would be 1000 CFU so threshold 500
counts_1l_tra$lim<-500
counts_1l_tra$dens_trans_lim<-pmax(counts_1l_tra$value,counts_1l_tra$lim)



lm2 <- lm(log10(dens_trans_lim) ~ plasmid*recipient, data = counts_1l_tra)
summary(aov(lm2))
lm2b <- lm(log10(dens_trans_lim) ~ plasmid*variable, data = subset(counts_1l_tra,recipient=="EcoRV"))
summary(aov(lm2b))

posthoc_1p <- emmeans(lm2b, ~ variable | plasmid) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  # filter(!p.value>0.05) %>%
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

legend_RM<-get_legend(gb)

gb<-ggplot(counts_1l_tra,aes(plasmid,value,fill=recipient,col=variable))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75))+
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_y_log10()+
  scale_color_manual(values = c("darkred","orange"))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.position = "none"
  ) +   
  labs(x = "plasmids in donor strain",y="transconjugants \n (cells/uL)",col="recipient",fill="RM in test \n recipient")  
gb


counts_1l_dens<-melt(counts_1,id.vars=c("expt","treatment","donor","plasmid","recipient","rep"),measure.vars = c("dens_rec_white","dens_rec_red"))

counts_1l_dens$recipient<-factor(counts_1l_dens$recipient,levels(counts_1l_dens$recipient)[c(1,2)])
counts_1l_dens$variable<-factor(counts_1l_dens$variable,levels(counts_1l_dens$variable)[c(2,1)])

counts_1l_dens <- counts_1l_dens %>%
  mutate(
    recipient = recode(recipient,
                       "MGdlac " = "none",
                       "MGdlac pEcoRVc"= "EcoRV"),
    variable = recode(variable,
                       dens_rec_red = "ref",
                       dens_rec_white= "test")
  )



lm3 <- lm(log10(value) ~ plasmid*variable, data = subset(counts_1l_dens,recipient=="EcoRV"))
summary(aov(lm3))


posthoc_2p <- emmeans(lm3, ~ variable | plasmid) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  # filter(!p.value>0.05) %>%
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




gc<-ggplot(counts_1l_dens,aes(plasmid,value,fill=recipient,col=variable))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75))+
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_y_log10()+
  scale_color_manual(values = c("darkred","orange"))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.position = "none"
  ) +   
  labs(x = "plasmids in donor strain",y="recipients \n (cells/uL)",col="recipient",fill="RM in test \n recipient")  
gc


# Fig_high<-plot_grid(g,NULL,nrow = 1, rel_widths = c(2,0.3),labels=c("B",""))
# Fig_high<-plot_grid(g,NULL,nrow = 1, rel_widths = c(2,0.3),labels=c("B",""))
# Fig_mid<-plot_grid(gb,legend_RM,nrow = 1, rel_widths = c(2,0.3),labels=c("C",""))
# Fig_low<-plot_grid(gc,NULL,nrow = 1, rel_widths = c(2,0.3),labels=c("D",""))


Fig_high<-plot_grid(NULL,legend_RM,nrow = 2, rel_heights = c(1,0.5),labels=c("A",""))

Fig_all<-plot_grid(Fig_high,g,gb,gc,nrow=4,rel_heights = c(1,1,1,1),labels=c("","B","C","D"))


# Fig1<-plot_grid(Fig_high,Fig_mid,Fig_low,nrow = 3,rel_heights = c(1,1,1))
save_plot("Fig1.pdf", Fig_all,base_height=7.5,base_aspect_ratio = 0.8 )
 