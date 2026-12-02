library(tidyverse)
require(cowplot)
library(emmeans)

counts<-read.csv("counts_fig2.csv",header=T,sep=",") #  
counts<-read.csv("counts_fig2_wIncF.csv",header=T,sep=",") #  

counts <- counts %>%
  mutate(
    recipient_RM = recode(recipient_RM,
                       K2 = "A6.1"),
    across(c(expt, plasmid, recipient_RM, treatment), factor),
    change_rec = freq_white - freq_white_t0
  )
 
# pCF12 transconjugants: nothing observed on round plates, 10-4 dilution 100uL 
# so assuming half a colony so 50 per uL 
counts$dens_trans_lim<-counts$dens_trans
counts$dens_trans_lim[counts$dens_trans==0]<-50

counts$plasmid<-factor(counts$plasmid,levels(counts$plasmid)[c(1,3,8,6,9,7,5,4,10,11,2)])
counts$recipient_RM<-factor(counts$recipient_RM,levels(counts$recipient_RM)[c(2,1)])

counts_agar<-subset(counts,treatment!="shaking")


counts_agar$dens_red_trans<-counts_agar$dens_trans_lim*(1-counts_agar$freq_white_trans)
counts_agar$dens_red_trans_lim<-counts_agar$dens_red_trans
counts_agar$dens_red_trans_lim[counts_agar$plasmid=="pCF12"]<-50
counts_agar$dens_red_trans_lim[counts_agar$plasmid=="pRK100"]<-50

counts_agar$invasion_red<-counts_agar$dens_red_trans_lim/counts_agar$dens_rec/(1-counts_agar$freq_white)


c11Palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", 
               "#D55E00", "#CC79A7","darkred", "violet", "lightgreen")


lm3_all <- lm(change_rec ~ plasmid * treatment*recipient_RM, data = counts_agar)
summary(aov(lm3_all))

posthoc_all <- emmeans(lm3_all, ~ recipient_RM | plasmid*treatment) %>%
  pairs(adjust = "tukey") %>%
  as.data.frame() %>%
  filter(!is.na(p.value)) %>%
  filter(!p.value>0.05) %>%
  separate(contrast, c("rec1", "rec2"), sep = " - ") %>%
  mutate(
     x1 = match(plasmid, levels(counts_agar$plasmid)),
    x2 = match(plasmid, levels(counts_agar$plasmid)),
     p_label = case_when(
       p.value < 0.001 ~ "***",
       p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
       TRUE            ~ "ns"
     )
   )



y_limits_all<- counts_agar %>%
  group_by(treatment) %>%
  summarise(
    y_max = max(change_rec, na.rm = TRUE),
    y_min = min(change_rec, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = pmax(y_max - y_min, 0.01),
    y_start = y_max + 0.08 * y_range
  )

posthoc_all <- posthoc_all %>%
  left_join(y_limits_all, by = "treatment") %>%
  group_by(treatment) %>%
  mutate(
    y = y_start + (row_number() - 1) * 0 * y_range,
    y_text = y + 0.025 * y_range,
    y_bottom = y - 0.035 * y_range,
    x_left = x1-0.15,
    x_right = x2+0.15
  ) %>%
  ungroup()



g<-ggplot(counts_agar,aes(plasmid,change_rec,col=plasmid,fill=recipient_RM))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position=position_dodge(0.75))+
  facet_grid(treatment~.,)+   
  geom_segment(
    data = posthoc_all,
    aes(x = x_left, xend = x_right, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_all,
    aes(x = x_left, xend = x_left, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_all,
    aes(x = x_right, xend = x_right, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_all,
    aes(x = (x_left+x_right) / 2, y = y_text, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_color_manual(values = c11Palette)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +  guides(col="none")+
  labs(x = "plasmid",y="change in Rtest proportion",col="plasmid in donor",fill="RM in recipient")  
g


legend_RM<-get_legend(g)


g<-ggplot(counts_agar,aes(plasmid,change_rec,col=plasmid,fill=recipient_RM))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position=position_dodge(0.75))+
  facet_grid(treatment~.,)+   
  geom_segment(
    data = posthoc_all,
    aes(x = x_left, xend = x_right, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_all,
    aes(x = x_left, xend = x_left, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_all,
    aes(x = x_right, xend = x_right, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_all,
    aes(x = (x_left+x_right) / 2, y = y_text, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_color_manual(values = c11Palette)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.position = "none"
  ) +  guides(col="none")+
  labs(x = "plasmid",y="change in Rtest proportion",col="plasmid in donor",fill="RM in recipient")  
g


lm_inva <- lm(change_rec ~ log10(invasion_red), data=subset(counts_agar,recipient_RM!="EcoRV")) 
summary(aov(lm_inva)) #    
summary(lm_inva)
lm_invb <- lm(change_rec ~ log10(invasion_red), data=subset(counts_agar,recipient_RM=="EcoRV")) 
summary(aov(lm_invb)) #    
summary(lm_invb)

lm_RMa <- lm(change_rec ~ freq_white_trans, data=subset(counts_agar,recipient_RM!="EcoRV")) 
summary(aov(lm_RMa)) #   

lm_RMb <- lm(change_rec ~ freq_white_trans, data=subset(counts_agar,recipient_RM=="EcoRV")) 
summary(aov(lm_RMb)) #   
summary(lm_RMb) 

g5a<-ggplot(data=subset(counts_agar,recipient_RM=="EcoRV"))+
  geom_point(aes(x=log10(invasion_red),y=change_rec,col=plasmid))+
  scale_fill_manual(values = c11Palette)+    scale_color_manual(values = c11Palette)+
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  labs(x = "log10 transfer efficiency \n (proportion of reference transconjugants) ",y="change in Rtest proportion",col="plasmid")  
g5a
legend_p<-get_legend(g5a)

g5a<-ggplot(data=subset(counts_agar,recipient_RM=="EcoRV"))+
  geom_point(aes(x=log10(invasion_red),y=change_rec,col=plasmid))+
  scale_fill_manual(values = c11Palette)+    scale_color_manual(values = c11Palette)+
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  theme(legend.position = "none")+  
  labs(x = "log10 transfer efficiency \n (proportion of reference transconjugants) ",y="change in Rtest proportion",col="plasmid")  
g5a

g5b<-ggplot(data=subset(counts_agar,recipient_RM=="EcoRV"))+
  geom_point(aes(x=1-freq_white_trans,y=change_rec,col=plasmid))+
  scale_fill_manual(values = c11Palette)+    scale_color_manual(values = c11Palette)+
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  theme(legend.position = "none")+  
  labs(x = "restriction efficiency \n (bias in transfer against Rtest)",y="change in Rtest proportion",col="plasmid")  
g5b


Fig_high<-plot_grid(g,legend_RM,nrow = 1, rel_widths = c(2,0.3),labels=c("A",""))
Fig_low<-plot_grid(g5a,g5b,legend_p,nrow = 1, rel_widths = c(1,1,0.3),labels=c("B","C",""))

Fig1<-plot_grid(Fig_high,Fig_low,nrow = 2,rel_heights = c(1,1.15))
save_plot("Fig2_wIncF_b.pdf", Fig1,base_height=6,base_aspect_ratio = 1.5 )

 

lm9 <- lm(change_rec ~ log10(invasion_red)+freq_white_trans + plasmid, data=subset(counts_agar,recipient_RM=="EcoRV")) 
summary(aov(lm9)) #    even after considering both quantitative ones, plasmid still has massive effect - something we're not evaluating ... 
summary(lm9)
 

g7<-ggplot(data=counts_agar)+
  geom_point(aes(x=invasion_red,y=freq_white_trans,col=change_rec))+
  scale_x_log10(limits = c(0.001, 10))+
  facet_grid(~recipient_RM)+
  scale_colour_gradientn(
    colours = c("red", "orange", "lightgray", "dodgerblue","blue" ),
    rescaler = ~ scales::rescale_mid(.x, mid = -0.15)
  )+
  #scale_colour_scico(palette = 'turku') +
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=12))+
  labs(y = "frequency of white among transconjugants",x="invasion red recipients",col="change in freq",shape="RM")  
g7
save_plot("effect_tra_bias&tra_tot.pdf", g7,base_height=5,base_aspect_ratio = 1.8) # 








g<-ggplot(counts_agar,aes(plasmid,change_rec,col=plasmid,fill=recipient_RM))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position=position_dodge(0.75))+
  facet_grid(treatment~.,)+   
  geom_segment(
    data = posthoc_all,
    aes(x = x_left, xend = x_right, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_all,
    aes(x = x_left, xend = x_left, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = posthoc_all,
    aes(x = x_right, xend = x_right, y = y_bottom, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = posthoc_all,
    aes(x = (x_left+x_right) / 2, y = y_text, label = p_label),
    inherit.aes = FALSE,
    colour = "black",
    size = 3
  ) +
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_color_manual(values = c9Palette)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14)
  ) +  guides(col="none")+
  labs(x = "plasmid",y="change in Rt frequency",col="plasmid in donor",fill="RM in recipient")  
g
save_plot("2A_poster.pdf", g,base_height=5,base_aspect_ratio = 2) # 


