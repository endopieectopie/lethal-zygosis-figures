library(tidyverse)
require(cowplot)
library(emmeans)
library(reshape2)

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
 
# here - from info file updated - this is pEcoRVc (ChlR)
# first RP4 and methylation in donor control for Fig 1

counts_1 <- counts %>%
  filter(recipient %in% c("MGdlac ","MGdlac pEcoRVc")) %>%
  filter(plasmid %in% c("none","RP4","RP4 pEcoRV")) %>%
  droplevels()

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
  #filter(!p.value>0.05) %>%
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

g<-ggplot(counts_1,aes(plasmid,change_rec,fill=recipient))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position=position_dodge(0.75))+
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
  scale_fill_manual(values = alpha(c("white", "gray"), .6))+   
  scale_color_manual(values = c9Palette)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    legend.position = "none"
  ) +  
  labs(x = "plasmids in donor strain",y="change in \n Rtest proportion",col="plasmid in donor",fill="RM in recipient")  
g

counts_1l_tra<-melt(counts_1,id.vars=c("expt","treatment","donor","plasmid","recipient","rep"),measure.vars = c("dens_trans_white","dens_trans_red"))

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
  labs(x = "plasmids in donor strain",y="transconjugants \n (cells/uL)",col="Recipient",fill="RM in test \n recipient")  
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
  labs(x = "plasmids in donor strain",y="transconjugants \n (cells/uL)",col="Recipient",fill="RM in test \n recipient")  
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
  labs(x = "plasmids in donor strain",y="recipients \n (cells/uL)",col="Recipient",fill="RM in test \n recipient")  
gc


# Fig_high<-plot_grid(g,NULL,nrow = 1, rel_widths = c(2,0.3),labels=c("B",""))
# Fig_high<-plot_grid(g,NULL,nrow = 1, rel_widths = c(2,0.3),labels=c("B",""))
# Fig_mid<-plot_grid(gb,legend_RM,nrow = 1, rel_widths = c(2,0.3),labels=c("C",""))
# Fig_low<-plot_grid(gc,NULL,nrow = 1, rel_widths = c(2,0.3),labels=c("D",""))


fluo<-read.csv("all_roi_intensities.csv",header=T,sep=",") #  

fluo <- fluo %>%
  mutate(
    # recipient = recode(recipient,
    #                    K2 = "A6.1"),
    across(c(timepoint,treatment,replicate,pair,Donor,Recipient), factor)#,
    #change_rec = freq_white - freq_white_t0,
    #dens_trans_red = dens_trans*(1-freq_white_trans),
    #dens_trans_white = dens_trans*freq_white_trans,
   )
  
fluo<-subset(fluo,Recipient=="EcoRVg"|Recipient=="Dlacg")
fluo<-droplevels(fluo)
fluo$replicate<-factor(fluo$replicate,levels(fluo$replicate)[c(2,1,4,3)])

fluo_reps<-fluo %>%                      # 
  group_by(.,  Time.point,treatment,replicate,Donor,Recipient) %>%        # pick groups to get stats for
  summarize(mean = mean(red_mean, na.rm = TRUE), sd=sd(red_mean, na.rm = TRUE), se = sd/sqrt(length(red_mean))) # get stats. Mean etc

g_e<-ggplot()+
  geom_jitter(data=fluo,aes(as.factor(Time.point),red_mean),width=0.15,height=0,size=0.1,col="gray")+
  geom_point(data=fluo_reps,aes(as.factor(Time.point),mean),size=0.5)+
  geom_segment(data=fluo_reps,aes(x=as.factor(Time.point),xend=as.factor(Time.point),y=mean-se,yend=mean+se))+
  #geom_line(data=fluo_reps,aes(as.factor(Time.point),mean))+
  #geom_ribbon(data=fluo_reps,aes(x=as.factor(Time.point),ymin=mean - se, ymax=mean + se),alpha=0.1)+       
  facet_grid(~replicate)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),panel.grid.major.x=element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +   
  labs(x = "time (h)",y="PI \n intensity",col="donor")  
g_e
save_plot("Fig1E.pdf", g_e,base_height=1.5,base_aspect_ratio = 2.2 )


lm4 <- lm(red_mean ~ replicate, data = subset(fluo,timepoint=="T5"))
summary(aov(lm4))
summary(lm4)
TukeyHSD(aov(lm4))

Fig_high<-plot_grid(NULL,legend_RM,nrow = 2, rel_heights = c(1,0.5),labels=c("A",""))

Fig_all<-plot_grid(Fig_high,g,gb,gc,nrow=4,rel_heights = c(1,1,1,1),labels=c("","B","C","D"))

Fig_all

# Fig1<-plot_grid(Fig_high,Fig_mid,Fig_low,nrow = 3,rel_heights = c(1,1,1))
save_plot("Fig1.pdf", Fig_all,base_height=7.5,base_aspect_ratio = 0.7 )
 