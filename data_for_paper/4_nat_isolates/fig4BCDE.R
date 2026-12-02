library(tidyverse)
require(cowplot)
library(emmeans)
library(reshape2)


c9Palette <- c(
  "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7", "darkred", "#E69F00",
  "#56B4E9", "#D55E00", "#F0E442"
)


df<-read.csv("all_cpet_data.csv",header=T,sep=",") #  

df <- df %>%
  mutate(
    recipient = recode(recipient,
      `K9-GFP/K10-RFP` = "R1.9 gfp",
      `K10-GFP/K9-RFP` = "R3.1 gfp",
    `K9 v K10-RFP` = "wt",
    `K9dRM v K10-RFP` = "dRM"),
    plasmid=recode(plasmid,
                   'pOX-38' = 'pOX38'),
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

gb <- ggplot(counts_4b, aes(plasmid, change_rec,col=plasmid)) +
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
  scale_color_manual(values = c("black","darkred","orange"))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    # legend.position="none",
    axis.text = element_text(size = 10)
  ) +
  ylim(c(-0.5,0.56))+
  labs(
    x = "plasmid in donor strain",
    y = "Change in \n gfp proportion",
    colour = "Plasmid"
  )


# lm2b <- lm(change_rec ~ plasmid, data = subset(counts_4b,recipient=="R1.9g"))
# summary(aov(lm2b))
# summary(lm2b)
# 
# lm2c <- lm(change_rec ~ plasmid, data = subset(counts_4b,recipient=="R3.1g"))
# summary(aov(lm2c))
# summary(lm2c)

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

g_e <- ggplot(counts_e, aes(recipient, change_rec,col=plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  #  facet_grid(~ plasmid) +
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
  scale_color_manual(values = c( "#000000", "#CC79A7")) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "R1.9 variant",
    y = "Change in \n R1.9 proportion",
    col="Plasmid"
  )

fluo<-read.csv("cpet_roi_intensities.csv",header=T,sep=",") #  

fluo <- fluo %>%
  mutate(
    Recipient = recode(Recipient,  # mistake in metadata ... 
                       Dlacg = "RM+ gfp",
                       PEcoRVDlacg = "RM- gfp"),
    Donor = recode(Donor,   
                   "- RP4" = "- RP4",
                   PEcoRVDlacg = "RM- gfp"),
    across(c(timepoint,treatment,replicate,pair,Donor,Recipient), factor)#,
  )

fluo_reps<-fluo %>%                      # 
  group_by(.,  timepoint,treatment,Donor,Recipient) %>%        # pick groups to get stats for
  summarize(mean = mean(ratio.red.green.fluorescence, na.rm = TRUE), sd=sd(ratio.red.green.fluorescence, na.rm = TRUE), se = sd/sqrt(length(ratio.red.green.fluorescence))) # get stats. Mean etc

g_c<-ggplot()+
  geom_point(data=fluo_reps,aes(as.factor(timepoint),mean,col=Donor),size=0.5)+
  geom_segment(data=fluo_reps,aes(x=as.factor(timepoint),xend=as.factor(timepoint),y=mean-se,yend=mean+se,col=Donor))+
  geom_line(data=fluo_reps,aes(as.factor(timepoint),mean,col=Donor,group=interaction(Donor,Recipient)))+
  facet_grid(~Recipient)+
  scale_color_manual(values = c("black","darkred","orange"))+
  ylim(c(0,2.2))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),panel.grid.major.x=element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +   
  labs(x = "time (h)",y="ratio RFP vs GFP \n fluorescence",col="donor")  

# methylation

counts<-read.csv("comp_EcoO109M.csv",header=T,sep=",") #  

counts <- counts %>%
  mutate(
    across(c(strain, contig,type,strand), factor)
  )

gcomp<-ggplot(data=subset(counts,strain!="MG1655"))+
  geom_histogram(aes(x=I,fill=strain,col=strain))+
  # scale_y_log10()+
  #facet_grid(~strain)+
  scale_fill_manual(values = c("red","lightblue"))+
  scale_color_manual(values = c("red","lightblue"))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 9),
    legend.position = "none"
  ) +
  guides(fill="none")+
  labs(
    x = "% 5mC at RGGNCCY",
    y = "nb of sites"
  )

# summary(subset(counts,strain=="R19"))
# summary(subset(counts,strain=="R19"&I<50))
# 
# summary(subset(counts,strain=="R31"))
# 
# summary(subset(counts,strain=="MG1655"))


###

counts_tra<-read.csv("tra_mutant.csv",header=T,sep=",")  

counts_tra <- counts_tra %>%
  mutate(
    recipient = recode(recipient,
                       "R1.9delta" = "R1.9 dRM"),
    plasmid = recode(plasmid,
                       "pOX-38" = "pOX38"),
    across(c(date, treatment, donor,plasmid,recipient,rep), factor),
    dens_don = don_CFU *10^don_dil /10,
    dens_rec = rec_CFU *10^rec_dil /10,
    dens_trans = trans_CFU *10^trans_dil /10,
    dens_tot = dens_don+dens_rec
  )

counts_tra$plasmid<-factor(counts_tra$plasmid,levels(counts_tra$plasmid)[c(2,1)])  

# calculating threshold transconjugant density in case none are observed
counts_tra$threshold<-"no"
counts_tra$threshold[counts_tra$trans_CFU==0]<-"yes" # this selects only the cases in which no CFUs were present for transconjugants
counts_tra$threshold<-as.factor(counts_tra$threshold)

counts_tra$dens_trans_lim<-counts_tra$dens_trans
counts_tra$dens_trans_lim[counts_tra$threshold=="yes"]<-0.5*10^(counts_tra$trans_dil[counts_tra$threshold=="yes"])/0.01/1000


g_tra<-ggplot(data=counts_tra)+
  geom_boxplot(aes(x=recipient,y=dens_trans_lim/dens_rec,col=plasmid),outlier.shape = NA)+
  geom_point(aes(x=recipient,y=dens_trans_lim/dens_rec,shape=threshold,col=plasmid,group=plasmid),position=position_jitterdodge(jitter.height=0,jitter.width=0.16,dodge.width=0.75),size=1)+
  scale_y_log10(breaks=c(1e-6,1e-4,1e-2,1)) +   
  scale_color_manual(values = c("darkred","#CC79A7"))+   
  theme_bw()+  theme(panel.grid.minor = element_blank(),panel.grid.major.x = element_blank(),axis.title=element_text(size=10),
                     legend.title=element_text(size=10),legend.text=element_text(size=10),
                     axis.text=element_text(size=10),legend.position = "none")+  
  labs(x = "recipient",y="T/R ratio",col="plasmid")  +
  guides(shape="none")

# lm_e <- lm(log10(dens_trans_lim/dens_rec) ~ plasmid * recipient, data = counts_tra)
# summary(aov(lm_e))
# 
# TukeyHSD()
# 
# lm_e2 <- lm(log10(dens_trans_lim/dens_rec) ~ recipient, data = subset(counts_tra,plasmid!="RP4"))
# summary(aov(lm_e2))

####

Fig_4d<-plot_grid(gcomp,g_tra,nrow=1,rel_widths = c(1,1),align='v')

Fig_4l<-plot_grid(gb,NULL,g_c,nrow=3,rel_heights = c(1,0.6,1),labels=c("",""),align='v')
Fig_4r<-plot_grid(Fig_4d,
                  NULL,g_e,
                  nrow=3,rel_heights = c(1,0.6,1),align='h',axis='lr')
Fig_4all<-plot_grid(Fig_4l,Fig_4r,ncol=2,rel_widths = c(1.5,1),labels=c("",""),align='v')

save_plot("Fig4_mix2.pdf", Fig_4all,base_height=4,base_aspect_ratio = 2.3) # 

#Fig_all<-plot_grid(Fig_RP4,Fig_dpdce,nrow = 1, rel_widths = c(1,1), align = 'h', axis = 'l')


#Fig_all<-plot_grid(Fig_high,g,gb,gc,nrow=4,rel_heights = c(1,1,1,1),labels=c("","B","C","D"))





save_plot("Fig4bits.pdf", gc,base_height=2,base_aspect_ratio = 2.6) # 