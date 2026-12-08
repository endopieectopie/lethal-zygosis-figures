library(tidyverse)
require(cowplot)

counts<-read.csv("all_cpet_dtime_wo_control.csv",header=T,sep=",") #  

counts<-subset(counts,plasmid!="pESBL283")

counts <- counts %>%
  mutate(
    recipient_RM = recode(recipient_RM,
                       "MGdlac" = "none",
                       "MG_dlac" = "none",
                       "MG_dlac pEcoRV" = "EcoRV",
                       "pEcoRV" = "EcoRV",
                       "K10" = "R3.1",
                       "K9" = "R1.9",
                       "K2" = "A6.1",
                       "K7" = "oc1.5",
                       "K9-GFP/K10-RFP" = "R1.9 v R3.1",
                       "K10-GFP/K9-RFP" = "R3.1 v R1.9"),
    across(c(expt, treatment,plasmid,recipient_RM), factor),
    change_rec = freq_white - freq_white_t0,
    dens_trans_red = dens_trans*(1-freq_white_trans),
    dens_trans_white = dens_trans*freq_white_trans,
    dens_rec_white=dens_rec*freq_white,
    dens_rec_red=dens_rec*(1-freq_white),
    change_trans = freq_white_trans - freq_white_t0
  )

counts$recipient_RM<-factor(counts$recipient_RM,levels(counts$recipient_RM)[c(3,2,1,4,5,7,6,8)])

counts$dens_trans_lim<-counts$dens_trans
counts$dens_trans_lim[counts$dens_trans==0]<-50

counts$dens_red_trans<-counts$dens_trans_lim*(1-counts$freq_white_trans)

counts$dens_red_trans_lim<-counts$dens_red_trans
counts$dens_red_trans_lim[counts$plasmid=="pCF12"]<-50
counts$dens_red_trans_lim[counts$plasmid=="pRK100"]<-50

c9Palette1 <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7","darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")


library(stringr)
library(dplyr)

counts_summ<- subset(counts,!(recipient_RM=="R1.9 v R3.1" | recipient_RM=="R3.1 v R1.9")) %>% 
  group_by(plasmid, recipient_RM) %>% 
  summarise(freq_change = mean(change_rec), freq_change_se = sd(change_rec)/sqrt(6),
            freq_change_ant = mean(change_trans),freq_change_ant_se = sd(change_trans)/sqrt(6),
            .groups = "drop") 

gcomp<-ggplot(data=subset(counts_summ,recipient_RM!="none"))+
  geom_abline(intercept = 0,slope=1)+
  geom_vline(xintercept = 0,linetype=2)+geom_hline(yintercept = 0,linetype=2)+
  geom_segment(aes(x=freq_change-freq_change_se,y=freq_change_ant,xend=freq_change+freq_change_se,yend=freq_change_ant),linewidth =0.2)+
  geom_segment(aes(x=freq_change,y=freq_change_ant-freq_change_ant_se,xend=freq_change,yend=freq_change_ant+freq_change_ant_se),linewidth =0.2)+
  geom_text(aes(x=freq_change+0.01,y=freq_change_ant-0.02,label=plasmid),size=2.5)+
  geom_point(aes(x=freq_change,y=freq_change_ant,col=recipient_RM),size=2)+
  scale_color_manual(values = c9Palette1)+
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  labs(x = "change in Rtest proportion \n in absence of antibiotics",y="change in Rtest proportion \n with antibiotic selection",col="Rtest strain")  
gcomp 


####


counts2<-read.csv("pop_dyn_RM_t1.csv",header=T,sep=",") #  

counts2 <- counts2 %>%
  mutate(
    RM = recode(RM,
                "MGdlac" = "none",
                "MG_dlac" = "none",
                "MG_dlac pEcoRV" = "EcoRV",
                "pEcoRV" = "EcoRV",
                "K10" = "R3.1",
                "K9" = "R1.9",
                "K2" = "A6.1",
                "K7" = "oc1.5",
                "K9-GFP/K10-RFP" = "R1.9 v R3.1",
                "K10-GFP/K9-RFP" = "R3.1 v R1.9"),
    across(c(RM,plasmid,rep), factor)
  )

counts2$RM<-factor(counts2$RM,levels(counts2$RM)[c(6,1,2,3,4,5)])
counts2$plasmid<-factor(counts2$plasmid,levels(counts2$plasmid)[c(2,1)])

c9Palette2 <- c("#000000", "#0072B2", "#D55E00", "#CC79A7","#E69F00", "darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")


gb <- ggplot(counts2, aes(RM, prop_w_ant, colour = RM)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(plasmid~ .) +
  scale_color_manual(values = c9Palette2) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10),
    axis.text.x=element_blank(),axis.ticks.x=element_blank()
  ) +
  labs(
    x = "Recipient identity",
    y = "Recipient proportion",
    colour = "RM in recipient"
  )

gb

Fig_5<-plot_grid(gcomp,gb,nrow=1,rel_widths = c(1.1,1), align = 'v', axis = 'r',labels=c("A","B"))

 
save_plot("fig5.pdf", Fig_5,base_height=5,base_aspect_ratio = 2.2) # 


