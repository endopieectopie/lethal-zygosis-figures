library(tidyverse)
require(cowplot)

counts<-read.csv("all_Frances_screened.csv",header=T,sep=",")  

counts <- counts %>%
  mutate(
    recipient = recode(recipient,
                       "MGdlac " = "none",
                       "MGdlac pEcoRVc" = "EcoRV",
                       "MGdlac pEcoRVc RP4" = "EcoRV+RP4"),
    across(c(expt, treatment, donor,plasmid,recipient,rep), factor),
    dens_don = CFU_don *10^dil_don /10,
    dens_rec = CFU_rec *10^dil_rec /10,
    dens_trans = CFU_trans *10^dil_trans /10,
    dens_tot = dens_don+dens_rec
  )

counts$recipient<-factor(counts$recipient,levels(counts$recipient)[c(1,2,3,4,6,7,9,10,11,12,13,14,15,16,8,5)])  
counts$plasmid<-factor(counts$plasmid,levels(counts$plasmid)[c(8,1,7,2,3,4,5,6)])  

# calculating threshold transconjugant density in case none are observed
counts$threshold<-"no"
counts$threshold[counts$CFU_trans==0]<-"yes" # this selects only the cases in which no CFUs were present for transconjugants
counts$threshold<-as.factor(counts$threshold)

counts$dens_trans_lim<-counts$dens_trans
counts$dens_trans_lim[counts$threshold=="yes"]<-0.5*10^(counts$dil_trans[counts$threshold=="yes"])/counts$drop_vol_mL[counts$threshold=="yes"]/1000

# removing pESBL because conta

counts<-subset(counts,plasmid!="pESBL283")
# removing B because why not and k12 because Shiga toxin

counts<-subset(counts,recipient!="B")
counts<-subset(counts,recipient!="tm8.6")

# acknowledging that at least A6.1, A6.2, A6.5 strains are the same (tm4.1 probably too)
counts<-subset(counts,recipient!="A6.2"&recipient!="A6.5")


counts_high<-subset(counts,time_h==3 & plasmid!="R1" & plasmid!="pRK100" & plasmid!="pRK100drd")

counts_high<-droplevels(counts_high)
ctraPalette <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7","darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")

gTvR_high<-ggplot(data=subset(counts_high))+
  geom_boxplot(aes(x=recipient,y=dens_trans_lim/dens_rec,col=plasmid),outlier.shape = NA)+
  geom_jitter(aes(x=recipient,y=dens_trans_lim/dens_rec,shape=threshold,col=plasmid),width=0.2,height=0,size=1)+
  facet_grid(plasmid~.)+  #  
  scale_y_log10(breaks=c(1e-6,1e-4,1e-2,1)) +   
  scale_color_manual(values = ctraPalette)+  scale_fill_manual(values = ctraPalette)+
  theme_bw()+  theme(panel.grid.minor = element_blank(),panel.grid.major.x = element_blank(),axis.title=element_text(size=10),
                     legend.title=element_text(size=10),legend.text=element_text(size=10),
                     axis.text=element_text(size=10),legend.position = "none")+  
  labs(x = "recipient",y="T/R ratio",col="plasmid")  +
  guides(shape="none")

gTvR_high
 
save_plot("FigS6.pdf", gTvR_high,base_height=6,base_aspect_ratio = 1.5) # 

 