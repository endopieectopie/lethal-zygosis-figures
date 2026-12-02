library(tidyverse)
require(cowplot)
library(emmeans)
library(reshape2)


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
    #change_rec = freq_white - freq_white_t0,
    #dens_trans_red = dens_trans*(1-freq_white_trans),
    #dens_trans_white = dens_trans*freq_white_trans,
   )
#   
#fluo<-subset(fluo,replicate!="1"&replicate!="4"&replicate!="7"&replicate!="10")
#fluo<-droplevels(fluo)
# fluo$Recipient<-factor(fluo$Recipient,levels(fluo$Recipient)[c(2,1)])

fluo_reps<-fluo %>%                      # 
  group_by(.,  timepoint,treatment,Donor,Recipient) %>%        # pick groups to get stats for
  summarize(mean = mean(ratio.red.green.fluorescence, na.rm = TRUE), sd=sd(ratio.red.green.fluorescence, na.rm = TRUE), se = sd/sqrt(length(ratio.red.green.fluorescence))) # get stats. Mean etc

c9Palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", 
               "#D55E00", "#CC79A7","darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")


g_e<-ggplot()+
  # geom_jitter(data=fluo,aes(as.factor(timepoint),ratio.red.green.fluorescence,col=Donor),width=0.1,height=0,size=0.1)+
  geom_point(data=fluo_reps,aes(as.factor(timepoint),mean,col=Donor),size=0.5)+
  geom_segment(data=fluo_reps,aes(x=as.factor(timepoint),xend=as.factor(timepoint),y=mean-se,yend=mean+se,col=Donor))+
  geom_line(data=fluo_reps,aes(as.factor(timepoint),mean,col=Donor,group=interaction(Donor,Recipient)))+
  #geom_ribbon(data=fluo_reps,aes(x=as.factor(Time.point),ymin=mean - se, ymax=mean + se),alpha=0.1)+       
  facet_grid(~Recipient)+
  scale_color_manual(values = c("black","darkred","orange"))+
  scale_y_log10(breaks=c(0.30,0.4,0.5,0.75,1,1.5,2))+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),panel.grid.major.x=element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +   
  labs(x = "time (h)",y="ratio RFP vs GFP \n fluorescence",col="donor")  
g_e


#Fig_all<-plot_grid(Fig_high,g,gb,gc,nrow=4,rel_heights = c(1,1,1,1),labels=c("","B","C","D"))

# Fig1<-plot_grid(Fig_high,Fig_mid,Fig_low,nrow = 3,rel_heights = c(1,1,1))
save_plot("Fig4C_graphs.pdf", g_e,base_height=2,base_aspect_ratio = 3 )
head(fluo_reps)
