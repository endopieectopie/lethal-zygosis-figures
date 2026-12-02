library(tidyverse)
require(cowplot)
library(emmeans)
library(reshape2)



fluo<-read.csv("PIstain_roi_intensities.csv",header=T,sep=",") #  

fluo <- fluo %>%
  mutate(
    # recipient = recode(recipient,
    #                    K2 = "A6.1"),
    across(c(timepoint,treatment,replicate,pair,Donor,Recipient), factor)#,
    #change_rec = freq_white - freq_white_t0,
    #dens_trans_red = dens_trans*(1-freq_white_trans),
    #dens_trans_white = dens_trans*freq_white_trans,
   )
  
fluo<-subset(fluo,Recipient!="EcoRVg"&Recipient!="Dlacg")
fluo<-droplevels(fluo)
#fluo$replicate<-factor(fluo$replicate,levels(fluo$replicate)[c(2,1,4,3)])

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
save_plot("FigS8_nbs.pdf", g_e,base_height=2.5,base_aspect_ratio = 2.8 )


Fig_high<-plot_grid(NULL,legend_RM,nrow = 2, rel_heights = c(1,0.5),labels=c("A",""))

Fig_all<-plot_grid(Fig_high,g,gb,gc,nrow=4,rel_heights = c(1,1,1,1),labels=c("","B","C","D"))

Fig_all

# Fig1<-plot_grid(Fig_high,Fig_mid,Fig_low,nrow = 3,rel_heights = c(1,1,1))
save_plot("Fig1.pdf", Fig_all,base_height=7.5,base_aspect_ratio = 0.7 )
 