library(tidyverse)
require(cowplot)

counts_all<-read.csv("counts_time.csv",header=T,sep=",") #  

counts_all$treatment<-as.factor(counts_all$treatment)
counts_all$donor<-as.factor(counts_all$donor)
counts_all$plasmid<-as.factor(counts_all$plasmid)
counts_all$recipient<-as.factor(counts_all$recipient)
counts_all$rep<-as.factor(counts_all$rep)
counts_all$prop_don<-counts_all$prop_don/100
counts_all$prop_don<-as.factor(counts_all$prop_don)
counts_all$date<-as.factor(counts_all$date)
 
g_change2<-ggplot(data=subset(counts_all,treatment!=""))+
  geom_boxplot(aes(x=prop_don,y=prop_rec_w-prop_rec_w_t0),outlier.shape = NA)+
  geom_jitter(aes(x=prop_don,y=prop_rec_w-prop_rec_w_t0),height=0,width=0.16)+
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  labs(x = "initial proportion of donors",y="change in proportion RM recipient")  
g_change2
save_plot("change_in_freq2.pdf", g_change2,base_height=5,base_aspect_ratio = 1.6) # 

