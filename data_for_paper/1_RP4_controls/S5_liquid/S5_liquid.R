library(tidyverse)
require(cowplot)
library(emmeans)

df<-read.csv("20260806_RP4.csv",header=T,sep=",") #  



c9Palette <- c(
  "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7", "darkred", "#E69F00",
  "#56B4E9", "#D55E00", "#F0E442"
)

df <- df %>%
  mutate(
    recipient_RM = recode(recipient_RM,
                       `MGdlac pEcoRVa` = "EcoRV",
                       `MGdlac ` = "none"),
    treatment = recode(treatment,
                          `shaking` = "liquid"),
    across(c(expt, treatment, plasmid, recipient_RM), factor),
    change_rec = freq_white - freq_white_t0,
    dens_w = dens_rec * freq_white,
    dens_w_trans = dens_trans * freq_white_trans,
    dens_r = dens_rec * (1 - freq_white),
    dens_r_trans = dens_trans * (1 - freq_white_trans)
  )


df$recipient_RM<-factor(df$recipient_RM,levels(df$recipient_RM)[c(2,1)]) 
 
df_liquid<-subset(df,treatment=="liquid")

g<-ggplot(df_liquid,aes(recipient_RM,change_rec))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(height=0,width=0.16)+
  facet_grid(~plasmid)+  # 
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  labs(x = "RM in test recipient",y="change in Rt proportion")  


lm1 <- lm(change_rec ~ recipient_RM*plasmid,data=df) 
summary(aov(lm1)) #  effect of plasmid, recipient, plasmid * recipient interaction, plasmid * treatment interaction
summary(lm1)
TukeyHSD(aov(lm1),which="plasmid") 
TukeyHSD(aov(lm1),which="recipient_RM") 


df$dens_translim<-df$dens_trans

df$dens_translim[df$dens_translim==0]<-50


g5<-ggplot(data=df,aes(x=recipient_RM,y=dens_translim/dens_rec))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(height=0,width=0.16)+
  facet_grid(~plasmid)+  # 
  scale_y_log10()+
  theme_bw()+  theme(panel.grid.minor = element_blank(),axis.title=element_text(size=10))+
  labs(x = "RM in test recipient",y="T/R ratio",col="plasmid")   
g5

FigS2<-plot_grid(g,g5,nrow = 2, rel_heights = c(1,1), align = 'v', axis = 'l',labels=c("A","B"))
save_plot("FigS5.pdf", FigS2,base_height=4.5,base_aspect_ratio = 1.5) # 




