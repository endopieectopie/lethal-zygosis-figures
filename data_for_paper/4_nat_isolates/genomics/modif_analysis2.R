library(tidyverse)
require(cowplot)

  counts<-read.csv("comp_EcoO109M.csv",header=T,sep=",") #  


counts <- counts %>%
  mutate(
    across(c(strain, contig,type,strand), factor)
  )
 

gcomp<-ggplot(data=counts)+
  geom_histogram(aes(x=I))+
  # scale_y_log10()+
  facet_grid(~strain)+
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "% 5mC at RGGNCCY",
    y = "nb of sites"
  )
gcomp 


summary(subset(counts,strain=="R19"))
summary(subset(counts,strain=="R19"&I<50))

summary(subset(counts,strain=="R31"))

summary(subset(counts,strain=="MG1655"))
####
 

#Fig_5<-plot_grid(gcomp,gb,nrow=1,rel_widths = c(1.1,1), align = 'v', axis = 'r',labels=c("A","B"))

 
save_plot("Fig4D.pdf", gcomp,base_height=1.6,base_aspect_ratio = 2.1) # 


