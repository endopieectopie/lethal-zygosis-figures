library(tidyverse)
require(cowplot)

counts<-read.csv("pop_dyn_RM_t1.csv",header=T,sep=",") #  

counts <- counts %>%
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

counts$RM<-factor(counts$RM,levels(counts$RM)[c(6,1,2,3,4,5)])

c9Palette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7","darkred", "#E69F00", "#56B4E9", "#D55E00", "#F0E442")



gb <- ggplot(counts, aes(RM, prop_w_ant, colour = plasmid)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, height = 0, size = 1) +
  facet_grid(plasmid~ .) +
  scale_color_manual(values = c9Palette) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 10)
  ) +
  labs(
    x = "Recipient",
    y = "proportion Rtest",
    colour = "Plasmid"
  )

gb
 
save_plot("fig5B.pdf", gb,base_height=3,base_aspect_ratio = 1.8) # 


