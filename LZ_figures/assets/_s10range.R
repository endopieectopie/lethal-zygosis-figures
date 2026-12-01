.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
library(tidyverse)
counts <- read.csv("../data_for_paper/5_opp_costs/all_cpet_dtime_wo_control.csv")
rm_recode <- c("MGdlac"="none","MG_dlac"="none","MG_dlac pEcoRV"="EcoRV","pEcoRV"="EcoRV",
               "K10"="R3.1","K9"="R1.9","K2"="A6.1","K7"="oc1.5",
               "K9-GFP/K10-RFP"="R1.9 v R3.1","K10-GFP/K9-RFP"="R3.1 v R1.9")
counts <- counts |> filter(plasmid != "pESBL283") |>
  mutate(recipient_RM = recode(recipient_RM, !!!rm_recode),
         across(c(expt,treatment,plasmid,recipient_RM), factor),
         change_rec = freq_white - freq_white_t0,
         change_trans = freq_white_trans - freq_white_t0)
s <- counts |> filter(!recipient_RM %in% c("R1.9 v R3.1","R3.1 v R1.9","none")) |>
  group_by(plasmid, recipient_RM) |>
  summarise(fc=mean(change_rec), fca=mean(change_trans), .groups="drop")
print(s, n=30); cat("x range:", range(s$fc), " y range:", range(s$fca), "\n")
