d <- read.csv("data_for_paper/1_RP4_controls/S1_fluo/all_roi_intensities.csv")
str(d[,1:8])
print(table(d$Donor, d$Recipient))
print(table(d$timepoint, d$Recipient))
