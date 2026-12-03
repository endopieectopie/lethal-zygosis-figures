d <- read.csv("data_for_paper/figS1/figS1_roi_intensities.csv")
str(d[,1:8])
print(table(d$Donor, d$Recipient))
print(table(d$timepoint, d$Recipient))
