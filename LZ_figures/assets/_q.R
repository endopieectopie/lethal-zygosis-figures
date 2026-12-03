d <- read.csv("data_for_paper/fig1/figS2B_dtime.csv")
print(table(d$donor, d$plasmid))
print(table(d$recipient[d$plasmid %in% c("none","RP4v2")], d$plasmid[d$plasmid %in% c("none","RP4v2")]))
