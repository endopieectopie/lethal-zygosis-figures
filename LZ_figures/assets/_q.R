d <- read.csv("data_for_paper/1_RP4_controls/1_S2B_data_dtime.csv")
print(table(d$donor, d$plasmid))
print(table(d$recipient[d$plasmid %in% c("none","RP4v2")], d$plasmid[d$plasmid %in% c("none","RP4v2")]))
