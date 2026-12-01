setwd("C:/Users/dracm/Desktop/LZ_paper/LZ_figures")
source("R/_setup.R")
counts_tra <- read.csv(lz_data("4_nat_isolates", "tra_mutant.csv")) |>
  mutate(
    recipient = recode(recipient, "R1.9delta" = "R1.9 dRM"),
    plasmid   = recode(plasmid, "pOX-38" = "pOX38"),
    across(c(date, treatment, donor, plasmid, recipient, rep), factor),
    dens_rec   = rec_CFU   * 10^rec_dil   / 10,
    dens_trans = trans_CFU * 10^trans_dil / 10,
    threshold  = factor(if_else(trans_CFU == 0, "yes", "no")),
    dens_trans_lim = if_else(threshold == "yes",
                             0.5 * 10^trans_dil / 0.01 / 1000,
                             dens_trans)
  )
mk <- function(pos, just) {
  ggplot(counts_tra, aes(recipient, dens_trans_lim / dens_rec, col = plasmid)) +
    geom_boxplot(outlier.shape = NA) +
    geom_point(aes(shape = threshold, group = plasmid),
               position = position_jitterdodge(jitter.height=0, jitter.width=0.16, dodge.width=0.75),
               size = 1) +
    scale_y_log10(breaks = c(1e-6,1e-4,1e-2,1)) +
    scale_color_manual(values = plasmid_cols) +
    theme_lz() +
    theme(legend.position = "inside",
          legend.position.inside = pos,
          legend.justification = just,
          legend.background = element_rect(colour="black", linewidth=0.3, fill="white")) +
    guides(shape="none") +
    labs(x="recipient", y="T/R ratio")
}
ggsave("assets/probe_leg_tl.png", mk(c(0.02,0.98), c(0,1)), width=3.4, height=3.2)
ggsave("assets/probe_leg_bl.png", mk(c(0.02,0.02), c(0,0)), width=3.4, height=3.2)
cat("done\n")
