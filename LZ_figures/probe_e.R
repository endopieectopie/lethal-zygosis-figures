setwd("C:/Users/dracm/Desktop/LZ_paper/LZ_figures")
source("R/_setup.R")
df <- read.csv(lz_data("4_nat_isolates", "all_cpet_data.csv")) |>
  mutate(
    recipient = recode(recipient,
                       `K9-GFP/K10-RFP`  = "R1.9 gfp",
                       `K10-GFP/K9-RFP`  = "R3.1 gfp",
                       `K9 v K10-RFP`    = "wt",
                       `K9dRM v K10-RFP` = "dRM"),
    plasmid = recode(plasmid, `pOX-38` = "pOX38"),
    across(c(date, treatment, donor, plasmid, recipient), factor),
    change_rec = freq_white - freq_white_t0
  )
counts_e <- df |> filter(date == "20261106") |> droplevels() |>
  mutate(recipient = factor(recipient, levels = c("wt", "dRM")))
lm_E <- lm(change_rec ~ plasmid * recipient, data = counts_e)
dodge_off <- 0.75/4
ph_pox <- emmeans_pairs(lm_E, ~ recipient | plasmid) |>
  filter(plasmid == "pOX38") |>
  separate(contrast, c("strain1", "strain2"), sep = " - ") |>
  mutate(x_left  = match(strain1, levels(counts_e$recipient)) + dodge_off,
         x_right = match(strain2, levels(counts_e$recipient)) + dodge_off) |>
  left_join(
    counts_e |>
      summarise(y_max = max(change_rec, na.rm = TRUE),
                y_min = min(change_rec, na.rm = TRUE),
                by    = "all") |>
      mutate(y_range = pmax(y_max - y_min, 0.01),
             y_start = y_max + 0.08 * y_range),
    by = "by")
print(as.data.frame(ph_pox))
