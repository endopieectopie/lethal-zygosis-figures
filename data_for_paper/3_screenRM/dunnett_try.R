library(dplyr)
library(emmeans)

analysis_df <- df %>%
  mutate(
    date = factor(date),
    plasmid = factor(plasmid),
    recipient = recode(as.character(recipient), MGdlac = "none"),
    recipient = factor(
      recipient,
      levels = c("none", setdiff(unique(recipient), "none"))
    ),
    plm_effect = dens_rec / dens_rec_nop
  ) %>%
  filter(
    is.finite(plm_effect),
    plm_effect > 0
  )

lm1 <- lm(
  log10(plm_effect) ~ plasmid * recipient,
  data = analysis_df
)

anova_lm1 <- anova(lm1)
summary_lm1 <- summary(lm1)

emm_rec <- emmeans(
  lm1,
  ~ recipient | plasmid
)

posthoc_rec <- contrast(
  emm_rec,
  method = "trt.vs.ctrl",
  ref = 1,
  adjust = "dunnett"
) %>%
  as.data.frame() %>%
  filter(!is.na(p.value))

posthoc_b <- pairs(
  emm_rec,
  adjust = "tukey"
) %>%
  as.data.frame() %>%
  filter(!is.na(p.value), p.value <= 0.05)

anova_lm1
summary_lm1
posthoc_rec
posthoc_b