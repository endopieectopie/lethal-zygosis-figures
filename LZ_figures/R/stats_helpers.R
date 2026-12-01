# stats_helpers.R — shared statistics helpers.
# Reproduces the emmeans -> pairs -> significance-bracket workflow that was
# hand-rolled separately in each original script.

library(emmeans)
library(dplyr)
library(tidyr)

# significance label from a p-value (caption convention: * <0.05, ** <0.01, *** <0.001)
p_to_label <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

# Run pairwise contrasts on an emmeans spec and return a tidy data frame.
# spec is given as a formula, e.g. ~ recipient | plasmid
emmeans_pairs <- function(model, spec, adjust = "tukey") {
  emmeans(model, spec) |>
    pairs(adjust = adjust) |>
    as.data.frame() |>
    filter(!is.na(p.value)) |>
    mutate(p_label = p_to_label(p.value))
}

# Geometry for a significance bracket drawn between two dodged groups.
# df must contain columns x1, x2 (x positions); `by` names the column in df
# matching the `by` column in y_limits (usually the x-axis factor).
# Returns df with y positions and left/right tick positions ready for
# geom_segment + geom_text.
sig_brackets <- function(df, y_limits, by, pad = 0.15, tip = 0.035,
                         text_off = 0.025) {
  df |>
    left_join(y_limits, by = stats::setNames("by", by)) |>
    mutate(
      y       = y_start,
      y_text  = y + text_off * y_range,
      y_bottom = y - tip * y_range,
      x_left  = x1 - pad,
      x_right = x2 + pad
    )
}

# Compute a shared y baseline per group: max observed + 8% of the range
# (matches the convention in the original Fig 1 script)
group_y_limits <- function(data, group, value) {
  group <- rlang::enquo(group); value <- rlang::enquo(value)
  data |>
    group_by(by = !!group) |>
    summarise(
      y_max = max(!!value, na.rm = TRUE),
      y_min = min(!!value, na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      y_range = pmax(y_max - y_min, 0.01),
      y_start = y_max + 0.08 * y_range
    )
}

# Draw brackets + star labels on an existing ggplot given a prepared df
# (from sig_brackets()). Add to a plot with `+ sig_bracket_geoms(df)`.
sig_bracket_geoms <- function(df, text_size = 2.8) {
  list(
    geom_segment(data = df, inherit.aes = FALSE,
                 aes(x = x_left, xend = x_right, y = y, yend = y)),
    geom_segment(data = df, inherit.aes = FALSE,
                 aes(x = x_left, xend = x_left, y = y_bottom, yend = y)),
    geom_segment(data = df, inherit.aes = FALSE,
                 aes(x = x_right, xend = x_right, y = y_bottom, yend = y)),
    geom_text(data = df, inherit.aes = FALSE, size = text_size,
              aes(x = (x_left + x_right) / 2, y = y_text, label = p_label))
  )
}
