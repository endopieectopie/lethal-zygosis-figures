# model_metrics.R — derived per-run metrics for the metacommunity
# model sweep CSVs (fig5_continuous_sweep.csv, fig5_binary_sweep.csv).
# Ports metrics.py: euc, c1..c3, prop_d1..prop_d3.

add_model_metrics <- function(sweep) {
  NUM_COMM <- 8
  NUM_DEF  <- 3
  GENOTYPES <- c("000", "001", "010", "011",
                 "100", "101", "110", "111")   # bits: carries D1 D2 D3

  cost_cols <- sprintf("community_%d_c%d",
                       rep(1:NUM_COMM, each = NUM_DEF),
                       rep(1:NUM_DEF, NUM_COMM))

  # cost_cols are ordered (c1, c2, c3) per community, so slice per
  # defence rather than reshaping the whole block (array() would fill
  # column-major and scramble community/defence alignment)
  cost_mat <- as.matrix(dplyr::select(sweep, dplyr::all_of(cost_cols)))
  costs <- array(0, dim = c(nrow(sweep), NUM_COMM, NUM_DEF))
  for (d in seq_len(NUM_DEF))
    costs[, , d] <- cost_mat[, seq(d, NUM_COMM * NUM_DEF, by = NUM_DEF)]

  # euc: mean pairwise Euclidean distance between the 8 community cost
  # vectors (28 pairs)
  com_pairs <- utils::combn(NUM_COMM, 2)
  euc <- apply(com_pairs, 2, \(p)
               sqrt(rowSums((costs[, p[1], ] - costs[, p[2], ])^2))) |>
    rowMeans()

  # n_profiles: number of distinct cost vectors among the 8 communities
  n_profiles <- apply(costs, 1, \(m) nrow(unique(m)))

  # c1..c3: cost of each defence averaged over communities
  c_avg <- apply(costs, c(1, 3), mean)

  # prop_d1..3: share of present genotypes carrying each defence
  has <- as.matrix(sweep[paste0("has_", GENOTYPES)])
  carries <- t(sapply(GENOTYPES, \(g) as.integer(strsplit(g, "")[[1]])))
  n_present <- rowSums(has)
  prop_d <- (has %*% carries) / n_present
  colnames(prop_d) <- paste0("prop_d", 1:NUM_DEF)

  sweep |>
    dplyr::mutate(euc = euc, n_profiles = n_profiles,
                  c1 = c_avg[, 1], c2 = c_avg[, 2], c3 = c_avg[, 3]) |>
    dplyr::bind_cols(as.data.frame(prop_d))
}
