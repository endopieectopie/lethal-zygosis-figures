# model.R — R port of the metacommunity defence-diversity model.
#
# Reference implementation: src/model.py in the model repository
#   github.com/EvoEpiLab/defence-diversity
# (mirrored alongside the data at data_for_paper/fig5/fig5_model.py).
# The model is described in the manuscript Methods section
# "Metacommunity model": 8 communities connected by symmetric
# migration, 3 phages with uniform impact, 3 defence systems each
# protecting against one phage, and 8 bacterial genotypes — one per
# combination of defences (000 .. 111).
#
# Each community i has its own cost c[i,d] for each defence d. The cost
# of a genotype is the sum of the costs of the defences it carries.
# Population dynamics per community (Methods eq.):
#
#   dB/dt = r0*B*(1 - N/K) - cost*B - phage*B + m*(MIG %*% B) - 0.1*B
#
# where N is the community total density, K the carrying capacity,
# phage impact applies only to strains lacking the matching defence,
# and the migration term exchanges a fraction m of each community's
# density symmetrically with the other seven.
#
# This file is NOT used to build the figures — the chapters read the
# repository's published sweep CSVs. It exists so the model can be
# explored and new sweeps run entirely in R; see the "Model" chapter
# (figures/model.qmd) for a worked example and a live check of this
# port against the published simulation output.

library(deSolve)

# ----------------------------------------------------------------------
# Fixed setup — identical constants to model.py
# ----------------------------------------------------------------------
NUM_COMM     <- 8   # communities linked by migration
NUM_STRAINS  <- 8   # genotypes: all combinations of 3 defences
NUM_PHAGES   <- 3
NUM_DEFENSES <- 3

K            <- 100    # carrying capacity (per community)
R0           <- 1.0    # intrinsic growth rate
DEATH        <- 0.1    # background death rate
PHAGE_IMPACT <- 0.2    # impact of each phage on a vulnerable strain
M            <- 0.01   # migration rate (per Methods / run defaults)

T_END <- 1e5           # integration horizon used by the published runs
THRESH <- 1e-3         # genotype counts as present above this abundance

# Genotype-by-defence incidence matrix, rows in the same lexicographic
# order as itertools.product([0,1], repeat=3) in model.py:
# 000 001 010 011 100 101 110 111 — entry [g,d] = 1 if genotype g
# carries defence d.
STRAIN_DEFS <- as.matrix(expand.grid(d3 = 0:1, d2 = 0:1, d1 = 0:1))[, 3:1]
colnames(STRAIN_DEFS) <- NULL

GENOTYPE_LABELS <- apply(STRAIN_DEFS, 1, paste0, collapse = "")

# Defence d confers immunity to phage d (identity map), so a genotype is
# immune to the phages whose defences it carries and vulnerable to the
# rest. STRAIN_VULNERABILITY[g, p] = 1 if genotype g is vulnerable to
# phage p — with the identity map this is simply 1 - STRAIN_DEFS.
STRAIN_VULNERABILITY <- 1 - STRAIN_DEFS

# Symmetric migration: each community sends 1/7 of the outflow to every
# other community; diagonal -1 accounts for what leaves.
MIG_MATRIX <- matrix(1 / (NUM_COMM - 1), NUM_COMM, NUM_COMM) -
  diag(NUM_COMM)

# Initial condition. The published runs use
# numpy.random.RandomState(42).uniform(1, 10, (8, 8)), which cannot be
# reproduced by R's RNG. The validation in figures/model.qmd checks
# that the steady state is insensitive to the initial condition, so a
# fresh uniform draw is used here.
init_cond <- function(seed = 42) {
  set.seed(seed)
  matrix(runif(NUM_COMM * NUM_STRAINS, 1, 10),
         NUM_COMM, NUM_STRAINS)
}
INIT_COND <- init_cond()

# ----------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------

# cost_matrix : 8x3, per-community cost of each defence (Methods:
# the genotype's cost is the sum of its carried defences' costs).
#
# Returns strain_costs (community x genotype cost of carriage) and
# D_matrix (community x genotype phage mortality; 0.2 per lacking
# defence, identical in every community because phage impact is
# uniform).
build_model <- function(cost_matrix) {
  phage_impacts <- matrix(PHAGE_IMPACT, NUM_COMM, NUM_PHAGES)
  strain_costs  <- cost_matrix %*% t(STRAIN_DEFS)
  D_matrix      <- phage_impacts %*% t(STRAIN_VULNERABILITY)
  list(strain_costs = strain_costs, D_matrix = D_matrix)
}

# Right-hand side of the Methods equation, evaluated on the 8x8 state
# matrix B (rows = communities, cols = genotypes). Returned as a closure
# over the run parameters, matching deSolve's func(t, y, parms) calling
# convention.
make_deriv <- function(strain_costs, D_matrix, m) {
  function(t, y, parms) {
    B <- matrix(y, NUM_COMM, NUM_STRAINS)
    comm_totals <- rowSums(B)
    dB <- R0 * B * (1 - comm_totals / K) -
      strain_costs * B -
      D_matrix * B +
      m * (MIG_MATRIX %*% B) -
      DEATH * B
    list(as.vector(dB))
  }
}

# Integrate one configuration to T_END (LSODA, as the published code)
# and summarise the steady state per genotype:
#
#   present : logical(8) — abundance > THRESH in >=1 community
#   totals  : numeric(8) — abundance summed over communities
#   B       : numeric 8x8 — full final state
steady_state_profile <- function(cost_matrix, m = M,
                                 t_end = T_END, thresh = THRESH,
                                 y0 = as.vector(INIT_COND)) {
  mm <- build_model(cost_matrix)
  sol <- deSolve::ode(
    y = y0, times = c(0, t_end),
    func = make_deriv(mm$strain_costs, mm$D_matrix, m),
    parms = NULL, method = "lsoda"
  )
  final_B <- matrix(sol[nrow(sol), -1], NUM_COMM, NUM_STRAINS)
  list(present = colSums(final_B > thresh) > 0,
       totals  = colSums(final_B),
       B       = final_B)
}

# Run a sweep: cost_matrices is a list of 8x3 cost matrices (or an
# array 8 x 3 x n). Returns a data frame in the same column layout as
# the repository's results/<mode>_sweep.csv.
run_sweep <- function(cost_matrices, m = M, t_end = T_END,
                      thresh = THRESH) {
  if (is.array(cost_matrices) && !is.list(cost_matrices))
    cost_matrices <- lapply(seq_len(dim(cost_matrices)[3]),
                            \(k) cost_matrices[, , k])
  rows <- lapply(cost_matrices, function(cm) {
    p <- steady_state_profile(cm, m = m, t_end = t_end, thresh = thresh)
    out <- as.data.frame(t(as.numeric(p$present)))
    names(out) <- paste0("has_", GENOTYPE_LABELS)
    ab <- as.data.frame(t(p$totals))
    names(ab) <- paste0("abund_", GENOTYPE_LABELS)
    data.frame(
      num_genotypes_equilibrium = sum(p$present),
      genotypes_present = paste(GENOTYPE_LABELS[p$present],
                                collapse = ","),
      out, ab, check.names = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

# Convenience: pull the 8x3 cost matrix out of one sweep-CSV row (the
# community_i_cd columns), so published configurations can be rerun
# directly for validation.
row_cost_matrix <- function(row) {
  cost_cols <- sprintf("community_%d_c%d",
                       rep(1:NUM_COMM, each = NUM_DEFENSES),
                       rep(1:NUM_DEFENSES, NUM_COMM))
  matrix(unlist(row[cost_cols]), NUM_COMM, NUM_DEFENSES, byrow = TRUE)
}
