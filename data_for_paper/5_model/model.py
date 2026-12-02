"""
Bacterial defence systems model.

8 communities, 8 genotypes (all combinations of 3 defence systems), 3 phages,
symmetric migration, uniform phage impact. Each defence system protects
against one phage.

The only thing that differs between the binary and continuous sweeps is the
8x3 cost matrix passed to `steady_state_profile` (see configs.py).
"""

import itertools
import numpy as np
from scipy.integrate import solve_ivp

# ----------------------------------------------------------------------
# Fixed setup
# ----------------------------------------------------------------------
NUM_COMM = 8
NUM_STRAINS = 8
NUM_PHAGES = 3
NUM_DEFENSES = 3

K = 100            # carrying capacity
R0 = 1.0           # intrinsic growth rate
DEATH = 0.1        # background death rate
PHAGE_IMPACT = 0.2 # impact of each phage on a vulnerable strain
INIT_SEED = 42     # seed for the initial condition

# strain_defs[g, d] = 1 if genotype g carries defence d   (8x3, rows 000..111)
STRAIN_DEFS = np.array(list(itertools.product([0, 1], repeat=NUM_DEFENSES)))
DEFENSE_IMMUNITY = np.identity(NUM_PHAGES).astype(int)
STRAIN_IMMUNITY = (STRAIN_DEFS @ DEFENSE_IMMUNITY != 0).astype(int)
STRAIN_VULNERABILITY = 1 - STRAIN_IMMUNITY

GENOTYPE_LABELS = ["".join(map(str, p)) for p in STRAIN_DEFS]   # '000'..'111'

# symmetric migration: each community sends equally to the 7 others
MIG_MATRIX = (np.full((NUM_COMM, NUM_COMM), 1 / (NUM_COMM - 1))
              - np.identity(NUM_COMM))

# initial condition (same for every run)
INIT_COND = np.random.RandomState(INIT_SEED).uniform(1, 10, (NUM_COMM, NUM_STRAINS))


# ----------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------
def build_model(cost_matrix):
    """cost_matrix : 8x3, per-community cost of each of the 3 defences.

    Returns strain_costs (8x8) and D_matrix (8x8), community x genotype.
    """
    phage_impacts = np.full((NUM_COMM, NUM_PHAGES), PHAGE_IMPACT)
    strain_costs = np.asarray(cost_matrix, float) @ STRAIN_DEFS.T
    D_matrix = phage_impacts @ STRAIN_VULNERABILITY.T
    return strain_costs, D_matrix


def deriv(t, y, strain_costs, D_matrix, m):
    B = y.reshape(NUM_COMM, NUM_STRAINS)
    comm_totals = B.sum(axis=1, keepdims=True)
    dB = (R0 * B * (1 - comm_totals / K)
          - strain_costs * B
          - D_matrix * B
          + m * (MIG_MATRIX @ B)
          - DEATH * B)
    return dB.ravel()


def steady_state_profile(cost_matrix, m, t_end=1e5, thresh=1e-3):
    """Integrate to t_end and return, per genotype:

    present : bool (8,)  genotype above `thresh` in at least one community
    totals  : float (8,) total abundance summed over communities
    """
    strain_costs, D_matrix = build_model(cost_matrix)
    sol = solve_ivp(deriv, (0, t_end), INIT_COND.ravel(),
                    args=(strain_costs, D_matrix, m),
                    method="LSODA", t_eval=[t_end])
    final_B = sol.y[:, -1].reshape(NUM_COMM, NUM_STRAINS)
    present = (final_B > thresh).any(axis=0)
    totals = final_B.sum(axis=0)
    return present, totals