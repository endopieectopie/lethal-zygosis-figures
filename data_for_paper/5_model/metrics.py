"""
Derived per-run metrics, computed from a sweep CSV (no simulation needed).

    euc        mean pairwise Euclidean distance between the 8 community
               cost vectors (28 pairs) -> variability in costs between communities
    c1..c3     cost of defence 1..3 averaged over the 8 communities
    prop_d1..3 proportion of the genotypes present at equilibrium that carry
               defence 1..3 (each present genotype counts once)
"""

import sys
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

from model import GENOTYPE_LABELS, NUM_COMM, NUM_DEFENSES

ROOT = Path(__file__).resolve().parents[1]

COST_COLS = [f"community_{c}_c{d}"
             for c in range(1, NUM_COMM + 1)
             for d in range(1, NUM_DEFENSES + 1)]


def load_results(mode):
    """Read results/<mode>_sweep.csv and add the derived metrics."""
    # genotypes_present must stay text, otherwise '011' is read as 11
    df = pd.read_csv(ROOT / "results" / f"{mode}_sweep.csv",
                     dtype={"genotypes_present": str})
    return add_metrics(df)


def add_metrics(df):
    df = df.copy()
    costs = df[COST_COLS].to_numpy(float).reshape(len(df), NUM_COMM, NUM_DEFENSES)

    # euc: mean distance over all 28 community pairs
    pairs = list(combinations(range(NUM_COMM), 2))
    i, j = np.array(pairs).T
    dists = np.linalg.norm(costs[:, i, :] - costs[:, j, :], axis=2)   # runs x 28
    df["euc"] = dists.mean(axis=1)

    # c1..c3: average cost of each defence over communities
    for d in range(NUM_DEFENSES):
        df[f"c{d + 1}"] = costs[:, :, d].mean(axis=1)

    # prop_d1..3: share of present genotypes carrying each defence
    has = df[[f"has_{l}" for l in GENOTYPE_LABELS]].to_numpy(int)          # runs x 8
    carries = np.array([[int(ch) for ch in l] for l in GENOTYPE_LABELS])   # 8 x 3
    n_present = has.sum(axis=1)
    for d in range(NUM_DEFENSES):
        df[f"prop_d{d + 1}"] = (has @ carries[:, d]) / n_present

    return df