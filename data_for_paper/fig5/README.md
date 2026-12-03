# Diversity of defence systems: modelling code

Code and simulated data for the modelling part of *[paper title]* ([authors], [year]).

The model asks how variation in the cost of anti-phage defence systems across
connected bacterial communities maintains diversity of defence genotypes.

## Model

- **8 communities** connected by symmetric migration (rate `m = 0.01`)
- **3 phages** with uniform impact (`0.2` on every vulnerable strain)
- **3 defence systems**, each protecting against one phage
- **8 bacterial genotypes**, one for each combination of defences (`000` … `111`)

Each community has its own cost for each defence system. The cost of a genotype
is the sum of the costs of the defences it carries. Population dynamics follow
logistic growth with carrying capacity `K = 100`, minus defence costs, phage
impact on undefended strains, and background death, plus migration:

```
dB/dt = r0·B·(1 − N/K) − cost·B − phage·B + m·(migration) − 0.1·B
```

Each configuration is integrated to `t = 1e5` (LSODA). A genotype counts as
present if its abundance exceeds `1e-3` in at least one community.

## Cost sweeps

| mode | costs per defence | configurations |
|---|---|---|
| `binary` | 0.15 (cheap) or 0.25 (costly) → 8 cost profiles per community | all 6,435 combinations (exhaustive; community labels are exchangeable) |
| `continuous` | one of 6 levels: 0, 0.08, 0.16, 0.24, 0.32, 0.40 → 216 cost profiles | 10,000 random configurations, stratified: 1,250 for each number of distinct profiles (1–8) |

Note that `continuous` costs are drawn from 6 discrete levels rather than a
truly continuous range.

## Installation

Requires Python ≥ 3.9.

```
pip install -r requirements.txt
```

## Reproducing the results

Run all commands from the repository folder.

**1. Simulations** (a few minutes each):

```
python scripts/run_sweep.py --mode binary
python scripts/run_sweep.py --mode continuous
```

Add `--limit 20` for a quick test run.

**2. Figures**, written to `figures/` as .svg, .pdf and .jpg:

| figure | command |
|---|---|
| genotypes vs. cost variability (binary) | `python scripts/plot_genotypes_vs_euc.py --mode binary` |
| genotypes vs. cost variability (continuous) | `python scripts/plot_genotypes_vs_euc.py --mode continuous` |
| proportion carrying a defence vs. its average cost | `python scripts/plot_avg_cost.py --mode continuous` |
| genotypes vs. number of distinct cost profiles | `python scripts/plot_genotypes_vs_patterns.py --mode binary` |

All random seeds are fixed (initial conditions: 42; continuous sampling: 12345;
plot jitter: 0), so every run gives identical results.

## Output

`results/<mode>_sweep.csv` has one row per configuration:

| column | meaning |
|---|---|
| `run` | configuration number |
| `community_i_cd` | cost of defence `d` in community `i` |
| `num_genotypes_equilibrium` | number of genotypes present at equilibrium |
| `genotypes_present` | which genotypes, e.g. `001,110` |
| `n_distinct_patterns` | number of distinct cost profiles among the 8 communities |
| `has_<genotype>` | 1 if the genotype is present |
| `abund_<genotype>` | total abundance over all communities |

Derived metrics used in the figures are computed by `src/metrics.py` when
the CSV is loaded:

| metric | definition |
|---|---|
| `euc` | mean Euclidean distance between the cost vectors of all 28 pairs of communities |
| `c1`, `c2`, `c3` | average cost of each defence over the 8 communities |
| `prop_d1`, `prop_d2`, `prop_d3` | proportion of the genotypes present that carry each defence |

## Repository structure

```
src/
  model.py        model setup, ODE, steady state
  configs.py      generators for binary and continuous configurations
  metrics.py      derived metrics (euc, average costs, proportions)
scripts/
  run_sweep.py    run a sweep → results/<mode>_sweep.csv
  plot_*.py       one script per figure
results/          simulation output
figures/          generated figures
```

## Citation

If you use this code, please cite *[paper reference]*.
[Zenodo DOI badge, once archived]

## License

[MIT — see LICENSE]

## Contact

Ekaterine Kikodze, University of Lausanne — ekaterine.kikodze@unil.ch
