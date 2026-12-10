# Cluster population vs simulation length (water)

The reference study's convergence check, repeated on our water runs with the **torsion
partitioning (barrier-cut)** clustering. The reference plots every cluster's population from
the first 10, 50 and 100 ns of its simulations and concludes that 10 ns already gives the
converged populations. Our water REST2 runs are 60 ns (folic-acid 100 ns, paracetamol 10 ns),
so the windows here are **10 ns / 35 ns / full length**.

`analysis/report/cut_population_convergence.py` (2026-12-10). It reads only the committed
`analysis-report/<name>/water-cut/` outputs, so it needs no trajectory and no clustering.

## What is held fixed

The partition is the barrier-cut clustering of the **full** trajectory, exactly as
`report_cut.sbatch` produced it (MD-tools defaults: `kT_cut` 1, `mass_floor` 0.001, `min_p2p`
pi/3, `kT_step` 0.5, 72 bins, every frame, state 0). Only the set of frames entering the
population average changes with the window.

This is what "population as a function of simulation length" means, and it is the only way the
three bars can share an x axis: re-clustering each window would give each window its own
cluster names. It therefore tests whether the **populations** are converged, *not* whether the
partition itself is stable. The population of each cluster is a percentage of the frames in
**that** window, so each window's bars sum to 100 %.

Clusters are drawn in mass order (A is the largest, as MD-tools numbers them); everything past
the 12th is summed into one `other` bar, so that a 300-cluster partition stays readable.

## Files

| file | what |
|---|---|
| `cluster_population_vs_length.png` | the four-panel figure: 1l8g (4 rotatable bonds), 4j7d (5), 4ase (6), 4kn0 (9) |
| `cluster_population_vs_length.csv` | the populations behind it (`compound, window_ns, frames, cluster, population_pct`) |
| `population_shift_all.png` | every compound: TVD(10 ns vs full) and TVD(35 ns vs full) against rotatable bonds, coloured by cluster count |
| `population_shift_all.csv` | the same as numbers, plus how many clusters are still unseen at each window and what share of the final population they hold |
| `*_kT2.png` / `*_kT2.csv` | both of the above repeated on the kT_cut 2 partition (see below) |

The convergence measure is the **total variation distance** between the window's population
vector and the full-length one, over the whole partition:
`TVD = 0.5 * sum_c |p_c(t) - p_c(full)|`. It is 0 for identical populations and 1 for disjoint
ones; TVD = 0.05 means the populations agree to within 5 percentage points in total.

## Result: 10 ns is not enough here

Over the 46 compounds with a water barrier-cut run:

| window | TVD < 0.05 | TVD < 0.10 | median TVD | worst |
|---|---|---|---|---|
| 10 ns | **2 / 46** | 5 / 46 | 0.214 | 0.500 (4erf) |
| 35 ns | 13 / 46 | 27 / 46 | 0.087 | 0.190 (4ibj) |

(46 rows, 45 distinct water runs: `4erf` and `4erf-reduce` differ only in the complex and
share one water trajectory, which is why their numbers are identical.)

Only **4j7d (0.022)** and **4p6w (0.033)** reproduce their full-length populations at 10 ns.
The median compound is still ~0.22 away, i.e. about a fifth of the population sits in the
wrong cluster. This contradicts the reference study's claim for our systems.

Two things worth knowing before quoting that:

- **Rotatable-bond count does not predict it.** The worst case, `4erf` (TVD 0.50), has 7
  rotatable bonds and only 49 clusters; `3wz8` with 9 rotatable bonds is at 0.12, better than
  `4ibi` with 5 (0.38). Whether a slow torsion happens to flip inside the window matters more
  than how many torsions there are.
- **Part of the gap is unseen clusters, part is reweighting.** At 10 ns `4ibi` has not yet
  visited 12 of its 25 clusters, which together hold 31 % of the final population; `6qge`
  misses 216 of 738 (29 %). By 35 ns almost every compound has visited everything
  (`unseen_mass_35ns` is at most 1.2 %, and exactly 0 for 32 of the 46), and what is left is the
  populations still shifting between clusters that have all been seen.

## kT_cut 1 vs kT_cut 2

The figures above use **kT_cut 1** — the MD-tools default, the `water-cut/` directories, and
the setting the rest of this repository's cut figures use. `report_cut.sbatch` also ran
kT_cut 2 for every compound (`water-cut-kT2/`), which only cuts at higher barriers and so
merges clusters: the median partition drops from 110 clusters to 56.

The `*_kT2.png` / `*_kT2.csv` files repeat the whole analysis there. **The conclusion does not
depend on the cut:**

| | median clusters | median TVD(10 ns) | TVD(10 ns) < 0.05 | median TVD(35 ns) |
|---|---|---|---|---|
| kT_cut 1 | 110 | 0.214 | 2 / 46 | 0.087 |
| kT_cut 2 | 56 | 0.166 | 3 / 46 | 0.081 |

Coarsening helps a little — broader clusters are less sensitive to exactly where a torsion
sits, and the mean TVD(10 ns) falls from 0.234 to 0.215 — but 10 ns is still unconverged for
**43 of 46** compounds, and `4erf` is the worst case at 0.500 either way. The compounds that
gain most are the ones the fine cut shattered: `6qmj` (294 → 60 clusters, TVD 0.307 → 0.216)
and `4r4o` (159 → 24, 0.234 → 0.146).

For the four-panel figure, kT_cut 1 is the better one to show: at kT_cut 2 the `4ase`
partition collapses onto a single cluster holding 94 % of the frames, so that panel stops
saying anything. `4kn0` does get easier to read (320 → 97 clusters, the top 12 covering 75 %
instead of 56 %).

## Caveat

These are REST2 state-0 ensembles, so "10 ns" is 10 ns of the unbiased replica, not 10 ns of
plain MD; the reference study's runs are plain MD. The comparison is therefore generous to the
reference: replica exchange should converge *faster* per nanosecond of the reference replica,
and it still is not converged at 10 ns.
