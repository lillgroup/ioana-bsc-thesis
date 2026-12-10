# Cluster population vs simulation length (water)

The reference study's convergence check, repeated on our water runs with the **torsion
partitioning (barrier-cut)** clustering. The reference plots every cluster's population from
the first 10, 50 and 100 ns of its simulations and concludes that 10 ns already gives the
converged populations. Our water REST2 runs are 60 ns (folic-acid 100 ns, paracetamol 10 ns),
so the windows here are **10 / 35 / 50 ns and the full length**.

Everything here is the **water** ensemble (state 0); the complexes are not touched.

`analysis/report/cut_population_convergence.py` (2026-12-10). It reads only the
`analysis-report/<name>/water-cut*/` outputs, so it needs no trajectory and no clustering.

## What is held fixed

The partition is the barrier-cut clustering of the **full** trajectory, exactly as
`report_cut.sbatch` produced it (MD-tools defaults: `kT_cut` 1, `mass_floor` 0.001, `min_p2p`
pi/3, `kT_step` 0.5, 72 bins, every frame, state 0). Only the set of frames entering the
population average changes with the window.

This is what "population as a function of simulation length" means, and it is the only way the
bars can share an x axis: re-clustering each window would give each window its own cluster
names. It therefore tests whether the **populations** are converged, *not* whether the
partition itself is stable. The population of each cluster is a percentage of the frames in
**that** window, so each window's bars sum to 100 %.

Clusters are drawn in mass order (A is the largest, as MD-tools numbers them); everything past
the 12th is summed into one `other` bar, so that a 300-cluster partition stays readable.

**The windows are cumulative and nested.** 50 ns and 60 ns already share 83 % of their frames,
so those two bars agreeing is a far weaker statement than the 10 ns bar agreeing with the
60 ns one. Read the 50 ns bar as "the populations have stopped moving by the end of the run",
not as an independent measurement. See the folic-acid note below for what happens when the
comparison is *not* nearly-nested.

## Files

| file | what |
|---|---|
| `cluster_population_vs_length.png` | the four-panel figure: 4erf (7 rotatable bonds), 4ibi (5), 4ibj (5), 3qxt (9) |
| `cluster_population_vs_length.csv` | the populations behind it (`compound, window_ns, frames, cluster, population_pct`) |
| `population_shift_all.png` | every compound: TVD(10 / 35 / 50 ns vs full) against rotatable bonds, coloured by cluster count |
| `population_shift_all.csv` | the same as numbers, plus `tvd_10_35` / `tvd_35_50` / `tvd_50_60` (consecutive windows against each other), `top12_mass`, and how many clusters are still unseen at each window and what share of the final population they hold |
| `*_kT2.png` / `*_kT2.csv` | both of the above repeated on the kT_cut 2 partition (see below) |

The convergence measure is the **total variation distance** between the window's population
vector and the full-length one, over the whole partition:
`TVD = 0.5 * sum_c |p_c(t) - p_c(full)|`. It is 0 for identical populations and 1 for disjoint
ones; TVD = 0.05 means the populations agree to within 5 percentage points in total.

## Result: 10 ns is not enough, but the runs do converge

Over the 46 compounds with a water barrier-cut run (45 distinct trajectories: `4erf` and
`4erf-reduce` differ only in the complex and share one water run):

| window | TVD < 0.05 | TVD < 0.10 | median TVD | worst |
|---|---|---|---|---|
| 10 ns | **2 / 46** | 5 / 46 | 0.214 | 0.500 (4erf) |
| 35 ns | 13 / 46 | 27 / 46 | 0.087 | 0.190 (4ibj) |
| 50 ns | 29 / 46 | **45 / 46** | 0.038 | 0.110 (folic-acid) |

Only **4j7d (0.022)** and **4p6w (0.033)** reproduce their full-length populations at 10 ns;
the median compound is still ~0.21 away, i.e. about a fifth of the population sits in the
wrong cluster. That contradicts the reference study's claim for our systems. By 50 ns the
median is 0.038 and every compound but one is inside 0.10, so the runs *are* long enough --
they just need 5x longer than the reference reports.

### The four panel compounds, and why these four

They are chosen on `tvd_10_35` -- the direct 10 ns vs 35 ns distance, i.e. the blue-vs-orange
gap you actually see in the figure -- among partitions still readable as a bar chart (top 12
clusters >= 60 % of frames). They are the cases where stopping at 10 ns would have been most
misleading, which is what justifies the 60 ns runs.

| compound | rot. bonds | clusters | TVD(10, 35) | TVD 10 ns | 35 ns | 50 ns |
|---|---|---|---|---|---|---|
| 4erf | 7 | 49 | **0.410** | 0.500 | 0.094 | 0.034 |
| 4ibi | 5 | 25 | 0.244 | 0.377 | 0.167 | 0.042 |
| 3qxt | 9 | 271 | 0.266 | 0.324 | 0.142 | 0.074 |
| 4ibj | 5 | 18 | 0.143 | 0.286 | **0.190** | 0.077 |

`4erf` is the clearest single argument: its two largest clusters **swap rank**. At 10 ns B
holds 61 % and A holds 8 %; by 60 ns A holds 41 % and B 27 %. A 10 ns run would have named
the wrong dominant conformer.

`4ibj` is kept although its 10 -> 35 gap is smaller, because it has the **largest TVD(35 ns
vs full) in the whole set** (0.190): the case showing that even 35 ns is not enough, which is
what argues for 60 rather than for 35.

Note `4ibi` and `4ibj` are the same scaffold series. `6qmk` (7 rotatable bonds, 97 clusters,
top 12 = 67 %, TVD(10,35) 0.288) or `4kn0` (9, 320, 56 %, 0.378) are the obvious substitutes
if that matters.

Three things worth knowing before quoting any of this:

- **Rotatable-bond count does not predict it.** The worst case, `4erf` (TVD 0.50), has 7
  rotatable bonds and only 49 clusters; `3wz8` with 9 rotatable bonds is at 0.12, better than
  `4ibi` with 5 (0.38). Whether a slow torsion happens to flip inside the window matters more
  than how many torsions there are.
- **Part of the gap is unseen clusters, part is reweighting.** At 10 ns `4ibi` has not yet
  visited 12 of its 25 clusters, which together hold 31 % of the final population; `6qge`
  misses 216 of 738 (29 %). By 35 ns almost every compound has visited everything
  (`unseen_mass_35ns` is at most 1.2 %, and exactly 0 for 32 of the 46), and what is left is
  the populations still shifting between clusters that have all been seen.
- **folic-acid is the one honest 50 ns test, and it is the worst.** Its run is 100 ns, so its
  "50 ns vs full" compares 50 ns against a genuinely independent further 50 ns rather than
  against a window that contains it. It scores 0.110, the largest at that window, while the
  60 ns compounds -- whose 50 ns window overlaps the full run by 83 % -- cluster around 0.03.
  The flattering 50 ns column is therefore partly an artefact of the overlap, and the true
  "converged" threshold for the 60 ns runs is probably somewhat beyond 50 ns.

## What this figure CANNOT tell you: whether the partition is converged

The partition is taken from the full run and held fixed. That is deliberate -- it is the only
way the windows can share an x axis -- but it assumes away a real question, and the figure
should not be presented as if it had answered it.

The barrier-cut tree is itself **estimated from the data**. `cut_clustering` computes a free
energy `F = -ln p` on a 72-bin histogram of the torsion coordinates, cuts each cell on
whichever coordinate carries the highest barrier clearing the current `E*`, places the cut at
a bin midpoint, and keeps a split only if both sides retain `mass_floor` of the frames. The
barrier heights, which coordinate wins, where the cut falls and which splits survive are all
functions of the same frames whose populations are being tested. With 10 ns of data the
histogram is different, so the barriers are different, so in general **the tree is different
and the clusters are not the same objects at all** -- cluster "C" at 10 ns need not be cluster
"C" at 60 ns, or any cluster at 60 ns.

So this figure establishes a **necessary** condition, not a sufficient one: if the populations
have not converged at a fixed partition, nothing has converged. The converse does not follow.

Testing the partition needs a different measurement: re-run `cut_clustering` on each
cumulative window, then compare each window's labelling with the full-length one on the frames
they share, using a measure that does not depend on cluster names -- adjusted Rand index or
variation of information -- alongside `n_clusters(t)` and the cut coordinates and angles
themselves. `analysis/shuyu_clustering/cluster_convergence.py` does the `n_clusters(t)` half
of this for symmetry-first HDBSCAN, but it has never been run for barrier cuts and cannot be
without a code change: it imports `build_fit` from `cluster_prune` and has no cut path.

## kT_cut 1 vs kT_cut 2

The figures above use **kT_cut 1** -- the MD-tools default, the `water-cut/` directories, and
the setting the rest of this repository's cut figures use. `report_cut.sbatch` also ran
kT_cut 2 for every compound (`water-cut-kT2/`), which only cuts at higher barriers and so
merges clusters: the median partition drops from 110 clusters to 56.

The `*_kT2` files repeat the whole analysis there. **The conclusion does not depend on the
cut:**

| | median clusters | median TVD 10 ns | 35 ns | 50 ns | TVD(10 ns) < 0.05 |
|---|---|---|---|---|---|
| kT_cut 1 | 110 | 0.214 | 0.087 | 0.038 | 2 / 46 |
| kT_cut 2 | 56 | 0.166 | 0.081 | 0.034 | 3 / 46 |

Coarsening helps a little -- broader clusters are less sensitive to exactly where a torsion
sits -- but 10 ns is still unconverged for **43 of 46** compounds, and `4erf` is the worst case
at 0.500 either way. The compounds that gain most are the ones the fine cut shattered: `6qmj`
(294 -> 60 clusters, TVD 0.307 -> 0.216) and `4r4o` (159 -> 24, 0.234 -> 0.146).

For the four-panel figure, kT_cut 1 is the better one to show: at kT_cut 2 the `4ase`
partition collapses onto a single cluster holding 94 % of the frames. `4kn0` does get easier
to read (320 -> 97 clusters, the top 12 covering 75 % instead of 56 %).

## Caveat

These are REST2 state-0 ensembles, so "10 ns" is 10 ns of the unbiased replica, not 10 ns of
plain MD; the reference study's runs are plain MD. The comparison is therefore generous to the
reference: replica exchange should converge *faster* per nanosecond of the reference replica,
and it still is not converged at 10 ns.

## Choosing the barrier-cut resolution E* (why 2 k_BT)

`cut_resolution_choice.png` / `.csv` -- `analysis/report/cut_resolution_choice.py`, built only from the
committed `results/<name>/<version>/<name>_entropy_scan.csv` (45 compounds; 4erf-reduce dropped as it
shares 4erf's water trajectory). No clustering and no trajectory are read, so it runs in seconds.

E* (`kT_cut`) is the lowest barrier the annealing will still cut on. It has to be one fixed value for
the whole set: tuning it per compound would mean comparing compounds under different cluster
definitions, which breaks the comparison the clusters exist to support. The question is therefore not
"what is optimal for each compound" but "is one value defensible for all of them".

**A -- E* = 1 is excluded on method.** The log-log slope `d ln n_clusters / d ln pi_min` says what is
making the clusters. At -1 the mass floor is: drop the floor tenfold, get tenfold more clusters, no
intrinsic scale. At 0 the barriers are. Median over the 41 non-floor-limited compounds:

| E* | median slope | median clusters (water, pi_min 1e-3) |
|---|---|---|
| 1 k_BT | **-0.74** | 98 |
| 2 k_BT | -0.49 | 50 |
| 3 k_BT | -0.27 | 35 |

At the MD-tools default of 1 the partition mostly tracks the floor, so those clusters are bins rather
than conformers. This is also what one expects physically: 1 k_BT is the amplitude of thermal
fluctuation itself, so a 1 k_BT barrier in F = -ln p sits at the noise level of the profile it was
measured from.

**B -- above 2 the choice does not change any cross-compound conclusion.** E* moves the absolute
numbers a long way (folic-acid S_c: 4.61 -> 3.31 -> 2.93) but barely moves the ordering of compounds,
which is the only thing a comparison across the set uses:

| | Spearman rho(S_c) | rho(n_clusters) |
|---|---|---|
| E* 1 vs 2 | 0.919 | 0.918 |
| E* 2 vs 3 | 0.936 | 0.907 |

Median rank shift from E* 2 to 3 is 3 places out of 42. So the choice above 2 is immaterial to the
conclusions, and the remaining criterion is to keep as much resolution as possible -- i.e. take the
smallest value that clears A, which is 2.

**C -- and going further costs real structure.** At E* = 3 several compounds collapse to a two-state
description: 5ov8 72 -> 26 -> 2 clusters, 4j7d water 8 -> 5 -> 2, 1j17 24 -> 4 -> 4, 4ibb 29 -> 8 -> 4.

### Caveats

- **Four compounds are floor-limited at every E\*** (6qge, 5h9r, 1xbo, 4x5p): slope ~ -1 at 1, 2 and 3
  alike. The method never finds a barrier structure in them at any resolution. They are ringed in panel
  A and excluded from its medians and from B, rather than averaged in silently.
- **About six compounds are flat in E\*** (3zyu, 4p6w, 1l8g, 6cjr, 4j7d, 4ibj) -- too few effective
  torsions for the resolution to matter. The argument lives on the flexible half of the set; note that
  4j7d, the flagship, is one of the uninformative ones here.
- Panels A and C use the water ensembles only. The per-compound `*_entropy_scan.png` figures show the
  same three E* values for water *and* each complex, over the full mass-floor grid.
- Only three E* values were ever computed (`entropy_scan.py`, `KTS = (1.0, 2.0, 3.0)`), so this does not
  resolve, say, 1.5 against 2. Given rho ~ 0.93 that gap does not affect any conclusion drawn from the
  clusters, but the figure should not be read as locating an elbow to finer than 1 k_BT.
