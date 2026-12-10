# Dataset overview
## Composition of the simulated set

`dataset_composition.png` / `.csv` (`analysis/report/dataset_composition.py`, 2026-12-10): the
reference study's Figure 1 on our set, as one figure with five panels -- (A) molecular weight,
(B) rotatable bonds, (C) H-bond donors, (D) H-bond acceptors, (E) charge as a pie over
negative / neutral / positive (red / grey / blue, the electrostatic-potential convention).

One row per simulated **ligand** (n = 46), not per complex. Descriptors are RDKit's, computed
on the water-run ligand SDF -- the species that was actually simulated, so the protonation and
the formal charge are the simulated ones, not the deposited ones. The descriptor functions are
imported from `descriptor_correlations.py` rather than copied, so the two cannot drift apart.

Skipped: `<name>-reduce` (same ligand and same water run as `<name>`, would double-count) and
**paracetamol** -- at 151 Da and 1 rotatable bond against a set whose next lightest is 415 Da,
it was a lone outlier in every panel, and it is the only ligand with no complex run. Keep it
with `--exclude ""`.

| panel | median | range |
|---|---|---|
| (A) molecular weight | 489 Da | 415-590 |
| (B) rotatable bonds | 6 | 4-9 |
| (C) H-bond donors | 2 | 0-7 |
| (D) H-bond acceptors | 6 | 2-12 |
| (E) formal charge | neutral | -2 to +1 |

Charge: 29 neutral (63 %), 16 anionic (35 %; 10 at -2, 6 at -1), 1 cationic (2 %; 4j7d, the
amidinium). The rotatable-bond range is a flat 4-9 with 8 compounds at every value except 8,
so flexibility is close to uniformly sampled across the set.

