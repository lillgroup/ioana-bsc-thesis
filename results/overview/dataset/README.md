# Dataset overview

## Composition of the simulated set

`dataset_composition.png` / `.csv` (`analysis/report/dataset_composition.py`, 2026-12-10): the
reference study's Figure 1 on our set, as one figure with five panels -- (A) molecular weight,
(B) rotatable bonds, (C) H-bond donors, (D) H-bond acceptors, (E) formal charge.

One row per simulated **ligand** (n = 47), not per complex: `<name>-reduce` shares its ligand
and its water run with `<name>` and is counted once. Descriptors are RDKit's, computed on the
water-run ligand SDF -- the species that was actually simulated, so the protonation and the
formal charge are the simulated ones, not the deposited ones. The descriptor functions are
imported from `descriptor_correlations.py` rather than copied, so the two cannot drift apart.

| panel | median | range |
|---|---|---|
| (A) molecular weight | 488 Da | 151-590 |
| (B) rotatable bonds | 6 | 1-9 |
| (C) H-bond donors | 2 | 0-7 |
| (D) H-bond acceptors | 6 | 2-12 |
| (E) formal charge | 0 | -2 to +1 |

30 of 47 ligands are neutral, 16 anionic (10 at -2, 6 at -1) and 1 cationic (4j7d, the
amidinium). The single compound at 151 Da with 1 rotatable bond is paracetamol, the small
reference compound, which is also the only ligand with no complex run.

### Two conventions for "rotatable bonds" -- they disagree

`descriptor_correlations.py` applies `CalcNumRotatableBonds` to the molecule **with explicit
hydrogens**, so an -OH or -NH2 makes its C-O / C-N bond rotatable (the heteroatom is no longer
terminal). `dataset_overview.py` strips hydrogens first. The two committed CSVs therefore
disagree for **19 of 46** compounds, by up to 7: 5h9r 13 vs 6, 4x5p 10 vs 6, 6qge 13 vs 9,
1xbo 10 vs 8.

`dataset_composition.csv` carries both columns: `rotatable bonds` (heavy-atom graph -- what
panel B plots, and what matches `dataset_rotatable_bonds.csv`, verified at 0 mismatches) and
`rotatable bonds (with polar H)` (what `descriptor_correlations.csv` holds). Anything quoting
a rotatable-bond count should say which convention it means. The convergence analysis in
`results/overview/convergence/` uses the heavy-atom count.
