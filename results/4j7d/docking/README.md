# 4J7D: docking scores and aromatic/Tyr63 analysis of the two complex conformers

Answers the question "compute a docking score from the static structure" for the
two tail conformers of ligand I31 in the MDM2 p53-binding cleft.

* state **A** = tail DOWN, 71.8 % of the complex ensemble, 0.43 A from the crystal pose
* state **B** = tail UP, 12.5 %, 2.25 A from the crystal pose
* the flip is torsion tors1 (N1-C6-C7-C8): 23.3 +/- 17.7 deg (A) -> 177.9 +/- 29.4 deg (B)

Reference value from the simulation itself: the 71.8 / 12.5 % populations give
**dG(B - A) = +1.04 kcal/mol**, i.e. A is favoured. Independently reproduced by
buried-SASA accounting (tail buries 86.4 A^2 in A vs 27.8 A^2 in B; at
25 cal/mol/A^2 that predicts +1.1 kcal/mol).

## Headline result: the static structure gives the WRONG sign

| quantity | 2 central structures | 150-frame ensembles | MD |
|---|---|---|---|
| Vina total                | -1.081 (B better) | **+0.411 (A better)** | +1.04 |
| Vinardo total             | -1.211 (B better) | **+0.300 (A better)** | +1.04 |
| GNINA empirical affinity  | -1.081 (B better) | **+0.411 (A better)** | +1.04 |
| GNINA CNNaffinity (kcal)  | +0.065 (tie)      | **+0.51  (A better)** | +1.04 |
| GNINA CNNscore            | -0.006 (tie)      | **A better**          |   -   |

All deltas are (B - A); positive = A favoured. Ensemble p-values 7e-09 (Vina),
4e-05 (Vinardo), 7e-09 / 8e-20 / 4e-08 (GNINA empirical / CNNaffinity / CNNscore).

The *empirical* score changes sign between the medoid structure and the ensemble.
The *CNN* scores were directionally correct even on the static structures; they
only needed the ensemble to become decisive.

### Why the medoid misleads
`central_A.pdb` is the medoid in **torsion space** (clustering is on t0..t4), so it
has no reason to be the median in contact or energy space. It scores -5.575 while
its own cluster averages -6.748, i.e. 1.17 kcal/mol worse than its own ensemble
mean and in the bad tail of the distribution (cluster best -8.003). central_B is
0.32 kcal/mol *better* than its ensemble mean. The two biases compound and hand
state B a spurious ~1.5 kcal/mol advantage.

## Term decomposition (central poses, Vina weights)

| term | weight | raw A | raw B | weighted d(B-A) | share of B's apparent gain |
|---|---|---|---|---|---|
| gauss1         | -0.0356 |   34.514 |   47.456 | -0.461 | 29 % |
| gauss2         | -0.0052 | 1027.930 | 1096.802 | -0.355 | 22 % |
| repulsion      | +0.8402 |    0.568 |    0.730 | +0.136 | penalty |
| hydrophobic    | -0.0351 |   42.182 |   55.635 | -0.472 | 30 % |
| non_dir_h_bond | -0.5874 |    0.000 |    0.524 | -0.308 | 19 % |

The H-bond term fires **only in state B** (0.000 -> 0.524), confirming the
structural observation. But it supplies only ~19 % of B's apparent advantage, and
pi-stacking contributes **exactly zero** because the Vina functional form has no
pi term and no electrostatics.

## Aromatic (pi) contacts -- measured from the trajectory, not from the score

`pistack_4j7d.csv`. Centroid distance d, interplanar angle folded to 0-90 deg.

| ligand pi system | protein | state | <d> | <angle> | stacked % | T-edge % | within 6 A |
|---|---|---|---|---|---|---|---|
| chlorophenyl | His92 | A | 5.44 | 52.8 | 15.3 | 39.4 | **79.3** |
| chlorophenyl | His92 | B | 6.23 | 51.1 | 16.0 | 19.2 | **53.6** |
| ethoxy-aryl  | Tyr63 | A | >9   |  -   |  -   |  -   | ~0 |
| ethoxy-aryl  | Tyr63 | B | 7.26 | 54.0 |  2.5 | 14.3 | 29.5 |

* The main aromatic contact is **edge-to-face (T-shaped), not parallel stacking** --
  mean interplanar angle 51-53 deg. Do not call it "pi-stacking".
* State **A has more** of it (79.3 % vs 53.6 % within 6 A). Parallel stacking is a
  tie (15.3 vs 16.0 %).
* State B gains a genuinely new contact, ethoxy-aryl...Tyr63, absent in A.
* Summed over all pairs: total pi contact A 0.95 vs B 0.87. B trades a strong
  His92 contact for a weaker new Tyr63 one and does not come out ahead.

## The Tyr63 mechanism

Hypothesis tested: "Tyr63 is on a flexible loop, comes in, rotates the tail and
forms the H-bond." Largely correct, with two corrections.

|  | state A | state B |
|---|---|---|
| Tyr63 chi1 (ensemble circular mean) | +49.3 deg | -33.5 deg |
| Tyr63 chi1 (central structures)     | +58.9 deg | -56.0 deg |
| Tyr63 OH ... I31 N2-H               | 11.63 A (3.5 A in 2.8 %) | 6.69 A (3.5 A in **22.2 %**) |
| Tyr63 OH ... I31 O1 (tail ether)    | 9.36 A | 9.15 A |

Coupling, restricted to frames in A or B:

    chi1 = p (+60 deg)  ->  A 94.0 %   B  6.0 %
    chi1 = m (-60 deg)  ->  A 43.8 %   B 56.2 %
    odds ratio 20.1; state B is 9.3x more likely in the m rotamer

**Correction 1 -- not a flexible loop.** Tyr63 backbone RMSF is 0.67 A, equal to
the protein median of 0.68 A. The flexible loop is the one just after it
(Glu65 1.12, Lys66 1.15, Gln67 1.22) and the chain termini (Met20 4.37,
Glu21 2.60, Ser105 2.25). What moves is the **side-chain chi1 torsion**, not a loop.

**Correction 2 -- the H-bond is on the amidinium, not the tail.** Baker-Hubbard:

    state A:  I31 N1-H -> His92 NE2   3.4 %
              I31 N2-H -> Tyr63 OH    3.3 %
    state B:  I31 N2-H -> Tyr63 OH   22.2 %

The ligand's only donors are N1-H and N2-H (it is an amidinium cation). The tail
ether O1 is acceptor-only and never reaches a protein donor in either state.

Causality (does Tyr63 move first?) **cannot** be decided here: the REST2
state-demuxed trajectory has exchange-driven dynamics, so only the correlation is
measurable. Testing the order needs plain MD at 300 K.

## Independent support for the coupling, from GNINA

Scoring every ligand conformer against a *fixed* receptor (`gnina_fixed.csv`):

    CNNscore            in receptor A    in receptor B
      ligand conformer A    0.656            0.434
      ligand conformer B    0.585            0.592

Each receptor conformation prefers its own ligand conformation -- the signature of
a coupled / induced-fit pair.

## FAILED CONTROL: fixed receptor, empirical score

Transplanting ligand poses across protein snapshots does not work for this system.

      ligand A in receptor A     -4.694 +/- 1.709 kcal/mol
      ligand B in receptor A     -3.294 +/- 2.775
      ligand A in receptor B    +10.382 +/- 6.927   <- positive = clash
      ligand B in receptor B     -2.958 +/- 3.838

`repulsion` (Vina's largest weight, +0.840) goes from raw 1.9 to raw 29.9 and
accounts for essentially the whole difference. The protein breathes by 1.32 A CA
RMSD on average (max 2.36 A), which a steep repulsion term cannot absorb.

This is an artefact, not real incompatibility: if Tyr63-m truly clashed with the
tail-down pose, state A with Tyr63-m would never occur. It occurs in 6.44 % of all
frames (9.0 % of state A). Use the matched-receptor numbers instead.

## Calibration note

GNINA CNNaffinity for state A is 6.845 pK -> Kd ~ 143 nM -> dG ~ -9.34 kcal/mol.
RG7112-class MDM2 affinity is ~18 nM (dG ~ -10.6), so the CNN is ~1.3 kcal/mol
optimistic -- good for a scoring function. The empirical term (-6.7) is ~4 kcal/mol
off, which is why the CNN number is the one to quote.

## Methods

* poses: 1 medoid + 150 random frames per state, from
  `REST2-complex-xtalwater/4j7d/REST2-run1/solute_state0_prod1.nc` (20000 frames,
  2 ps spacing), cluster labels from `analysis-report/4j7d/4J7D-cut/labels.csv`
* ligand prepared as SDF with bond orders assigned from the SMILES template via
  RDKit `AssignBondOrdersFromTemplate` (34 heavy atoms, formal charge +1,
  18 aromatic bonds) -- not left to geometry-based bond perception
* AutoDock Vina 1.2.7 (conda-forge) via the Python API, box = ligand extent + 10 A
* GNINA v1.3.2, `--score_only --cnn_scoring rescore --seed 0`, CUDA 12.8 + cuDNN 9,
  one RTX 4090. Batching all poses into one multi-model SDF cut 302 scorings from
  ~10 min to 24 s.

## Which pocket residues actually switch? (per-residue, ensemble)

`rescontact_4j7d.csv`. Contact = any residue heavy atom within 4.5 A of any
ligand heavy atom, over 2500 frames per state.

| residue | any lig. atom A % | any B % | verdict | tail A % | tail B % | chlorophenyl A % | chlorophenyl B % |
|---|---|---|---|---|---|---|---|
| Gly54 |  99.0 |  94.4 | both    | 74.2 |  0.0 |  90.8 |  91.8 |
| Ile57 |  99.8 |  99.5 | both    | 86.2 |  0.0 |  99.4 |  99.5 |
| Met58 |  70.0 |   6.2 | **A only** | 69.8 |  0.0 |   0.0 |   0.0 |
| Tyr63 |  21.8 |  66.1 | **B gains** | 20.8 |  1.0 |   7.2 |  44.8 |
| Val89 | 100.0 | 100.0 | both    | 77.7 | 72.4 |  99.7 |  99.0 |
| His92 |  99.6 |  99.7 | both    |  0.0 | 33.5 |  99.6 |  99.7 |
| Leu50 | 100.0 | 100.0 | both    |  0.0 |  0.0 | 100.0 | 100.0 |
| Leu53 |  95.2 |  95.9 | both    |  0.1 |  0.0 |  95.2 |  95.9 |
| Phe82 |  58.7 |  53.5 | both    |  0.0 |  0.0 |  58.7 |  53.5 |
| Phe87 |  76.0 |  72.1 | both    |  0.0 |  0.0 |  76.0 |  72.1 |
| Ile95 |  99.6 |  99.8 | both    |  0.0 |  0.0 |  99.6 |  99.8 |
| Tyr96 |  81.5 |  76.6 | both    |  0.0 |  0.0 |  81.5 |  76.6 |
| Gln68 |  96.7 |  92.7 | both    | 14.6 |  0.0 |   0.0 |   0.0 |

Residues in contact in >50 % of frames: **A 12, B 12** -- the same number.

**Only Met58 switches off (70.0 -> 6.2 %) and only Tyr63 switches on
(21.8 -> 66.1 %).** Every other pocket residue is engaged in both states.

### Correction to a tempting misreading

It is natural to say "the tail leaves Gly54/Ile57 and the chlorophenyl rings move
in behind it". The data says otherwise: Gly54's chlorophenyl contact is 90.8 % in A
and 91.8 % in B, Ile57's is 99.4 % -> 99.5 % -- **unchanged**. The rings were
already touching those residues in state A; the tail was contacting them *in
addition*. So Gly54 and Ile57 never disengage because they never depended on the
tail, not because anything refilled the vacated space.

This is the thermodynamically consistent reading. A genuine refill would have
compensated most of the tail's 58.6 A^2 of lost burial; the measured core
compensation is only 14.3 A^2, which is why dG(B - A) stays at +1.04 kcal/mol and
the tail-down state remains dominant.

### Two further observations

* **His92 gains tail contact, 0.0 % -> 33.5 %.** When the tail swings up it moves
  toward His92 rather than into bulk solvent -- part of the 14.3 A^2 compensation.
* **Tyr63 gains aryl contact, 7.2 % -> 44.8 %**, not only the hydrogen bond, so its
  engagement in state B is broader than the H-bond alone.

### Figure caption that matches the data

> The tail swing breaks only Met58 and gains only Tyr63. Gly54, Ile57, Val89 and
> His92 stay engaged in both states through the chlorophenyl rings, whose contacts
> are unchanged. The tail's 58.6 A^2 of burial is lost with only 14.3 A^2 recovered
> elsewhere, which is why the tail-down state remains dominant (71.8 % vs 12.5 %).
