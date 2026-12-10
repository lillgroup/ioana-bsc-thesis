# PyMOL movies of the REST2 state-0 runs

The trajectories under `analysis-report/<name>/` are ligand-only (67 atoms), so movies have to come
from each run's own `REST2-run1/whole_state0_prod1.nc` plus `build/built.pdb`. Those raw frames are
wrapped into the periodic box -- the ligand hops across the boundary and the protein is split in
half -- so they cannot be handed to PyMOL directly.

`make_movie_inputs.py` (via `make_movie_inputs.sbatch`, because imaging 400 frames x 24669 atoms is
not a login-node job) repairs the images, aligns, trims, and writes PDB + DCD pairs to

    /scicore/home/lill0000/popa0002/thesis/movies/<name>/

**deliberately outside the repo** -- they are simulation output. Only the scripts are tracked here.

## What it writes, for 4j7d

| file | atoms | frames | what it is |
|---|---|---|---|
| `4j7d_water_ligand` | 67 | 600 | ligand only, superposed on its heavy atoms -- the molecule stands still and the torsions are the only motion |
| `4j7d_water_solvated` | 1830 | 600 | ligand + 586 waters + 2 Na+ / 3 Cl-, imaged and translated to keep the ligand centred but **not** rotated, so the solvent still moves as it did |
| `4j7d_complex` | 1635 | 400 | protein + ligand + the 153 water atoms within 5 A of the ligand in frame 0, superposed on protein CA so the camera holds the pocket |

Run lengths differ and the captions must say so: **water is 60 ns over 600 frames (100 ps each);
the complex is 40 ns over 400 frames (100 ps each).** Played at the same fps they advance at
different ns/s, which is misleading if the two clips are shown side by side.

## Viewing and rendering

`water_movie.pml` loads both water views into one session (ligand-only enabled, solvated disabled;
one line swaps them) and `render.pml` turns whatever is loaded into PNG frames and then an mp4.
Both are written to be run from the local PyMOL working copy at
`C:/Users/ioapo/thesis-remote/pymol/4J7D`, which also holds the older hand-built `movie.pml` for the
complex (800 frames strided from the solute trajectory) and the static `view.pml` / `contacts.pml`
scenes. Those older files are not tracked here.

    @water_movie.pml
    @render.pml
