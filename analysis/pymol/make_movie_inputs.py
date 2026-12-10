"""PyMOL-ready movie inputs from a REST2 state-0 run: periodic images fixed, aligned, trimmed.

The trajectories under analysis-report/ are ligand-only (67 atoms), so the movies come from the
run's own `REST2-run1/whole_state0_prod1.nc` plus `build/built.pdb`. Raw frames are wrapped into
the periodic box, so the ligand hops across the boundary and the protein is split in half -- that
is what this fixes before PyMOL ever sees the coordinates.

Writes, per compound, into $OUTROOT/<name>/ (deliberately NOT into the repo -- trajectories are
simulation output):

  <name>_water_ligand.pdb/.dcd     ligand only, every frame superposed on its heavy atoms, so the
                                   molecule sits still and you watch the torsions turn
  <name>_water_solvated.pdb/.dcd   ligand + waters + ions, imaged, translated so the ligand stays
                                   centred but NOT rotated, so the solvent still moves naturally
  <name>_complex.pdb/.dcd          protein + ligand + the waters within --shell nm of the ligand in
                                   frame 0, superposed on protein CA so the camera holds the pocket

  python -I make_movie_inputs.py --name 4j7d
"""
import argparse
import json
import os

import mdtraj as md
import numpy as np

WORK = "/scicore/home/lill0000/popa0002/thesis/analysis-report"
OUTROOT = "/scicore/home/lill0000/popa0002/thesis/movies"

LIG_SEL = "not water and not protein and not resname NA and not resname CL and not resname K"


def whole_traj(run):
    top = md.load(os.path.join(run, "build", "built.pdb")).topology
    nc = os.path.join(run, "REST2-run1", "whole_state0_prod1.nc")
    t = md.load(nc, top=top)
    print(f"  loaded {len(t)} frames x {t.n_atoms} atoms from {nc}")
    return t


def molecules_of(t, atom_indices):
    """The whole molecules (bonded components) containing the given atoms, as sets of Atom."""
    want = set(int(i) for i in atom_indices)
    out = []
    for mol in t.topology.find_molecules():
        if any(a.index in want for a in mol):
            out.append(mol)
    return out


def residue_expand(t, atom_indices):
    """Every atom of every residue touched by atom_indices."""
    res = {t.topology.atom(int(i)).residue.index for i in atom_indices}
    return np.array([a.index for a in t.topology.atoms if a.residue.index in res], dtype=int)


def write(t, path_stem):
    t[0].save_pdb(path_stem + ".pdb")
    t.save_dcd(path_stem + ".dcd")
    mb = (os.path.getsize(path_stem + ".dcd") + os.path.getsize(path_stem + ".pdb")) / 1e6
    print(f"  wrote {os.path.basename(path_stem)}.pdb/.dcd  "
          f"({len(t)} frames x {t.n_atoms} atoms, {mb:.1f} MB)")


def do_water(run, out, name):
    t = whole_traj(run)
    lig = t.topology.select(LIG_SEL)
    print(f"  ligand: {len(lig)} atoms ({t.topology.atom(int(lig[0])).residue.name})")
    t.image_molecules(inplace=True, anchor_molecules=molecules_of(t, lig))

    heavy = np.array([i for i in lig if t.topology.atom(int(i)).element.symbol != "H"], dtype=int)

    # (1) ligand alone, rotationally superposed -> torsional motion is the only thing left moving
    lonely = t.atom_slice(lig)
    lonely.superpose(lonely, frame=0,
                     atom_indices=np.array([np.where(lig == h)[0][0] for h in heavy], dtype=int))
    write(lonely, os.path.join(out, f"{name}_water_ligand"))

    # (2) solvated, translation only -- rotating the box would make the solvent whirl
    solv = t[:]
    centre = solv.xyz[:, heavy, :].mean(axis=1, keepdims=True)
    solv.xyz = solv.xyz - centre
    write(solv, os.path.join(out, f"{name}_water_solvated"))


def do_complex(run, out, name, label, shell):
    t = whole_traj(run)
    lig = t.topology.select(LIG_SEL)
    prot = t.topology.select("protein")
    print(f"  ligand: {len(lig)} atoms ({t.topology.atom(int(lig[0])).residue.name}), "
          f"protein: {len(prot)} atoms")
    t.image_molecules(inplace=True, anchor_molecules=molecules_of(t, prot))

    ca = t.topology.select("name CA")
    t.superpose(t, frame=0, atom_indices=ca)

    wat = t.topology.select("water")
    near = md.compute_neighbors(t[0], shell, lig, haystack_indices=wat)[0]
    near = residue_expand(t, near) if len(near) else np.array([], dtype=int)
    keep = np.unique(np.concatenate([prot, lig, near]).astype(int))
    print(f"  keeping protein + ligand + {len(near)} water atoms within {shell*10:.0f} A "
          f"of the ligand in frame 0 -> {len(keep)} atoms")
    write(t.atom_slice(keep), os.path.join(out, f"{name}_complex"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--name", required=True)
    ap.add_argument("--shell", type=float, default=0.5, help="pocket water shell, nm (default 0.5)")
    ap.add_argument("--skip-water", action="store_true")
    ap.add_argument("--skip-complex", action="store_true")
    a = ap.parse_args()

    man = json.load(open(os.path.join(WORK, a.name, "manifest.json")))
    out = os.path.join(OUTROOT, a.name)
    os.makedirs(out, exist_ok=True)

    if not a.skip_water:
        print(f"== {a.name} water ==")
        do_water(man["water"]["run"], out, a.name)
    if not a.skip_complex:
        for c in man["complexes"]:
            print(f"== {a.name} complex {c['label']} ==")
            do_complex(c["run"], out, a.name, c["label"], a.shell)
    print(f"\nall files in {out}")


if __name__ == "__main__":
    main()