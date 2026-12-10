#!/usr/bin/env python
"""Composition of the simulated ligand set, in one figure (the reference study's Figure 1).

  A  molecular weight          D  H-bond acceptors
  B  rotatable bonds           E  formal charge
  C  H-bond donors

One row per simulated LIGAND, not per complex. Descriptors are RDKit's, computed on the
water-run ligand SDF (analysis-report/<name>/water.sdf) -- the actual simulated species, so
the protonation and the formal charge are the ones that were simulated, not the ones in the
deposited structure. The descriptor functions are IMPORTED from descriptor_correlations.py
rather than copied, so this figure and results/overview/dataset/descriptor_correlations.csv
cannot disagree.

<name>-reduce entries are skipped: they re-use the same water trajectory and the same ligand
as <name>, and would double-count.

  python -I dataset_composition.py
      -> results/overview/dataset/dataset_composition.png / .csv
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from descriptor_correlations import DESC  # noqa: E402  same definitions, one source

THESIS = "/scicore/home/lill0000/popa0002/thesis"
REPO = f"{THESIS}/bsc-thesis"
WORK = f"{THESIS}/analysis-report"
OUT = f"{REPO}/results/overview/dataset"
BAR = "#4878a8"
RDLogger.DisableLog("rdApp.*")

# panel -> (column, kind, x label); kind "int" draws one bar per integer value
PANELS = [
    ("A", "molecular weight", "float", "molecular weight (Da)"),
    ("B", "rotatable bonds", "int", "rotatable bonds (heavy atoms)"),
    ("C", "H-bond donors", "int", "H-bond donors"),
    ("D", "H-bond acceptors", "int", "H-bond acceptors"),
    ("E", "formal charge", "int", "formal charge (e)"),
]


def load_mol(name):
    """The simulated water ligand, hydrogens kept; falls back to the manifest's sdf."""
    paths = [f"{WORK}/{name}/water.sdf"]
    man = f"{WORK}/{name}/manifest.json"
    if os.path.exists(man):
        try:
            paths.append(json.load(open(man))["water"]["sdf"])
        except Exception:
            pass
    for p in paths:
        if not os.path.exists(p):
            continue
        mol = Chem.MolFromMolFile(p, removeHs=False, sanitize=True)
        if mol is None:                                  # same rescue as descriptor_correlations
            mol = Chem.MolFromMolFile(p, removeHs=False, sanitize=False)
            if mol is None:
                continue
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL
                             ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES, catchErrors=True)
        return mol, p
    return None, None


def table():
    rows, missing = [], []
    for r in csv.DictReader(open(f"{HERE}/compounds.csv")):
        name = r["name"]
        if name.endswith("-reduce"):                     # same ligand and water run as <name>
            continue
        mol, path = load_mol(name)
        if mol is None:
            missing.append(name)
            continue
        d = {"ligand": name, "has_complex": bool(r["complexes"])}
        for k, f in DESC.items():
            try:
                d[k] = float(f(mol))
            except Exception:
                d[k] = np.nan
        # DESC runs on the molecule WITH explicit hydrogens, so an -OH or -NH2 makes its
        # C-O / C-N bond rotatable (the heteroatom is no longer terminal). That is a
        # different convention from dataset_overview.py, which strips H first, and the two
        # committed CSVs disagree for 19 of these compounds. Record both; the figure and
        # dataset_rotatable_bonds.csv use the heavy-atom count.
        d["rotatable bonds (with polar H)"] = d.pop("rotatable bonds")
        try:
            from rdkit.Chem import rdMolDescriptors
            d["rotatable bonds"] = float(
                rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol)))
        except Exception:
            d["rotatable bonds"] = np.nan
        rows.append(d)
    return pd.DataFrame(rows), missing


def int_panel(ax, v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)].astype(int)
    xs = np.arange(v.min(), v.max() + 1)
    counts = np.array([(v == x).sum() for x in xs])
    ax.bar(xs, counts, width=0.72, color=BAR, edgecolor="white", lw=0.6, zorder=3)
    ax.set_xticks(xs)
    for x, c in zip(xs, counts):
        if c:
            ax.text(x, c, str(c), ha="center", va="bottom", fontsize=7.5, color="0.25")
    return v


def float_panel(ax, v, nbins=12):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    ax.hist(v, bins=nbins, color=BAR, edgecolor="white", lw=0.6, zorder=3)
    return v


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    d, missing = table()
    d = d.sort_values("ligand")
    d.to_csv(f"{a.out}/dataset_composition.csv", index=False)
    if missing:
        print(f"  no sdf for: {' '.join(missing)}")

    fig, axes = plt.subplots(2, 3, figsize=(14.5, 7.6))
    axes = axes.ravel()
    for ax, (tag, col, kind, xlabel) in zip(axes, PANELS):
        v = float_panel(ax, d[col]) if kind == "float" else int_panel(ax, d[col])
        ax.set_xlabel(xlabel)
        ax.set_ylabel("compounds")
        ax.grid(axis="y", lw=0.4, alpha=0.5, zorder=0)
        ax.set_axisbelow(True)
        ax.set_title(f"({tag}) {xlabel}", fontsize=11, loc="left")
        lo, hi, med = v.min(), v.max(), np.median(v)
        txt = (f"median {med:.0f}\nrange {lo:.0f}–{hi:.0f}" if kind == "int"
               else f"median {med:.0f}\nrange {lo:.0f}–{hi:.0f} Da")
        ax.text(0.97, 0.95, txt, transform=ax.transAxes, ha="right", va="top", fontsize=8,
                bbox=dict(fc="white", ec="0.75", lw=0.5, alpha=0.9))
        # integer panels also carry a count above each bar, so they need more headroom
        ax.set_ylim(0, ax.get_ylim()[1] * (1.30 if kind == "int" else 1.18))
    axes[-1].axis("off")
    nc = int(d.has_complex.sum())
    axes[-1].text(0.02, 0.72,
                  f"{len(d)} simulated ligands\n{nc} with a bound (complex) run\n"
                  f"{len(d) - nc} water only\n\n"
                  "descriptors: RDKit, on the water-run\nligand SDF (the simulated species,\n"
                  "so charges are as simulated)\n\n"
                  "(B) counts rotatable bonds on the\nheavy-atom graph. Counting them with\n"
                  "explicit H makes every C-OH and\nC-NH2 rotatable too; that column is in\n"
                  "the csv as 'rotatable bonds\n(with polar H)'\n\n"
                  "<name>-reduce entries share a ligand\nand a water run with <name> and are\n"
                  "counted once",
                  transform=axes[-1].transAxes, fontsize=9, va="top", color="0.25")
    fig.suptitle(f"Composition of the simulated ligand set (n = {len(d)})", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(f"{a.out}/dataset_composition.png", dpi=200)
    print(f"-> {a.out}/dataset_composition.png / .csv   n = {len(d)}")
    for _, col, kind, lab in PANELS:
        v = d[col].dropna()
        print(f"   {lab:26s} median {v.median():7.1f}   range {v.min():.0f}-{v.max():.0f}")


if __name__ == "__main__":
    main()
