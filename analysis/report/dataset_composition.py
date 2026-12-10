#!/usr/bin/env python
"""Composition of the simulated ligand set, in one figure (the reference study's Figure 1).

  A  molecular weight     B  rotatable bonds     C  H-bond donors
  D  H-bond acceptors     E  charge (pie: negative / neutral / positive)

One row per simulated LIGAND, not per complex. Descriptors are RDKit's, computed on the
water-run ligand SDF (analysis-report/<name>/water.sdf) -- the actual simulated species, so
the protonation and the formal charge are the ones that were simulated, not the ones in the
deposited structure. The descriptor functions are IMPORTED from descriptor_correlations.py
rather than copied, so this figure and results/overview/dataset/descriptor_correlations.csv
cannot disagree.

Skipped: <name>-reduce entries (same ligand and same water run as <name>, would double-count)
and, by default, paracetamol -- the small reference compound, 151 Da and 1 rotatable bond
against a set whose next lightest is over 400 Da, so it is a lone outlier in every panel and
is the only ligand with no complex run. Pass --exclude "" to keep it.

ROTATABLE BONDS: counted on the heavy-atom graph, which is what dataset_overview.py and
results/overview/dataset/dataset_rotatable_bonds.csv use. descriptor_correlations.py instead
counts them with explicit hydrogens, where every -OH and -NH2 adds one; the two disagree for
19 of 46 compounds. Both columns are written to the csv.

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
from matplotlib.gridspec import GridSpec  # noqa: E402
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import rdMolDescriptors  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from descriptor_correlations import DESC  # noqa: E402  same definitions, one source

THESIS = "/scicore/home/lill0000/popa0002/thesis"
REPO = f"{THESIS}/bsc-thesis"
WORK = f"{THESIS}/analysis-report"
OUT = f"{REPO}/results/overview/dataset"
RDLogger.DisableLog("rdApp.*")

# one colour per panel
PANELS = [
    ("A", "molecular weight", "float", "molecular weight (Da)", "#3b6fb6"),
    ("B", "rotatable bonds", "int", "rotatable bonds", "#e8833a"),
    ("C", "H-bond donors", "int", "H-bond donors", "#2ca25f"),
    ("D", "H-bond acceptors", "int", "H-bond acceptors", "#8d6bb1"),
]
# electrostatic-potential convention: red negative, blue positive, grey neutral
CHARGE_COLOURS = {"negative": "#d1495b", "neutral": "#9a9a9a", "positive": "#3b6fb6"}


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
        return mol
    return None


def table(exclude):
    rows, missing = [], []
    for r in csv.DictReader(open(f"{HERE}/compounds.csv")):
        name = r["name"]
        if name.endswith("-reduce") or name in exclude:
            continue
        mol = load_mol(name)
        if mol is None:
            missing.append(name)
            continue
        d = {"ligand": name, "has_complex": bool(r["complexes"])}
        for k, f in DESC.items():
            try:
                d[k] = float(f(mol))
            except Exception:
                d[k] = np.nan
        # DESC runs on the molecule WITH explicit hydrogens: see the module docstring.
        d["rotatable bonds (with polar H)"] = d.pop("rotatable bonds")
        try:
            d["rotatable bonds"] = float(
                rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol)))
        except Exception:
            d["rotatable bonds"] = np.nan
        rows.append(d)
    return pd.DataFrame(rows), missing


def int_panel(ax, v, colour):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)].astype(int)
    xs = np.arange(v.min(), v.max() + 1)
    counts = np.array([(v == x).sum() for x in xs])
    ax.bar(xs, counts, width=0.72, color=colour, edgecolor="white", lw=0.6, zorder=3)
    ax.set_xticks(xs)
    for x, c in zip(xs, counts):
        if c:
            ax.text(x, c, str(c), ha="center", va="bottom", fontsize=8, color="0.25")
    return v


def float_panel(ax, v, colour, nbins=12):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    ax.hist(v, bins=nbins, color=colour, edgecolor="white", lw=0.6, zorder=3)
    return v


def charge_pie(ax, v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    n = len(v)
    cats = [("negative", int((v < 0).sum())), ("neutral", int((v == 0).sum())),
            ("positive", int((v > 0).sum()))]
    cats = [(k, c) for k, c in cats if c]
    ax.pie([c for _, c in cats],
           labels=[f"{k}\n{c} ({100 * c / n:.0f} %)" for k, c in cats],
           colors=[CHARGE_COLOURS[k] for k, _ in cats],
           startangle=90, counterclock=False, labeldistance=1.14,
           textprops=dict(fontsize=9),
           wedgeprops=dict(edgecolor="white", linewidth=1.5))
    ax.set_aspect("equal")
    return cats


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--exclude", nargs="*", default=["paracetamol"],
                    help="ligands to leave out (default paracetamol, a lone outlier)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    d, missing = table(set(a.exclude))
    d = d.sort_values("ligand")
    d.to_csv(f"{a.out}/dataset_composition.csv", index=False)
    if missing:
        print(f"  no sdf for: {' '.join(missing)}")

    # 3 panels on top, 2 centred below, so there is no empty corner
    fig = plt.figure(figsize=(14.0, 7.8))
    gs = GridSpec(2, 6, figure=fig, hspace=0.42, wspace=0.75)
    axes = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]),
            fig.add_subplot(gs[0, 4:6]), fig.add_subplot(gs[1, 1:3]),
            fig.add_subplot(gs[1, 3:5])]

    for ax, (tag, col, kind, xlabel, colour) in zip(axes, PANELS):
        v = (float_panel(ax, d[col], colour) if kind == "float"
             else int_panel(ax, d[col], colour))
        ax.set_xlabel(xlabel)
        ax.set_ylabel("compounds")
        ax.grid(axis="y", lw=0.4, alpha=0.5, zorder=0)
        ax.set_axisbelow(True)
        ax.set_title(f"({tag}) {xlabel}", fontsize=11, loc="left")
        lo, hi, med = v.min(), v.max(), np.median(v)
        unit = " Da" if kind == "float" else ""
        ax.text(0.97, 0.95, f"median {med:.0f}\nrange {lo:.0f}–{hi:.0f}{unit}",
                transform=ax.transAxes, ha="right", va="top", fontsize=8,
                bbox=dict(fc="white", ec="0.75", lw=0.5, alpha=0.9))
        ax.set_ylim(0, ax.get_ylim()[1] * (1.30 if kind == "int" else 1.18))

    cats = charge_pie(axes[4], d["formal charge"])
    axes[4].set_title("(E) formal charge", fontsize=11, loc="left")

    fig.suptitle(f"Composition of the simulated ligand set (n = {len(d)})", fontsize=13)
    fig.savefig(f"{a.out}/dataset_composition.png", dpi=200, bbox_inches="tight")
    print(f"-> {a.out}/dataset_composition.png / .csv   n = {len(d)}"
          + (f"   (excluded: {' '.join(a.exclude)})" if a.exclude else ""))
    for _, col, _, lab, _ in PANELS:
        v = d[col].dropna()
        print(f"   {lab:26s} median {v.median():7.1f}   range {v.min():.0f}-{v.max():.0f}")
    print("   charge: " + ", ".join(f"{k} {c}" for k, c in cats))


if __name__ == "__main__":
    main()
