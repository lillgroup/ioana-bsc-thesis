"""Two figures describing the simulated set, for the methods and motivation slides.

  rotatable_bonds_hist.png  number of compounds per rotatable-bond count (one count per ligand, not
                            per complex), split by whether the ligand also has a complex simulation.
  crystal_cluster_mass.png  population of the barrier-cut cluster the crystal ligand falls into, per
                            complex (analysis-report/<name>/<label>-cut/summary.json crystal_assignment
                            + groups.csv). The motivation for comparing against the whole bound
                            ensemble: how often the crystal's own cluster is NOT the bound state.

  python -I dataset_overview.py  -> results/overview/dataset/*.png / *.csv
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

THESIS = "/scicore/home/lill0000/popa0002/thesis"
REPO = f"{THESIS}/bsc-thesis"
WORK = f"{THESIS}/analysis-report"
OUT = f"{REPO}/results/overview/dataset"
BAR, ACCENT, WARN = "#4878a8", "#2ca25f", "#e6550d"


def crystal_masses():
    """Per complex: population of the barrier-cut cluster holding the crystal ligand."""
    comp = pd.read_csv(f"{REPO}/analysis/report/compounds.csv", dtype=str, keep_default_na=False)
    rows, notes = [], []
    for _, c in comp.iterrows():
        if not c["complexes"] or c["name"].endswith("-reduce"):
            continue
        name = c["name"]
        for entry in c["complexes"].split(";"):
            label = entry.split("=")[0]
            cut = f"{WORK}/{name}/{label}-cut"
            if not os.path.exists(f"{cut}/summary.json"):
                notes.append(f"{name} {label}: no summary.json"); continue
            g = pd.read_csv(f"{cut}/groups.csv", dtype={"cluster": str},
                            keep_default_na=False).set_index("cluster")
            ca = json.load(open(f"{cut}/summary.json")).get("crystal_assignment", {})
            xs = sorted({a["cluster"] for a in ca.values() if a.get("cluster")})
            if not xs:
                notes.append(f"{name} {label}: crystal not placed in any cluster"); continue
            xc = xs[0]
            rows.append(dict(compound=name, complex=label, crystal_cluster=xc,
                             crystal_cluster_mass=round(float(g.loc[xc, "mass"]), 4),
                             n_clusters=len(g), biggest_mass=round(float(g["mass"].max()), 4),
                             crystal_is_biggest=bool(g["mass"].idxmax() == xc)))
    return pd.DataFrame(rows), notes


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cut", type=float, default=0.60, help="the 'crystal cluster is not the whole story' line")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    # ---- 1. rotatable bonds -------------------------------------------------
    k = pd.read_csv(f"{REPO}/results/overview/kl-divergence/data/kl_cross_cut.csv")
    k = k[(k.method == "cut") & (~k.ligand.str.endswith("-reduce"))]
    lig = k.drop_duplicates("ligand")[["ligand", "rot_bonds"]]
    counts = lig.rot_bonds.value_counts().sort_index()
    print(f"compounds with a complex: {len(lig)}")
    print(counts.to_string())
    lig.to_csv(f"{args.out}/dataset_rotatable_bonds.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.6, 4.6), layout="constrained")
    b = ax.bar(counts.index, counts.values, color=BAR, edgecolor="white", lw=1.2, width=0.78)
    ax.bar_label(b, fontsize=11, padding=2, color="0.2")
    ax.set_xticks(counts.index)
    ax.set_xlabel("rotatable bonds", fontsize=11)
    ax.set_ylabel("compounds", fontsize=11)
    ax.set_ylim(0, counts.max() * 1.18)
    ax.grid(alpha=0.25, axis="y")
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(f"The simulated set: {len(lig)} ligands, each in water and in its complex\n"
                 f"{counts.index.min()}–{counts.index.max()} rotatable bonds, median "
                 f"{int(lig.rot_bonds.median())}", fontsize=11.5)
    fig.savefig(f"{args.out}/rotatable_bonds_hist.png", dpi=150)
    plt.close(fig)

    # ---- 2. crystal cluster population --------------------------------------
    d, notes = crystal_masses()
    d = d.sort_values("crystal_cluster_mass").reset_index(drop=True)
    d.to_csv(f"{args.out}/crystal_cluster_mass.csv", index=False)
    n = len(d)
    below = (d.crystal_cluster_mass < args.cut).sum()
    print(f"\ncomplexes with the crystal placed: {n}")
    print(f"crystal cluster below {100 * args.cut:.0f} % of the bound ensemble: {below}/{n} "
          f"({100 * below / n:.0f} %)")
    for t in (0.5, 0.6, 0.8):
        print(f"   below {100 * t:.0f} %: {(d.crystal_cluster_mass < t).sum()}/{n}")
    print(f"crystal cluster is the most populated one: {d.crystal_is_biggest.sum()}/{n}")
    print(f"median crystal cluster mass: {d.crystal_cluster_mass.median():.3f}")
    if notes:
        print("\nnotes:\n  " + "\n  ".join(notes))

    fig, ax = plt.subplots(figsize=(7.6, 4.6), layout="constrained")
    edges = np.arange(0, 1.0001, 0.1)
    cols = [WARN if e < args.cut - 1e-9 else ACCENT for e in edges[:-1]]
    h, _ = np.histogram(d.crystal_cluster_mass, bins=edges)
    ax.bar(edges[:-1], h, width=0.1, align="edge", color=cols, edgecolor="white", lw=1.2)
    ax.axvline(args.cut, color="0.25", ls="--", lw=1.4)
    ax.annotate(f"{below} of {n} complexes ({100 * below / n:.0f} %)\nbelow {100 * args.cut:.0f} %",
                xy=(args.cut - 0.02, ax.get_ylim()[1] * 0.92), ha="right", va="top", fontsize=10,
                color=WARN, fontweight="bold")
    ax.set_xlabel("population of the barrier-cut cluster the crystal ligand falls into", fontsize=11)
    ax.set_ylabel("complexes", fontsize=11)
    ax.set_xlim(0, 1)
    ax.set_xticks(edges, [f"{100 * e:.0f} %" for e in edges], fontsize=9.5)
    ax.grid(alpha=0.25, axis="y")
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title("The crystal pose is usually not the whole bound ensemble\n"
                 f"barrier-cut clusters of each complex (kT_cut 1), {n} complexes where the crystal "
                 "could be placed", fontsize=11.5)
    fig.savefig(f"{args.out}/crystal_cluster_mass.png", dpi=150)
    print(f"\nwrote {args.out}/rotatable_bonds_hist.png, {args.out}/crystal_cluster_mass.png")


if __name__ == "__main__":
    main()
