"""The crystal-only counterpart of cluster_match_auc.py: how much of the free (water) ensemble has a
match when the ONLY reference is the crystal conformation, as the literature does (Zivanovic et al.,
JCTC 2020, 16, 6575: a cluster is "bioactive" if its representative is within 1.2-2 A of the crystal
ligand), versus when the reference is the whole bound ensemble.

Water clusters: the barrier-cut clusters of the water run (report_cut.sbatch, kT_cut 1, ALL of them, so
the masses add up to 1), the same ones cluster_match_auc.py uses.
  d_xtal(Y^w)  = mean symmetry-corrected heavy-atom RMSD of water cluster Y's frames to the crystal
                 ligand (rmsd_density.rmsd_to_crystal); d_rep(Y^w) = the same for Y's central frame only
  A_xtal(r)    = sum of pi^w_Y over the water clusters with d_xtal(Y^w) < r
  A_cplx(r)    = the same with dmin to the NEAREST complex cluster (read from <name>_cluster_match.csv)
  score        = (1/r_max) * integral_0^r_max A(r) dr
A_cplx - A_xtal at a given r is the free-ensemble population that a crystal-only reference calls
"not bioactive" (and charges as induced fit / conformational selection) although the complex
simulation does sample a matching bound conformer.

  python -I cluster_match_xtal.py --name 4j7d
    -> results/<name>/<version>/<name>_cluster_match_xtal.png / .csv
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from kl_cross import WORK, REPO  # noqa: E402
from rmsd_density import rmsd_to_crystal  # noqa: E402

R = np.linspace(0.0, 10.0, 2001)
GOLD, COMPLEX, GAP = "#e6a100", "#b2182b", "0.55"
MARKS = (1.2, 2.0)          # the cutoffs used by Zivanovic et al.


def curve(d, mass, r_max):
    acc = np.array([mass[d < r].sum() for r in R])
    keep = R <= r_max
    return acc, float(np.trapezoid(acc[keep], R[keep]) / r_max)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--name", required=True)
    ap.add_argument("--r-max", type=float, default=10.0, help="integration range of the score")
    ap.add_argument("--x-max", type=float, default=4.0, help="plotted RMSD range")
    args = ap.parse_args()
    man = json.load(open(f"{WORK}/{args.name}/manifest.json"))
    if not man["complexes"]:
        sys.exit("no complex: nothing to compare")
    stem = os.path.join(REPO, "results", args.name, man["version"], f"{args.name}_cluster_match")

    cut = f"{WORK}/{args.name}/water-cut"
    lab = pd.read_csv(f"{cut}/labels.csv", keep_default_na=False, dtype={"cluster": str})["cluster"].to_numpy()
    groups = pd.read_csv(f"{cut}/groups.csv", keep_default_na=False, dtype={"cluster": str}).set_index("cluster")
    match = pd.read_csv(stem + ".csv", dtype={"water_cluster": str, "best_complex_cluster": str},
                        keep_default_na=False)

    panels, rows = [], []
    for c in man["complexes"]:
        rmsd = rmsd_to_crystal(man["water"], c["refs"][0])
        if len(rmsd) != len(lab):
            sys.exit(f"{len(lab)} water labels, {len(rmsd)} frames")
        names = list(np.unique(lab))
        mass = np.array([(lab == k).mean() for k in names])
        d_xtal = np.array([rmsd[lab == k].mean() for k in names])
        d_rep = np.array([rmsd[int(groups.loc[k, "central_frame"])] for k in names])
        m = match[match.complex == c["label"]].set_index("water_cluster")
        d_cplx = np.array([float(m.loc[k, "dmin_rmsd"]) for k in names])
        best = [m.loc[k, "best_complex_cluster"] for k in names]
        a_x, s_x = curve(d_xtal, mass, args.r_max)
        a_r, s_r = curve(d_rep, mass, args.r_max)
        a_c, s_c = curve(d_cplx, mass, args.r_max)
        panels.append((c["label"], a_x, s_x, a_r, s_r, a_c, s_c))
        for i, k in enumerate(names):
            rows.append({"complex": c["label"], "water_cluster": k, "water_mass": round(mass[i], 6),
                         "rmsd_to_crystal_mean": round(float(d_xtal[i]), 3),
                         "rmsd_to_crystal_representative": round(float(d_rep[i]), 3),
                         "dmin_to_complex_cluster": round(float(d_cplx[i]), 3),
                         "nearest_complex_cluster": best[i],
                         "hidden_by_crystal_only_at_2A": bool(d_xtal[i] >= 2.0 and d_cplx[i] < 2.0)})
        print(f"{args.name} {c['label']}: {len(names)} water clusters | crystal-only score {s_x:.3f} "
              f"(representative {s_r:.3f}), complex-ensemble score {s_c:.3f}", flush=True)
        for r in MARKS:
            ax_, ac_ = mass[d_xtal < r].sum(), mass[d_cplx < r].sum()
            print(f"    at {r:.1f} A: crystal-only {100 * ax_:5.1f} %, complex ensemble {100 * ac_:5.1f} %, "
                  f"hidden {100 * (ac_ - ax_):5.1f} %", flush=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(panels), figsize=(8.0 * len(panels), 5.4), layout="constrained",
                             squeeze=False, sharey=True)
    for ax, (label, a_x, s_x, a_r, s_r, a_c, s_c) in zip(axes[0], panels):
        ax.fill_between(R, 100 * a_x, 100 * a_c, color=GAP, alpha=0.30, lw=0,
                        label="called non-bioactive by a crystal-only reference,\nbut matched by a sampled bound conformer")
        ax.plot(R, 100 * a_c, color=COMPLEX, lw=2.2,
                label=f"vs the whole bound ensemble: score {s_c:.3f}")
        ax.plot(R, 100 * a_x, color=GOLD, lw=2.2, label=f"vs the crystal only: score {s_x:.3f}")
        ax.plot(R, 100 * a_r, color=GOLD, lw=1.4, ls="--",
                label=f"vs the crystal only, cluster representative: score {s_r:.3f}")
        ax.set_xlabel(f"RMSD threshold r (Å)   —   scores integrate to {args.r_max:g} Å")
        for r, side in zip(MARKS, (-1, 1)):
            i = np.argmin(np.abs(R - r))
            ax.axvline(r, color="0.3", ls=":", lw=1, zorder=0)
            ax.plot([r, r], [100 * a_x[i], 100 * a_c[i]], color="0.2", lw=2.6, solid_capstyle="butt", zorder=4)
            ax.annotate(f"{r:g} Å: {100 * a_x[i]:.0f} % → {100 * a_c[i]:.0f} %\n"
                        f"({100 * (a_c[i] - a_x[i]):.0f} % hidden)",
                        xy=(r, 50 * (a_x[i] + a_c[i])), xytext=(r + 0.10 * side, 50 * (a_x[i] + a_c[i])),
                        ha="left" if side > 0 else "right", va="center", fontsize=9,
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", lw=0.6))
        ax.set_xlim(0, args.x_max)
        ax.set_ylim(0, 102)
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right", fontsize=8.5)
        ax.set_title(f"{label} complex", fontsize=10)
    axes[0][0].set_ylabel("water population counted as bioactive (%)")
    fig.suptitle(f"{args.name}: what counts as bioactive depends on the reference\n"
                 "water barrier-cut clusters (kT_cut 1, all of them); mean symmetry-corrected heavy-atom RMSD;\n"
                 "dotted lines = the 1.2 and 2 Å cutoffs used for the crystal reference in the literature",
                 fontsize=10)
    pd.DataFrame(rows).to_csv(stem + "_xtal.csv", index=False)
    fig.savefig(stem + "_xtal.png", dpi=150)
    print(f"wrote {stem}_xtal.png / .csv")


if __name__ == "__main__":
    main()
