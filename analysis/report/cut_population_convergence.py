#!/usr/bin/env python
"""Cluster population as a function of simulation length, for the TORSION PARTITIONING
(barrier-cut) clustering -- the reference study's convergence figure, on our water runs.

The reference study plots the population of every cluster from the first 10, 50 and 100 ns of
its simulations and concludes that 10 ns already gives the converged populations. Our water
REST2 runs are 60 ns (folic-acid 100 ns, paracetamol 10 ns), so the windows here are
10 / 35 / 50 ns and the full length. Everything is the WATER ensemble (state 0); the
complexes are not touched.

The windows are cumulative and nested, so 50 ns and 60 ns already share 83 % of their frames.
Those two bars agreeing is a much weaker statement than the 10 ns bar agreeing with the 60 ns
one: read the 50 ns bar as "the populations have stopped moving by the end", not as an
independent measurement.

THE PARTITION IS HELD FIXED. It is the barrier-cut clustering of the FULL trajectory, exactly
as report_cut.sbatch produced it (analysis-report/<name>/water-cut, MD-tools defaults: kT_cut 1,
mass_floor 0.001, min_p2p pi/3, kT_step 0.5, 72 bins, every frame). Only the set of frames that
enters the population average changes with the window. This is what "population as a function of
simulation length" means: re-clustering each window would give each window its own clusters and
the bars could not share an x axis. It therefore tests whether the POPULATIONS are converged,
not whether the partition itself is stable.

Clusters are drawn in mass order (A is the largest, as MD-tools numbers them); the ones beyond
--top are summed into a single "other" bar so that a 300-cluster partition stays readable. The
population of every cluster is a percentage of the frames IN THAT WINDOW, so each window's bars
sum to 100 %.

  python -I cut_population_convergence.py --compounds 1l8g 4j7d 5mwh 4kn0 [--kt 2]
      -> results/overview/convergence/cluster_population_vs_length[_kT2].{png,csv}
  python -I cut_population_convergence.py --all [--kt 2]
      -> results/overview/convergence/population_shift_all[_kT2].{png,csv}
         every compound: the total variation distance between each short window's
         populations and the full-length populations, over the full partition.

Needs only the committed water-cut outputs; no trajectory and no clustering is read, so it runs
in seconds on the login node (env analysis-env-main, for rdkit's rotatable-bond count).
"""
import argparse
import csv
import json
import os

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
WORK = "/scicore/home/lill0000/popa0002/thesis/analysis-report"
OUT = os.path.join(REPO, "results", "overview", "convergence")

# the reference figure's scheme: the full-length window is always grey, the shorter ones
# coloured in order, so the eye compares every bar against the grey one.
PALETTE = ("#3b6fb6", "#ee854a", "#6acc64", "#b07aa1")
GREY = "#9a9a9a"


def colour(i, n):
    return GREY if i == n - 1 else PALETTE[i % len(PALETTE)]


def rot_bonds(name):
    """Rotatable bonds of the water ligand, heavy-atom graph."""
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdMolDescriptors
        RDLogger.DisableLog("rdApp.*")
        man = json.load(open(os.path.join(WORK, name, "manifest.json")))
        mol = Chem.SDMolSupplier(man["water"]["sdf"], removeHs=False)[0]
        return rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol)) if mol else None
    except Exception:
        return None


def cut_dir(kt):
    """report_cut.sbatch writes the default kT_cut 1 to water-cut/, any other to water-cut-kT<X>/."""
    return "water-cut" if float(kt) == 1.0 else f"water-cut-kT{kt:g}"


def load(name, kt=1.0):
    """labels.csv (frame, time_ps, cluster) and summary.json of the water barrier-cut run."""
    d = os.path.join(WORK, name, cut_dir(kt))
    lab = pd.read_csv(os.path.join(d, "labels.csv"))
    summ = json.load(open(os.path.join(d, "summary.json")))
    order = [k for k, _ in sorted(summ["cluster_mass"].items(),
                                  key=lambda kv: (-kv[1], kv[0]))]       # mass order, A first
    return lab, summ, order


def populations(lab, order, t_ns):
    """Population of every cluster in `order` using only frames up to t_ns, as a fraction."""
    sel = lab[lab["time_ps"] <= t_ns * 1000.0 + 1e-6]
    n = len(sel)
    counts = sel["cluster"].value_counts()
    return np.array([counts.get(k, 0) for k in order], float) / max(n, 1), n


def tvd(p, q):
    """Total variation distance: 0.5 * sum|p - q|, in [0, 1]. 0 = identical populations."""
    return float(0.5 * np.abs(np.asarray(p) - np.asarray(q)).sum())


def windows_for(lab, wanted):
    """The requested windows, clipped to the run length; the last one is always the full run."""
    full = float(lab["time_ps"].max()) / 1000.0
    w = [t for t in wanted if t < full - 1e-6]
    return w + [full]


def panel(ax, name, lab, summ, order, wins, top):
    shown = order[:top]
    rest = order[top:]
    x = np.arange(len(shown) + (1 if rest else 0))
    width = 0.8 / len(wins)
    rows = []
    for i, t in enumerate(wins):
        p, nfr = populations(lab, order, t)
        bars = list(p[:top]) + ([p[top:].sum()] if rest else [])
        ax.bar(x + (i - (len(wins) - 1) / 2) * width, 100 * np.array(bars), width,
               label=f"{t:g} ns", color=colour(i, len(wins)),
               edgecolor="white", linewidth=0.4, zorder=3)
        for k, lb in enumerate(shown + (["other"] if rest else [])):
            rows.append(dict(compound=name, window_ns=t, frames=nfr, cluster=lb,
                             population_pct=100 * bars[k]))
    ax.set_xticks(x)
    ax.set_xticklabels(shown + (["other"] if rest else []), fontsize=8)
    ax.set_ylabel("population (%)")
    ax.grid(axis="y", lw=0.4, alpha=0.5, zorder=0)
    ax.set_axisbelow(True)
    nrot = rot_bonds(name)
    cover = 100 * sum(summ["cluster_mass"][k] for k in shown)
    ax.set_title(f"{name} — {nrot} rotatable bonds, {summ['n_clusters']} clusters"
                 + (f"\n(top {len(shown)} shown, {cover:.0f} % of all frames)" if rest else ""),
                 fontsize=10)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.16)        # headroom, so the TVD box clears the bars
    p10, _ = populations(lab, order, wins[0])
    pfull, _ = populations(lab, order, wins[-1])
    ax.text(0.98, 0.95, f"TVD({wins[0]:g} ns, {wins[-1]:g} ns) = {tvd(p10, pfull):.3f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8,
            bbox=dict(fc="white", ec="0.7", lw=0.5, alpha=0.9))
    return rows


def figure(names, wanted, top, out, kt=1.0):
    ncol = 2 if len(names) > 1 else 1
    nrow = int(np.ceil(len(names) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.0 * ncol, 3.6 * nrow), squeeze=False)
    rows, labelsets = [], []
    for ax, name in zip(axes.ravel(), names):
        lab, summ, order = load(name, kt)
        wins = windows_for(lab, wanted)
        rows += panel(ax, name, lab, summ, order, wins, top)
        labelsets.append(tuple(ax.get_legend_handles_labels()[1]))
    for ax in axes.ravel()[len(names):]:
        ax.axis("off")
    # one legend above the panels, so it never sits on top of a bar -- but only when every
    # panel has the same windows (a 100 ns run among 60 ns ones would need its own).
    if len(set(labelsets)) == 1:
        h, l = axes.ravel()[0].get_legend_handles_labels()
        fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 0.945),
                   ncol=len(l), frameon=False, fontsize=11)
    else:
        for ax in axes.ravel()[:len(names)]:
            ax.legend(fontsize=8, frameon=False, ncol=len(wanted) + 1)
    fig.suptitle("Cluster population vs simulation length — torsion partitioning "
                 f"(barrier cuts, kT_cut {kt:g}), water", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out + ".png", dpi=200)
    pd.DataFrame(rows).to_csv(out + ".csv", index=False)
    print(f"-> {out}.png / .csv")


def all_compounds(wanted, out, kt=1.0):
    names = [r["name"] for r in csv.DictReader(open(os.path.join(HERE, "compounds.csv")))]
    rows = []
    for n in names:
        if not os.path.exists(os.path.join(WORK, n, cut_dir(kt), "labels.csv")):
            continue
        lab, summ, order = load(n, kt)
        wins = windows_for(lab, wanted)
        if len(wins) < 2:
            continue                                   # paracetamol: 10 ns IS the full run
        pfull, nfull = populations(lab, order, wins[-1])
        mass = sorted(summ["cluster_mass"].values(), reverse=True)
        r = dict(compound=n, rot_bonds=rot_bonds(n), n_clusters=summ["n_clusters"],
                 top12_mass=float(sum(mass[:12])), full_ns=wins[-1], frames=nfull)
        for t in wins[:-1]:
            p, _ = populations(lab, order, t)
            r[f"tvd_{t:g}ns"] = tvd(p, pfull)
            r[f"unseen_{t:g}ns"] = int((p == 0).sum())
            r[f"unseen_mass_{t:g}ns"] = float(pfull[p == 0].sum())
        # how far CONSECUTIVE windows are from each other: tvd_10_35 is what you see when you
        # compare the blue and orange bars in the figure, which is not the same as either of
        # them against the grey one.
        for a, b in zip(wins[:-1], wins[1:]):
            pa, _ = populations(lab, order, a)
            pb, _ = populations(lab, order, b)
            r[f"tvd_{a:g}_{b:g}"] = tvd(pa, pb)
        rows.append(r)
    df = pd.DataFrame(rows).sort_values("tvd_10ns", ascending=False)
    df.to_csv(out + ".csv", index=False)

    fig, axes = plt.subplots(1, len(wanted), figsize=(6.5 * len(wanted), 5), squeeze=False)
    axes = axes.ravel()
    for ax, t in zip(axes, wanted):
        col = f"tvd_{t:g}ns"
        if col not in df:
            ax.axis("off")
            continue
        ax.scatter(df["rot_bonds"], df[col], s=28, c=df["n_clusters"], cmap="viridis",
                   norm=matplotlib.colors.LogNorm(), edgecolor="0.3", linewidth=0.4, zorder=3)
        for _, r in df.iterrows():
            ax.annotate(r["compound"], (r["rot_bonds"], r[col]), fontsize=6,
                        xytext=(3, 3), textcoords="offset points")
        ax.axhline(0.05, color="tab:green", ls="--", lw=1,
                   label="TVD 0.05 (populations within 5 %)")
        ax.set_xlabel("rotatable bonds")
        ax.set_ylabel(f"TVD({t:g} ns vs full length)")
        ax.set_title(f"population shift between {t:g} ns and the full run (kT_cut {kt:g})")
        ax.grid(lw=0.4, alpha=0.5, zorder=0)
        ax.set_axisbelow(True)
        ax.legend(fontsize=8, frameon=False)
    sm = plt.cm.ScalarMappable(cmap="viridis", norm=matplotlib.colors.LogNorm(
        vmin=df["n_clusters"].min(), vmax=df["n_clusters"].max()))
    fig.colorbar(sm, ax=axes, label="clusters in the full-length partition", pad=0.02)
    fig.savefig(out + ".png", dpi=200, bbox_inches="tight")
    print(f"-> {out}.png / .csv  ({len(df)} compounds)")
    print(df.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    # the default four are chosen on tvd_10_35 in population_shift_all.csv among partitions
    # readable as a bar chart (top 12 clusters >= 60 % of frames): the compounds where the
    # 10 ns populations are furthest from the 35 ns ones, i.e. where 10 ns would have been
    # most misleading. 4ibj is kept although its 10->35 gap is smaller because it has the
    # largest TVD(35 ns vs full) in the whole set: the case where even 35 ns is not enough.
    ap.add_argument("--compounds", nargs="+", default=["4erf", "4ibi", "4ibj", "3qxt"])
    ap.add_argument("--windows", type=float, nargs="+", default=[10, 35, 50],
                    help="ns; the full run length is always added as the last window")
    ap.add_argument("--top", type=int, default=12, help="clusters drawn before 'other'")
    ap.add_argument("--all", action="store_true", help="the summary over every compound instead")
    ap.add_argument("--kt", type=float, default=1.0,
                    help="kT_cut of the barrier-cut run to read: 1 (MD-tools default, "
                         "water-cut/) or 2 (water-cut-kT2/)")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    suf = "" if a.kt == 1.0 else f"_kT{a.kt:g}"
    if a.all:
        all_compounds(a.windows, a.out or os.path.join(OUT, f"population_shift_all{suf}"), a.kt)
    else:
        figure(a.compounds, a.windows, a.top,
               a.out or os.path.join(OUT, f"cluster_population_vs_length{suf}"), a.kt)


if __name__ == "__main__":
    main()
