"""Why E* = 2 k_BT: the barrier-cut resolution is a fixed rule, not a per-compound fit.

Three panels, all from the committed *_entropy_scan.csv (no clustering, no trajectory):
  A  d ln n_clusters / d ln pi_min per compound. At -1 the mass floor manufactures the
     clusters; at 0 the barriers do. E* = 1 sits at -0.76 -> its clusters are bins.
  B  conformational entropy at E* = 1 and 3 against E* = 2, with Spearman rho. The
     absolute values move a lot, the ordering of compounds does not -- so every
     cross-compound comparison survives the choice.
  C  cluster count per compound across E*. Going to 3 collapses several compounds to
     two clusters, which is where resolution starts being destroyed.

  python -I cut_resolution_choice.py   ->  results/overview/convergence/cut_resolution_choice.png/.csv
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(REPO, "results", "overview", "convergence")

KTS = (1.0, 2.0, 3.0)
COLOURS = {1.0: "#1b9e77", 2.0: "#d95f02", 3.0: "#7570b3"}   # same as entropy_scan.py
GREY = "#9a9a9a"
PI_REF = 1e-3                      # the mass floor used everywhere else
# never leave a barrier-limited partition at any E*: the method has nothing to grip
FLOOR_LIMITED = ("6qge", "5h9r", "1xbo", "4x5p")
DUPLICATE = ("4erf-reduce",)       # same water trajectory as 4erf


def collect():
    rows = []
    for f in sorted(glob.glob(os.path.join(REPO, "results", "*", "*", "*_entropy_scan.csv"))):
        name = os.path.basename(f).replace("_entropy_scan.csv", "")
        if name in DUPLICATE:
            continue
        d = pd.read_csv(f)
        d = d[d.system == "water"]
        r = {"name": name}
        for kt in KTS:
            w = d[d.E_star == kt].sort_values("pi_min")
            if len(w) < 4:
                r = None
                break
            # log-log slope of cluster count against the mass floor
            r[f"slope{kt:g}"] = float(np.polyfit(np.log(w.pi_min), np.log(w.n_clusters), 1)[0])
            ref = w[np.isclose(w.pi_min, PI_REF)]
            r[f"S{kt:g}"] = float(ref.S.iloc[0])
            r[f"n{kt:g}"] = int(ref.n_clusters.iloc[0])
        if r:
            rows.append(r)
    t = pd.DataFrame(rows).drop_duplicates("name").reset_index(drop=True)
    t["floor_limited"] = t.name.isin(FLOOR_LIMITED)
    return t


def panel_a(ax, t):
    rng = np.random.default_rng(0)
    keep = t[~t.floor_limited]
    for i, kt in enumerate(KTS):
        y = keep[f"slope{kt:g}"].to_numpy()
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(y)), y, s=26, color=COLOURS[kt],
                   alpha=0.70, edgecolor="none", zorder=3)
        m = float(np.median(y))
        ax.plot([i - 0.33, i + 0.33], [m, m], color="k", lw=2.4, zorder=4)
        ax.annotate(f"{m:.2f}", (i + 0.36, m), fontsize=11, va="center", fontweight="bold")
        bad = t[t.floor_limited][f"slope{kt:g}"].to_numpy()
        ax.scatter(np.full(len(bad), i), bad, s=34, facecolor="none", edgecolor="0.35",
                   lw=1.3, zorder=5)
    ax.axhline(-1, color="#c0392b", ls="--", lw=1.4)
    ax.annotate("mass floor sets the clusters", (2.42, -1.0), color="#c0392b", fontsize=10,
                ha="right", va="bottom")
    ax.axhline(0, color="0.45", ls=":", lw=1.2)
    ax.annotate("barriers set the clusters", (2.42, 0.02), color="0.35", fontsize=10,
                ha="right", va="bottom")
    ax.set_xticks(range(len(KTS)))
    ax.set_xticklabels([f"{k:g}" for k in KTS])
    ax.set_xlim(-0.55, 2.62)
    ax.set_xlabel("E*  (k$_B$T)")
    ax.set_ylabel(r"d ln n$_{clusters}$ / d ln $\pi_{min}$")
    ax.set_title("A   is the partition an artefact of the mass floor?", fontsize=12, loc="left")
    ax.grid(alpha=0.25, axis="y")


def panel_b(ax, t):
    keep = t[~t.floor_limited]
    lim = (0, max(keep[[f"S{k:g}" for k in KTS]].to_numpy().max() for _ in [0]) * 1.08)
    ax.plot(lim, lim, color="0.75", lw=1.1, ls="--", zorder=1)
    for kt, mk in ((1.0, "o"), (3.0, "^")):
        rho = spearmanr(keep["S2"], keep[f"S{kt:g}"]).statistic
        ax.scatter(keep["S2"], keep[f"S{kt:g}"], s=38, marker=mk, color=COLOURS[kt],
                   alpha=0.78, edgecolor="none", zorder=3,
                   label=f"E* = {kt:g} k$_B$T    $\\rho$ = {rho:.3f}")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("S$_c$ at E* = 2 k$_B$T  (k$_B$)")
    ax.set_ylabel("S$_c$ at E* = 1 or 3 k$_B$T  (k$_B$)")
    ax.legend(fontsize=10, loc="upper left", frameon=False)
    ax.set_title("B   the values move, the ordering does not", fontsize=12, loc="left")
    ax.grid(alpha=0.25)


def panel_c(ax, t, highlight):
    xs = np.arange(len(KTS))
    for _, r in t.iterrows():
        y = [r[f"n{k:g}"] for k in KTS]
        if r["name"] in highlight:
            continue
        ax.plot(xs, y, color=GREY, lw=0.8, alpha=0.40, zorder=2)
    pal = ("#c0392b", "#2166ac", "#b07aa1", "#1b7837")
    for c, nm in zip(pal, highlight):
        r = t[t.name == nm]
        if not len(r):
            continue
        y = [int(r[f"n{k:g}"].iloc[0]) for k in KTS]
        ax.plot(xs, y, color=c, lw=2.1, marker="o", ms=5, zorder=4, label=f"{nm}  {y[0]}→{y[1]}→{y[2]}")
    ax.set_yscale("log")
    ax.set_ylim(bottom=1.15)          # headroom under the collapse lines for the legend
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{k:g}" for k in KTS])
    ax.set_xlim(-0.12, 2.12)
    ax.set_xlabel("E*  (k$_B$T)")
    ax.set_ylabel("clusters in the water ensemble")
    ax.legend(fontsize=9.5, loc="lower left", frameon=False, title="collapse cases",
              title_fontsize=9.5)
    ax.set_title("C   the price of going further", fontsize=12, loc="left")
    ax.grid(alpha=0.25, which="both")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--highlight", nargs="+", default=["5ov8", "4j7d", "1j17", "4ibb"])
    a = ap.parse_args()
    t = collect()
    os.makedirs(OUT, exist_ok=True)
    t.to_csv(os.path.join(OUT, "cut_resolution_choice.csv"), index=False)

    keep = t[~t.floor_limited]
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.3), layout="constrained")
    panel_a(axes[0], t)
    panel_b(axes[1], t)
    panel_c(axes[2], t, a.highlight)
    fig.suptitle(
        f"Choosing the barrier-cut resolution E*: water ensembles, {len(t)} compounds "
        f"($\\pi_{{min}}$ = 10$^{{-3}}$; {len(t) - len(keep)} floor-limited compounds ringed in A and "
        "excluded from A's medians and from B)\n"
        "E* = 1 is excluded because its clusters track the mass floor, not the barriers; above 2 the choice "
        "does not change how compounds rank against each other, so take the smallest value that clears it",
        fontsize=11.5)
    p = os.path.join(OUT, "cut_resolution_choice.png")
    fig.savefig(p, dpi=150)
    print(f"wrote {p}")
    for kt in KTS:
        print(f"  E* {kt:g}: median slope {keep[f'slope{kt:g}'].median():.3f}, "
              f"median clusters {int(keep[f'n{kt:g}'].median())}")
    for kt in (1.0, 3.0):
        print(f"  rho(S at E*=2, S at E*={kt:g}) = {spearmanr(keep['S2'], keep[f'S{kt:g}']).statistic:.3f}")


if __name__ == "__main__":
    main()