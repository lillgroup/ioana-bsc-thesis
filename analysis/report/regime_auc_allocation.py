"""The AUC-based allocation on its own: every complex ranked by its cluster-match score and coloured by
the regime that score puts it in.

  score   area under the matched-water-population curve / r_max (cluster_match_auc.py): how much of the
          free ensemble has a structural counterpart in the bound one. 1 = all of it.
  regime  lock and key if score >= --lk-min, induced fit if score < --if-max, conformational selection
          in between.
No KL or JS information enters this figure; regime_two_definitions.py compares it with the
population-based allocation.

  python -I regime_auc_allocation.py
    -> results/overview/cluster-match/regime_auc_allocation.png / .csv
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

OUT = "/scicore/home/lill0000/popa0002/thesis/bsc-thesis/results/overview/cluster-match"
REGIMES = {"lock and key": "#2ca25f", "conformational selection": "#3182bd", "induced fit": "#e6550d"}
ORDER = list(REGIMES)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lk-min", type=float, default=0.88)
    ap.add_argument("--if-max", type=float, default=0.80)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    d = pd.read_csv(f"{args.out}/data/cluster_match_all.csv")
    d["regime_auc"] = np.where(d.score >= args.lk_min, ORDER[0],
                               np.where(d.score < args.if_max, ORDER[2], ORDER[1]))
    d = d.sort_values("score", ascending=False).reset_index(drop=True)
    n = d.regime_auc.value_counts()
    for r in ORDER:
        s = d[d.regime_auc == r].score
        print(f"{r:26s} n = {len(s):2d}  score {s.min():.3f} - {s.max():.3f}")
    d.to_csv(f"{args.out}/data/regime_auc_allocation.csv", index=False)

    half = (len(d) + 1) // 2
    lo = 0.615
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 8.4), layout="constrained")
    for ax, part in zip(axes, (d.iloc[:half], d.iloc[half:])):
        y = np.arange(len(part))
        ax.barh(y, part.score, color=[REGIMES[r] for r in part.regime_auc], edgecolor="white",
                lw=0.6, height=0.78, zorder=3)
        for i, r in enumerate(part.itertuples()):
            ax.text(r.score + 0.004, i, f"{r.score:.3f}", va="center", fontsize=8.4, color="0.25")
        for c in (args.if_max, args.lk_min):
            ax.axvline(c, color="0.35", ls="--", lw=1.2, zorder=4)
            ax.text(c, -0.95, f"{c:g}", fontsize=8.8, color="0.3", ha="center", va="bottom")
        ax.set_yticks(y, part.label, fontsize=8.8)
        ax.set_xlim(lo, 1.0)
        ax.set_ylim(len(part) - 0.5, -1.0)
        ax.grid(alpha=0.25, axis="x")
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("cluster-match score (AUC)", fontsize=10)

    fig.legend(handles=[Patch(color=REGIMES[r], label=f"{r}  (n = {int(n[r])})") for r in ORDER],
               loc="outside lower center", ncol=3, frameon=False, fontsize=10.5)
    fig.suptitle("Binding regime allocated from the cluster-match score alone\n"
                 f"lock and key: AUC ≥ {args.lk_min:g}   ·   conformational selection: "
                 f"{args.if_max:g} – {args.lk_min:g}   ·   induced fit: AUC < {args.if_max:g}\n"
                 "AUC = area under the matched-water-population curve / 10 Å, barrier-cut clusters "
                 "(kT_cut 1); 1 = every free conformer has a bound counterpart",
                 fontsize=11, ha="left", x=0.006)
    fig.savefig(f"{args.out}/regime_auc_allocation.png", dpi=150)
    print(f"wrote {args.out}/regime_auc_allocation.png / data/regime_auc_allocation.csv")


if __name__ == "__main__":
    main()
