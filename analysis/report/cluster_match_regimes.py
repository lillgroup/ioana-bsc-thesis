"""The cluster-match score of every compound, coloured by the binding regime the KL analysis assigns it
(kl_cross.py REGIMES: lock and key / conformational selection / induced fit).

  score   area under the matched-water-population curve / r_max (cluster_match_auc.py): how much of the
          free ensemble has a counterpart in the bound one. 1 = every free conformer is also a bound one.
  regime  from the two cross-KL of the barrier-cut clusters (kl_cross.py, results/overview/kl-divergence/
          data/kl_cross_cut.csv): induced fit if KL(p||w) >= 0.64, lock and key if both KL < 0.38,
          conformational selection otherwise.
The two are built from different quantities -- a structural RMSD match vs a population divergence --
so their agreement is a check, not a tautology: the less the protein has to reshape the ligand, the
more of the free ensemble already looks bound.

  python -I cluster_match_regimes.py   -> results/overview/cluster-match/cluster_match_regimes.png / .csv
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy.stats import spearmanr

REPO = "/scicore/home/lill0000/popa0002/thesis/bsc-thesis"
OUT = f"{REPO}/results/overview/cluster-match"
KL = f"{REPO}/results/overview/kl-divergence/data/kl_cross_cut.csv"
REGIMES = {"lock and key": "#2ca25f", "conformational selection": "#3182bd", "induced fit": "#e6550d"}
ORDER = list(REGIMES)


def load():
    m = pd.read_csv(f"{OUT}/data/cluster_match_all.csv")
    k = pd.read_csv(KL)
    k = k[k.method == "cut"][["ligand", "complex", "regime", "KL_p_w_waterdef", "KL_w_p_complexdef"]]
    d = m.merge(k, on=["ligand", "complex"], how="left")
    if d.regime.isna().any():
        print("no regime for:", ", ".join(d[d.regime.isna()].label))
        d = d[d.regime.notna()]
    return d.sort_values("score", ascending=False).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()
    d = load()
    d.to_csv(f"{args.out}/data/cluster_match_regimes.csv", index=False)
    rho, p = spearmanr(d.score, d.KL_p_w_waterdef)
    stat = d.groupby("regime").score.agg(["count", "mean"]).reindex(ORDER)
    for r in ORDER:
        print(f"{r:26s} n = {stat.loc[r, 'count']:2.0f}  mean score {stat.loc[r, 'mean']:.3f}")
    print(f"spearman(score, KL(p||w)) = {rho:.2f}  (p = {p:.1g})")

    half = (len(d) + 1) // 2
    lo = max(0.55, float(d.score.min()) - 0.04)
    fig = plt.figure(figsize=(13.5, 9.6), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[7.0, 1.25], hspace=0.06)
    cols = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
    for ax, part in zip(cols, (d.iloc[:half], d.iloc[half:])):
        y = np.arange(len(part))
        ax.barh(y, part.score, color=[REGIMES[r] for r in part.regime], edgecolor="white", lw=0.6, height=0.78)
        for i, r in enumerate(part.itertuples()):
            ax.text(r.score + 0.004, i, f"{r.score:.3f}", va="center", fontsize=8.2, color="0.25")
            ax.text(lo + 0.008, i, f"{int(r.rot_bonds)}", va="center", fontsize=7.2, color="white", alpha=0.85)
        ax.set_yticks(y, part.label, fontsize=8.6)
        ax.invert_yaxis()
        ax.set_xlim(lo, 1.0)
        ax.set_ylim(len(part) - 0.5, -0.5)
        ax.grid(alpha=0.25, axis="x")
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", length=0)
    cols[0].text(lo + 0.008, -1.1, "white number = rotatable bonds", fontsize=7.5, color="0.45", va="center")

    strip = fig.add_subplot(gs[1, :])
    rng = np.random.default_rng(1)
    for i, r in enumerate(ORDER):
        s = d[d.regime == r].score.to_numpy()
        strip.scatter(s, i + rng.uniform(-0.17, 0.17, len(s)), s=42, color=REGIMES[r], alpha=0.75,
                      edgecolor="white", lw=0.7, zorder=3)
        strip.plot([s.mean()] * 2, [i - 0.34, i + 0.34], color=REGIMES[r], lw=3, zorder=4)
        strip.text(s.mean(), i - 0.46, f"mean {s.mean():.3f}", color=REGIMES[r], fontsize=8.5,
                   ha="center", va="bottom", fontweight="bold")
    strip.set_yticks(range(len(ORDER)), [f"{r}\n(n = {int(stat.loc[r, 'count'])})" for r in ORDER], fontsize=9)
    strip.invert_yaxis()
    strip.set_xlim(lo, 1.0)
    strip.set_ylim(len(ORDER) - 0.45, -0.75)
    strip.grid(alpha=0.25, axis="x")
    strip.set_axisbelow(True)
    for s in ("top", "right", "left"):
        strip.spines[s].set_visible(False)
    strip.tick_params(axis="y", length=0)
    strip.set_xlabel("cluster-match score = area under the matched-water-population curve / 10 Å\n"
                     "(1 = every conformer of the free ligand has a counterpart in the bound ensemble)",
                     fontsize=9.5)

    fig.legend(handles=[Patch(color=REGIMES[r], label=r) for r in ORDER], loc="outside upper right",
               ncol=3, frameon=False, fontsize=10)
    fig.suptitle("How much of the free ligand's ensemble is already bound-like, by binding regime\n"
                 "barrier-cut clusters (kT_cut 1), all of them; regime from the cross-KL of the same "
                 f"clusters (kl_cross.py)\nthe two measure different things and agree: "
                 f"Spearman(score, KL(p‖w)) = {rho:.2f}", fontsize=11, ha="left", x=0.01)
    fig.savefig(f"{args.out}/cluster_match_regimes.png", dpi=150)
    print(f"wrote {args.out}/cluster_match_regimes.png / data/cluster_match_regimes.csv")


if __name__ == "__main__":
    main()
