"""The AUC-based allocation on its own: every complex as a dot on the cluster-match axis, over a
background that fades induced fit -> conformational selection -> lock and key.

  score   area under the matched-water-population curve / r_max (cluster_match_auc.py): how much of the
          free ensemble has a structural counterpart in the bound one. 1 = all of it.
  regime  lock and key around score >= --lk-min, induced fit around score < --if-max, conformational
          selection in between. The transitions are drawn as sigmoids of width --blend (as the
          lock and key / conformational selection / induced fit gradient of kl_joint.draw_js_regions),
          because the thresholds are round numbers on a continuum, not natural breaks: each dot is
          tinted by the same blend, so a compound near a boundary is visibly between two regimes.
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
from matplotlib.colors import to_rgb

OV = "/scicore/home/lill0000/popa0002/thesis/bsc-thesis/results/overview"
OUT = f"{OV}/cluster-match"
REGIMES = {"lock and key": "#2ca25f", "conformational selection": "#3182bd", "induced fit": "#e6550d"}
ORDER = list(REGIMES)
LO, HI = 0.615, 1.0


def weights(x, args):
    """Smooth membership of each regime at score x: sigmoids centred on the two thresholds."""
    step = lambda d: 1.0 / (1.0 + np.exp(-d / args.blend))
    w_lk = step(x - args.lk_min)
    w_if = step(args.if_max - x) * (1.0 - w_lk)
    return w_lk, np.clip(1.0 - w_lk - w_if, 0.0, 1.0), w_if


def blend(x, args, alpha=1.0):
    """RGB of the regime mixture at x, washed out towards white by alpha < 1."""
    w = weights(np.asarray(x, float), args)
    rgb = sum(wi[..., None] * np.array(to_rgb(REGIMES[n])) for wi, n in zip(w, ORDER))
    return 1.0 - alpha * (1.0 - rgb)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lk-min", type=float, default=0.88)
    ap.add_argument("--if-max", type=float, default=0.80)
    ap.add_argument("--blend", type=float, default=0.018, help="width of the regime transitions")
    ap.add_argument("--sort-by", default="rot_bonds", choices=("rot_bonds", "heavy_atoms"),
                    help="group the rows by this; heavy atoms is the descriptor that actually "
                         "correlates with the score (Spearman -0.45 vs -0.08 for rotatable bonds)")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    d = pd.read_csv(f"{args.out}/data/cluster_match_all.csv")
    if args.sort_by == "heavy_atoms":
        h = pd.read_csv(f"{OV}/dataset/descriptor_correlations.csv")
        d = d.merge(h[["ligand", "complex", "heavy atoms"]], on=["ligand", "complex"], how="left")
        d["heavy_atoms"] = d["heavy atoms"].astype(int)
    n_per_ligand = d.ligand.value_counts()
    d["label"] = [r.complex.lower() if n_per_ligand[r.ligand] > 1 else r.ligand   # folic acid -> 3ql3, 4lrh
                  for r in d.itertuples()]
    d["regime_auc"] = np.where(d.score >= args.lk_min, ORDER[0],
                               np.where(d.score < args.if_max, ORDER[2], ORDER[1]))
    w_lk, w_cs, w_if = weights(d.score.to_numpy(), args)
    for n, w in zip(("w_lock_and_key", "w_conformational_selection", "w_induced_fit"), (w_lk, w_cs, w_if)):
        d[n] = w.round(3)
    key = args.sort_by
    d = d.sort_values([key, "score"], ascending=[True, False]).reset_index(drop=True)
    n = d.regime_auc.value_counts()
    for r in ORDER:
        s = d[d.regime_auc == r].score
        print(f"{r:26s} n = {len(s):2d}  score {s.min():.3f} - {s.max():.3f}")
    mixed = d[(np.maximum.reduce([d.w_lock_and_key, d.w_conformational_selection, d.w_induced_fit]) < 0.8)]
    print("\nbetween two regimes (no weight above 0.8):\n" + mixed[
        ["label", "score", "w_lock_and_key", "w_conformational_selection", "w_induced_fit"]
    ].to_string(index=False))
    d.to_csv(f"{args.out}/data/regime_auc_allocation.csv", index=False)

    grad = blend(np.linspace(LO, HI, 700), args, alpha=0.26)[None, :, :]
    half = (len(d) + 1) // 2
    fig = plt.figure(figsize=(13.5, 8.8), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[22, 1.5])
    for col, part in enumerate((d.iloc[:half], d.iloc[half:])):
        ax = fig.add_subplot(gs[0, col])
        y = np.arange(len(part))
        ax.imshow(grad, extent=(LO, HI, -1.2, len(part) - 0.4), origin="lower", aspect="auto",
                  interpolation="bilinear", zorder=0)
        ax.hlines(y, LO, part.score, color="0.55", lw=0.7, alpha=0.6, zorder=2)
        ax.scatter(part.score, y, s=115, c=blend(part.score.to_numpy(), args), edgecolor="0.25",
                   lw=0.9, zorder=4)
        for i, r in enumerate(part.itertuples()):
            ax.text(r.score + 0.008, i, f"{r.score:.3f}", va="center", fontsize=8.4, color="0.2")
        for c in (args.if_max, args.lk_min):
            ax.axvline(c, color="0.4", ls=":", lw=1, zorder=1)
            ax.text(c, -1.0, f"{c:g}", fontsize=8.6, color="0.3", ha="center", va="bottom")
        rb = part[key].to_numpy()
        for i in range(1, len(part)):                 # thin rule between groups
            if rb[i] != rb[i - 1]:
                ax.axhline(i - 0.5, color="0.55", lw=0.8, zorder=5)
        for v in np.unique(rb):                       # the value, once per group
            rows = np.flatnonzero(rb == v)
            ax.text(-0.075, rows.mean(), f"{int(v)}", transform=ax.get_yaxis_transform(),
                    fontsize=10, color="0.35", fontweight="bold", ha="center", va="center")
        ax.set_yticks(y, part.label, fontsize=8.8)
        ax.set_xlim(LO, HI)
        ax.set_ylim(len(part) - 0.4, -1.2)
        ax.grid(alpha=0.22, axis="x", zorder=1)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("cluster-match score (AUC)", fontsize=10)
        ax.set_ylabel(key.replace("_", " "), fontsize=10, labelpad=26)

    bar = fig.add_subplot(gs[1, :])
    bar.imshow(blend(np.linspace(LO, HI, 700), args)[None, :, :], extent=(LO, HI, 0, 1),
               origin="lower", aspect="auto", interpolation="bilinear")
    bar.set_xlim(LO, HI)
    bar.set_yticks([])
    bar.set_xticks([args.if_max, args.lk_min], [f"{args.if_max:g}", f"{args.lk_min:g}"], fontsize=9.5)
    for s in bar.spines.values():
        s.set_visible(False)
    for r, x, ha in ((ORDER[2], LO + 0.006, "left"), (ORDER[1], (args.if_max + args.lk_min) / 2, "center"),
                     (ORDER[0], HI - 0.006, "right")):
        bar.text(x, 0.5, f"{r}  (n = {int(n[r])})", color="white", fontsize=10, fontweight="bold",
                 ha=ha, va="center")

    stem = "regime_auc_allocation" + ("" if key == "rot_bonds" else f"_{key}")
    fig.savefig(f"{args.out}/{stem}.png", dpi=150)
    print(f"\nwrote {args.out}/{stem}.png / data/regime_auc_allocation.csv")


if __name__ == "__main__":
    main()
