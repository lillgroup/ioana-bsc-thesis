"""The JS-halves plane with just three ligands on it, one per binding regime: the teaching version of
results/overview/kl-divergence/js_joint_halves_cut_regions.png.

  x = KL(pi_water || m), y = KL(pi_protein || m), m = (pi_water + pi_protein) / 2, in k_B. These are
  the two TERMS of the Jensen-Shannon divergence, not JS itself: JS = (x + y) / 2, so a point's JS is
  its distance along the diagonal and lines of constant JS run perpendicular to it.
  0 = the free and bound ensembles fill the clusters identically, ln 2 = they share no cluster.
  y alone is the half that says how much of the BOUND conformer is missing from water, so the regime
  boundaries are horizontal-ish: induced fit above fit, lock and key below lk on both axes.

Two versions are written: --style plain (white background, threshold lines only) and --style gradient
(the regimes fading into each other, as kl_joint.draw_js_regions).

  python -I js_three_examples.py --lk 4j7d --cs 4kn0 --if 4ase
    -> results/overview/kl-divergence/js_three_examples.png / _gradient.png
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

DATA = "/scicore/home/lill0000/popa0002/thesis/bsc-thesis/results/overview/kl-divergence"
REGIMES = {"lock and key": "#2ca25f", "conformational selection": "#3182bd", "induced fit": "#e6550d"}
ORDER = list(REGIMES)
LN2 = float(np.log(2))


def shade(X, Y, lk, fit, blend, alpha=0.26):
    step = lambda d: 1.0 / (1.0 + np.exp(-d / blend))
    w_if = step(Y - fit)
    w_lk = step(lk - np.maximum(X, Y)) * (1.0 - w_if)
    w_cs = np.clip(1.0 - w_if - w_lk, 0.0, 1.0)
    rgb = sum(w[..., None] * np.array(to_rgb(REGIMES[n]))
              for w, n in ((w_lk, ORDER[0]), (w_cs, ORDER[1]), (w_if, ORDER[2])))
    return 1.0 - alpha * (1.0 - rgb)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lk", default="4j7d")
    ap.add_argument("--cs", default="4kn0")
    ap.add_argument("--if", dest="fit", default="4ase")
    ap.add_argument("--lock-key-max", type=float, default=0.38)
    ap.add_argument("--induced-fit-min", type=float, default=0.64)
    ap.add_argument("--blend", type=float, default=0.045)
    ap.add_argument("--out", default=DATA)
    args = ap.parse_args()

    d = pd.read_csv(f"{DATA}/data/kl_joint_cut.csv")
    d = d[d.method == "cut"]
    pts = []
    for name, regime in ((args.lk, ORDER[0]), (args.cs, ORDER[1]), (args.fit, ORDER[2])):
        row = d[d.ligand == name]
        if row.empty:
            raise SystemExit(f"no JS data for {name}")
        r = row.iloc[0]
        pts.append((name, r["complex"], float(r.JS_w_m), float(r.JS_p_m),
                    float(r.JS_w_m_se), float(r.JS_p_m_se), float(r.JS), regime))
        print(f"{regime:26s} {name:11s} {r['complex']:6s} x = {r.JS_w_m:.3f}  y = {r.JS_p_m:.3f}  JS = {r.JS:.3f}")

    top = LN2 * 1.04
    for style in ("plain", "gradient"):
        fig, ax = plt.subplots(figsize=(7.4, 7.0), layout="constrained")
        if style == "gradient":
            g = np.linspace(-0.03 * top, top, 600)
            ax.imshow(shade(*np.meshgrid(g, g), args.lock_key_max, args.induced_fit_min, args.blend),
                      extent=(g[0], g[-1], g[0], g[-1]), origin="lower", aspect="auto",
                      interpolation="bilinear", zorder=0)
        ax.plot([0, top], [0, top], ls="--", color="0.75", lw=1, zorder=1)
        if style == "gradient":          # the plain version shows the points before any boundary
            ax.axhline(args.induced_fit_min, color="0.45", ls=":", lw=1.1, zorder=1)
            ax.plot([0, args.lock_key_max, args.lock_key_max],
                    [args.lock_key_max, args.lock_key_max, 0], color="0.45", ls=":", lw=1.1, zorder=1)
        ax.axhline(LN2, color="0.3", ls=(0, (1, 3)), lw=1, zorder=1)
        ax.text(top, LN2, "ln 2: no cluster shared ", fontsize=8.5, color="0.35", ha="right", va="bottom")

        for name, cx, x, y, xe, ye, js, regime in pts:
            col = REGIMES[regime]
            ax.errorbar(x, y, xerr=xe, yerr=ye, fmt="o", ms=15, color=col, ecolor="0.35",
                        elinewidth=1.1, capsize=3, mec="white", mew=1.6, zorder=5)
            ax.annotate(name, xy=(x, y), xytext=(15, -4), textcoords="offset points", fontsize=13,
                        color=col, fontweight="bold", va="center")
        if style == "gradient":
            for r, (tx, ty, ha, va) in zip(ORDER, ((0.02, 0.355, "left", "top"),
                                                   (0.66, 0.40, "right", "center"),
                                                   (0.66, 0.665, "right", "bottom"))):
                ax.text(tx, ty, r, color=REGIMES[r], fontsize=11, fontweight="bold", alpha=0.65,
                        ha=ha, va=va)
        ax.set_xlim(-0.02, top)
        ax.set_ylim(-0.02, top)
        ax.set_xlabel("KL($\\pi^{water}\\,\\|\\,m$)   (k$_B$),   m = ($\\pi^{water}$ + $\\pi^{protein}$)/2",
                      fontsize=11)
        ax.set_ylabel("KL($\\pi^{protein}\\,\\|\\,m$)   (k$_B$)\n"
                      "how much of the bound conformer is missing from water", fontsize=11)
        ax.grid(alpha=0.25, zorder=1)
        ax.set_axisbelow(True)
        ax.set_title("Three ligands on the Jensen-Shannon plane\n"
                     "the two KL terms of JS = [KL($\\pi^w\\|m$) + KL($\\pi^p\\|m$)]/2, joint "
                     "barrier-cut clustering; bars = block SE"
                     + (f"\ndotted lines: lock and key below {args.lock_key_max:g} on both axes, "
                        f"induced fit above {args.induced_fit_min:g}" if style == "gradient" else ""),
                     fontsize=10)
        suffix = "" if style == "plain" else "_gradient"
        p = f"{args.out}/js_three_examples{suffix}.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        print(f"wrote {p}")


if __name__ == "__main__":
    main()
