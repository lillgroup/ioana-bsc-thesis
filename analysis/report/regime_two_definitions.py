"""Two ways of allocating each complex to a binding regime, and how much they agree.

  JS definition   the cross-KL rule already used to colour the JS plots (kl_cross.py regime(),
                  results/overview/kl-divergence/data/kl_cross_cut.csv): induced fit if
                  KL(p||w) >= 3.0 k_B (bound conformer <~ 5 % of water), lock and key if both
                  cross-KL < 1.0 k_B (>~ 37 %), conformational selection otherwise. A statement
                  about how the cluster POPULATIONS are redistributed on binding.
  AUC definition  the cluster-match score (cluster_match_auc.py): the area under the curve of the
                  water population whose nearest complex cluster is within r, over r_max = 10 A.
                  A statement about STRUCTURAL coverage: how much of the free ensemble has a bound
                  counterpart at all. Cut at --lk-min and --if-max.

The two are built from different quantities, so the comparison is a real test of the regime picture
rather than a restatement of it.

  python -I regime_two_definitions.py
    -> results/overview/cluster-match/regime_two_definitions.png / .csv
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

REPO = "/scicore/home/lill0000/popa0002/thesis/bsc-thesis"
OV = f"{REPO}/results/overview"
OUT = f"{OV}/cluster-match"
REGIMES = {"lock and key": "#2ca25f", "conformational selection": "#3182bd", "induced fit": "#e6550d"}
ORDER = list(REGIMES)
SHORT = {"lock and key": "lock\nand key", "conformational selection": "conformational\nselection",
         "induced fit": "induced\nfit"}


def blend(score, lk_min, if_max, width, alpha=1.0):
    """RGB of the regime mixture at a cluster-match score, as regime_auc_allocation: sigmoid
    membership of each regime instead of hard bands, because the thresholds are round numbers on a
    continuum. alpha < 1 washes the colour out towards white."""
    s = np.asarray(score, float)
    step = lambda d: 1.0 / (1.0 + np.exp(-d / width))
    w_lk = step(s - lk_min)
    w_if = step(if_max - s) * (1.0 - w_lk)
    w_cs = np.clip(1.0 - w_lk - w_if, 0.0, 1.0)
    rgb = sum(w[..., None] * np.array(to_rgb(REGIMES[n])) for w, n in zip((w_lk, w_cs, w_if), ORDER))
    return 1.0 - alpha * (1.0 - rgb)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lk-min", type=float, default=0.88, help="AUC at or above this = lock and key")
    ap.add_argument("--if-max", type=float, default=0.80, help="AUC below this = induced fit")
    ap.add_argument("--blend", type=float, default=0.018,
                    help="width of the AUC regime transitions (as regime_auc_allocation)")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()

    m = pd.read_csv(f"{OUT}/data/cluster_match_all.csv")
    k = pd.read_csv(f"{OV}/kl-divergence/data/kl_cross_cut.csv")
    k = k[k.method == "cut"][["ligand", "complex", "regime", "KL_p_w_waterdef", "KL_w_p_complexdef"]]
    j = pd.read_csv(f"{OV}/kl-divergence/data/kl_joint_cut.csv")
    j = j[j.method == "cut"][["ligand", "complex", "JS", "JS_se"]]
    d = m.merge(k, on=["ligand", "complex"]).merge(j, on=["ligand", "complex"])
    d = d.rename(columns={"regime": "regime_js"})
    d["regime_auc"] = np.where(d.score >= args.lk_min, ORDER[0],
                               np.where(d.score < args.if_max, ORDER[2], ORDER[1]))
    d["agree"] = d.regime_js == d.regime_auc
    rho, p = spearmanr(d.score, d.JS)
    C = pd.crosstab(d.regime_js, d.regime_auc).reindex(index=ORDER, columns=ORDER).fillna(0).astype(int)
    print(f"n = {len(d)} | agreement {100 * d.agree.mean():.0f} % ({d.agree.sum()}/{len(d)}) | "
          f"Spearman(AUC, JS) = {rho:.2f} (p = {p:.1g})")
    print("\nrows = JS definition, cols = AUC definition\n" + C.to_string())
    print("\ndisagreements:\n" + d[~d.agree].sort_values("score", ascending=False)[
        ["label", "score", "JS", "regime_js", "regime_auc"]].round(3).to_string(index=False))
    d.sort_values("score", ascending=False).to_csv(f"{args.out}/data/regime_two_definitions.csv", index=False)

    fig = plt.figure(figsize=(15.5, 8.2), layout="constrained")
    gs = fig.add_gridspec(1, 2, width_ratios=[2.45, 1.0])
    ax = fig.add_subplot(gs[0, 0])

    # the AUC definition as a vertical gradient, not three hard bands
    lo, hi = 0.615, 0.985
    grad = blend(np.linspace(lo, hi, 600), args.lk_min, args.if_max, args.blend, alpha=0.26)[:, None, :]
    ax.imshow(grad, extent=(-0.02, 0.72, lo, hi), origin="lower", aspect="auto",
              interpolation="bilinear", zorder=0)
    for r, y in zip(ORDER, ((args.lk_min + hi) / 2, (args.if_max + args.lk_min) / 2,
                            (lo + args.if_max) / 2)):
        ax.text(0.012, y, SHORT[r].replace("\n", " "), transform=ax.get_yaxis_transform(),
                color=REGIMES[r], fontsize=9.5, fontweight="bold", alpha=0.9, va="center", ha="left")
    for y in (args.lk_min, args.if_max):
        ax.axhline(y, color="0.45", ls=":", lw=1, zorder=1)
        ax.text(0.998, y, f"AUC {y:g}", transform=ax.get_yaxis_transform(), fontsize=8.5,
                color="0.35", ha="right", va="bottom")

    for r in ORDER:
        s = d[d.regime_js == r]
        for mk, sub, lw in (("o", s[s.agree], 0.8), ("X", s[~s.agree], 1.4)):
            if len(sub):
                ax.scatter(sub.JS, sub.score, s=120 if mk == "X" else 85, marker=mk, color=REGIMES[r],
                           edgecolor="white" if mk == "o" else "0.15", lw=lw, zorder=4, alpha=0.95)
    for t in d[~d.agree].itertuples():                      # label only the compounds that disagree
        ax.annotate(t.label, (t.JS, t.score), textcoords="offset points", xytext=(7, -3),
                    fontsize=8.2, color="0.2", zorder=5)
    ax.set_xlabel("JS($\\pi^{water}$, $\\pi^{protein}$) (k$_B$)  —  0 = same ensemble, ln 2 = no cluster shared",
                  fontsize=10)
    ax.set_ylabel("cluster-match score (AUC): free population with a bound counterpart", fontsize=10)
    ax.set_ylim(lo, hi)
    ax.set_xlim(-0.02, 0.72)
    ax.grid(alpha=0.25)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=9, mfc=REGIMES[r], mec="white", label=r)
                       for r in ORDER]
              + [Line2D([], [], ls="", marker="o", ms=9, mfc="0.6", mec="white", label="the two agree"),
                 Line2D([], [], ls="", marker="X", ms=11, mfc="0.6", mec="0.15", label="they disagree")],
              loc="lower left", fontsize=9,
              title="marker colour = JS definition;  background = AUC definition",
              title_fontsize=9, framealpha=0.92)

    cax = fig.add_subplot(gs[0, 1])
    M = C.to_numpy()
    cax.imshow(np.where(np.eye(3, dtype=bool), M, np.nan), cmap="Greens", vmin=0, vmax=M.max() * 1.5)
    cax.imshow(np.where(np.eye(3, dtype=bool), np.nan, M), cmap="Oranges", vmin=0, vmax=M.max() * 1.5)
    for i in range(3):
        for j_ in range(3):
            cax.text(j_, i, M[i, j_], ha="center", va="center", fontsize=19,
                     fontweight="bold" if i == j_ else "normal", color="0.1")
    cax.set_xticks(range(3), [SHORT[r] for r in ORDER], fontsize=9)
    cax.set_yticks(range(3), [SHORT[r] for r in ORDER], fontsize=9)
    for i, r in enumerate(ORDER):
        cax.get_xticklabels()[i].set_color(REGIMES[r])
        cax.get_yticklabels()[i].set_color(REGIMES[r])
    cax.set_xlabel("AUC definition", fontsize=10.5, fontweight="bold")
    cax.set_ylabel("JS definition", fontsize=10.5, fontweight="bold")
    cax.xaxis.set_label_position("top")
    cax.xaxis.tick_top()
    cax.tick_params(length=0)
    for s in cax.spines.values():
        s.set_visible(False)
    cax.set_title(f"\nagreement {100 * d.agree.mean():.0f} %  ({d.agree.sum()}/{len(d)} complexes)\n"
                  f"green diagonal = same call", fontsize=10.5, pad=14)

    fig.suptitle("Two independent ways to allocate a complex to a binding regime, compared\n"
                 "JS definition: how the cluster populations are redistributed (cross-KL, kl_cross.py)   ·   "
                 "AUC definition: how much of the free ensemble is structurally covered by the bound one\n"
                 f"barrier-cut clusters (kT_cut 1); the two quantities are independent and correlate at "
                 f"Spearman = {rho:.2f}", fontsize=11, ha="left", x=0.006)
    fig.savefig(f"{args.out}/regime_two_definitions.png", dpi=150)
    print(f"\nwrote {args.out}/regime_two_definitions.png / data/regime_two_definitions.csv")


if __name__ == "__main__":
    main()
