"""What do the two regime metrics correlate with? Spearman of each ligand descriptor against the
cluster-match score (AUC) and against JS, over the complexes with both.

Descriptors from the water-run ligand SDF (RDKit): size, flexibility, polarity, charge, aromaticity.
Charge is the formal charge of the simulated species; n_torsions / n_clusters come from the
barrier-cut analysis itself rather than from the molecule.

  python -I descriptor_correlations.py -> results/overview/dataset/descriptor_correlations.png / .csv
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy.stats import spearmanr

RDLogger.DisableLog("rdApp.*")
THESIS = "/scicore/home/lill0000/popa0002/thesis"
REPO = f"{THESIS}/bsc-thesis"
WORK = f"{THESIS}/analysis-report"
OV = f"{REPO}/results/overview"
OUT = f"{OV}/dataset"

DESC = {
    "rotatable bonds": lambda m: rdMolDescriptors.CalcNumRotatableBonds(m),
    "heavy atoms": lambda m: m.GetNumHeavyAtoms(),
    "molecular weight": Descriptors.MolWt,
    "formal charge": Chem.GetFormalCharge,
    "|formal charge|": lambda m: abs(Chem.GetFormalCharge(m)),
    "TPSA": rdMolDescriptors.CalcTPSA,
    "H-bond donors": rdMolDescriptors.CalcNumHBD,
    "H-bond acceptors": rdMolDescriptors.CalcNumHBA,
    "rings": rdMolDescriptors.CalcNumRings,
    "aromatic rings": rdMolDescriptors.CalcNumAromaticRings,
    "fraction sp3": rdMolDescriptors.CalcFractionCSP3,
    "cLogP": Descriptors.MolLogP,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    m = pd.read_csv(f"{OV}/cluster-match/data/cluster_match_all.csv")
    j = pd.read_csv(f"{OV}/kl-divergence/data/kl_joint_cut.csv")
    j = j[j.method == "cut"][["ligand", "complex", "JS"]]
    d = m.merge(j, on=["ligand", "complex"])

    rows = []
    for lig, g in d.groupby("ligand"):
        sdf = f"{WORK}/{lig}/water.sdf"
        if not os.path.exists(sdf):
            print(f"  no sdf for {lig}"); continue
        mol = Chem.MolFromMolFile(sdf, removeHs=False, sanitize=True)
        if mol is None:
            mol = Chem.MolFromMolFile(sdf, removeHs=False, sanitize=False)
            if mol is None:
                print(f"  unreadable sdf for {lig}"); continue
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL
                             ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES, catchErrors=True)
        r = {"ligand": lig}
        for k, f in DESC.items():
            try:
                r[k] = float(f(mol))
            except Exception:
                r[k] = np.nan
        # one row per complex, descriptors repeated
        for t in g.itertuples():
            rows.append({**r, "complex": t.complex, "label": t.label, "score": t.score, "JS": t.JS})
    d = pd.DataFrame(rows)
    d.to_csv(f"{args.out}/descriptor_correlations.csv", index=False)
    print(f"n = {len(d)} complexes, {d.ligand.nunique()} ligands")

    res = []
    for k in DESC:
        v = d[k]
        if v.nunique() < 3:
            continue
        rs, ps = spearmanr(v, d.score, nan_policy="omit")
        rj, pj = spearmanr(v, d.JS, nan_policy="omit")
        res.append(dict(descriptor=k, rho_score=rs, p_score=ps, rho_JS=rj, p_JS=pj))
    R = pd.DataFrame(res).sort_values("rho_score")
    print("\nSpearman against the cluster-match score (AUC) and against JS:")
    print(R.round(3).to_string(index=False))
    R.round(4).to_csv(f"{args.out}/descriptor_correlations_spearman.csv", index=False)

    y = np.arange(len(R))
    fig, ax = plt.subplots(figsize=(8.6, 0.42 * len(R) + 2.4), layout="constrained")
    ax.barh(y - 0.2, R.rho_score, height=0.38, color="#4878a8", label="vs cluster-match score (AUC)")
    ax.barh(y + 0.2, R.rho_JS, height=0.38, color="#d08c3c", label="vs JS divergence")
    for i, t in enumerate(R.itertuples()):
        for off, rho, p in ((-0.2, t.rho_score, t.p_score), (0.2, t.rho_JS, t.p_JS)):
            ax.text(rho + (0.015 if rho >= 0 else -0.015), i + off,
                    f"{rho:.2f}" + ("*" if p < 0.05 else ""), va="center",
                    ha="left" if rho >= 0 else "right", fontsize=8.2, color="0.2")
    ax.axvline(0, color="0.3", lw=1)
    ax.set_yticks(y, R.descriptor, fontsize=9.5)
    ax.set_xlim(-0.75, 0.75)
    ax.set_xlabel("Spearman ρ   (* = p < 0.05, uncorrected for multiple testing)", fontsize=10)
    ax.grid(alpha=0.25, axis="x")
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(fontsize=9, loc="lower right")
    ax.set_title("What do the two regime metrics track?\n"
                 f"{len(d)} complexes; ligand descriptors (RDKit) vs the structural-coverage score "
                 "and the population divergence\nJS runs opposite in sign to AUC by construction",
                 fontsize=11)
    fig.savefig(f"{args.out}/descriptor_correlations.png", dpi=150)
    print(f"\nwrote {args.out}/descriptor_correlations.png / .csv")


if __name__ == "__main__":
    main()
