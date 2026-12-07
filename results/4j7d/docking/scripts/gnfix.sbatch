#!/bin/bash
#SBATCH --job-name=gnfix4j7d
#SBATCH --partition=rtx4090
#SBATCH --qos=rtx4090-30min
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --output=%x-%j.out
#
# READ-ONLY. Scores all 302 ligand conformers against ONE FIXED receptor,
# once with the state-A receptor and once with the state-B receptor.
# Writes ~/scoring_4j7d/fixedrec/{fixedA,fixedB}.txt and gnina_fixed.csv

set -u
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
export LD_LIBRARY_PATH=$MAMBA_ROOT_PREFIX/envs/gnina-cu12/lib:${LD_LIBRARY_PATH:-}
PY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python
GNINA=$HOME/software/gnina/gnina
W=$HOME/scoring_4j7d/fixedrec
cd $W
echo "host=$(hostname) gpu=${CUDA_VISIBLE_DEVICES:-none}"

for R in A B; do
  echo "=== scoring 302 ligand poses against the fixed state-$R receptor ==="
  /usr/bin/time -f "  elapsed %E" \
  $GNINA -r "rec_fixed_$R.pdb" -l ligands_all.sdf \
         --score_only --cnn_scoring rescore --seed 0 --cpu 8 > "fixed$R.txt" 2>&1
  echo "  lines: $(wc -l < fixed$R.txt)   affinities: $(grep -c '^Affinity:' fixed$R.txt)"
done

$PY -I - <<'PY'
import re, os, pandas as pd, numpy as np
from scipy import stats
W = os.path.expanduser("~/scoring_4j7d/fixedrec")

def parse(path):
    rows, cur = [], {}
    for ln in open(path, errors="ignore"):
        ln = ln.strip()
        m = re.match(r"^Affinity:\s*([-\d.]+)", ln)
        if m: cur = {"affinity": float(m.group(1))}; continue
        for key, tag in (("CNNscore", "cnnscore"), ("CNNaffinity", "cnnaffinity"),
                         ("CNNvariance", "cnnvar"),
                         ("Intramolecular energy", "intra")):
            m = re.match(rf"^{key}:\s*([-\d.]+)", ln)
            if m: cur[tag] = float(m.group(1))
        m = re.match(r"^##\s+(\S+)\s+(.*)$", ln)
        if m and m.group(1) != "Name" and cur:
            vals = m.group(2).split()
            try: vals = [float(v) for v in vals]
            except ValueError: vals = []
            cur["name"] = m.group(1)
            for k, v in zip(("gauss1", "gauss2", "repulsion", "hydrophobic",
                             "hbond", "num_tors_div"), vals):
                cur[k] = v
            rows.append(cur); cur = {}
    return pd.DataFrame(rows)

out = {}
for R in ("A", "B"):
    d = parse(f"{W}/fixed{R}.txt")
    if d.empty:
        print(f"receptor {R}: PARSE FAILED"); continue
    d["cluster"] = d.name.str.split("_").str[0]
    d["kind"] = d.name.str.split("_").str[1]
    out[R] = d
    print(f"receptor {R}: parsed {len(d)} poses")

W_VINA = dict(gauss1=-0.035579, gauss2=-0.005156, repulsion=0.840245,
              hydrophobic=-0.035069, hbond=-0.587439)

for R, d in out.items():
    e = d[d.kind == "ens"]
    cen = d[d.kind == "central"].set_index("cluster")
    print("\n" + "=" * 80)
    print(f" FIXED STATE-{R} RECEPTOR  -- all 302 ligand conformers, same protein")
    print("=" * 80)
    for col, desc, hi in (("affinity", "empirical affinity (kcal/mol, lower better)", False),
                          ("cnnaffinity", "CNNaffinity (pK, higher better)", True),
                          ("cnnscore", "CNNscore (0-1, higher better)", True)):
        print(f"\n  {desc}")
        for c in ("A", "B"):
            g = e[e.cluster == c][col].dropna()
            print(f"     ligand state {c}: central {cen[col].get(c, np.nan):8.3f}"
                  f"  |  ensemble {g.mean():8.3f} +/- {g.std():5.3f} (n={len(g)})")
        a = e[e.cluster == "A"][col].dropna(); b = e[e.cluster == "B"][col].dropna()
        dl = b.mean() - a.mean()
        print(f"     delta(B - A) = {dl:+.3f}  -> "
              f"{'B' if ((dl>0)==hi) else 'A'} better,  p = "
              f"{stats.mannwhitneyu(a, b).pvalue:.2e}")
    # term decomposition
    print("\n  term decomposition of delta(B - A), Vina weights applied:")
    tot = 0.0
    for k, w in W_VINA.items():
        a = e[e.cluster == "A"][k].mean(); b = e[e.cluster == "B"][k].mean()
        contrib = w * (b - a); tot += contrib
        print(f"     {k:12s} raw A {a:9.3f}  B {b:9.3f}   weighted d = {contrib:+7.3f}")
    print(f"     {'SUM':12s} {'':31s} weighted d = {tot:+7.3f}")

if len(out) == 2:
    print("\n" + "=" * 80)
    print(" HOW MUCH OF THE EFFECT IS THE RECEPTOR, NOT THE LIGAND?")
    print("=" * 80)
    for c in ("A", "B"):
        for R in ("A", "B"):
            g = out[R]
            g = g[(g.kind == "ens") & (g.cluster == c)].affinity.dropna()
            print(f"   ligand state {c} in receptor {R}: {g.mean():7.3f} +/- {g.std():.3f}")
    print("\n   (ligand A in rec A) vs (ligand B in rec B) is the physical pairing;")
    print("   the cross terms isolate the receptor's own contribution.")

pd.concat([d.assign(receptor=R) for R, d in out.items()]).to_csv(
    f"{W}/gnina_fixed.csv", index=False)
print("\nwrote gnina_fixed.csv")
PY
echo DONE_FIXED
