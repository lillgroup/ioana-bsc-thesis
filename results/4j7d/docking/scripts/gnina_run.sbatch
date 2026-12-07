#!/bin/bash
#SBATCH --job-name=gnina4j7d
#SBATCH --partition=rtx4090
#SBATCH --qos=rtx4090-30min
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=%x-%j.out
#
# READ-ONLY: scores 302 already-written pose files with GNINA and writes
#   ~/scoring_4j7d/gnina.csv          one row per pose
#   ~/scoring_4j7d/central_*.gnina.txt  full output for the 2 representatives
# It deletes nothing and touches no trajectory.

set -u
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
export LD_LIBRARY_PATH=$MAMBA_ROOT_PREFIX/envs/gnina-cu12/lib:${LD_LIBRARY_PATH:-}
PY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python
GNINA=$HOME/software/gnina/gnina
W=$HOME/scoring_4j7d
cd $W

echo "host=$(hostname)  gpu=${CUDA_VISIBLE_DEVICES:-none}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>&1 | head -2
$GNINA --version 2>&1 | head -3

run_g () {   # $1 = tag
  $GNINA -r "frames/rec_$1.pdb" -l "frames/lig_$1.sdf" \
         --score_only --cnn_scoring rescore --seed 0 --cpu 8 2>&1
}

echo ""
echo "#############################################################"
echo "# FULL OUTPUT, THE TWO REPRESENTATIVE POSES"
echo "#############################################################"
for t in $(ls frames/lig_*_central_*.sdf | sed 's#frames/lig_##; s#\.sdf##'); do
  echo ""; echo "--------- $t ---------"
  run_g "$t" | tee "central_$t.gnina.txt"
done

echo ""
echo "#############################################################"
echo "# ENSEMBLE"
echo "#############################################################"
: > gnina.csv
echo "cluster,kind,frame,affinity,cnnscore,cnnaffinity,cnnvar" >> gnina.csv
i=0
for f in frames/lig_*.sdf; do
  tag=$(basename "$f" .sdf); tag=${tag#lig_}
  cl=${tag%%_*}; rest=${tag#*_}; kind=${rest%%_*}; fr=${rest##*_}
  out=$(run_g "$tag")
  aff=$(echo "$out" | awk '/^Affinity:/{print $2}'    | head -1)
  cs=$( echo "$out" | awk '/^CNNscore:/{print $2}'    | head -1)
  ca=$( echo "$out" | awk '/^CNNaffinity:/{print $2}' | head -1)
  cv=$( echo "$out" | awk '/^CNNvariance:/{print $2}' | head -1)
  echo "$cl,$kind,$fr,${aff:-NA},${cs:-NA},${ca:-NA},${cv:-NA}" >> gnina.csv
  i=$((i+1)); [ $((i % 50)) -eq 0 ] && echo "  ... $i / 302"
done
echo "rows: $(wc -l < gnina.csv)"

$PY -I - <<'PY'
import pandas as pd, numpy as np, os
from scipy import stats
d = pd.read_csv(os.path.expanduser("~/scoring_4j7d/gnina.csv"))
for c in ("affinity", "cnnscore", "cnnaffinity", "cnnvar"):
    d[c] = pd.to_numeric(d[c], errors="coerce")
print("\nparsed", len(d), "rows; NA affinity:", int(d.affinity.isna().sum()))
cen = d[d.kind == "central"].set_index("cluster")
e = d[d.kind == "ens"]
for col, desc, hi in (
        ("affinity",    "GNINA empirical affinity (kcal/mol, LOWER = better)", False),
        ("cnnaffinity", "GNINA CNNaffinity (pK units, HIGHER = better)",       True),
        ("cnnscore",    "GNINA CNNscore (pose quality 0-1, HIGHER = better)",  True)):
    print("\n" + "=" * 78); print(f" {desc}"); print("=" * 78)
    for c in ("A", "B"):
        g = e[e.cluster == c][col].dropna()
        cv = cen[col].get(c, float("nan"))
        print(f"   state {c}:  central {cv:8.3f}  |  ensemble {g.mean():8.3f}"
              f" +/- {g.std():6.3f} (n={len(g)})  median {g.median():8.3f}")
    a = e[e.cluster == "A"][col].dropna(); b = e[e.cluster == "B"][col].dropna()
    dlt = b.mean() - a.mean()
    win = "B" if ((dlt > 0) == hi) else "A"
    print(f"   delta(B - A) = {dlt:+.3f}   ->  {win} scores better")
    print(f"   Mann-Whitney p = {stats.mannwhitneyu(a, b).pvalue:.2e}")

print("\n" + "=" * 78)
print(" CNNaffinity as a free energy   (dG = -1.364 x pK, 298 K)")
print("=" * 78)
a = e[e.cluster == "A"].cnnaffinity.dropna(); b = e[e.cluster == "B"].cnnaffinity.dropna()
for c, g in (("A", a), ("B", b)):
    print(f"   state {c}: {-1.364*g.mean():7.2f} +/- {1.364*g.std():.2f} kcal/mol")
print(f"   delta(B - A) = {-1.364*(b.mean()-a.mean()):+.2f} kcal/mol")
print("   MD populations (71.8 / 12.5 %) give dG(B - A) = +1.04 kcal/mol")
PY
echo DONE_GNINA
