set -u
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
PY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python
OB=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/obabel
VINA=$MAMBA_ROOT_PREFIX/envs/dock-env/bin/vina
W=$HOME/scoring_4j7d
rm -rf $W; mkdir -p $W/frames
cd $W

# ---- 1. dump frames: central A, central B, and N random per cluster --------
NENS=${NENS:-150}
$PY -I - "$NENS" <<'PY'
import sys, numpy as np, pandas as pd, mdtraj as md, json, os
NENS = int(sys.argv[1])
RUN = "/scicore/home/lill0000/popa0002/thesis/REST2-complex-xtalwater/4j7d"
CUT = "/scicore/home/lill0000/popa0002/thesis/analysis-report/4j7d/4J7D-cut"
W   = os.path.expanduser("~/scoring_4j7d/frames")

lab = pd.read_csv(f"{CUT}/labels.csv").cluster.to_numpy()
g = pd.read_csv(f"{CUT}/groups.csv")
print(g.to_string(), flush=True)
cen = {r.cluster: int(r.central_frame) for _, r in g.iterrows()}

t = md.load(f"{RUN}/REST2-run1/solute_state0_prod1.nc",
            top=f"{RUN}/build/built.solute.pdb")
top = t.top
lig = top.select("resname I31")
prot = top.select("protein")
print(f"{t.n_frames} frames | receptor {len(prot)} atoms | ligand {len(lig)} atoms",
      flush=True)

jobs = []
rng = np.random.default_rng(0)
for c in ("A", "B"):
    f = np.flatnonzero(lab == c)
    picks = [("central", cen[c])] + [
        ("ens", int(i)) for i in np.sort(rng.choice(f, min(NENS, len(f)), replace=False))]
    for kind, fr in picks:
        tag = f"{c}_{kind}_{fr}"
        t[fr].atom_slice(prot).save_pdb(f"{W}/rec_{tag}.pdb")
        t[fr].atom_slice(lig).save_pdb(f"{W}/lig_{tag}.pdb")
        jobs.append(dict(cluster=c, kind=kind, frame=fr, tag=tag))
json.dump(jobs, open(f"{W}/../jobs.json", "w"))
print(f"wrote {len(jobs)} receptor/ligand pairs", flush=True)
PY

# ---- 2. convert to pdbqt ----------------------------------------------------
echo "=== converting to pdbqt ==="
n=0
for f in frames/rec_*.pdb; do
  b=$(basename "$f" .pdb)
  $OB "$f" -O "frames/$b.pdbqt" -xr >/dev/null 2>&1
  n=$((n+1))
done
for f in frames/lig_*.pdb; do
  b=$(basename "$f" .pdb)
  $OB "$f" -O "frames/$b.pdbqt" --partialcharge gasteiger >/dev/null 2>&1
done
echo "converted $n receptors"
echo "--- ligand pdbqt atom types (central A) ---"
CA=$(ls frames/lig_A_central_*.pdbqt | head -1)
awk '/^ATOM|^HETATM/{print $NF}' "$CA" | sort | uniq -c | sort -rn
echo "--- receptor pdbqt atom types (central A) ---"
RA=$(ls frames/rec_A_central_*.pdbqt | head -1)
awk '/^ATOM|^HETATM/{print $NF}' "$RA" | sort | uniq -c | sort -rn
echo "--- rotatable bonds in ligand pdbqt ---"
grep -c '^BRANCH' "$CA"

# ---- 3. score ---------------------------------------------------------------
score_one () {   # $1 = tag, $2 = scoring function
  $VINA --receptor "frames/rec_$1.pdbqt" --ligand "frames/lig_$1.pdbqt" \
        --scoring "$2" --score_only 2>&1
}

echo ""
echo "============================================================="
echo " THE TWO CENTRAL (REPRESENTATIVE) STRUCTURES - FULL BREAKDOWN"
echo "============================================================="
for tag in $(ls frames/lig_*_central_*.pdbqt | sed 's#frames/lig_##; s#\.pdbqt##'); do
  for sf in vina vinardo; do
    echo ""
    echo "----- $tag   [$sf] -----"
    score_one "$tag" "$sf" | grep -vE '^#|^$|^Scoring function|^Rigid receptor|^Ligand:|^Computing|^Reading|^Performing|^WARNING: Could not find'
  done
done

# ---- 4. ensemble ------------------------------------------------------------
echo ""
echo "============================================================="
echo " ENSEMBLE SCORES  (every sampled frame, both functions)"
echo "============================================================="
: > ens.csv
echo "cluster,kind,frame,sf,total,gauss1,gauss2,repulsion,hydrophobic,hbond" >> ens.csv
for f in frames/lig_*.pdbqt; do
  tag=$(basename "$f" .pdbqt); tag=${tag#lig_}
  cl=${tag%%_*}; rest=${tag#*_}; kind=${rest%%_*}; fr=${rest##*_}
  for sf in vina vinardo; do
    out=$(score_one "$tag" "$sf")
    tot=$(echo "$out" | awk '/Estimated Free Energy of Binding/{print $(NF-1)}' | head -1)
    g1=$(echo  "$out" | awk '/gauss 1/{print $NF}' | head -1)
    g2=$(echo  "$out" | awk '/gauss 2/{print $NF}' | head -1)
    rp=$(echo  "$out" | awk '/repulsion/{print $NF}' | head -1)
    hp=$(echo  "$out" | awk '/hydrophobic/{print $NF}' | head -1)
    hb=$(echo  "$out" | awk '/[Hh]ydrogen/{print $NF}' | head -1)
    echo "$cl,$kind,$fr,$sf,${tot:-NA},${g1:-NA},${g2:-NA},${rp:-NA},${hp:-NA},${hb:-NA}" >> ens.csv
  done
done
wc -l ens.csv

$PY -I - <<'PY'
import pandas as pd, numpy as np, os
d = pd.read_csv(os.path.expanduser("~/scoring_4j7d/ens.csv"))
d = d.apply(pd.to_numeric, errors="ignore")
print("\nrows:", len(d), " NA totals:", d.total.isna().sum())
for sf in d.sf.unique():
    s = d[(d.sf == sf) & (d.kind == "ens")]
    print("\n" + "=" * 78)
    print(f" {sf.upper()}   ensemble mean +/- SD over sampled frames (kcal/mol)")
    print("=" * 78)
    cols = ["total", "gauss1", "gauss2", "repulsion", "hydrophobic", "hbond"]
    hdr = "          " + "".join(f"{c:>14s}" for c in cols)
    print(hdr)
    for c in ("A", "B"):
        g = s[s.cluster == c]
        line = f"  {c} (n={len(g):3d})"
        for col in cols:
            line += f"  {g[col].mean():6.3f}+-{g[col].std():5.3f}"
        print(line)
    a, b = s[s.cluster == "A"], s[s.cluster == "B"]
    print(f"\n  delta (B - A) total   = {b.total.mean()-a.total.mean():+.3f} kcal/mol")
    print(f"  delta (B - A) hydrophobic = {b.hydrophobic.mean()-a.hydrophobic.mean():+.3f} (unweighted term)")
    print(f"  delta (B - A) hbond      = {b.hbond.mean()-a.hbond.mean():+.3f} (unweighted term)")
    from scipy import stats
    tt = stats.mannwhitneyu(a.total.dropna(), b.total.dropna())
    print(f"  Mann-Whitney U on total: p = {tt.pvalue:.2e}")
    print(f"  A better (more negative) in {(a.total.mean()<b.total.mean())}")
d.to_csv(os.path.expanduser("~/scoring_4j7d/ens.csv"), index=False)
PY
echo "DONE"
