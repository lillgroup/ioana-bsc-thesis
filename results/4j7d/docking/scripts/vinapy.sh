set -u
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
DPY=$MAMBA_ROOT_PREFIX/envs/dock-env/bin/python
APY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python
cd $HOME/scoring_4j7d

$DPY -I - <<'PY'
import glob, os, sys, numpy as np
from vina import Vina

W = os.path.expanduser("~/scoring_4j7d")
def lig_box(pdbqt):
    xyz = []
    for ln in open(pdbqt):
        if ln.startswith(("ATOM", "HETATM")):
            xyz.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    xyz = np.array(xyz)
    cen = (xyz.max(0) + xyz.min(0)) / 2
    size = (xyz.max(0) - xyz.min(0)) + 10.0
    return cen.tolist(), np.maximum(size, 20.0).tolist()

files = sorted(glob.glob(f"{W}/frames/lig_*.pdbqt"))
print(f"{len(files)} poses", flush=True)
rows = []
hdr = None
for k, lf in enumerate(files):
    tag = os.path.basename(lf)[4:-6]
    rf = f"{W}/frames/rec_{tag}.pdbqt"
    cl, kind, fr = tag.split("_")
    cen, size = lig_box(lf)
    for sf in ("vina", "vinardo"):
        try:
            v = Vina(sf_name=sf, verbosity=0)
            v.set_receptor(rf)
            v.set_ligand_from_file(lf)
            v.compute_vina_maps(center=cen, box_size=size)
            e = np.asarray(v.score(), dtype=float)
            if hdr is None:
                hdr = len(e)
                print(f"  v.score() returns {hdr} values", flush=True)
            rows.append([cl, kind, fr, sf] + [f"{x:.4f}" for x in e])
        except Exception as ex:
            print("  FAIL", tag, sf, ex, flush=True)
            rows.append([cl, kind, fr, sf] + ["NA"] * (hdr or 5))
    if (k + 1) % 50 == 0:
        print(f"  ... {k+1}/{len(files)}", flush=True)

ncol = max(len(r) for r in rows) - 4
names = ["total", "inter", "intra", "torsion", "intra_best", "x5", "x6"][:ncol]
with open(f"{W}/vina_scores.csv", "w") as fh:
    fh.write("cluster,kind,frame,sf," + ",".join(names) + "\n")
    for r in rows:
        fh.write(",".join(r) + "\n")
print("wrote vina_scores.csv", flush=True)
PY

echo ""
$APY -I - <<'PY'
import pandas as pd, numpy as np, os
from scipy import stats
d = pd.read_csv(os.path.expanduser("~/scoring_4j7d/vina_scores.csv"))
for c in d.columns[4:]:
    d[c] = pd.to_numeric(d[c], errors="coerce")
print("columns:", list(d.columns))
cen = d[d.kind == "central"]
e = d[d.kind == "ens"]
for sf in ("vina", "vinardo"):
    print("\n" + "=" * 76)
    print(f" {sf.upper()}  total score (kcal/mol, more negative = better)")
    print("=" * 76)
    cc = cen[cen.sf == sf].set_index("cluster").total
    for c in ("A", "B"):
        g = e[(e.sf == sf) & (e.cluster == c)].total.dropna()
        print(f"   state {c}:  central pose {cc.get(c, np.nan):8.3f}"
              f"   |  ensemble {g.mean():8.3f} +/- {g.std():5.3f} (n={len(g)})"
              f"   median {g.median():8.3f}   best {g.min():8.3f}")
    a = e[(e.sf == sf) & (e.cluster == "A")].total.dropna()
    b = e[(e.sf == sf) & (e.cluster == "B")].total.dropna()
    print(f"   delta(B - A) = {b.mean()-a.mean():+.3f} kcal/mol  -> "
          f"{'A' if a.mean() < b.mean() else 'B'} scores better")
    print(f"   Mann-Whitney p = {stats.mannwhitneyu(a, b).pvalue:.2e}")
    print(f"   P(random B pose beats random A pose) = "
          f"{(b.values[:,None] < a.values[None,:]).mean()*100:.1f} %")
PY
echo DONE
