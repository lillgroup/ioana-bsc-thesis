set -u
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
APY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python

$APY -I - <<'PY'
import pandas as pd, numpy as np, os, csv
from scipy import stats

p = os.path.expanduser("~/scoring_4j7d/vina_scores.csv")
raw = list(csv.reader(open(p)))
hdr, body = raw[0], [r for r in raw[1:] if r]
nval = max(len(r) for r in body) - 4
print(f"header had {len(hdr)-4} value columns; rows carry {nval}")
cols = ["cluster", "kind", "frame", "sf"] + [f"v{i}" for i in range(nval)]
body = [r + ["NA"] * (len(cols) - len(r)) for r in body]
d = pd.DataFrame(body, columns=cols)
for i in range(nval):
    d[f"v{i}"] = pd.to_numeric(d[f"v{i}"], errors="coerce")
d = d.rename(columns={"v0": "total"})
print(d.head(3).to_string())
print("\nper-column means (to identify what each slot is), cluster A ens, vina:")
s = d[(d.sf == "vina") & (d.cluster == "A") & (d.kind == "ens")]
for i in range(nval):
    c = "total" if i == 0 else f"v{i}"
    print(f"   slot {i}: {s[c].mean():10.4f}  (sd {s[c].std():7.4f})")

cen = d[d.kind == "central"]
e = d[d.kind == "ens"]
for sf in ("vina", "vinardo"):
    print("\n" + "=" * 78)
    print(f" {sf.upper()}   total docking score (kcal/mol, MORE NEGATIVE = better)")
    print("=" * 78)
    cc = cen[cen.sf == sf].set_index("cluster").total
    for c in ("A", "B"):
        g = e[(e.sf == sf) & (e.cluster == c)].total.dropna()
        if not len(g):
            print(f"   state {c}: no data"); continue
        print(f"   state {c}:  central pose {cc.get(c, np.nan):8.3f}"
              f"  |  ensemble {g.mean():8.3f} +/- {g.std():5.3f} (n={len(g)})"
              f"  median {g.median():8.3f}  best {g.min():8.3f}")
    a = e[(e.sf == sf) & (e.cluster == "A")].total.dropna()
    b = e[(e.sf == sf) & (e.cluster == "B")].total.dropna()
    if len(a) and len(b):
        print(f"\n   delta(B - A) = {b.mean()-a.mean():+.3f} kcal/mol   ->  "
              f"{'A' if a.mean() < b.mean() else 'B'} scores better")
        print(f"   Mann-Whitney p = {stats.mannwhitneyu(a, b).pvalue:.2e}")
        print(f"   P(random B pose beats random A pose) = "
              f"{(b.values[:,None] < a.values[None,:]).mean()*100:.1f} %")
        print(f"   for comparison, MD populations give dG(B-A) = +1.04 kcal/mol")
PY
