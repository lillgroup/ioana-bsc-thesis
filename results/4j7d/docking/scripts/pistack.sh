export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
PY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python

$PY -I - <<'PY'
import numpy as np, pandas as pd, mdtraj as md, itertools, json

RUN = "/scicore/home/lill0000/popa0002/thesis/REST2-complex-xtalwater/4j7d"
CUT = "/scicore/home/lill0000/popa0002/thesis/analysis-report/4j7d/4J7D-cut"

lab = pd.read_csv(f"{CUT}/labels.csv").cluster.to_numpy()
t = md.load(f"{RUN}/REST2-run1/solute_state0_prod1.nc",
            top=f"{RUN}/build/built.solute.pdb")
top = t.top
print(f"loaded {t.n_frames} frames, {t.n_atoms} atoms")

ligres = [r for r in top.residues if r.name == "I31"][0]
lig = [a.index for a in ligres.atoms]
nm  = {a.index: a.name for a in ligres.atoms}
el  = {a.index: a.element.symbol for a in ligres.atoms}
heavy = [i for i in lig if el[i] != "H"]

# ---------- 1. find the ligand's ring systems from connectivity -------------
xyz0 = t.xyz[0] * 10.0
import collections
adj = collections.defaultdict(set)
for i, j in itertools.combinations(heavy, 2):
    if np.linalg.norm(xyz0[i] - xyz0[j]) < 1.80:
        adj[i].add(j); adj[j].add(i)

def find_rings(adj, nodes, maxlen=6):
    rings = set()
    for s in nodes:
        # BFS paths up to maxlen
        stack = [(s, [s])]
        while stack:
            v, path = stack.pop()
            for w in adj[v]:
                if w == s and len(path) >= 5:
                    rings.add(tuple(sorted(path)))
                elif w not in path and len(path) < maxlen:
                    stack.append((w, path + [w]))
    # keep minimal rings only
    return sorted(rings, key=len)

rings_lig = [r for r in find_rings(adj, heavy) if len(r) in (5, 6)]
# de-duplicate: drop any ring that is a superset of a smaller one
keep = []
for r in rings_lig:
    if not any(set(k) < set(r) for k in keep):
        keep.append(r)
rings_lig = keep

print("\nligand ring systems detected:")
lig_pi = {}
for k, r in enumerate(rings_lig):
    names = [nm[i] for i in r]
    aromatic = all(el[i] == "C" for i in r) and len(r) == 6
    # does it carry a Cl?
    has_cl = any(el[j] == "Cl" for i in r for j in adj[i])
    has_o  = any(el[j] == "O" for i in r for j in adj[i])
    tag = ("chlorophenyl" if has_cl else
           "ethoxy-aryl" if has_o else
           "imidazoline" if any(el[i] == "N" for i in r) else f"ring{k}")
    if tag in lig_pi:
        tag = tag + "-B"
    lig_pi[tag] = list(r)
    print(f"   {tag:16s} {len(r)}-membered  {names}")

# the amidinium pi fragment: N=C-N  (sp2 C between the two ring N)
Ns = [i for i in heavy if el[i] == "N"]
amid_c = [i for i in heavy if el[i] == "C" and
          len([j for j in adj[i] if el[j] == "N"]) == 2]
if amid_c:
    c = amid_c[0]
    frag = [c] + [j for j in adj[c] if el[j] == "N"]
    lig_pi["amidinium(N=C-N+)"] = frag
    print(f"   amidinium       3-atom pi  {[nm[i] for i in frag]}")
nH = {i: len([j for j in ligres.atoms if j.element.symbol == 'H' and
              np.linalg.norm(xyz0[i] - xyz0[j.index]) < 1.30]) for i in Ns}
print("   ligand N atoms and attached H:", {nm[i]: nH[i] for i in Ns})

# ---------- 2. protein aromatic rings ---------------------------------------
RINGDEF = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HIE": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HID": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "HIP": ["CG", "ND1", "CD2", "CE1", "NE2"],
}
prot_pi = {}
for r in top.residues:
    if r.name in RINGDEF and r.is_protein:
        want = RINGDEF[r.name]
        idx = {a.name: a.index for a in r.atoms}
        if all(w in idx for w in want):
            prot_pi[f"{r.name}{r.resSeq}"] = [idx[w] for w in want]
print(f"\nprotein aromatic rings: {len(prot_pi)} -> {list(prot_pi)}")

# ---------- 3. geometry helpers ---------------------------------------------
def ring_geom(xyz, idx):
    """centroid (nf,3) and unit normal (nf,3) for a ring, per frame."""
    p = xyz[:, idx, :]                      # (nf, n, 3)
    cen = p.mean(1)
    q = p - cen[:, None, :]
    # normal = smallest singular vector
    _, _, vt = np.linalg.svd(q, full_matrices=False)
    n = vt[:, -1, :]
    return cen, n / np.linalg.norm(n, axis=1, keepdims=True)

def angle_between(n1, n2):
    c = np.abs(np.einsum('ij,ij->i', n1, n2)).clip(0, 1)
    return np.degrees(np.arccos(c))         # folded to 0-90

rng = np.random.default_rng(0)
SUB = {}
for c in ("A", "B"):
    f = np.flatnonzero(lab == c)
    SUB[c] = np.sort(rng.choice(f, min(3000, len(f)), replace=False))
    print(f"cluster {c}: {len(f)} frames, using {len(SUB[c])}")

print("\n" + "=" * 86)
print("PI-STACKING CENSUS   (fraction of frames; d = centroid-centroid A)")
print("=" * 86)
print("  classification:  stack  = d < 5.5 A and interplanar angle < 30 deg")
print("                   T-edge = d < 6.0 A and angle > 50 deg")
rows = []
for c in ("A", "B"):
    x = t.xyz[SUB[c]] * 10.0
    lg = {k: ring_geom(x, v) for k, v in lig_pi.items()}
    pg = {k: ring_geom(x, v) for k, v in prot_pi.items()}
    for lk, (lc, ln) in lg.items():
        for pk, (pc, pn) in pg.items():
            d = np.linalg.norm(lc - pc, axis=1)
            if d.min() > 9.0:
                continue
            th = angle_between(ln, pn)
            pstack = ((d < 5.5) & (th < 30)).mean()
            tedge = ((d < 6.0) & (th > 50)).mean()
            close = (d < 6.0).mean()
            rows.append(dict(cluster=c, lig=lk, prot=pk, dmin=d.min(),
                             dmean=d.mean(), ang=th.mean(),
                             pstack=pstack, tedge=tedge, close=close))
df = pd.DataFrame(rows)
piv = df[(df.pstack > 0.02) | (df.tedge > 0.02) | (df.close > 0.05)]
for c in ("A", "B"):
    s = piv[piv.cluster == c].sort_values("close", ascending=False)
    print(f"\n--- cluster {c} ---")
    print(f"{'ligand pi system':18s} {'protein':9s} {'<d>':>6s} {'dmin':>6s} "
          f"{'<ang>':>6s} {'stack%':>7s} {'Tedge%':>7s} {'d<6 %':>7s}")
    for _, r in s.iterrows():
        print(f"{r.lig:18s} {r.prot:9s} {r.dmean:6.2f} {r.dmin:6.2f} "
              f"{r.ang:6.1f} {r.pstack*100:7.1f} {r.tedge*100:7.1f} {r.close*100:7.1f}")
df.to_csv("/scicore/home/lill0000/popa0002/pistack_4j7d.csv", index=False)

# totals
print("\n   TOTAL pi contacts per state (sum over pairs, stack + T-edge):")
for c in ("A", "B"):
    s = df[df.cluster == c]
    print(f"     cluster {c}:  stacked {s.pstack.sum():.2f}   T-edge {s.tedge.sum():.2f}"
          f"   any(d<6) {s.close.sum():.2f}   pairs within 6 A: {(s.close>0.5).sum()}")

# ---------- 4. TYR63: is it on a flexible loop? ------------------------------
print("\n" + "=" * 86)
print("IS TYR63 ON A FLEXIBLE LOOP?   backbone RMSF per residue (A)")
print("=" * 86)
ca = top.select("name CA and protein")
sub = t[np.sort(rng.choice(t.n_frames, 4000, replace=False))]
sub.superpose(sub, 0, atom_indices=ca)
bb = top.select("backbone and protein")
x = sub.xyz[:, bb, :] * 10.0
rmsf = np.sqrt(((x - x.mean(0)) ** 2).sum(-1).mean(0))
per = {}
for k, ai in enumerate(bb):
    r = top.atom(ai).residue
    per.setdefault(f"{r.name}{r.resSeq}", []).append(rmsf[k])
per = {k: float(np.mean(v)) for k, v in per.items()}
order = sorted(per.items(), key=lambda z: -z[1])
print("   most flexible 12 residues:")
for k, v in order[:12]:
    print(f"      {k:9s} {v:5.2f}")
print("   least flexible 5:")
for k, v in order[-5:]:
    print(f"      {k:9s} {v:5.2f}")
print(f"\n   median backbone RMSF = {np.median(list(per.values())):.2f} A")
print("   the Tyr63 neighbourhood:")
for rs in range(58, 70):
    hits = [k for k in per if k.endswith(str(rs)) and not k.endswith("1"+str(rs))]
    for k in hits:
        flag = "   <== TYR63" if k == "TYR63" else ""
        print(f"      {k:9s} {per[k]:5.2f}{flag}")

# ---------- 5. TYR63 side-chain state vs the tail state ----------------------
print("\n" + "=" * 86)
print("TYR63 SIDE CHAIN vs THE TAIL STATE")
print("=" * 86)
y = [r for r in top.residues if r.resSeq == 63 and r.name.startswith("TYR")][0]
ya = {a.name: a.index for a in y.atoms}
chi1 = md.compute_dihedrals(t, np.array([[ya["N"], ya["CA"], ya["CB"], ya["CG"]]]))[:, 0]
chi2 = md.compute_dihedrals(t, np.array([[ya["CA"], ya["CB"], ya["CG"], ya["CD1"]]]))[:, 0]
chi1 = np.degrees(chi1); chi2 = np.degrees(chi2)
oh = ya["OH"]; hh = ya.get("HH")

o1 = next(i for i in heavy if el[i] == "O")
tailC = [i for i in heavy if nm[i] in ("C17", "C18")]
targets = {"O1(tail ether)": o1}
for i in Ns:
    targets[f"{nm[i]}(H={nH[i]})"] = i
d_oh = {k: np.linalg.norm(t.xyz[:, oh, :] - t.xyz[:, v, :], axis=1) * 10
        for k, v in targets.items()}

def circmean(a):
    r = np.radians(a); return np.degrees(np.arctan2(np.sin(r).mean(), np.cos(r).mean()))

for c in ("A", "B"):
    m = lab == c
    print(f"\n--- cluster {c}  ({m.sum()} frames) ---")
    print(f"   Tyr63 chi1 = {circmean(chi1[m]):+7.1f} deg   "
          f"chi2 = {circmean(chi2[m]):+7.1f} deg")
    for k, v in d_oh.items():
        print(f"   Tyr63 OH ... {k:16s}  {v[m].mean():6.2f} +/- {v[m].std():4.2f} A"
              f"   (min {v[m].min():5.2f})   <3.5 A in {(v[m]<3.5).mean()*100:5.1f}% of frames")

# chi1 rotamer bins
def rot(a):
    a = np.asarray(a)
    return np.where(np.abs(a) < 120, np.where(a > 0, "p(+60)", "m(-60)"), "t(180)")
r1 = rot(chi1)
print("\n   Tyr63 chi1 rotamer x tail state contingency (% of all frames):")
ct = pd.crosstab(pd.Series(lab, name="tail"), pd.Series(r1, name="chi1"),
                 normalize=True) * 100
print(ct.round(2).to_string())
print("\n   P(chi1 rotamer | tail state), rows sum to 100:")
ct2 = pd.crosstab(pd.Series(lab, name="tail"), pd.Series(r1, name="chi1"),
                  normalize="index") * 100
print(ct2.round(1).to_string())

# ---------- 6. H-bonds involving Tyr63, per cluster --------------------------
print("\n" + "=" * 86)
print("H-BONDS INVOLVING TYR63 OR THE TAIL OXYGEN   (Baker-Hubbard, per cluster)")
print("=" * 86)
for c in ("A", "B"):
    sel = t[SUB[c]]
    hb = md.baker_hubbard(sel, freq=0.02, periodic=False)
    print(f"\n--- cluster {c} ---")
    found = False
    for d, h, a in hb:
        rd, ra = top.atom(d).residue, top.atom(a).residue
        tag = f"{rd.name}{rd.resSeq}:{top.atom(d).name} -> {ra.name}{ra.resSeq}:{top.atom(a).name}"
        if "I31" in (rd.name, ra.name) and (rd.name != ra.name):
            dist = np.linalg.norm(sel.xyz[:, d, :] - sel.xyz[:, a, :], axis=1) * 10
            occ = (dist < 3.5).mean() * 100
            print(f"   {tag:48s}  d = {dist.mean():5.2f} A   <3.5 A {occ:5.1f}%")
            found = True
    if not found:
        print("   (no ligand-protein H-bond above the 2% cutoff)")
PY
