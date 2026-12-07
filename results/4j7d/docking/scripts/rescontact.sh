export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
PY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python

$PY -I - <<'PY'
import numpy as np, pandas as pd, mdtraj as md

RUN = "/scicore/home/lill0000/popa0002/thesis/REST2-complex-xtalwater/4j7d"
CUT = "/scicore/home/lill0000/popa0002/thesis/analysis-report/4j7d/4J7D-cut"
CUTOFF = 4.5          # A, heavy atom to heavy atom

lab = pd.read_csv(f"{CUT}/labels.csv").cluster.to_numpy()
t = md.load(f"{RUN}/REST2-run1/solute_state0_prod1.nc",
            top=f"{RUN}/build/built.solute.pdb")
top = t.top
ligres = [r for r in top.residues if r.name == "I31"][0]
nm = {a.index: a.name for a in ligres.atoms}
el = {a.index: a.element.symbol for a in ligres.atoms}
lig_heavy = np.array([a.index for a in ligres.atoms if a.element.symbol != "H"])

TAILN = ("O1", "C17", "C18")
tail = np.array([i for i in lig_heavy if nm[i] in TAILN])
# the two chlorophenyl rings + their Cl
ARYL = ("C1","C2","C3","C27","C28","C29","C20","C21","C22","C23","C24","C25",
        "CL1","CL2","Cl1","Cl2")
aryl = np.array([i for i in lig_heavy if nm[i] in ARYL])
core = np.array([i for i in lig_heavy if i not in set(tail)])
print(f"ligand heavy {len(lig_heavy)} | tail {len(tail)} "
      f"({[nm[i] for i in tail]}) | chlorophenyl+Cl {len(aryl)} | core {len(core)}")

RES = [54, 57, 58, 63, 89, 92, 50, 53, 82, 87, 95, 96, 99, 68, 71, 78, 51, 49, 91]
groups = {}
for rs in RES:
    r = [x for x in top.residues if x.resSeq == rs and x.is_protein]
    if not r:
        continue
    r = r[0]
    idx = np.array([a.index for a in r.atoms if a.element.symbol != "H"])
    groups[f"{r.name}{rs}"] = idx

rng = np.random.default_rng(0)
SUB = {}
for c in ("A", "B"):
    f = np.flatnonzero(lab == c)
    SUB[c] = np.sort(rng.choice(f, min(2500, len(f)), replace=False))

def frac_contact(frames, res_idx, lig_idx):
    """fraction of frames where ANY res heavy atom is within CUTOFF of ANY lig atom"""
    hits = np.zeros(len(frames), dtype=bool)
    mind = np.full(len(frames), 99.0)
    CH = 400
    for s in range(0, len(frames), CH):
        fr = frames[s:s+CH]
        x = t.xyz[fr][:, res_idx, None, :]
        y = t.xyz[fr][:, None, lig_idx, :]
        d = np.linalg.norm(x - y, axis=-1).reshape(len(fr), -1) * 10
        m = d.min(1)
        mind[s:s+CH] = m
        hits[s:s+CH] = m < CUTOFF
    return hits.mean(), mind.mean(), np.median(mind)

print("\n" + "=" * 102)
print(f" PER-RESIDUE CONTACT, cutoff {CUTOFF} A heavy-heavy, ensembles of 2500 frames")
print("=" * 102)
print(f"{'residue':9s} | {'ANY ligand atom':>28s} | {'TAIL only':>22s} | "
      f"{'CHLOROPHENYL only':>22s}")
print(f"{'':9s} | {'A %':>8s} {'B %':>8s} {'verdict':>10s} | "
      f"{'A %':>7s} {'B %':>7s} {'d_B':>6s} | {'A %':>7s} {'B %':>7s} {'d_B':>6s}")
rows = []
for name, idx in groups.items():
    aA, mA, _ = frac_contact(SUB["A"], idx, lig_heavy)
    aB, mB, _ = frac_contact(SUB["B"], idx, lig_heavy)
    tA, _, _ = frac_contact(SUB["A"], idx, tail)
    tB, dtB, _ = frac_contact(SUB["B"], idx, tail)
    yA, _, _ = frac_contact(SUB["A"], idx, aryl)
    yB, dyB, _ = frac_contact(SUB["B"], idx, aryl)
    if max(aA, aB) < 0.10:
        continue
    if aA > 0.5 and aB > 0.5:
        verdict = "BOTH"
    elif aA > 0.5 and aB < 0.2:
        verdict = "A only"
    elif aB > 0.5 and aA < 0.2:
        verdict = "B only"
    else:
        verdict = "partial"
    rows.append(dict(residue=name, any_A=aA, any_B=aB, verdict=verdict,
                     tail_A=tA, tail_B=tB, aryl_A=yA, aryl_B=yB))
    print(f"{name:9s} | {aA*100:8.1f} {aB*100:8.1f} {verdict:>10s} | "
          f"{tA*100:7.1f} {tB*100:7.1f} {dtB:6.2f} | "
          f"{yA*100:7.1f} {yB*100:7.1f} {dyB:6.2f}")

d = pd.DataFrame(rows)
d.to_csv("/scicore/home/lill0000/popa0002/rescontact_4j7d.csv", index=False)

print("\n" + "=" * 102)
print(" SUMMARY: which residues actually switch?")
print("=" * 102)
for v in ("BOTH", "A only", "B only", "partial"):
    s = d[d.verdict == v]
    if len(s):
        print(f"   {v:8s}: {', '.join(s.residue)}")
print("\n   Residues whose TAIL contact is lost but whose ANY-atom contact survives:")
for _, r in d.iterrows():
    if r.tail_A > 0.3 and r.tail_B < 0.1 and r.any_B > 0.5:
        print(f"      {r.residue:9s} tail {r.tail_A*100:5.1f}% -> {r.tail_B*100:4.1f}%"
              f"   but any-atom {r.any_A*100:5.1f}% -> {r.any_B*100:5.1f}%"
              f"   (chlorophenyl {r.aryl_A*100:5.1f}% -> {r.aryl_B*100:5.1f}%)")
print("\n   total residues in contact (any atom, >50% of frames):"
      f"  A {(d.any_A>0.5).sum()}   B {(d.any_B>0.5).sum()}")
PY
