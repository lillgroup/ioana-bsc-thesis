set -u
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
PY=$MAMBA_ROOT_PREFIX/envs/analysis-env-main/bin/python
W=$HOME/scoring_4j7d/fixedrec
mkdir -p $W

$PY -I - <<'PY'
import os, numpy as np, pandas as pd, mdtraj as md
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

RUN = "/scicore/home/lill0000/popa0002/thesis/REST2-complex-xtalwater/4j7d"
CUT = "/scicore/home/lill0000/popa0002/thesis/analysis-report/4j7d/4J7D-cut"
W   = os.path.expanduser("~/scoring_4j7d/fixedrec")
CEN = {"A": 6183, "B": 19177}
NENS = 150

lab = pd.read_csv(f"{CUT}/labels.csv").cluster.to_numpy()
t = md.load(f"{RUN}/REST2-run1/solute_state0_prod1.nc",
            top=f"{RUN}/build/built.solute.pdb")
top = t.top
prot = top.select("protein")
lig  = top.select("resname I31")
ca   = top.select("name CA and protein")

# ---- superpose EVERY frame onto the central-A frame, on protein CA ---------
t.superpose(t, CEN["A"], atom_indices=ca)
print("superposed all frames onto central-A protein CA", flush=True)
rmsd_ca = md.rmsd(t, t, CEN["A"], atom_indices=ca) * 10
print(f"protein CA RMSD to ref after superposition: "
      f"mean {rmsd_ca.mean():.2f} A, max {rmsd_ca.max():.2f} A", flush=True)

# ---- the two fixed receptors, now in a common frame -----------------------
for k, fr in CEN.items():
    t[fr].atom_slice(prot).save_pdb(f"{W}/rec_fixed_{k}.pdb")
print("wrote rec_fixed_A.pdb, rec_fixed_B.pdb", flush=True)

# ---- all ligand poses into ONE multi-model SDF ----------------------------
rng = np.random.default_rng(0)
picks = []
for c in ("A", "B"):
    f = np.flatnonzero(lab == c)
    picks.append((c, "central", CEN[c]))
    for i in np.sort(rng.choice(f, min(NENS, len(f)), replace=False)):
        picks.append((c, "ens", int(i)))
print(f"{len(picks)} ligand poses", flush=True)

SMI = "CCOc1cc(C(C)(C)C)ccc1C1=[NH+][C@@](C)(c2ccc(Cl)cc2)[C@@](C)(c2ccc(Cl)cc2)N1"
tpl = Chem.MolFromSmiles(SMI)

wtr = Chem.SDWriter(f"{W}/ligands_all.sdf")
tmp = f"{W}/_tmp.pdb"
order, bad = [], 0
for c, kind, fr in picks:
    t[fr].atom_slice(lig).save_pdb(tmp)
    m = Chem.MolFromPDBBlock(open(tmp).read(), removeHs=True, proximityBonding=True)
    try:
        m2 = AllChem.AssignBondOrdersFromTemplate(tpl, m)
    except Exception:
        bad += 1; continue
    name = f"{c}_{kind}_{fr}"
    m2.SetProp("_Name", name)
    wtr.write(m2)
    order.append(name)
wtr.close()
os.remove(tmp)
pd.DataFrame({"name": order}).to_csv(f"{W}/order.csv", index=False)
print(f"wrote ligands_all.sdf with {len(order)} poses ({bad} failed)", flush=True)
PY
ls -la $W
