"""Positive control: redock n-octyl-beta-D-glucoside (BOG) into the dengue-2 E hinge pocket (PDB 1OKE), compare to the crystal pose.
python scripts/run_redock.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from glycanpipe import prep, sites, scoring, dock
from glycanpipe.paths import RAW, RESULTS, DATA

lib = pd.read_csv(DATA / "glycan_library.csv").set_index("lib_id")
smi = lib.loc["CCD:BOG", "smiles"]
rec = sites.load_receptor("1OKE", "A")
# crystal ligand (chain A BOG) as a template-matched RDKit mol
lines = [l for l in open(RAW / "1oke.pdb") if l.startswith("HETATM") and l[17:20] == "BOG" and l[21] == "A"]
tmpl = Chem.MolFromSmiles(smi)
pm = Chem.MolFromPDBBlock("".join(lines), removeHs=True, sanitize=False)
xtal = AllChem.AssignBondOrdersFromTemplate(tmpl, pm)
xyz_x = xtal.GetConformer().GetPositions()
centre = xyz_x.mean(0)
gs = scoring.GridScorer(rec["xyz"], rec["types"], centre, size=22.0, spacing=0.5)
mol = prep.protonate_ligand(smi)
mol, cids = prep.make_conformers(mol, n=150, seed=3)
res, idx, keys, n_rot = dock.dock_ligand(mol, cids, gs, n_starts=160, seed=1, top=9)
heavy = Chem.RemoveHs(mol)
rows = []
for rank, (sc, c, xyz) in enumerate(res, 1):
    pose = Chem.Mol(heavy)
    pose.RemoveAllConformers()
    conf = Chem.Conformer(heavy.GetNumAtoms())
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, p.tolist())
    pose.AddConformer(conf)
    rmsd = rdMolAlign.CalcRMS(pose, xtal)      # symmetry-aware, no re-alignment: same frame as the protein
    rows.append(dict(rank=rank, score=round(sc, 3), rmsd_to_crystal=round(rmsd, 2), conformer=c))
df = pd.DataFrame(rows)
# Score of the crystal pose itself in the same function. FIX (critique 2026-12-25): the PDB file lists atoms in its own order
# (C1,O1,C2,...) but `keys` follow the RDKit/SMILES order, so crystal atoms must be mapped onto the ligand's atom order first.
xyz_x_ord, order = prep.coords_in_ligand_order(heavy, xtal)
assert len(order) == len(keys)
assert all(heavy.GetAtomWithIdx(i).GetSymbol() == xtal.GetAtomWithIdx(int(j)).GetSymbol() for i, j in enumerate(order))
sx = gs.score(xyz_x_ord, keys, n_rot)
# relax the crystal pose rigidly in the same function: how far does the function move the true pose?
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
cen = xyz_x_ord.mean(0)
f = lambda p: gs.score(dock._pose_xyz(xyz_x_ord, p[:3], p[3:], cen), keys, n_rot)
rel = minimize(f, np.zeros(6), method="L-BFGS-B", options={"maxiter": 60, "eps": 1e-2})
relaxed = dock._pose_xyz(xyz_x_ord, rel.x[:3], rel.x[3:], cen)
relaxed_shift = float(np.sqrt(((relaxed - xyz_x_ord) ** 2).sum(1).mean()))
best_score = float(df.score.min())
out = dict(engine=dock.engine_report(), crystal_pose_score=round(float(sx), 3), crystal_pose_relaxed_score=round(float(rel.fun), 3),
           crystal_relaxed_shift_A=round(relaxed_shift, 2), best_docked_score=round(best_score, 3),
           best_rmsd=float(df.rmsd_to_crystal.min()), top1_rmsd=float(df.rmsd_to_crystal.iloc[0]), n_starts=160, n_conformers=len(cids),
           box_centre="centroid of the crystal ligand (gives the location away: easy control)", n_ligands=1, poses=df.to_dict("records"))
# harder variant: box centre displaced 4 A so the search must find the pocket (same grid size)
ctr2 = centre + np.array([4.0, 0.0, 0.0])
gs2 = scoring.GridScorer(rec["xyz"], rec["types"], ctr2, size=22.0, spacing=0.5)
res2, *_ = dock.dock_ligand(mol, cids, gs2, n_starts=160, seed=1, top=9)
r2 = []
for sc, c, xyz in res2:
    pose = Chem.Mol(heavy); pose.RemoveAllConformers(); cf = Chem.Conformer(heavy.GetNumAtoms())
    for i, p in enumerate(xyz): cf.SetAtomPosition(i, p.tolist())
    pose.AddConformer(cf); r2.append(dict(score=round(sc, 3), rmsd_to_crystal=round(rdMolAlign.CalcRMS(pose, xtal), 2)))
out["displaced_box_4A"] = dict(top1_rmsd=r2[0]["rmsd_to_crystal"], best_rmsd=min(x["rmsd_to_crystal"] for x in r2), poses=r2)
json.dump(out, open(RESULTS / "redock_bog_1oke.json", "w"), indent=1)
print(df.to_string(index=False)); print("crystal pose score (atom-order-corrected)", sx, "relaxed", rel.fun, "shift", relaxed_shift, "best docked", best_score)
print("displaced box:", out["displaced_box_4A"]["top1_rmsd"], out["displaced_box_4A"]["best_rmsd"])
