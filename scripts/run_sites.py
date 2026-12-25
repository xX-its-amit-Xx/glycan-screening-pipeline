"""Transfer the dengue-2 E hinge-pocket site (crystal n-octyl-beta-D-glucoside, PDB 1OKE) onto Zika E (PDB 5JHM) by
sequence alignment + C-alpha superposition, and describe both candidate sites. python scripts/run_sites.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from glycanpipe import sites
from glycanpipe.paths import RAW, RESULTS

zk = sites.load_receptor("5JHM", "A")
dv = sites.load_receptor("1OKE", "A")
tf = sites.align_transform(RAW / "1oke.pdb", "A", RAW / "5jhm.pdb", "A")
bog = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(RAW / "1oke.pdb")
                if l.startswith("HETATM") and l[17:20] == "BOG" and l[21] == "A"])
c_dv = bog.mean(0)
c_zk = sites.apply(c_dv[None, :], tf)[0]
near_dv = sites.residues_near(dv, c_dv, 4.5)
near_zk = sites.residues_near(zk, c_zk, 6.0)
# how buried is the transferred centre? count Zika heavy atoms within 6 A
buried = int((np.linalg.norm(zk["xyz"] - c_zk, axis=1) < 6.0).sum())
dist_to_prot = float(np.linalg.norm(zk["xyz"] - c_zk, axis=1).min())
out = dict(alignment=dict(identity=round(tf["identity"], 3), aligned_pairs=tf["n_aligned"], pairs_in_fit=tf["n_pairs"], ca_rmsd=round(tf["rmsd"], 2)),
           dengue_bog_centre=c_dv.round(2).tolist(), zika_pocket_centre=c_zk.round(2).tolist(),
           dengue_pocket_residues_4p5A=[f"{n}{i}" for i, n in near_dv], zika_pocket_residues_6A=[f"{n}{i}" for i, n in near_zk],
           zika_heavy_atoms_within_6A=buried, zika_nearest_protein_atom_A=round(dist_to_prot, 2),
           note="site transferred by homology; whether glycans bind Zika E here is a hypothesis, not an observation")
# second candidate site: densest cluster of basic side chains (Lys NZ / Arg CZ) on chain A; motivated by the report of a positively
# charged patch on Zika E that "may influence host attachment" (Dai 2016) and by SPR binding of sulfated glycans to Zika E (Kim 2017).
atoms = list(zk["topology"].atoms())
basic = [(a.residue.name + a.residue.id, zk["all_xyz"][a.index]) for a in atoms if (a.residue.name == "LYS" and a.name == "NZ") or (a.residue.name == "ARG" and a.name == "CZ")]
bx = np.array([b[1] for b in basic])
cnt = (np.linalg.norm(bx[:, None] - bx[None], axis=2) < 14.0).sum(1)
best = int(cnt.argmax())
members = np.linalg.norm(bx - bx[best], axis=1) < 14.0
c_kr = bx[members].mean(0)
out["kr_patch"] = dict(centre=c_kr.round(2).tolist(), residues=[basic[i][0] for i in np.where(members)[0]], n_basic=int(members.sum()),
                       total_basic_on_chain=len(basic), nearest_protein_atom_A=round(float(np.linalg.norm(zk["xyz"] - c_kr, axis=1).min()), 2),
                       note="data-driven electrostatic hot-spot; not claimed to be the patch described in the literature")
json.dump(out, open(RESULTS / "sites.json", "w"), indent=1)
print(json.dumps(out, indent=1))
