"""Cookbook 3: dock a glycan of your choice (SMILES) into a prepared site of Zika E, with settings you choose.
python cookbook/03_dock_your_own_glycan.py "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O" --site hinge_pocket --starts 48
Needs the grid from scripts/run_screen.py (scratch/grid_<site>.pkl)."""
import sys, argparse, pickle, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from glycanpipe import prep, dock, scoring
from glycanpipe.paths import SCRATCH
ap = argparse.ArgumentParser()
ap.add_argument("smiles", nargs="?", default="OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O")
ap.add_argument("--site", default="hinge_pocket"); ap.add_argument("--starts", type=int, default=48); ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args()
pkl = SCRATCH / f"grid_{a.site}.pkl"
if not pkl.exists():
    sys.exit("run: python scripts/run_screen.py first (builds the grid)")
gs = pickle.load(open(pkl, "rb")); gs.grid = None
mol = prep.protonate_ligand(a.smiles, pH=7.4)
mol, cids = prep.make_conformers(mol, n=60)
print("*** TOY ENGINE: scores below are NOT AutoDock Vina scores and are not binding energies ***")
print("engine:", dock.engine_report()["engine_used"], "| conformers:", len(cids))
res, idx, keys, n_rot = dock.dock_ligand(mol, cids, gs, n_starts=a.starts, seed=a.seed, top=5)
print(f"rotatable bonds {n_rot}; poses (score, conformer, distance of pose centre from the box centre in A):")
for sc, c, xyz in res:
    print(f"  {sc:7.3f}  conf {c:3d}  {np.linalg.norm(xyz.mean(0) - gs.centre):5.1f}")
