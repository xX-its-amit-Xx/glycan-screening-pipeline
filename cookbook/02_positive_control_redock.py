"""Cookbook 2: before trusting a docking engine on unknown glycans, make it re-find a KNOWN one.
Re-dock n-octyl-beta-D-glucoside into the dengue-2 E hinge pocket (PDB 1OKE) and compare to the crystal pose.
Reads results/redock_bog_1oke.json (written by scripts/run_redock.py, ~2 min). python cookbook/02_positive_control_redock.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
f = ROOT / "results" / "redock_bog_1oke.json"
if not f.exists():
    sys.exit("run: python scripts/run_redock.py")
d = json.load(open(f))
print("*** TOY ENGINE (not AutoDock Vina). One ligand, one protein: a sanity check, not a validation. ***")
print("engine:", d["engine"]["engine_used"], "| real engine:", d["engine"]["is_real_engine"])
print("poses (rank, score, RMSD to the crystal pose in A):")
for p in d["poses"]:
    print(f"  {p['rank']}  {p['score']:7.3f}  {p['rmsd_to_crystal']:5.2f}")
print(f"\ntop-1 RMSD {d['top1_rmsd']:.2f} A; best of {len(d['poses'])} poses {d['best_rmsd']:.2f} A; success criterion <= 2.0 A")
print(f"box centred on the crystal ligand ({d['box_centre']}). With the box displaced 4 A: top-1 RMSD {d['displaced_box_4A']['top1_rmsd']:.2f} A.")
print(f"crystal pose (atoms matched to the ligand's atom types) scores {d['crystal_pose_score']}; relaxed rigidly in the same function it moves "
      f"{d['crystal_relaxed_shift_A']} A and scores {d['crystal_pose_relaxed_score']}; best docked pose scores {d['best_docked_score']}.")
print("-> the toy function's minimum is near, but not at, the crystal pose.")
