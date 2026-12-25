"""Cookbook 4: the docking score cannot see charge. Compare it with a charge-aware rescoring for anionic glycans.
Reads results/rescoring.csv (scripts/run_rescore.py). python cookbook/04_charge_blind_vs_charge_aware.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
import pandas as pd
f = ROOT / "results" / "rescoring.csv"
if not f.exists():
    sys.exit("run scripts/run_screen.py then scripts/run_rescore.py")
d = pd.read_csv(f)
print("*** TOY ENGINE:", d.engine.iloc[0], "; the charge-aware column is a toy molecular-mechanics energy without solvent ***")
for site, g in d.groupby("site"):
    print(f"\n== {site} (n={len(g)}) ==")
    cols = ["name", "net_charge", "heavy", "score", "toy_mm_kJmol", "rank_dock", "rank_mm"]
    an = g[g.net_charge < 0].sort_values("rank_mm")
    print("anionic glycans: docking rank vs toy MM rank")
    print(an[cols].round(2).to_string(index=False, max_colwidth=34))
    print("mean rank shift (positive = moves UP under charge-aware scoring) by net charge:\n", g.groupby("net_charge").rank_shift.mean().round(1).to_string())
print("\nCaveat: the toy MM score has no solvation term, so it over-rewards charge. Real MM-GBSA adds the cost of stripping water off the sulfates.")
