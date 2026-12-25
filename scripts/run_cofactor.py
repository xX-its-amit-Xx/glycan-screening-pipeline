"""Stage 9: competitor swap. Compare the empty-site ranking with the ranking after the best docked glycan is pre-bound in the site.
Run AFTER run_screen.py --site hinge_pocket. python scripts/run_cofactor.py  -> results/cofactor_swap.csv"""
import sys, subprocess
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
import pandas as pd
R = ROOT / "results"
base = pd.read_csv(R / "screen_hinge_pocket.csv"); base = base[base.status == "ok"]
comp = base[(base.heavy >= 12) & (base.heavy <= 25)].sort_values("score").iloc[0].lib_id   # best small glycan acts as the competitor
if not (R / "screen_hinge_pocket_cofactor.csv").exists():
    subprocess.run([sys.executable, str(ROOT / "scripts" / "run_screen.py"), "--site", "hinge_pocket", "--max-heavy", "60", "--workers", "2", "--tag", "_cofactor", "--extra-receptor", comp], check=True)
sw = pd.read_csv(R / "screen_hinge_pocket_cofactor.csv"); sw = sw[sw.status == "ok"]
m = base[["lib_id", "name", "heavy", "score"]].merge(sw[["lib_id", "score"]], on="lib_id", suffixes=("_before", "_after"))
m = m[m.lib_id != comp]
m["rank_before"] = m.score_before.rank(); m["rank_after"] = m.score_after.rank(); m["rank_change"] = m.rank_before - m.rank_after
m["competitor"] = comp
sys.path.insert(0, str(ROOT / "src"))
from glycanpipe import dock
m["engine"] = dock.ENGINE
m.sort_values("rank_after").to_csv(R / "cofactor_swap.csv", index=False)
print("competitor:", comp); print(m.sort_values("rank_change").head(5)[["name", "rank_before", "rank_after"]]); print(m.sort_values("rank_change").tail(5)[["name", "rank_before", "rank_after"]])
