"""Cookbook 5: feel how metadynamics settings matter, on a model you can run in seconds.
A 'ligand' sits in a well (docked pose, x=-1) behind an ~8 kT barrier from an alternative pose (x=+1). We vary hill height and bias factor and count
escapes. python cookbook/05_metadynamics_in_one_dimension.py  -> results/metad_scan.csv"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from glycanpipe import metad_toy as M
rows = []
for height in (0.0, 0.05, 0.15, 0.4):
    for bf in (None, 5.0, 15.0):
        if height == 0.0 and bf is not None:
            continue
        esc = []
        for seed in range(6):
            tr, hc, hh = M.run(height=height, bias_factor=bf, n_steps=40000, seed=seed)
            esc.append(M.crossings(tr) > 0)
        rows.append(dict(hill_height_kT=height, bias_factor=bf if bf else "none", replicas=6, fraction_escaped=float(np.mean(esc))))
df = pd.DataFrame(rows)
df.to_csv(ROOT / "results" / "metad_scan.csv", index=False)
print(df.to_string(index=False))
print("\nRead: an unbiased run never leaves (0 escapes). Too-small hills also never leave; larger hills force escape from everything, true or false,"
      "\nwhich is why the height must be calibrated on poses whose truth you know.")
