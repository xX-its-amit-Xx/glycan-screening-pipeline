"""Cookbook 6: why free-energy calculations use BAR/MBAR and not the simplest formula. A system with a known answer.
python cookbook/06_free_energy_estimators.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from glycanpipe import fep_toy as F
for ratio in (2, 8, 40):
    zs, bs = [], []
    for s in range(20):
        r = F.estimate(1.0, float(ratio), n=500, seed=s); zs.append(r["zwanzig"] - r["exact"]); bs.append(r["bar"] - r["exact"])
    print(f"spring ratio {ratio:3d}: exact {r['exact']:.3f} kT | Zwanzig error {np.mean(zs):+.3f} +/- {np.std(zs):.3f} | BAR error {np.mean(bs):+.3f} +/- {np.std(bs):.3f}")
print("\nBoth estimators scatter more as the two states diverge; two-sided BAR has the smaller scatter at every ratio. This is why a big glycan change is split into lambda windows.")
