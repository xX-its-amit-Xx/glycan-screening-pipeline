"""Post-process results/size_bias.json from results/rescoring.csv: drop the uncorrected p-value and add the partial Spearman
correlation between the docking score and the charge-aware score controlling for heavy-atom count (rank-residual method),
with a bootstrap CI over glycans. python scripts/bias_extras.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from glycanpipe.paths import RESULTS


def partial_spearman(x, y, z):
    rx, ry, rz = (pd.Series(v).rank().to_numpy() for v in (x, y, z))
    ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    return float(np.corrcoef(ex, ey)[0, 1])


rng = np.random.default_rng(0)
d = pd.read_csv(RESULTS / "rescoring.csv")
b = json.load(open(RESULTS / "size_bias.json"))
for site, v in b.items():
    g = d[d.site == site].dropna(subset=["score", "toy_mm_kJmol", "heavy"])
    x, y, z = g.score.to_numpy(), g.toy_mm_kJmol.to_numpy(), g.heavy.to_numpy()
    boots = [partial_spearman(x[i], y[i], z[i]) for i in (rng.integers(0, len(x), len(x)) for _ in range(2000))]
    v.pop("p", None)
    v["partial_spearman_dock_vs_toymm_given_heavy_atoms"] = round(partial_spearman(x, y, z), 3)
    v["ci95_partial_spearman"] = [round(float(np.nanpercentile(boots, 2.5)), 3), round(float(np.nanpercentile(boots, 97.5)), 3)]
    v["note"] = "n_by_net_charge shows single-digit n for every charged group; p-values deliberately not reported (two sites, same glycans, uncorrected)"
json.dump(b, open(RESULTS / "size_bias.json", "w"), indent=1)
print(json.dumps({s: (v["partial_spearman_dock_vs_toymm_given_heavy_atoms"], v["ci95_partial_spearman"]) for s, v in b.items()}))
