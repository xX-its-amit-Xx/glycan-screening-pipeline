"""Stage 4 (toy MM rescoring) of every docked glycan at each site; compares rank with the Vina-style docking score.
python scripts/run_rescore.py   -> results/rescoring.csv, results/size_bias.json"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from glycanpipe import prep, sites, toy_mm
from glycanpipe.paths import RESULTS, DATA

rec = sites.load_receptor("5JHM", "A")
prot = toy_mm.protein_params(rec["pdb"])
lib = pd.read_csv(DATA / "glycan_library.csv").set_index("lib_id")
rows, bias = [], {}
rng = np.random.default_rng(0)


def boot_ci(x, y, n=2000):
    """95% percentile bootstrap CI of Spearman rho (resampling glycans)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y)); x, y = x[ok], y[ok]
    v = [spearmanr(x[i], y[i])[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(n))]
    return [round(float(np.nanpercentile(v, 2.5)), 3), round(float(np.nanpercentile(v, 97.5)), 3)]

for site in ("hinge_pocket", "kr_patch"):
    f = RESULTS / f"screen_{site}.csv"
    if not f.exists():
        continue
    df = pd.read_csv(f)
    df = df[df.status == "ok"].copy()
    emm = []
    for r in df.itertuples():
        mol = prep.protonate_ligand(lib.loc[r.lib_id, "smiles"])
        q, sg, ep = toy_mm.ligand_united_params(mol)
        xyz = np.array(json.loads(r.pose))
        emm.append(toy_mm.interaction_energy(prot, xyz, q, sg, ep) if len(q) == len(xyz) else np.nan)
    df["toy_mm_kJmol"] = emm
    df["net_charge"] = [int(round(sum(a.GetFormalCharge() for a in prep.protonate_ligand(lib.loc[l, "smiles"]).GetAtoms()))) for l in df.lib_id]
    df["rank_dock"] = df.score.rank()
    df["rank_mm"] = df.toy_mm_kJmol.rank()
    df["rank_shift"] = df.rank_dock - df.rank_mm
    df["score_per_heavy"] = df.score / df.heavy
    df["rank_dock_size_norm"] = df.score_per_heavy.rank()
    df["site"] = site
    rho, p = spearmanr(df.score, df.toy_mm_kJmol, nan_policy="omit")
    rs, ps = spearmanr(df.score, df.heavy)
    rm, pm = spearmanr(df.toy_mm_kJmol, df.heavy)
    bias[site] = dict(n=int(len(df)), engine="toy-rigid-conformer (NOT AutoDock Vina)",
                      ci95_dock_vs_toymm=boot_ci(df.score, df.toy_mm_kJmol), ci95_dockscore_vs_heavy=boot_ci(df.score, df.heavy),
                      ci95_toymm_vs_heavy=boot_ci(df.toy_mm_kJmol, df.heavy), spearman_dock_vs_toymm=round(float(rho), 3), spearman_dockscore_vs_heavy_atoms=round(float(rs), 3),
                      spearman_toymm_vs_heavy_atoms=round(float(rm), 3), mean_rank_shift_by_net_charge=df.groupby("net_charge").rank_shift.mean().round(2).to_dict(),
                      n_by_net_charge=df.net_charge.value_counts().to_dict())
    rows.append(df.drop(columns=["pose"]))
from glycanpipe import dock
allr = pd.concat(rows); allr["engine"] = dock.ENGINE
allr.to_csv(RESULTS / "rescoring.csv", index=False)
json.dump(bias, open(RESULTS / "size_bias.json", "w"), indent=1)
print(json.dumps(bias, indent=1))
import subprocess; subprocess.run([sys.executable, str(Path(__file__).with_name("bias_extras.py"))], check=True)  # drop p, add partial correlation
