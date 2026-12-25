"""Stages 1-2 on the whole docking set: prepare ligands, dock each into a site on Zika E, save poses and scores.
python scripts/run_screen.py [--site hinge_pocket|kr_patch] [--starts 64] [--max-heavy 45] [--workers 4]
Skip-if-done: results/screen_<site>.csv and poses in $GLYCAN_SCRATCH/poses are reused."""
import sys, json, argparse, pickle
from pathlib import Path
from multiprocessing import Pool
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from rdkit import Chem
from glycanpipe import prep, sites, scoring, dock
from glycanpipe.paths import RESULTS, DATA, SCRATCH

G = {}


def init(path):
    G["gs"] = pickle.load(open(path, "rb"))


def work(job):
    lid, smi, starts, seed = job
    mol = prep.protonate_ligand(smi)
    mol, cids = prep.make_conformers(mol, n=60, seed=7)
    if not cids:
        return dict(lib_id=lid, status="no_conformer")
    res, idx, keys, n_rot = dock.dock_ligand(mol, cids, G["gs"], n_starts=starts, seed=seed, top=3)
    best = res[0]
    return dict(lib_id=lid, status="ok", score=best[0], n_rot=n_rot, n_conf=len(cids),
                scores_top3=[round(r[0], 3) for r in res], pose=best[2].round(3).tolist(), heavy=len(idx))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--site", default="hinge_pocket")
    ap.add_argument("--starts", type=int, default=64)
    ap.add_argument("--max-heavy", type=int, default=60)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="")
    ap.add_argument("--extra-receptor", default="", help="lib_id of a ligand whose best pose is added to the receptor (cofactor swap)")
    a = ap.parse_args()
    out = RESULTS / f"screen_{a.site}{a.tag}.csv"
    if out.exists():
        print("done already:", out); sys.exit(0)
    s = json.load(open(RESULTS / "sites.json"))
    rec = sites.load_receptor("5JHM", "A")
    centre = np.array(s["zika_pocket_centre"] if a.site == "hinge_pocket" else s["kr_patch"]["centre"])
    lib = pd.read_csv(DATA / "glycan_library.csv")
    lib = lib[lib.heavy <= a.max_heavy].reset_index(drop=True)
    rxyz, rtypes = rec["xyz"], rec["types"]
    if a.extra_receptor:
        prev = pd.read_csv(RESULTS / f"screen_{a.site}.csv").set_index("lib_id")
        pose = np.array(json.loads(prev.loc[a.extra_receptor, "pose"]))
        m = prep.protonate_ligand(lib.set_index("lib_id").loc[a.extra_receptor, "smiles"])
        _, ltypes = scoring.type_ligand(m)
        rxyz = np.vstack([rxyz, pose]); rtypes = list(rtypes) + list(ltypes)
    gs = scoring.GridScorer(rxyz, rtypes, centre, size=22.0, spacing=0.5)
    for smi in lib.smiles:
        _, ty = scoring.type_ligand(prep.protonate_ligand(smi))
        for t in ty:
            gs.add_class(t.key())
    gs.grid = None
    pkl = SCRATCH / f"grid_{a.site}{a.tag}.pkl"
    pickle.dump(gs, open(pkl, "wb"))
    jobs = [(r.lib_id, r.smiles, a.starts, a.seed) for r in lib.itertuples()]
    with Pool(a.workers, initializer=init, initargs=(str(pkl),)) as p:
        rows = p.map(work, jobs, chunksize=1)
    df = pd.DataFrame(rows).merge(lib[["lib_id", "name", "tier", "mw", "charge", "n_stereo"]], on="lib_id")
    df["pose"] = df.pose.apply(json.dumps)
    df["engine"] = dock.ENGINE
    df.sort_values("score").to_csv(out, index=False)
    print(df.sort_values("score")[["lib_id", "name", "score", "heavy"]].head(12).to_string(index=False))
