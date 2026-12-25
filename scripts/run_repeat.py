"""Seed repeatability of the toy docker: re-dock a subset with 5 docking seeds (same conformers), report mean pairwise rank correlation with a
bootstrap CI over glycans, and per-glycan score spread. Revised 2026-12-25 (20 glycans, 5 seeds, CI).
python scripts/run_repeat.py -> results/seed_repeat.json"""
import sys, json, pickle, itertools
from pathlib import Path
from multiprocessing import Pool
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from glycanpipe import prep, dock
from glycanpipe.paths import RESULTS, SCRATCH, DATA
SEEDS = (0, 101, 102, 103, 104)
site = "hinge_pocket"
G = {}


def init(path):
    G["gs"] = pickle.load(open(path, "rb")); G["gs"].grid = None


def work(job):
    lid, smi = job
    mol = prep.protonate_ligand(smi); mol, cids = prep.make_conformers(mol, n=60, seed=7)
    return [dock.dock_ligand(mol, cids, G["gs"], n_starts=64, seed=s, top=1)[0][0][0] for s in SEEDS]


def mean_pairwise(M):
    return float(np.mean([spearmanr(M[:, i], M[:, j])[0] for i, j in itertools.combinations(range(M.shape[1]), 2)]))


if __name__ == "__main__":
    out = RESULTS / "seed_repeat.json"
    if out.exists():
        sys.exit("done already")
    scr = pd.read_csv(RESULTS / f"screen_{site}.csv"); scr = scr[scr.status == "ok"]
    lib = pd.read_csv(DATA / "glycan_library.csv").set_index("lib_id")
    sub = scr[scr.heavy <= 40].sample(20, random_state=1)
    with Pool(int(__import__("os").environ.get("CONTROL_WORKERS", "2")), initializer=init, initargs=(str(SCRATCH / f"grid_{site}.pkl"),)) as p:
        M = np.array(p.map(work, [(r.lib_id, lib.loc[r.lib_id, "smiles"]) for r in sub.itertuples()], chunksize=1))   # glycans x seeds
    rng = np.random.default_rng(0)
    bs = [mean_pairwise(M[rng.integers(0, len(M), len(M))]) for _ in range(500)]
    sd = M.std(axis=1, ddof=1)
    # top-3 reproducibility: is the best glycan of the subset the same under each seed?
    best = [int(np.argmin(M[:, j])) for j in range(M.shape[1])]
    res = dict(engine=dock.ENGINE, n=int(len(sub)), seeds=list(SEEDS), mean_pairwise_spearman=round(mean_pairwise(M), 3),
               ci95_mean_pairwise_spearman=[round(float(np.percentile(bs, 2.5)), 3), round(float(np.percentile(bs, 97.5)), 3)],
               mean_per_glycan_score_sd=round(float(sd.mean()), 3), max_per_glycan_score_sd=round(float(sd.max()), 3),
               mean_range_across_seeds=round(float((M.max(1) - M.min(1)).mean()), 3), n_positive_scores=int((M > 0).sum()), n_scores=int(M.size),
               score_range=[round(float(M.min()), 3), round(float(M.max()), 3)], best_glycan_index_per_seed=best, lib_ids=list(sub.lib_id),
               scores=M.round(3).tolist())
    json.dump(res, open(out, "w"), indent=1); print({k: v for k, v in res.items() if k not in ("scores", "lib_ids")})
