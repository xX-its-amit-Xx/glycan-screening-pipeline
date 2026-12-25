"""Negative control: dock the mirror image (every stereocentre inverted) of the small library glycans and compare with the natural glycan.
A method that sees chirality should score the mirror image worse. Revised 2026-12-25 after the critique: every glycan with <= 36 heavy atoms
(not 10 random ones), 3 docking seeds per structure, a bootstrap CI over glycans, a paired Wilcoxon test, and a NATURAL-vs-NATURAL reference
(seed 0 vs the mean of seeds 101,102) that shows how big the difference is with no chirality change at all.
python scripts/run_mirror.py [--site hinge_pocket] -> results/mirror_control.csv, results/mirror_summary.json"""
import sys, json, argparse, pickle
from pathlib import Path
from multiprocessing import Pool
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
from glycanpipe import prep, dock, scoring
from glycanpipe.paths import RESULTS, SCRATCH, DATA

SEEDS = (0, 101, 102)
G = {}


def init(path):
    G["gs"] = pickle.load(open(path, "rb")); G["gs"].grid = None


def mirror_smiles(smi):
    return smi.replace("@@", "!").replace("@", "@@").replace("!", "@")   # swap every tetrahedral tag


def work(job):
    lid, smi = job
    out = {"lib_id": lid}
    for tag, s in (("natural", smi), ("mirror", mirror_smiles(smi))):
        mol = prep.protonate_ligand(s); mol, cids = prep.make_conformers(mol, n=60, seed=7)
        for k in {t.key() for t in scoring.type_ligand(mol)[1]}:
            G["gs"].add_class(k)
        out[tag] = [dock.dock_ligand(mol, cids, G["gs"], n_starts=64, seed=sd, top=1)[0][0][0] for sd in SEEDS]
    return out


def boot(x, n=5000, seed=0):
    rng = np.random.default_rng(seed); x = np.asarray(x)
    m = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(n)]
    return [round(float(np.percentile(m, 2.5)), 3), round(float(np.percentile(m, 97.5)), 3)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--site", default="hinge_pocket"); ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    out = RESULTS / "mirror_control.csv"
    if out.exists():
        sys.exit("done already")
    scr = pd.read_csv(RESULTS / f"screen_{a.site}.csv"); scr = scr[(scr.status == "ok") & (scr.heavy <= 36)]
    lib = pd.read_csv(DATA / "glycan_library.csv").set_index("lib_id")
    chiral = [l for l in scr.lib_id if lib.loc[l, "n_stereo"] > 0]       # an achiral molecule is its own mirror image: exclude
    pkl = SCRATCH / f"grid_{a.site}.pkl"
    with Pool(a.workers, initializer=init, initargs=(str(pkl),)) as p:
        rows = p.map(work, [(l, lib.loc[l, "smiles"]) for l in chiral], chunksize=1)
    df = pd.DataFrame([dict(lib_id=r["lib_id"], name=lib.loc[r["lib_id"], "name"], heavy=int(lib.loc[r["lib_id"], "heavy"]),
                            nat_s0=r["natural"][0], nat_s101=r["natural"][1], nat_s102=r["natural"][2],
                            mir_s0=r["mirror"][0], mir_s101=r["mirror"][1], mir_s102=r["mirror"][2]) for r in rows])
    df["score_natural"] = df[["nat_s0", "nat_s101", "nat_s102"]].mean(1)
    df["score_mirror"] = df[["mir_s0", "mir_s101", "mir_s102"]].mean(1)
    df["delta_mirror_minus_natural"] = df.score_mirror - df.score_natural          # negative = mirror image scores BETTER (the unwanted outcome)
    df["null_delta_natural_vs_natural"] = df.nat_s0 - df[["nat_s101", "nat_s102"]].mean(1)
    df["engine"] = dock.ENGINE; df["site"] = a.site
    df.to_csv(out, index=False)
    d, nd = df.delta_mirror_minus_natural.values, df.null_delta_natural_vs_natural.values
    ci, nci = boot(d), boot(nd)
    w = wilcoxon(d)
    summ = dict(engine=dock.ENGINE, site=a.site, n_glycans=int(len(df)), seeds=list(SEEDS), mean_delta=round(float(d.mean()), 3), ci95_mean_delta=ci,
                sd_delta=round(float(d.std(ddof=1)), 3), n_mirror_better=int((d < 0).sum()), wilcoxon_p=round(float(w.pvalue), 4),
                null_mean_delta_natural_vs_natural=round(float(nd.mean()), 3), null_ci95=nci, null_sd=round(float(nd.std(ddof=1)), 3),
                verdict=("mirror images score better than natural glycans (CI excludes 0): the toy score does not see chirality" if ci[1] < 0 else
                         "INCONCLUSIVE: the 95% CI of the mean mirror-minus-natural score includes 0"))
    json.dump(summ, open(RESULTS / "mirror_summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))
