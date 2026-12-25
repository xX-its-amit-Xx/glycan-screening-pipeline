"""Figures and summary numbers from results/*.csv|json. python scripts/analyze.py -> results/figures/*.png, results/summary.json"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from glycanpipe import metad_toy as M
R = ROOT / "results"; F = R / "figures"; F.mkdir(exist_ok=True)
S = {}
plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9})

# A: positive control
d = json.load(open(R / "redock_bog_1oke.json"))
p = pd.DataFrame(d["poses"])
fig, ax = plt.subplots(figsize=(5.2, 3))
ax.bar(p["rank"], p.rmsd_to_crystal, color=["#5ec8a0" if x <= 2 else "#98a2b3" for x in p.rmsd_to_crystal])
ax.axhline(2, ls="--", c="k", lw=.8); ax.set_xlabel("docked pose rank"); ax.set_ylabel("RMSD to crystal pose (A)")
ax.set_title("TOY ENGINE. Sanity check (n=1): re-docking octyl-glucoside, dengue E (1OKE)", fontsize=8)
fig.tight_layout(); fig.savefig(F / "A_redock.png"); plt.close(fig)
S["redock"] = dict(engine=d["engine"]["engine_used"], top1_rmsd=d["top1_rmsd"], best_rmsd=d["best_rmsd"], n_poses=len(p), crystal_pose_score=d["crystal_pose_score"], crystal_pose_relaxed_score=d["crystal_pose_relaxed_score"], crystal_relaxed_shift_A=d["crystal_relaxed_shift_A"], best_score=float(p.score.min()), displaced_box_top1_rmsd=d["displaced_box_4A"]["top1_rmsd"])

# B/C: rescoring and size bias
if (R / "rescoring.csv").exists():
    r = pd.read_csv(R / "rescoring.csv")
    sites = list(r.site.unique())
    fig, axs = plt.subplots(1, len(sites), figsize=(5 * len(sites), 4), squeeze=False)
    for ax, s in zip(axs[0], sites):
        g = r[r.site == s]
        for ch, c in ((0, "#98a2b3"), (-1, "#f2b84b"), (-2, "#f7768e"), (-3, "#bb9af7"), (-4, "#7aa2f7")):
            h = g[g.net_charge == ch]
            if len(h): ax.scatter(h.rank_dock, h.rank_mm, c=c, s=28, label=f"net charge {ch}")
        ax.plot([0, len(g)], [0, len(g)], c="k", lw=.5); ax.set_xlabel("rank by Vina-style docking score (1 = best)"); ax.set_ylabel("rank by charge-aware toy MM energy")
        ax.set_title("TOY ENGINE: " + s.replace("_", " "), fontsize=9)
    axs[0][0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(F / "B_rank_shift.png"); plt.close(fig)
    fig, axs = plt.subplots(1, len(sites), figsize=(5 * len(sites), 3.4), squeeze=False)
    for ax, s in zip(axs[0], sites):
        g = r[r.site == s]; rho = spearmanr(g.heavy, g.score)[0]
        ax.scatter(g.heavy, g.score, s=20, c="#5ec8a0"); ax.set_xlabel("heavy atoms in the glycan"); ax.set_ylabel("docking score (lower = better)")
        ax.set_title(f"TOY ENGINE, {s.replace('_', ' ')}: Spearman(size, score) = {rho:.2f}", fontsize=9)
    fig.tight_layout(); fig.savefig(F / "C_size_bias.png"); plt.close(fig)
    S["rescoring"] = json.load(open(R / "size_bias.json")); S["engine"] = "toy-rigid-conformer (NOT AutoDock Vina); metadynamics panel is a 1-D teaching model"
    S["top_by_site"] = {}
    for s in sites:
        g = r[r.site == s]
        S["top_by_site"][s] = dict(dock=g.nsmallest(6, "score")[["name", "net_charge", "score", "toy_mm_kJmol"]].round(2).to_dict("records"),
                                    mm=g.nsmallest(6, "toy_mm_kJmol")[["name", "net_charge", "score", "toy_mm_kJmol"]].round(2).to_dict("records"))

# D: metadynamics toy
tr0, _, _ = M.run(height=0.0, n_steps=40000, seed=2)
tr1, hc, hh = M.run(height=0.3, bias_factor=8.0, n_steps=40000, seed=2)
grid = np.linspace(-1.8, 1.8, 300)
fes = M.fes_estimate(hc, hh, 0.15, grid, 8.0); true = M.potential(grid) - M.potential(grid).min()
fig, axs = plt.subplots(1, 2, figsize=(9, 3.2))
axs[0].plot(tr0, lw=.5, c="#98a2b3", label="unbiased: stuck"); axs[0].plot(tr1, lw=.5, c="#5ec8a0", label="well-tempered metadynamics"); axs[0].legend(fontsize=7)
axs[0].set_title("1-D teaching model (no docking engine)", fontsize=8); axs[0].set_xlabel("step"); axs[0].set_ylabel("collective variable (pose coordinate)")
axs[1].plot(grid, true, c="k", label="true landscape"); axs[1].plot(grid, fes, c="#5ec8a0", label="recovered from the bias"); axs[1].legend(fontsize=7)
axs[1].set_xlabel("collective variable"); axs[1].set_ylabel("free energy (kT)")
fig.tight_layout(); fig.savefig(F / "D_metadynamics_toy.png"); plt.close(fig)
S["metad"] = dict(crossings_unbiased=M.crossings(tr0), crossings_wt=M.crossings(tr1), fes_max_abs_err_kT=float(np.abs(fes[(grid > -1.2) & (grid < 1.2)] - true[(grid > -1.2) & (grid < 1.2)]).max()))

# E/F: controls
for name, fn in (("mirror_control", "mirror_control.csv"), ("seed_repeat", "seed_repeat.json")):
    f = R / fn
    if f.exists():
        S[name] = json.load(open(f)) if fn.endswith("json") else json.load(open(R / "mirror_summary.json"))
if (R / "cofactor_swap.csv").exists():
    c = pd.read_csv(R / "cofactor_swap.csv")
    fig, ax = plt.subplots(figsize=(4.6, 4))
    ax.scatter(c.rank_before, c.rank_after, s=22, c="#7aa2f7"); ax.plot([0, len(c)], [0, len(c)], c="k", lw=.5)
    ax.set_xlabel("rank, empty site"); ax.set_ylabel("rank, competitor glycan pre-bound"); ax.set_title("TOY ENGINE: competitor swap (hinge pocket)", fontsize=9)
    fig.tight_layout(); fig.savefig(F / "E_cofactor_swap.png"); plt.close(fig)
    S["cofactor"] = dict(engine="toy-rigid-conformer (NOT AutoDock Vina)", spearman=float(spearmanr(c.rank_before, c.rank_after)[0]), n=len(c), competitor=str(c.competitor.iloc[0]))
for f in ("md_zika_dimer.json", "sites.json"):
    if (R / f).exists():
        S[f.split(".")[0]] = json.load(open(R / f))
json.dump(S, open(R / "summary.json", "w"), indent=1, default=str)
print(json.dumps({k: (v if k in ("redock", "metad", "cofactor") else "...") for k, v in S.items()}, indent=1, default=str))
