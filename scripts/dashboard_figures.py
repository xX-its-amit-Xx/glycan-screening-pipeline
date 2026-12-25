"""Extra figures for the dashboard, drawn only from results/*.csv|json (no new data, no new numbers).
python scripts/dashboard_figures.py  ->  results/figures/F_*.png ... M_*.png
Every title says TOY ENGINE where a docking score is involved, and every panel states n and its source file."""
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"; F = R / "figures"; F.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 9})
GREEN, GREY, AMBER, RED, BLUE = "#2a9d74", "#7a8594", "#d9961a", "#d6455d", "#4a6fd1"


def save(fig, name):
    fig.tight_layout(); fig.savefig(F / name); plt.close(fig)


# F: seed repeatability, every glycan's five scores
sr = json.load(open(R / "seed_repeat.json"))
sc = np.array(sr["scores"]); order = np.argsort(sc.mean(1))
fig, ax = plt.subplots(figsize=(6.4, 3.6))
for i, j in enumerate(order):
    ax.plot([i, i], [sc[j].min(), sc[j].max()], c=GREY, lw=2, alpha=.6)
    ax.scatter([i] * sc.shape[1], sc[j], s=14, c=GREEN, zorder=3)
ax.set_xlabel(f"glycans (n = {sr['n']}), ordered by mean score"); ax.set_ylabel("best-pose score (lower = better)")
ax.set_xticks([])
ax.set_title(f"TOY ENGINE. Same glycan, {len(sr['seeds'])} seeds: grey bar = spread; mean spread {sr['mean_range_across_seeds']:.2f}\nsource: results/seed_repeat.json", fontsize=8)
save(fig, "F_seed_spread.png")

# G: mirror control
mc = pd.read_csv(R / "mirror_control.csv"); ms = json.load(open(R / "mirror_summary.json"))
fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.2), sharey=True)
for ax, col, ttl, c in ((axs[0], "delta_mirror_minus_natural", "mirror minus natural", GREEN), (axs[1], "null_delta_natural_vs_natural", "natural vs natural (reference)", GREY)):
    ax.hist(mc[col].dropna(), bins=14, color=c, edgecolor="white"); ax.axvline(0, c="k", lw=.8); ax.set_xlabel("score difference (lower = better)"); ax.set_title(ttl, fontsize=8)
axs[0].set_ylabel("glycans")
axs[0].axvline(ms["mean_delta"], c=RED, ls="--", lw=1); axs[1].axvline(ms["null_mean_delta_natural_vs_natural"], c=RED, ls="--", lw=1)
fig.suptitle(f"TOY ENGINE. Mirror-image control, n = {ms['n_glycans']} glycans; mean {ms['mean_delta']:+.2f} (CI {ms['ci95_mean_delta'][0]:+.2f} to {ms['ci95_mean_delta'][1]:+.2f}): inconclusive\nsource: results/mirror_control.csv, mirror_summary.json", fontsize=8)
save(fig, "G_mirror_control.png")

# H: top 10 at the hinge pocket against seed noise
hp = pd.read_csv(R / "screen_hinge_pocket.csv"); hp = hp[hp.status == "ok"].sort_values("score").head(10)
noise = sr["mean_range_across_seeds"]; best = hp.score.iloc[0]
fig, ax = plt.subplots(figsize=(6.4, 3.6))
y = np.arange(len(hp))[::-1]
ax.axvspan(best, best + noise, color=AMBER, alpha=.25, label=f"within seed noise of #1 (+{noise:.2f})")
ax.scatter(hp.score, y, s=46, c=[GREEN if s - best < noise else GREY for s in hp.score], zorder=3)
ax.set_yticks(y); ax.set_yticklabels([n[:34] for n in hp.name], fontsize=7); ax.set_xlabel("docking score (lower = better)"); ax.legend(fontsize=7, loc="upper right")
ax.set_title("TOY ENGINE. Top 10 at the hinge pocket (one seed; n = 44 docked)\na tier, not a ranking. source: results/screen_hinge_pocket.csv, seed_repeat.json", fontsize=8)
save(fig, "H_top10_noise.png")

# I: score distributions at the two sites
kr = pd.read_csv(R / "screen_kr_patch.csv"); kr = kr[kr.status == "ok"]; hp_all = pd.read_csv(R / "screen_hinge_pocket.csv"); hp_all = hp_all[hp_all.status == "ok"]
fig, ax = plt.subplots(figsize=(6.4, 3.2))
bins = np.linspace(min(kr.score.min(), hp_all.score.min()), max(kr.score.max(), hp_all.score.max()), 16)
ax.hist(hp_all.score, bins=bins, alpha=.7, color=GREEN, label=f"hinge pocket (n = {len(hp_all)})"); ax.hist(kr.score, bins=bins, alpha=.6, color=BLUE, label=f"Lys/Arg patch (n = {len(kr)})")
ax.set_xlabel("best-pose docking score (lower = better)"); ax.set_ylabel("glycans"); ax.legend(fontsize=7)
ax.set_title("TOY ENGINE. How scores spread at the two sites (same glycans, one seed)\nsource: results/screen_hinge_pocket.csv, screen_kr_patch.csv", fontsize=8)
save(fig, "I_score_distribution.png")

# J: charge groups
rs = pd.read_csv(R / "rescoring.csv"); g = rs[rs.site == "kr_patch"] if "kr_patch" in set(rs.site) else rs
grp = g.groupby("net_charge").rank_shift.agg(["mean", "count"]).reset_index().sort_values("net_charge")
fig, ax = plt.subplots(figsize=(6.0, 3.2))
ax.bar(grp.net_charge.astype(str), grp["mean"], color=[GREEN if m > 0 else RED for m in grp["mean"]])
for i, (m, n) in enumerate(zip(grp["mean"], grp["count"])):
    ax.text(i, m + (.4 if m >= 0 else -.4), f"n={n}", ha="center", va="bottom" if m >= 0 else "top", fontsize=8)
ax.axhline(0, c="k", lw=.8); ax.set_xlabel("net charge of the glycan"); ax.set_ylabel("mean rank shift (positive = climbs under charge-aware scoring)")
ax.set_title("TOY ENGINE. Rank shift by charge at the Lys/Arg patch; charged groups hold 1 to 9 glycans: anecdotes\nsource: results/rescoring.csv", fontsize=8)
save(fig, "J_charge_groups.png")

# K: re-docking poses, score vs distance from the crystal pose
rd = json.load(open(R / "redock_bog_1oke.json")); p = pd.DataFrame(rd["poses"])
fig, ax = plt.subplots(figsize=(6.0, 3.4))
ax.scatter(p.rmsd_to_crystal, p.score, c=[GREEN if x <= 2 else GREY for x in p.rmsd_to_crystal], s=36)
ax.axvline(2, ls="--", c="k", lw=.8); ax.axhline(rd["crystal_pose_score"], c=AMBER, lw=1, label=f"crystal pose scored in our function ({rd['crystal_pose_score']:.2f})")
ax.set_xlabel("RMSD to the crystal pose (A)"); ax.set_ylabel("pose score (lower = better)"); ax.legend(fontsize=7)
ax.set_title(f"TOY ENGINE. The {len(p)} best poses of the positive control (n = 1 ligand): score vs distance from truth\nsource: results/redock_bog_1oke.json", fontsize=8)
save(fig, "K_redock_score_vs_rmsd.png")

# L: metadynamics scan as a table of colours
ms_ = pd.read_csv(R / "metad_scan.csv")
piv = ms_.pivot_table(index="bias_factor", columns="hill_height_kT", values="fraction_escaped", aggfunc="mean")
fig, ax = plt.subplots(figsize=(6.4, 2.6))
im = ax.imshow(piv.values, aspect="auto", cmap="Greens", vmin=0, vmax=1)
ax.set_xticks(range(piv.shape[1])); ax.set_xticklabels([f"{c:g}" for c in piv.columns], fontsize=7); ax.set_yticks(range(piv.shape[0])); ax.set_yticklabels([str(i) for i in piv.index], fontsize=7)
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v = piv.values[i, j]
        if v == v: ax.text(j, i, f"{v:.0%}", ha="center", va="center", fontsize=7, color="white" if v > .6 else "black")
ax.set_xlabel("hill height (kT)"); ax.set_ylabel("bias factor"); fig.colorbar(im, ax=ax, label="fraction of replicas escaped")
ax.set_title(f"Toy double-well metadynamics: {int(ms_.replicas.iloc[0])} replicas per cell (blank = not run)\nsource: results/metad_scan.csv", fontsize=8)
save(fig, "L_metad_scan.png")

# M: correlation forest from size_bias.json
sb = json.load(open(R / "size_bias.json")); rows = []
for s, b in sb.items():
    lab = s.replace("_", " ")
    rows += [(f"{lab}: docking vs charge-aware", b["spearman_dock_vs_toymm"], *b["ci95_dock_vs_toymm"]),
             (f"{lab}: docking score vs size", b["spearman_dockscore_vs_heavy_atoms"], *b["ci95_dockscore_vs_heavy"]),
             (f"{lab}: partial, docking vs charge-aware", b["partial_spearman_dock_vs_toymm_given_heavy_atoms"], *b["ci95_partial_spearman"])]
fig, ax = plt.subplots(figsize=(6.6, 3.4)); y = np.arange(len(rows))[::-1]
for yy, (lab, m, lo, hi) in zip(y, rows):
    ax.plot([lo, hi], [yy, yy], c=GREY, lw=2); ax.scatter([m], [yy], c=GREEN, zorder=3)
ax.axvline(0, c="k", lw=.8); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7); ax.set_xlabel("Spearman rank correlation, 95% bootstrap interval")
ax.set_title(f"TOY ENGINE. Scores vs size and vs each other (n = {sb[next(iter(sb))]['n']} glycans per site)\nsource: results/size_bias.json", fontsize=8)
save(fig, "M_correlations.png")
print("wrote", sorted(f.name for f in F.glob("*.png")))
