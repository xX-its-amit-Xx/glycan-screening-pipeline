"""Stage 3 (real MM-GBSA on a protein-protein interface) + Stage 7 (short real MD) with OpenMM on CPU, Zika E dimer 5JHM chains A+B.
Bounded: energy minimisation, then --ps picoseconds of implicit-solvent (GBn2) Langevin MD at 300 K, 2 fs steps, snapshots every 1 ps.
This is a SMOKE-SCALE demonstration of the machinery, NOT a converged simulation: converged glycan MD is future work (docs/FUTURE_WORK.md).
python scripts/run_md.py --ps 6"""
import sys, json, time, argparse
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from openmm import app, unit, LangevinMiddleIntegrator, Platform
import openmm as mm
from glycanpipe import sites, mmgbsa
from glycanpipe.paths import RESULTS, SCRATCH

ap = argparse.ArgumentParser()
ap.add_argument("--ps", type=int, default=1)
ap.add_argument("--min-iter", type=int, default=150)
ap.add_argument("--threads", type=int, default=2)
a = ap.parse_args()
out = RESULTS / "md_zika_dimer.json"
if out.exists():
    print("done already"); sys.exit(0)
rec = sites.load_receptor("5JHM", "AB")
pdb = app.PDBFile(str(rec["pdb"]))
top, pos = pdb.topology, pdb.positions
ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
system = ff.createSystem(top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
integ = LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
ctx = mm.Context(system, integ, Platform.getPlatformByName("CPU"), {"Threads": str(a.threads)})
ctx.setPositions(pos)
t0 = time.time()
e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
mm.LocalEnergyMinimizer.minimize(ctx, 10.0, a.min_iter)
st = ctx.getState(getEnergy=True, getPositions=True)
emin = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
minpos = st.getPositions()
t_min = time.time() - t0
ca = [i for i, at in enumerate(top.atoms()) if at.name == "CA"]
ref = np.array(minpos.value_in_unit(unit.nanometer))[ca]
ctx.setVelocitiesToTemperature(300 * unit.kelvin, 11)
snaps, rmsd, rg, temp = [], [], [], []
t1 = time.time()
for ps in range(a.ps):
    integ.step(500)
    s = ctx.getState(getPositions=True, getEnergy=True)
    p = s.getPositions()
    x = np.array(p.value_in_unit(unit.nanometer))
    c = x[ca]
    # superpose-free RMSD of C-alpha after removing centre-of-mass drift (rigid-body drift is small over a few ps)
    rmsd.append(float(np.sqrt(((c - c.mean(0) - (ref - ref.mean(0))) ** 2).sum(1).mean()) * 10))
    rg.append(float(np.sqrt(((c - c.mean(0)) ** 2).sum(1).mean()) * 10))
    snaps.append(p)
t_md = time.time() - t1
rows = [mmgbsa.interface_mmgbsa(top, minpos, threads=a.threads)]
for p in snaps[:: max(1, len(snaps) // 3)]:
    rows.append(mmgbsa.interface_mmgbsa(top, p, threads=a.threads))
d = np.array([r["dG_bind_kJmol"] for r in rows])
res = dict(system="Zika E 5JHM chains A+B (crystallographic asymmetric unit; NOT asserted to be the biological dimer)", n_atoms=top.getNumAtoms(),
           force_field="amber14-all (ff14SB protein) + GBn2 implicit solvent (no salt term)", platform="OpenMM CPU", threads=a.threads,
           E_initial_kJmol=e0, E_minimised_kJmol=emin, minimise_s=round(t_min, 1), md_ps=a.ps, md_wall_s=round(t_md, 1),
           ca_rmsd_to_minimised_A=rmsd, ca_rg_A=rg, mmgbsa_snapshots=rows,
           dG_bind_mean_kJmol=float(d.mean()), dG_bind_sd_kJmol=float(d.std(ddof=1)) if len(d) > 1 else None,
           caveats=["no entropy term", "A-B interface of the crystal asymmetric unit may be a crystal contact", "few ps: statistics are illustrative only",
                    "protein-only; no glycan force field in this environment"])
json.dump(res, open(out, "w"), indent=1)
print(json.dumps({k: res[k] for k in ("n_atoms", "E_minimised_kJmol", "minimise_s", "md_wall_s", "dG_bind_mean_kJmol", "dG_bind_sd_kJmol")}, indent=1))
