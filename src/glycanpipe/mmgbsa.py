"""Stage 3 (REAL, for a protein-protein interface): single-trajectory end-state MM-GBSA with OpenMM.
dG_bind ~ <E_complex> - <E_A> - <E_B>, each E = force-field energy + implicit-solvent (GBn2 generalized Born + surface-area term)
evaluated on the SAME snapshot (A and B coordinates cut out of the complex). Conformational entropy (-T dS) is omitted, as is common
for ranking. For glycan ligands the identical code applies once the ligand has force-field parameters (GLYCAM06 / CHARMM36 / GAFF)."""
import numpy as np
from openmm import app, unit, LangevinMiddleIntegrator, Platform
import openmm as mm


def make_context(topology, positions, implicit="implicit/gbn2.xml", threads=2):
    ff = app.ForceField("amber14-all.xml", implicit)
    system = ff.createSystem(topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    integ = LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
    plat = Platform.getPlatformByName("CPU")
    ctx = mm.Context(system, integ, plat, {"Threads": str(threads)})
    ctx.setPositions(positions)
    return ctx, system, integ


def energy_of(topology, positions, **kw):
    ctx, system, integ = make_context(topology, positions, **kw)
    e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    del ctx
    return e


def split_chain_topology(topology, positions, chain_ids):
    mod = app.Modeller(topology, positions)
    keep = set(chain_ids)
    mod.delete([c for c in mod.topology.chains() if c.id not in keep])
    return mod.topology, mod.positions


def interface_mmgbsa(topology, positions, chain_a="A", chain_b="B", **kw):
    ec = energy_of(topology, positions, **kw)
    ta, pa = split_chain_topology(topology, positions, [chain_a])
    tb, pb = split_chain_topology(topology, positions, [chain_b])
    ea, eb = energy_of(ta, pa, **kw), energy_of(tb, pb, **kw)
    return dict(E_complex=ec, E_A=ea, E_B=eb, dG_bind_kJmol=ec - ea - eb)
