"""Stage 2: docking. THIS MODULE ALWAYS RUNS THE BUNDLED TOY docker (rigid conformers, random multi-start local optimisation of a
Vina-style function re-implemented in scoring.py). It never calls AutoDock Vina, smina, gnina or any other engine, even if one is
installed. `engine_report()` therefore always says "toy-rigid-conformer"; it also lists any real engines it FOUND on PATH
(`installed_but_not_called`) so a reader can see that a real engine exists and was not used. To get production numbers, run a real
engine yourself on the same prepared receptor and ligands (see docs/PIPELINE.md, stage 2)."""
import shutil
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Rot
from rdkit.Chem import rdMolDescriptors
from . import prep, scoring

ENGINE = "toy-rigid-conformer (this repo; NOT AutoDock Vina)"


def engine_report():
    found = {x: shutil.which(x) for x in ("vina", "smina", "gnina", "qvina2", "obabel")}
    try:
        import vina  # noqa: F401
        found["python-vina"] = "importable"
    except Exception:
        found["python-vina"] = None
    return {"engine_used": ENGINE, "is_real_engine": False,
            "installed_but_not_called": [k for k, v in found.items() if v and k != "obabel"], "detected": found}


def _pose_xyz(base, rv, t, centre):
    return Rot.from_rotvec(rv).apply(base - centre) + centre + t


def dock_ligand(mol, cids, gs, n_starts=96, seed=0, top=5, cluster_rmsd=2.0):
    """Random multi-start local optimisation of rigid conformers on the grid. Returns list of (score, conf id, xyz)."""
    rng = np.random.default_rng(seed)
    idx, types = scoring.type_ligand(mol)
    keys = [t.key() for t in types]
    for k in set(keys):
        gs.add_class(k)
    n_rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    confs = {c: mol.GetConformer(c).GetPositions()[idx] for c in cids}
    results = []
    for s in range(n_starts):
        c = cids[rng.integers(len(cids))]
        base = confs[c]
        cen = base.mean(0)
        rv0 = Rot.random(random_state=int(rng.integers(1 << 31))).as_rotvec()
        t0 = gs.centre + rng.uniform(-gs.size / 4, gs.size / 4, 3) - cen

        def f(p):
            return gs.score(_pose_xyz(base, p[:3], p[3:], cen), keys, n_rot)
        r = minimize(f, np.r_[rv0, t0], method="L-BFGS-B", options={"maxiter": 60, "eps": 1e-2})
        results.append((r.fun, c, _pose_xyz(base, r.x[:3], r.x[3:], cen)))
    results.sort(key=lambda x: x[0])
    kept = []
    for sc, c, xyz in results:
        if all(np.sqrt(((xyz - k[2]) ** 2).sum(1).mean()) > cluster_rmsd for k in kept):
            kept.append((sc, c, xyz))
        if len(kept) >= top:
            break
    return kept, idx, keys, n_rot
