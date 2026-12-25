"""Stage 3 (TOY): a physics-flavoured second opinion on docked poses: Coulomb (distance-dependent dielectric 4r) + 12-6 Lennard-Jones
between protein atoms (charges/LJ from the Amber ff14SB parameters shipped with OpenMM) and the ligand's heavy atoms
(Gasteiger charges, hydrogens folded into their heavy atom, generic LJ). NO solvation term: that is exactly what real MM-GBSA adds
(see mmgbsa.py), so this score over-rewards charge. It exists to show that a charge-blind score (Vina-style) and a charge-aware score
disagree for sulfated and sialylated glycans, which is the reason rescoring is a separate stage."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from openmm import app, NonbondedForce, unit

LJ = {"C": (3.40, 0.36), "N": (3.25, 0.71), "O": (2.96, 0.88), "S": (3.56, 1.05)}  # sigma (A), eps (kJ/mol), generic Amber-like


def protein_params(pdb_path):
    pdb = app.PDBFile(str(pdb_path))
    ff = app.ForceField("amber14-all.xml")
    sysm = ff.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff)
    nb = [f for f in sysm.getForces() if isinstance(f, NonbondedForce)][0]
    q, sig, eps = [], [], []
    for i in range(nb.getNumParticles()):
        c, s, e = nb.getParticleParameters(i)
        q.append(c.value_in_unit(unit.elementary_charge)); sig.append(s.value_in_unit(unit.angstrom)); eps.append(e.value_in_unit(unit.kilojoule_per_mole))
    xyz = np.array(pdb.positions.value_in_unit(unit.angstrom))
    return xyz, np.array(q), np.array(sig), np.array(eps)


def ligand_united_params(mol):
    """Heavy-atom charges (Gasteiger, H charge added to parent) and LJ for an RDKit mol with explicit H."""
    AllChem.ComputeGasteigerCharges(mol)
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    q = []
    for a in heavy:
        c = float(a.GetProp("_GasteigerCharge"))
        c += sum(float(n.GetProp("_GasteigerCharge")) for n in a.GetNeighbors() if n.GetAtomicNum() == 1)
        q.append(c)
    lj = [LJ.get(a.GetSymbol(), (3.4, 0.4)) for a in heavy]
    return np.array(q), np.array([l[0] for l in lj]), np.array([l[1] for l in lj])


def interaction_energy(prot, lig_xyz, lig_q, lig_sig, lig_eps, cutoff=12.0):
    pxyz, pq, psig, peps = prot
    d = np.linalg.norm(lig_xyz[:, None, :] - pxyz[None, :, :], axis=2)
    d = np.maximum(d, 0.8)
    m = d < cutoff
    # Coulomb with distance-dependent dielectric eps = 4 r (r in A): E[kJ/mol] = 138.935 * q_i q_j / (eps * r_nm) = 1389.35 q_i q_j / (4 r_A^2)
    coul = 1389.35 * (lig_q[:, None] * pq[None, :]) / (4.0 * d * d)
    sig = 0.5 * (lig_sig[:, None] + psig[None, :])
    eps = np.sqrt(lig_eps[:, None] * peps[None, :])
    x6 = (sig / d) ** 6
    lj = 4 * eps * (x6 * x6 - x6)
    lj = np.minimum(lj, 50.0)
    return float(np.where(m, coul + lj, 0.0).sum())
