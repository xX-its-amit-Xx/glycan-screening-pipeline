"""Receptor loading, homology transfer of a binding site between two structures, pocket description."""
from pathlib import Path
import numpy as np
from openmm.app import PDBFile
from Bio.PDB import PDBParser, Superimposer
from Bio.Data.IUPACData import protein_letters_3to1
from Bio import Align
from . import prep, scoring
from .paths import RAW, SCRATCH

PREP = SCRATCH / "prepared"
PREP.mkdir(parents=True, exist_ok=True)


def load_receptor(pdb_id: str, chain: str = "A", pH: float = 7.4):
    out = PREP / f"{pdb_id.lower()}_{chain}_H.pdb"
    if not out.exists():
        prep.prep_protein(RAW / f"{pdb_id.lower()}.pdb", out, chain, pH)
    pdb = PDBFile(str(out))
    pos = np.array(pdb.positions.value_in_unit(pdb.positions.unit)) * 10.0  # nm -> A
    idx, types = scoring.type_receptor(pdb.topology)
    return dict(pdb=out, topology=pdb.topology, xyz=pos[idx], types=types, all_xyz=pos)


def _ca(structure, chain):
    return {r.id[1]: r["CA"] for r in structure[0][chain] if r.id[0] == " " and "CA" in r}


def _seq(structure, chain):
    res = [r for r in structure[0][chain] if r.id[0] == " " and "CA" in r]
    s = "".join(protein_letters_3to1.get(r.get_resname().capitalize(), "X") for r in res)
    return s, res


def align_transform(mobile_pdb, mobile_chain, ref_pdb, ref_chain):
    """Global sequence alignment, then CA superposition over aligned pairs. Returns rotation, translation, rmsd, identity, n."""
    parser = PDBParser(QUIET=True)
    m, r = parser.get_structure("m", str(mobile_pdb)), parser.get_structure("r", str(ref_pdb))
    sm, rm = _seq(m, mobile_chain)
    sr, rr = _seq(r, ref_chain)
    al = Align.PairwiseAligner()
    al.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score = -10, -0.5
    al.mode = "global"
    a = al.align(sm, sr)[0]
    pairs = []
    for (s1, e1), (s2, e2) in zip(*a.aligned):
        for k in range(e1 - s1):
            pairs.append((rm[s1 + k], rr[s2 + k]))
    ident = sum(p[0].get_resname() == p[1].get_resname() for p in pairs) / max(len(pairs), 1)
    sup = Superimposer()
    # two passes: drop pairs >4 A after first fit (loops / insertions), refit
    f, mo = [p[0]["CA"] for p in pairs], [p[1]["CA"] for p in pairs]
    sup.set_atoms(mo, f)
    rot, tran = sup.rotran
    d = np.array([np.linalg.norm(np.dot(x.coord, rot) + tran - y.coord) for x, y in zip(f, mo)])
    keep = d < 4.0
    sup.set_atoms([c for c, k in zip(mo, keep) if k], [c for c, k in zip(f, keep) if k])
    rot, tran = sup.rotran
    return dict(rot=rot, tran=tran, rmsd=float(sup.rms), identity=float(ident), n_pairs=int(keep.sum()), n_aligned=len(pairs))


def apply(xyz, tf):
    """Move coordinates from the mobile frame into the reference frame (Bio.PDB convention: x @ rot + tran)."""
    return xyz @ tf["rot"] + tf["tran"]


def residues_near(receptor, point, cutoff=4.5):
    res = {}
    for a in receptor["topology"].atoms():
        pass
    atoms = list(receptor["topology"].atoms())
    d = np.linalg.norm(receptor["all_xyz"] - np.asarray(point), axis=1)
    for a, dd in zip(atoms, d):
        if dd < cutoff and a.element.symbol != "H":
            res[(a.residue.id, a.residue.name)] = 1
    return sorted(res, key=lambda x: int(x[0]))
