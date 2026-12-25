"""Stage 1: preparation. Protein (PDBFixer: fill gaps, add hydrogens at a stated pH) and ligand (protonation state,
3D conformer ensemble). Inputs/outputs are documented in docs/PIPELINE.md."""
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

# ionisable groups in glycans: carboxylic acids (sialic, uronic acids) and sulfates/sulfamates are anions at pH 7.4
_ACID = [("[CX3](=O)[OX2H1]", "[CX3](=O)[O-]"), ("[SX4](=O)(=O)[OX2H1]", "[SX4](=O)(=O)[O-]")]


def protonate_ligand(smiles: str, pH: float = 7.4):
    """Return an RDKit mol with explicit H. Acids are deprotonated when pH > 4 (sialic acid pKa ~2.6, sulfate < 1)."""
    m = Chem.MolFromSmiles(smiles)
    if pH > 4.0:
        for smarts, prod in _ACID:
            patt = Chem.MolFromSmarts(smarts)
            while m.HasSubstructMatch(patt):
                idx = m.GetSubstructMatch(patt)
                rw = Chem.RWMol(m)
                oxy = idx[-1]
                rw.GetAtomWithIdx(oxy).SetFormalCharge(-1)
                rw.GetAtomWithIdx(oxy).SetNumExplicitHs(0)
                Chem.SanitizeMol(rw)
                m = rw.GetMol()
    return Chem.AddHs(m)


def make_conformers(mol, n=60, seed=7, prune=0.5):
    """ETKDG (experimental-torsion distance geometry) ensemble, MMFF-relaxed, pruned for heavy-atom diversity."""
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    p.pruneRmsThresh = prune
    p.useRandomCoords = True
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n, params=p))
    if not cids:
        return mol, []
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
    return mol, cids


def prep_protein(pdb_in: Path, pdb_out: Path, chain: str = "A", pH: float = 7.4):
    """PDBFixer: keep one chain, drop water/heteroatoms, rebuild missing atoms, add hydrogens at pH."""
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile
    fx = PDBFixer(filename=str(pdb_in))
    fx.removeChains([i for i, c in enumerate(fx.topology.chains()) if c.id not in set(chain)])
    fx.removeHeterogens(keepWater=False)
    fx.findMissingResidues()
    fx.missingResidues = {}              # do not model long missing loops; only rebuild atoms of residues present
    fx.findNonstandardResidues()
    fx.replaceNonstandardResidues()
    fx.findMissingAtoms()
    fx.addMissingAtoms()
    fx.addMissingHydrogens(pH)
    with open(pdb_out, "w") as fh:
        PDBFile.writeFile(fx.topology, fx.positions, fh, keepIds=True)
    return fx


def coords_in_ligand_order(ligand_heavy, other):
    """Coordinates of `other` (same molecule, atoms in a DIFFERENT order, e.g. read from a PDB file) re-ordered to match `ligand_heavy`'s
    atom order. A PDB file lists atoms as C1,O1,C2,..., while atom types are assigned in SMILES/RDKit order; scoring coordinates against
    types without this map assigns types to the wrong atoms (the bug found by the 2026-12-25 critique in the first positive control)."""
    match = ligand_heavy.GetSubstructMatch(other)          # other-atom j <-> ligand-atom match[j]
    if len(match) != other.GetNumAtoms() or other.GetNumAtoms() != ligand_heavy.GetNumAtoms():
        raise ValueError("atoms of the two molecules could not be matched one-to-one")
    order = np.argsort(match)                              # order[i] = atom of `other` that is ligand atom i
    return other.GetConformer().GetPositions()[order], order
