"""Vina-style empirical scoring function, re-implemented from its published functional form (Trott & Olson 2010, J Comput Chem 31:455).
It is NOT the AutoDock Vina program and is not validated against it: use it to learn the stage; use real Vina/smina/gnina for production numbers.

PROVENANCE OF THE WEIGHTS. The six constants in W were first TYPED FROM MEMORY by the builder. On 2026-12-25 they were checked against
Table 1 of the paper (read method FULL: author manuscript PMC3041641, text obtained through the PubMed full-text tool): all six match, as do
the functional forms (gauss1, gauss2, repulsion, hydrophobic ramp 0.5-1.5 A, hydrogen-bond ramp 0 to -0.7 A, 8 A cutoff, division by
1 + w*N_rot). Matching the paper does not make this the Vina program. KNOWN DEVIATIONS (each can change ranks):
  - rotor count: RDKit CalcNumRotatableBonds, not Vina's own count of active torsions;
  - atom typing is simplified: a carbon is hydrophobic if it has no N/O neighbour (halogen and S neighbours are ignored); a ligand N is a
    donor if it has an H and never an acceptor; a receptor N is an acceptor only in histidine;
  - rigid conformers only (no torsional search), no intramolecular term, a 22 A cubic grid with trilinear interpolation, no gradient search;
  - the search is random multi-start L-BFGS, not Vina's iterated local search;
  - a score can be positive (an unfavourable 'best' pose); positive scores occur in the seed-repeat control (results/seed_repeat.json).
"""
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

W = dict(gauss1=-0.0356, gauss2=-0.00516, repulsion=0.840, hydrophobic=-0.0351, hbond=-0.587, rot=0.0585)
RADIUS = {"C": 1.9, "N": 1.8, "O": 1.7, "S": 2.0, "P": 2.1, "F": 1.5, "Cl": 1.8, "Br": 2.0, "I": 2.2}
CUTOFF = 8.0


class AType:
    """Heavy-atom class: element, hydrophobic, H-bond donor, H-bond acceptor."""
    def __init__(self, el, hyd, don, acc):
        self.el, self.hyd, self.don, self.acc = el, hyd, don, acc
        self.r = RADIUS.get(el, 1.9)

    def key(self):
        return (self.el, self.hyd, self.don, self.acc)


def pair_terms(d_surf, hyd_pair, hb_pair):
    """The five Vina terms for surface distances d_surf (A), vectorised."""
    g1 = np.exp(-(d_surf / 0.5) ** 2)
    g2 = np.exp(-((d_surf - 3.0) / 2.0) ** 2)
    rep = np.where(d_surf < 0, d_surf ** 2, 0.0)
    hyd = np.where(hyd_pair, np.clip(1.5 - d_surf, 0.0, 1.0), 0.0)
    hb = np.where(hb_pair, np.clip(-d_surf / 0.7, 0.0, 1.0), 0.0)
    return W["gauss1"] * g1 + W["gauss2"] * g2 + W["repulsion"] * rep + W["hydrophobic"] * hyd + W["hbond"] * hb


def type_receptor(topology):
    """Heavy-atom types for a PDBFixer/OpenMM topology (has bonds + hydrogens)."""
    atoms = list(topology.atoms())
    nbr = {a.index: [] for a in atoms}
    for b in topology.bonds():
        nbr[b[0].index].append(b[1])
        nbr[b[1].index].append(b[0])
    idx, types = [], []
    for a in atoms:
        el = a.element.symbol
        if el == "H":
            continue
        nb = nbr[a.index]
        nH = sum(n.element.symbol == "H" for n in nb)
        hetero = any(n.element.symbol in ("N", "O") for n in nb)
        if el == "C":
            t = AType("C", not hetero, False, False)
        elif el == "N":
            t = AType("N", False, nH > 0, nH == 0 and a.residue.name == "HIS")
        elif el == "O":
            t = AType("O", False, nH > 0, True)
        elif el == "S":
            t = AType("S", False, False, False)
        else:
            t = AType(el, False, False, False)
        idx.append(a.index)
        types.append(t)
    return np.array(idx), types


def type_ligand(mol):
    """Heavy-atom types of an RDKit mol with explicit H; returns (heavy atom indices, types)."""
    idx, types = [], []
    for a in mol.GetAtoms():
        el = a.GetSymbol()
        if el == "H":
            continue
        nH = a.GetTotalNumHs()
        hetero = any(n.GetSymbol() in ("N", "O") for n in a.GetNeighbors())
        if el == "C":
            t = AType("C", not hetero, False, False)
        elif el == "N":
            t = AType("N", False, nH > 0, False)
        elif el == "O":
            t = AType("O", False, nH > 0, True)
        else:
            t = AType(el, False, False, False)
        idx.append(a.GetIdx())
        types.append(t)
    return np.array(idx), types


class GridScorer:
    """Pre-computed affinity maps (one per ligand atom class) over a cubic box, like AutoDock/Vina grids."""
    def __init__(self, rec_xyz, rec_types, centre, size=24.0, spacing=0.5, lig_classes=()):
        self.centre = np.asarray(centre, float)
        self.size, self.spacing = size, spacing
        n = int(round(size / spacing)) + 1
        self.n = n
        ax = np.linspace(-size / 2, size / 2, n)
        gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
        self.grid = np.stack([gx, gy, gz], -1).reshape(-1, 3) + self.centre
        near = np.linalg.norm(rec_xyz - self.centre, axis=1) < size * 0.87 + CUTOFF
        self.rxyz = rec_xyz[near]
        self.rt = [t for t, k in zip(rec_types, near) if k]
        self.rr = np.array([t.r for t in self.rt])
        self.rhyd = np.array([t.hyd for t in self.rt])
        self.rdon = np.array([t.don for t in self.rt])
        self.racc = np.array([t.acc for t in self.rt])
        self.tree = cKDTree(self.rxyz)
        self.maps = {}
        for c in lig_classes:
            self.add_class(c)

    def add_class(self, key):
        if key in self.maps:
            return
        el, hyd, don, acc = key
        r = RADIUS.get(el, 1.9)
        out = np.zeros(len(self.grid))
        for s in range(0, len(self.grid), 8000):
            g = self.grid[s:s + 8000]
            d = np.linalg.norm(g[:, None, :] - self.rxyz[None, :, :], axis=2)
            m = d < CUTOFF
            ds = d - r - self.rr[None, :]
            hyd_pair = (bool(hyd) & self.rhyd)[None, :]
            hb_pair = ((bool(don) & self.racc) | (bool(acc) & self.rdon))[None, :]
            e = pair_terms(ds, np.broadcast_to(hyd_pair, d.shape), np.broadcast_to(hb_pair, d.shape))
            out[s:s + 8000] = np.where(m, e, 0.0).sum(1)
        self.maps[key] = out.reshape(self.n, self.n, self.n)

    def score(self, xyz, keys, n_rot):
        """Sum of interpolated per-atom energies, divided by (1 + w_rot * n_rot); plus a soft wall at the box edge."""
        f = (xyz - (self.centre - self.size / 2)) / self.spacing
        e = 0.0
        for k in sorted(set(keys)):          # sorted: set order changes with PYTHONHASHSEED and made repeated runs differ by float round-off amplified by the optimiser
            sel = [i for i, kk in enumerate(keys) if kk == k]
            e += map_coordinates(self.maps[k], f[sel].T, order=1, mode="nearest").sum()
        out = np.maximum(np.abs(xyz - self.centre) - self.size / 2 + 1.0, 0.0)
        e += 5.0 * float((out ** 2).sum())
        return e / (1.0 + W["rot"] * n_rot)
