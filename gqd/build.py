"""Build hexagonal graphene quantum dots (GQDs) from the graphene lattice.

The D6h series benzene -> coronene -> circumcoronene -> ... has formula
C(6n^2)H(6n), where n is the number of rings along one edge of the hexagon.
Structures are generated geometrically on the honeycomb lattice, hydrogens
are added to the edge carbons, and the result is turned into an RDKit
molecule (bond perception, formula, SMILES) and an ASE Atoms object.
"""
from __future__ import annotations

import numpy as np
from ase import Atoms
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds, rdMolDescriptors

CC_BOND = 1.42   # graphene C-C bond length (Angstrom)
CH_BOND = 1.09   # aromatic C-H bond length (Angstrom)

NAMES = {
    1: "benzene",
    2: "coronene",
    3: "circumcoronene",
    4: "circumcircumcoronene",
    5: "C150H30",
    6: "C216H36",
}


def ring_centres(n: int) -> np.ndarray:
    """Centres of the benzene rings in a hexagonal flake with n rings per edge."""
    a = np.sqrt(3) * CC_BOND          # graphene lattice constant, 2.46 A
    a1 = np.array([a, 0.0])
    a2 = np.array([a / 2, a * np.sqrt(3) / 2])
    k = n - 1
    centres = []
    for q in range(-k, k + 1):
        for r in range(-k, k + 1):
            if max(abs(q), abs(r), abs(q + r)) <= k:
                centres.append(q * a1 + r * a2)
    return np.array(centres)


def carbon_skeleton(n: int) -> np.ndarray:
    """Unique carbon positions (x, y) of the flake."""
    angles = np.deg2rad(30 + 60 * np.arange(6))
    hexagon = CC_BOND * np.c_[np.cos(angles), np.sin(angles)]
    pts = (ring_centres(n)[:, None, :] + hexagon[None, :, :]).reshape(-1, 2)
    unique = []
    for p in pts:
        if not any(np.linalg.norm(p - u) < 0.1 for u in unique):
            unique.append(p)
    return np.array(unique)


def carbon_neighbours(xy: np.ndarray, cutoff: float = 1.6) -> list[list[int]]:
    d = np.linalg.norm(xy[:, None] - xy[None], axis=-1)
    return [list(np.where((row > 0.1) & (row < cutoff))[0]) for row in d]


def hexagonal_gqd(n: int) -> Atoms:
    """Planar, hydrogen-terminated hexagonal GQD with n rings per edge."""
    xy = carbon_skeleton(n)
    nbrs = carbon_neighbours(xy)
    symbols, positions = [], []
    for p in xy:
        symbols.append("C")
        positions.append([p[0], p[1], 0.0])
    for i, nb in enumerate(nbrs):
        if len(nb) == 2:                          # edge carbon -> needs one H
            out = -((xy[nb[0]] - xy[i]) + (xy[nb[1]] - xy[i]))
            out /= np.linalg.norm(out)
            h = xy[i] + CH_BOND * out
            symbols.append("H")
            positions.append([h[0], h[1], 0.0])
    atoms = Atoms(symbols=symbols, positions=positions)
    atoms.info["name"] = NAMES.get(n, f"GQD_n{n}")
    atoms.info["n_rings_edge"] = n
    return atoms


def to_rdkit(atoms: Atoms, charge: int = 0) -> Chem.Mol:
    """Convert ASE Atoms to an RDKit Mol with perceived bonds and bond orders."""
    xyz = f"{len(atoms)}\n\n" + "\n".join(
        f"{s} {x:.6f} {y:.6f} {z:.6f}"
        for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.positions)
    )
    mol = Chem.MolFromXYZBlock(xyz)
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=charge)
    except Exception:
        rdDetermineBonds.DetermineConnectivity(mol)
    return mol


def describe(atoms: Atoms) -> dict:
    """Formula, SMILES and geometric size of a flake."""
    mol = to_rdkit(atoms)
    c = atoms.positions[np.array(atoms.get_chemical_symbols()) == "C"]
    centred = c - c.mean(axis=0)
    diameter = 2 * np.linalg.norm(centred[:, :2], axis=1).max()
    return {
        "name": atoms.info.get("name", ""),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "n_C": int((np.array(atoms.get_chemical_symbols()) == "C").sum()),
        "n_atoms": len(atoms),
        "n_rings": rdMolDescriptors.CalcNumRings(mol),
        "diameter_A": diameter,
        "L_A": float(np.sqrt(len(c) * 3 * np.sqrt(3) / 4 * CC_BOND**2)),  # sqrt(area of carbon sheet)
        "smiles": Chem.MolToSmiles(mol),
    }


# ---------------------------------------------------------------------------
# Nitrogen doping
# ---------------------------------------------------------------------------

def _graph(atoms: Atoms, cutoff: float = 1.75):
    pos = atoms.positions
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    sym = np.array(atoms.get_chemical_symbols())
    return sym, d, cutoff


def pyridinic_n(atoms: Atoms) -> Atoms:
    """Replace one edge C-H with a pyridinic N (the H is removed).

    The site chosen is the edge CH closest to the +x axis, so the same
    position is used for every flake size.
    """
    sym, d, cut = _graph(atoms)
    edge_c = [i for i in range(len(atoms)) if sym[i] == "C"
              and any(sym[j] == "H" and d[i, j] < 1.2 for j in range(len(atoms)))]
    pos = atoms.positions
    i = max(edge_c, key=lambda k: pos[k, 0] - 0.01 * abs(pos[k, 1]))
    h = [j for j in range(len(atoms)) if sym[j] == "H" and d[i, j] < 1.2][0]
    new = atoms.copy()
    new[i].symbol = "N"
    del new[h]
    new.info.update(atoms.info)
    new.info["name"] = f"{atoms.info['name']}_pyridinicN"
    new.info["dopant"] = "pyridinic-N"
    new.info["N_index"] = i if i < h else i - 1
    return new


def graphitic_2n(atoms: Atoms) -> Atoms:
    """Replace two interior (3-coordinated) carbons with graphitic N.

    Two N atoms keep the electron count even (closed shell). They are put
    in a para relationship across the central ring, on opposite
    sublattices, which is a common model for graphitic N in N-GQDs.
    """
    sym, d, cut = _graph(atoms)
    pos = atoms.positions
    carbons = np.where(sym == "C")[0]
    centre = pos[carbons].mean(axis=0)
    interior = [i for i in carbons
                if sum(1 for j in carbons if j != i and d[i, j] < 1.6) == 3]
    # the 6 atoms of the central ring are the interior C closest to the centre
    by_r = sorted(interior, key=lambda k: np.linalg.norm(pos[k] - centre))
    ring = by_r[:6]
    a = ring[0]
    b = max(ring, key=lambda k: np.linalg.norm(pos[k] - pos[a]))   # para partner
    new = atoms.copy()
    new[a].symbol = "N"
    new[b].symbol = "N"
    new.info.update(atoms.info)
    new.info["name"] = f"{atoms.info['name']}_graphitic2N"
    new.info["dopant"] = "graphitic-2N"
    return new
