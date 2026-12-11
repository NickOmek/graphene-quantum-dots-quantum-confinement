"""Hückel (nearest-neighbour tight-binding) model of the pi system.

Each carbon contributes one p_z orbital. H_ij = -t for bonded carbons,
0 otherwise. This is the textbook quantum model of graphene, and the
same Hamiltonian whose low-energy limit gives graphene's massless Dirac
electrons. Running it on finite flakes shows quantum confinement directly.
"""
from __future__ import annotations

import numpy as np
from ase import Atoms

T_HOPPING = 2.7  # eV, standard graphene nearest-neighbour hopping


def huckel_hamiltonian(atoms: Atoms, t: float = T_HOPPING, cutoff: float = 1.6) -> np.ndarray:
    sym = np.array(atoms.get_chemical_symbols())
    pos = atoms.positions[sym != "H"]
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    return np.where((d > 0.1) & (d < cutoff), -t, 0.0)


def huckel_gap(atoms: Atoms, t: float = T_HOPPING) -> tuple[float, np.ndarray]:
    """Return (HOMO-LUMO gap in eV, orbital energies). One pi electron per C."""
    e = np.linalg.eigvalsh(huckel_hamiltonian(atoms, t))
    n_occ = len(e) // 2
    return float(e[n_occ] - e[n_occ - 1]), e


def huckel_orbitals(atoms: Atoms, t: float = T_HOPPING):
    """Eigenvalues and eigenvectors (columns), for plotting HOMO/LUMO."""
    return np.linalg.eigh(huckel_hamiltonian(atoms, t))
