"""Build hydrated Fe(III) complexes and attach them to graphene quantum dots.

Fe3+ in water exists as [Fe(H2O)6]3+. Binding to a dot is modelled as a
ligand exchange in implicit water (ALPB):

    GQD + [Fe(H2O)6]3+  ->  [GQD-Fe(H2O)5]3+ + H2O

    dE_bind = E[GQD-Fe(H2O)5] + E[H2O] - E[GQD] - E[Fe(H2O)6]

A negative value means the dot displaces a water ligand favourably.
Fe(III) is high-spin d5, so every Fe system uses multiplicity 6.
"""
from __future__ import annotations

import numpy as np
from ase import Atoms

FE_O = 2.03     # Fe(III)-O(water), Angstrom
O_H = 0.97
HOH = np.deg2rad(104.5)
FE_CHARGE = 3
FE_MULT = 6     # high-spin Fe(III)


def _perp(u: np.ndarray) -> np.ndarray:
    trial = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    w = np.cross(u, trial)
    return w / np.linalg.norm(w)


def _water(fe: np.ndarray, u: np.ndarray) -> tuple[list[str], list[np.ndarray]]:
    """A water ligand on Fe along unit vector u, hydrogens pointing away."""
    o = fe + FE_O * u
    w = _perp(u)
    half = HOH / 2
    h1 = o + O_H * (np.cos(half) * u + np.sin(half) * w)
    h2 = o + O_H * (np.cos(half) * u - np.sin(half) * w)
    return ["O", "H", "H"], [o, h1, h2]


def octahedral_axes(down: np.ndarray) -> list[np.ndarray]:
    """Six octahedral directions, the first one along `down`."""
    down = down / np.linalg.norm(down)
    a = _perp(down)
    b = np.cross(down, a)
    # rotate the equatorial square by 45 degrees to keep it away from the flake
    e1, e2 = (a + b) / np.sqrt(2), (a - b) / np.sqrt(2)
    return [down, -down, e1, -e1, e2, -e2]


def hexaaqua_iron() -> Atoms:
    fe = np.zeros(3)
    syms, pos = ["Fe"], [fe]
    for u in octahedral_axes(np.array([0.0, 0.0, -1.0])):
        s, p = _water(fe, u)
        syms += s
        pos += p
    return Atoms(syms, positions=pos)


def water() -> Atoms:
    return Atoms("OH2", positions=[[0, 0, 0],
                                   [O_H * np.sin(HOH / 2), 0, O_H * np.cos(HOH / 2)],
                                   [-O_H * np.sin(HOH / 2), 0, O_H * np.cos(HOH / 2)]])


def attach_iron(dot: Atoms, site: np.ndarray, direction: np.ndarray, distance: float) -> Atoms:
    """Place Fe(H2O)5 so that Fe sits `distance` from `site` along `direction`.

    The vacant sixth position of the octahedron points back at the site.
    """
    direction = direction / np.linalg.norm(direction)
    fe = site + distance * direction
    syms, pos = ["Fe"], [fe]
    for u in octahedral_axes(-direction)[1:]:      # skip the axis pointing at the dot
        s, p = _water(fe, u)
        syms += s
        pos += p
    complex_ = dot.copy() + Atoms(syms, positions=pos)
    complex_.info.update(dot.info)
    complex_.info["n_dot_atoms"] = len(dot)
    return complex_


def binding_site(dot: Atoms) -> tuple[np.ndarray, np.ndarray, float, str]:
    """Choose where Fe3+ binds on a dot.

    * pyridinic N: in the plane, along the N lone pair (pointing outwards).
    * otherwise: above the plane (cation-pi), over a graphitic N if present,
      else over the central ring.
    """
    sym = np.array(dot.get_chemical_symbols())
    pos = dot.positions
    centre = pos[sym == "C"].mean(axis=0)
    n_idx = np.where(sym == "N")[0]
    if dot.info.get("dopant") == "pyridinic-N":
        n = pos[n_idx[0]]
        out = n - centre
        out[2] = 0.0
        return n, out, 2.10, "N lone pair (sigma)"
    if dot.info.get("dopant") == "graphitic-2N":
        return pos[n_idx[0]], np.array([0.0, 0.0, 1.0]), 2.60, "above graphitic N (pi)"
    carbons = np.where(sym == "C")[0]
    ring = sorted(carbons, key=lambda k: np.linalg.norm(pos[k] - centre))[:6]
    return pos[ring].mean(axis=0), np.array([0.0, 0.0, 1.0]), 2.60, "above central ring (cation-pi)"


# ---------------------------------------------------------------------------
# Rigid binding scans
# ---------------------------------------------------------------------------
# Fully relaxing [GQD-Fe(H2O)5]3+ with GFN2-xTB is unreliable: for some
# pi-bound starting points the open-shell SCF falls into unphysical solutions
# and the structure collapses. A rigid scan avoids this. The dot (relaxed
# alone) and the Fe(H2O)5 fragment (taken from relaxed [Fe(H2O)6]3+) are held
# fixed, Fe is moved along the binding direction, and the energy minimum
# along that line gives the binding energy. Every site is treated the same way.

def _rotation(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation matrix taking unit vector a onto unit vector b."""
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    v, c = np.cross(a, b), float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-8:
        if c > 0:
            return np.eye(3)
        p = _perp(a)
        return 2 * np.outer(p, p) - np.eye(3)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx / (1 + c)


def _axis_rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    k = axis / np.linalg.norm(axis)
    kx = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * kx + (1 - np.cos(angle)) * kx @ kx


def pentaaqua_fragment(aqua: Atoms) -> tuple[Atoms, np.ndarray]:
    """Remove one water from relaxed [Fe(H2O)6]3+; return fragment (Fe at origin)
    and the unit vector pointing into the vacant site."""
    sym = aqua.get_chemical_symbols()
    fe = aqua.positions[0]
    oxygens = [i for i, s in enumerate(sym) if s == "O"]
    o = oxygens[0]
    hs = sorted([i for i, s in enumerate(sym) if s == "H"],
                key=lambda k: np.linalg.norm(aqua.positions[k] - aqua.positions[o]))[:2]
    keep = [i for i in range(len(aqua)) if i not in [o] + hs]
    frag = aqua[keep]
    frag.positions -= fe
    vac = aqua.positions[o] - fe
    return frag, vac / np.linalg.norm(vac)


def place_fragment(dot: Atoms, frag: Atoms, vacancy: np.ndarray, site: np.ndarray,
                   direction: np.ndarray, distance: float, spin: float = 0.0) -> Atoms:
    """Put Fe at site + distance*direction with the vacant site facing the dot."""
    direction = direction / np.linalg.norm(direction)
    R = _axis_rotation(direction, spin) @ _rotation(vacancy, -direction)
    pos = frag.positions @ R.T + site + distance * direction
    out = dot.copy() + Atoms(frag.get_chemical_symbols(), positions=pos)
    out.info.update(dot.info)
    return out
