"""GFN2-xTB calculations through tblite (geometry optimisation, gaps, orbitals)."""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.optimize import FIRE, LBFGS
from ase.units import Bohr, Hartree
from tblite.ase import TBLite
from tblite.interface import Calculator

EV = Hartree  # 1 Hartree in eV (27.2114)

# number of atomic orbitals per element in the GFN2-xTB basis
NAO = {"H": 1, "C": 4, "N": 4, "O": 4, "Fe": 9}


def make_calc(charge: int = 0, multiplicity: int = 1, solvent: str | None = None) -> TBLite:
    kw = dict(method="GFN2-xTB", charge=charge, multiplicity=multiplicity, verbosity=0,
              max_iterations=1000)
    if multiplicity > 1:
        # open-shell Fe(III) systems converge more reliably with gentler mixing
        kw.update(mixer_damping=0.2)
    if solvent:
        kw["solvation"] = ("alpb", solvent)
    return TBLite(**kw)


def optimise(atoms: Atoms, path: str | Path, charge: int = 0, multiplicity: int = 1,
             solvent: str | None = None, fmax: float = 0.03, steps: int = 1000,
             optimiser: str = "lbfgs", recompute: bool = False) -> tuple[Atoms, float]:
    """Optimise a structure with GFN2-xTB and cache it as an .xyz file.

    Returns the optimised Atoms and the total energy in eV. FIRE with small
    steps is used for the charged, open-shell Fe complexes: big LBFGS steps
    can push GFN2-xTB into unphysical SCF solutions for those systems.
    """
    path = Path(path)
    if path.exists() and not recompute:
        opt = read(path)
        opt.info.update({k: v for k, v in atoms.info.items() if k not in opt.info})
    else:
        opt = atoms.copy()
        opt.calc = make_calc(charge, multiplicity, solvent)
        if optimiser == "fire":
            dyn = FIRE(opt, logfile=None, maxstep=0.05)
        else:
            dyn = LBFGS(opt, logfile=None, maxstep=0.1)
        if not dyn.run(fmax=fmax, steps=steps):
            raise RuntimeError(f"optimisation of {path.name} did not converge")
        opt.calc = None
        path.parent.mkdir(parents=True, exist_ok=True)
        write(path, opt, format="xyz")
    opt.calc = make_calc(charge, multiplicity, solvent)
    energy = opt.get_potential_energy()
    opt.calc = None
    return opt, float(energy)


def electronic_structure(atoms: Atoms, charge: int = 0, multiplicity: int = 1,
                         solvent: str | None = None) -> dict:
    """Single point: orbital energies (eV), occupations, coefficients, charges."""
    calc = Calculator("GFN2-xTB", atoms.numbers, atoms.positions / Bohr,
                      charge, multiplicity - 1)
    calc.set("verbosity", 0)
    if solvent:
        calc.add("alpb-solvation", solvent)
    res = calc.singlepoint()
    e = res.get("orbital-energies") * EV
    occ = res.get("orbital-occupations")
    homo = int(np.where(occ > 0.5)[0].max())
    return {
        "energy_eV": float(res.get("energy") * EV),
        "orbital_energies": e,
        "occupations": occ,
        "coefficients": res.get("orbital-coefficients"),
        "charges": res.get("charges"),
        "homo_index": homo,
        "E_HOMO": float(e[homo]),
        "E_LUMO": float(e[homo + 1]),
        "gap_eV": float(e[homo + 1] - e[homo]),
    }


def ao_owner(atoms: Atoms) -> np.ndarray:
    """Map every atomic orbital to the index of the atom it sits on."""
    owner = []
    for i, s in enumerate(atoms.get_chemical_symbols()):
        owner += [i] * NAO[s]
    return np.array(owner)


def pz_coefficients(atoms: Atoms, es: dict, orbital: int) -> np.ndarray:
    """p_z coefficient of one molecular orbital on every heavy atom.

    The flake lies in the xy plane, so pi orbitals live only on p_z. The
    p_z slot inside each p shell is found from the data (the slot carrying
    the weight of the HOMO) rather than assumed.
    """
    coeff = es["coefficients"]
    c = coeff[:, orbital] if coeff.shape[0] == len(ao_owner(atoms)) else coeff[orbital]
    sym = atoms.get_chemical_symbols()
    start = np.cumsum([0] + [NAO[s] for s in sym])[:-1]
    heavy = [i for i, s in enumerate(sym) if s in ("C", "N")]
    p_blocks = np.array([c[start[i] + 1:start[i] + 4] for i in heavy])
    slot = int(np.argmax((p_blocks ** 2).sum(axis=0)))
    out = np.zeros(len(atoms))
    out[heavy] = p_blocks[:, slot]
    return out


def single_point(atoms: Atoms, charge: int = 0, multiplicity: int = 1,
                 solvent: str | None = None) -> float:
    """Total energy (eV), or NaN if the SCF does not converge."""
    a = atoms.copy()
    a.calc = make_calc(charge, multiplicity, solvent)
    try:
        return float(a.get_potential_energy())
    except Exception:
        return float("nan")
