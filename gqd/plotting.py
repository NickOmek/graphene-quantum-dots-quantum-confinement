"""Shared figure style and drawing helpers."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from ase import Atoms

BLUE, ORANGE, AQUA, YELLOW, VIOLET = "#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def style():
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
        "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "axes.titleweight": "bold",
        "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
        "legend.frameon": False, "lines.linewidth": 2, "lines.markersize": 7,
    })


def draw_skeleton(ax, atoms: Atoms, bond_cut: float = 1.6, lw: float = 1.0):
    """Draw bonds of a planar molecule (top view) in grey."""
    pos = atoms.positions
    sym = np.array(atoms.get_chemical_symbols())
    heavy = np.where(sym != "H")[0]
    for a, i in enumerate(heavy):
        for j in heavy[a + 1:]:
            if np.linalg.norm(pos[i] - pos[j]) < bond_cut:
                ax.plot(*pos[[i, j], :2].T, color="#b5b5b5", lw=lw, zorder=1)
    for i in np.where(sym == "N")[0]:
        ax.scatter(*pos[i, :2], s=60, facecolor="white", edgecolor=VIOLET, lw=2, zorder=3)
    ax.set_aspect("equal")
    ax.axis("off")


def draw_orbital(ax, atoms: Atoms, coeff: np.ndarray, title: str = "", scale: float = 900):
    """Lobe picture of a pi orbital: circle area ~ |c|^2, colour = phase."""
    draw_skeleton(ax, atoms)
    pos = atoms.positions
    w = coeff ** 2
    w = w / w.max()
    for sign, col in ((1, BLUE), (-1, ORANGE)):
        m = (np.sign(coeff) == sign) & (w > 1e-3)
        ax.scatter(pos[m, 0], pos[m, 1], s=scale * w[m] / np.sqrt(len(atoms) / 36),
                   color=col, alpha=0.85, edgecolor="white", lw=0.6, zorder=2)
    ax.margins(0.08)
    ax.set_title(title, fontsize=10)
