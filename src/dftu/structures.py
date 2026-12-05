"""Anatase TiO2 cell, supercells and substitutional doping."""
from __future__ import annotations

import numpy as np


def anatase(a=3.785, c=9.514, u=0.2081):
    """Conventional 12-atom anatase cell (I41/amd, origin choice 1). Returns (species, frac, cell)."""
    ti = [[0, 0, 0], [0, 0.5, 0.25], [0.5, 0.5, 0.5], [0.5, 0, 0.75]]
    o = []
    for x, y, z in ti:
        o += [[x, y, z + u], [x, y, z - u]]
    frac = np.mod(np.array(ti + o, float), 1.0)
    return ["Ti"] * 4 + ["O"] * 8, frac, np.diag([a, a, c])


def supercell(species, frac, cell, reps=(2, 2, 1)):
    """Repeat the cell reps[i] times along each lattice vector."""
    reps = np.asarray(reps, int)
    shifts = np.array([[i, j, k] for i in range(reps[0]) for j in range(reps[1]) for k in range(reps[2])])
    new_frac = ((frac[None, :, :] + shifts[:, None, :]) / reps).reshape(-1, 3)
    return list(species) * len(shifts), new_frac, cell * reps[:, None]


def substitute(species, index: int, dopant: str):
    """Replace the atom at ``index`` with ``dopant``.

    Returns the new species list and the dopant fraction on the host sublattice.
    """
    host = species[index]
    out = list(species)
    out[index] = dopant
    return out, 1.0 / sum(1 for s in species if s == host)


def nearest_neighbours(frac, cell, index, cutoff):
    """Distances (angstrom) from atom ``index`` to every atom image within ``cutoff``.

    Searches all periodic images in a 3x3x3 block, which is required when a lattice
    constant is shorter than twice the cutoff (as in anatase, a = 3.785 A).
    Returns (sorted distances, atom indices in the same order).
    """
    frac = np.asarray(frac, float)
    span = np.arange(-1, 2)
    images = np.array([[i, j, k] for i in span for j in span for k in span])
    d = (frac[None, :, :] + images[:, None, :] - frac[index]) @ cell
    r = np.linalg.norm(d, axis=2)
    atom = np.broadcast_to(np.arange(len(frac)), r.shape)
    mask = (r > 1e-8) & (r < cutoff)
    order = np.argsort(r[mask])
    return r[mask][order], atom[mask][order]
