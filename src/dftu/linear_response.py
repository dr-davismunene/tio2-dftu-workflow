"""Hubbard U from linear response (Cococcioni and de Gironcoli)."""
from __future__ import annotations

import numpy as np


def hubbard_u_linear_response(alphas, n_bare, n_scf):
    """U = 1/chi0 - 1/chi for one Hubbard site.

    alphas: perturbing potentials (eV); n_bare: d-occupations after the first (non-self-consistent)
    iteration; n_scf: occupations at self-consistency. Slopes are taken by least squares.
    Returns (U, chi0, chi).
    """
    a = np.asarray(alphas, float)
    chi0 = np.polyfit(a, np.asarray(n_bare, float), 1)[0]
    chi = np.polyfit(a, np.asarray(n_scf, float), 1)[0]
    if chi0 == 0 or chi == 0:
        raise ValueError("zero response: check the perturbation sizes")
    return 1.0 / chi0 - 1.0 / chi, chi0, chi
