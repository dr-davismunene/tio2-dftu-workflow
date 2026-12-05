"""Choosing an empirical U from a scan of band gap against U."""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import brentq


def u_for_target_gap(u_values, gaps, target_gap, degree=2):
    """Fit gap(U) with a polynomial and return the U that reproduces ``target_gap``.

    Raises ValueError when the target lies outside the scanned range, because extrapolating
    a gap(U) curve is unreliable. Returns (u, fitted_polynomial).
    """
    u = np.asarray(u_values, float)
    g = np.asarray(gaps, float)
    if u.size < degree + 2:
        raise ValueError("need more scan points than polynomial degree + 1")
    poly = np.poly1d(np.polyfit(u, g, degree))
    lo, hi = poly(u.min()) - target_gap, poly(u.max()) - target_gap
    if lo * hi > 0:
        raise ValueError(f"target gap {target_gap} eV is outside the scanned range; extend the U scan")
    root = brentq(lambda x: poly(x) - target_gap, u.min(), u.max())
    if np.any(np.diff(poly(np.linspace(u.min(), u.max(), 200))) < 0):
        warnings.warn("gap(U) is not monotonic over the scan; the chosen U may not be unique", stacklevel=2)
    return float(root), poly
