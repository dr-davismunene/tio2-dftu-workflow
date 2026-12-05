"""Optical band gap from an absorption spectrum by Tauc analysis."""
from __future__ import annotations

import numpy as np

EXPONENTS = {"direct": 2.0, "indirect": 0.5}


def tauc_gap(energy, alpha, transition="indirect", window=(0.2, 0.7)):
    """Fit the linear part of (alpha E)^n against E and return the intercept as the gap (eV).

    n = 2 for direct allowed and 1/2 for indirect allowed transitions. The fit uses points whose
    Tauc value lies between window[0] and window[1] of its maximum above the edge.
    Returns (gap, slope, mask_of_points_used).
    """
    e = np.asarray(energy, float)
    y = (np.asarray(alpha, float) * e) ** EXPONENTS[transition]
    ymax = y.max()
    mask = (y >= window[0] * ymax) & (y <= window[1] * ymax)
    if mask.sum() < 3:
        raise ValueError("too few points in the fitting window")
    slope, intercept = np.polyfit(e[mask], y[mask], 1)
    return -intercept / slope, slope, mask
