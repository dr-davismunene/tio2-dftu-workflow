"""Produce docs/dftu_demo.png: choosing U from a gap scan, and a Tauc fit (synthetic data)."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from dftu import tauc_gap, u_for_target_gap

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
u = np.arange(0, 8.5, 1.0)
gaps = 2.05 + 0.21 * u - 0.005 * u**2 + np.random.default_rng(0).normal(0, 0.01, u.size)
best, poly = u_for_target_gap(u, gaps, target_gap=3.2)
uu = np.linspace(0, 8, 200)
ax1.plot(u, gaps, "o", color="#2f5fb3", label="synthetic gap scan")
ax1.plot(uu, poly(uu), "k-", lw=1, label="quadratic fit")
ax1.axhline(3.2, color="#d1772e", ls="--", lw=1, label="target gap")
ax1.axvline(best, color="#d1772e", ls=":", lw=1)
ax1.set(xlabel="U on Ti-3d (eV)", ylabel="band gap (eV)", title=f"U chosen = {best:.2f} eV")
ax1.legend(fontsize=8)

e = np.linspace(2.6, 4.2, 300)
alpha = np.clip(e - 3.2, 0, None) ** 2 / e + np.random.default_rng(1).normal(0, 2e-4, e.size).clip(0)
gap, slope, mask = tauc_gap(e, alpha, "indirect")
y = np.sqrt(alpha * e)
ax2.plot(e, y, color="#9aa3b2", label="synthetic spectrum")
ax2.plot(e[mask], y[mask], color="#2f5fb3", lw=2, label="fitting window")
ax2.plot(e, slope * (e - gap), "k--", lw=1, label=f"fit, Eg = {gap:.3f} eV")
ax2.set(ylim=(0, y.max() * 1.05), xlabel="photon energy (eV)", ylabel="(αE)^1/2 (arb.)", title="Tauc plot, indirect")
ax2.legend(fontsize=8)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "dftu_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
