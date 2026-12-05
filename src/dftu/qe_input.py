"""pw.x input with a Hubbard U correction (Quantum ESPRESSO 7.1+ HUBBARD card)."""
from __future__ import annotations

import numpy as np


def dftu_input(species, frac, cell, pseudos: dict, hubbard: dict, ecutwfc=50.0, kpts=(4, 4, 2),
               magnetic: dict | None = None, projector="ortho-atomic", prefix="tio2"):
    """Return pw.x input text.

    hubbard maps 'Ti-3d' style labels to U in eV. magnetic maps element to starting magnetisation;
    giving it switches on spin polarisation (needed for most dopants).
    """
    elements = list(dict.fromkeys(species))
    for label, value in hubbard.items():
        if label.split("-")[0] not in elements:
            raise ValueError(f"Hubbard label {label} refers to an element not in the structure")
        if value < 0:
            raise ValueError("U must be non-negative")
    spin = ""
    if magnetic:
        spin = "  nspin = 2\n" + "".join(
            f"  starting_magnetization({elements.index(e) + 1}) = {m}\n" for e, m in magnetic.items())
    lines = ["&CONTROL", "  calculation = 'scf'", f"  prefix = '{prefix}'", "  outdir = './tmp'",
             "  pseudo_dir = './pseudo'", "/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(species)}",
             f"  ntyp = {len(elements)}", f"  ecutwfc = {ecutwfc:.1f}", f"  ecutrho = {8 * ecutwfc:.1f}",
             "  occupations = 'smearing', smearing = 'gaussian', degauss = 0.005"]
    if spin:
        lines.append(spin.rstrip("\n"))
    lines += ["/", "&ELECTRONS", "  conv_thr = 1.0d-8", "  mixing_beta = 0.3", "/", "ATOMIC_SPECIES"]
    lines += [f"  {e} {pseudos[e][0]:.4f} {pseudos[e][1]}" for e in elements]
    lines.append("CELL_PARAMETERS angstrom")
    lines += ["  " + " ".join(f"{v:.8f}" for v in row) for row in np.asarray(cell)]
    lines.append("ATOMIC_POSITIONS crystal")
    lines += [f"  {s} " + " ".join(f"{v:.8f}" for v in p) for s, p in zip(species, frac)]
    lines.append("K_POINTS automatic")
    lines.append(f"  {kpts[0]} {kpts[1]} {kpts[2]} 0 0 0")
    lines.append(f"HUBBARD ({projector})")
    lines += [f"  U {label} {value:.3f}" for label, value in hubbard.items()]
    return "\n".join(lines) + "\n"
