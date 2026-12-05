# TiO2 DFT+U Workflow

[![tests](https://github.com/dr-davismunene/tio2-dftu-workflow/actions/workflows/tests.yml/badge.svg)](https://github.com/dr-davismunene/tio2-dftu-workflow/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24863519.svg)](https://doi.org/10.5281/zenodo.24863519)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Lint: ruff](https://img.shields.io/badge/lint-ruff-informational)

Tools for DFT+U studies of doped anatase TiO2: the crystal structure and supercells, substitutional doping, Quantum ESPRESSO inputs with a Hubbard correction, two ways of choosing U, and optical-gap extraction by Tauc analysis.

**Origin.** This is an open reference implementation of methods from my MSc dissertation at the University of Nairobi (2018–2020), *Electronic and optical properties of doped TiO₂ for photocatalysis: a DFT+U study*. It was written in 2026. It contains **tools only**: no dissertation data or results. The tests use synthetic inputs.

![Gap scan against U and a Tauc fit](docs/dftu_demo.png)

## What it does

- `anatase`, `supercell`, `substitute`: the 12-atom I41/amd cell, repeated supercells and single-site substitution with the resulting dopant fraction.
- `nearest_neighbours`: minimum-image bond lengths, used to check the TiO6 octahedra.
- `dftu_input`: a `pw.x` input with the Quantum ESPRESSO 7.1+ `HUBBARD` card and optional spin polarisation.
- `u_for_target_gap`: fits gap(U) from a scan and solves for the U that matches a reference gap, refusing to extrapolate.
- `hubbard_u_linear_response`: U = χ₀⁻¹ − χ⁻¹ from bare and self-consistent occupation responses.
- `tauc_gap`: optical gap from an absorption spectrum for direct or indirect transitions.

## What the tests check

| Test | Expectation |
|---|---|
| Structure | Each Ti has six O neighbours: four at 1.934 Å and two at 1.980 Å |
| Supercell and doping | A 2×2×1 cell has 48 atoms; one substituted Ti gives a 1/16 dopant fraction |
| Input | HUBBARD card and spin settings present; unknown elements or negative U rejected |
| U from gap scan | Solves the fitted curve exactly; refuses a target outside the scan |
| Linear response | Recovers U = 2 eV from known response slopes |
| Tauc analysis | Recovers direct and indirect gaps within 0.01 eV |

## Installation

```bash
git clone https://github.com/dr-davismunene/tio2-dftu-workflow.git
cd tio2-dftu-workflow
pip install -e ".[dev]"      # package plus test and plotting tools
```

## Run it

```bash
pytest -q                     # run the test suite
ruff check .                  # lint
python examples/demo.py       # regenerate the figure in docs/
```

## Example

```python
from dftu import anatase, supercell, substitute, dftu_input

species, frac, cell = supercell(*anatase(), reps=(2, 2, 1))
doped, x = substitute(species, 0, "Fe")
pseudos = {"Ti": (47.867, "Ti.upf"), "O": (15.999, "O.upf"), "Fe": (55.845, "Fe.upf")}
text = dftu_input(doped, frac, cell, pseudos, {"Ti-3d": 4.2, "Fe-3d": 5.0}, magnetic={"Fe": 0.5})
```

## Project structure

```
tio2-dftu-workflow/
├── src/dftu/structures.py        anatase cell, supercells, doping, neighbour distances
├── src/dftu/qe_input.py          pw.x input with HUBBARD card
├── src/dftu/uscan.py             U from a gap scan
├── src/dftu/linear_response.py   U from linear response
├── src/dftu/optics.py            Tauc analysis
├── tests/                        synthetic-data tests
├── examples/demo.py              regenerates docs/dftu_demo.png
└── .github/workflows/            lint and tests on every push
```

## Scope and limitations

- Choosing U to match an experimental gap is empirical; the resulting U need not transfer to other properties.
- The linear-response helper handles one Hubbard site; multi-site response matrices need the full inverse.
- Structures are unrelaxed; relax doped cells before computing properties.
- Tauc analysis assumes a single transition type and a clean linear region; defect tails shift the fitted gap.

## Citation

If this code helps your work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), or use GitHub's **Cite this repository** button.

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
