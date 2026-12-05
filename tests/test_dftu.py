import numpy as np
import pytest

from dftu import (
    anatase,
    dftu_input,
    hubbard_u_linear_response,
    nearest_neighbours,
    substitute,
    supercell,
    tauc_gap,
    u_for_target_gap,
)

PSEUDOS = {"Ti": (47.867, "Ti.upf"), "O": (15.999, "O.upf"), "N": (14.007, "N.upf"), "Fe": (55.845, "Fe.upf")}


def test_anatase_octahedral_coordination():
    species, frac, cell = anatase()
    for i in range(4):
        r, idx = nearest_neighbours(frac, cell, i, cutoff=2.1)
        assert len(r) == 6 and all(species[j] == "O" for j in idx)
        assert r[:4] == pytest.approx([1.934] * 4, abs=0.005)   # equatorial
        assert r[4:] == pytest.approx([1.980] * 2, abs=0.005)   # apical


def test_supercell_and_doping_concentration():
    species, frac, cell = supercell(*anatase(), reps=(2, 2, 1))
    assert len(species) == 48 and np.allclose(np.diag(cell), [7.57, 7.57, 9.514])
    doped, fraction = substitute(species, 0, "Fe")
    assert doped.count("Fe") == 1 and fraction == pytest.approx(1 / 16)


def test_dftu_input_has_hubbard_card_and_spin():
    species, frac, cell = anatase()
    doped, _ = substitute(species, 0, "Fe")
    text = dftu_input(doped, frac, cell, PSEUDOS, {"Ti-3d": 4.2, "Fe-3d": 5.0}, magnetic={"Fe": 0.5})
    assert "HUBBARD (ortho-atomic)" in text and "U Ti-3d 4.200" in text and "U Fe-3d 5.000" in text
    assert "nspin = 2" in text and "starting_magnetization(1) = 0.5" in text


def test_dftu_input_rejects_bad_hubbard():
    species, frac, cell = anatase()
    with pytest.raises(ValueError):
        dftu_input(species, frac, cell, PSEUDOS, {"Fe-3d": 4.0})
    with pytest.raises(ValueError):
        dftu_input(species, frac, cell, PSEUDOS, {"Ti-3d": -1.0})


def test_u_for_target_gap():
    u = np.array([0, 1, 2, 3, 4, 5, 6.0])
    gaps = 2.1 + 0.22 * u - 0.006 * u**2
    best, poly = u_for_target_gap(u, gaps, target_gap=3.0)
    assert poly(best) == pytest.approx(3.0, abs=1e-9)
    with pytest.raises(ValueError):
        u_for_target_gap(u, gaps, target_gap=5.0)


def test_linear_response_u():
    alphas = np.array([-0.1, -0.05, 0.05, 0.1])
    u, chi0, chi = hubbard_u_linear_response(alphas, 2.0 - 0.5 * alphas, 2.0 - 0.25 * alphas)
    assert chi0 == pytest.approx(-0.5) and chi == pytest.approx(-0.25)
    assert u == pytest.approx(2.0)


@pytest.mark.parametrize("transition,true_gap", [("indirect", 3.20), ("direct", 3.45)])
def test_tauc_recovers_gap(transition, true_gap):
    e = np.linspace(2.5, 4.5, 400)
    above = np.clip(e - true_gap, 0, None)
    alpha = (above ** 2 if transition == "indirect" else np.sqrt(above)) / e
    gap, _, _ = tauc_gap(e, alpha, transition)
    assert gap == pytest.approx(true_gap, abs=0.01)
