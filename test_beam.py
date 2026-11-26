"""Check the numerical results against standard textbook formulas.

Run:  python -m pytest
"""

import pytest

from beam import Beam

E = 200e9
I = 4.1667e-6
L = 4.0
P = 10e3
w = 2e3


def max_abs_deflection(beam):
    _, y = beam.slope_and_deflection()
    return abs(y).max()


def max_abs_moment(beam):
    return abs(beam.bending_moment()).max()


def test_simply_supported_central_point_load():
    beam = Beam(L, E, I).add_point_load(P, L / 2)
    assert max_abs_moment(beam) == pytest.approx(P * L / 4, rel=1e-3)
    assert max_abs_deflection(beam) == pytest.approx(P * L**3 / (48 * E * I), rel=1e-3)


def test_simply_supported_full_udl():
    beam = Beam(L, E, I).add_udl(w)
    assert max_abs_moment(beam) == pytest.approx(w * L**2 / 8, rel=1e-3)
    assert max_abs_deflection(beam) == pytest.approx(5 * w * L**4 / (384 * E * I), rel=1e-3)


def test_cantilever_end_point_load():
    beam = Beam(L, E, I, support="cantilever").add_point_load(P, L)
    assert max_abs_moment(beam) == pytest.approx(P * L, rel=1e-3)
    assert max_abs_deflection(beam) == pytest.approx(P * L**3 / (3 * E * I), rel=1e-3)


def test_cantilever_full_udl():
    beam = Beam(L, E, I, support="cantilever").add_udl(w)
    assert max_abs_moment(beam) == pytest.approx(w * L**2 / 2, rel=1e-3)
    assert max_abs_deflection(beam) == pytest.approx(w * L**4 / (8 * E * I), rel=1e-3)


def test_reactions_balance_the_loads():
    beam = Beam(L, E, I).add_point_load(P, 1.5).add_udl(w, 1.0, 3.0)
    r = beam.reactions()
    assert r["R_A"] + r["R_B"] == pytest.approx(P + w * 2.0)
