from dataclasses import replace

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from sparkfem import Plug
from sparkfem.fem import edge_load, edge_mass, load, mass, stiffness
from sparkfem.heat import FULL, IDLE, Heat, reaches, steps
from sparkfem.verify import cooling, rod


def side(m):
    e, _ = m.border()
    return e[np.isclose(m.p[e, 0], 2e-3).all(1)]


def test_heated_rod():
    """Even heat q in a long rod: T = T_air + q R / 2h + q (R^2 - r^2) / 4k."""
    m, q, k, h = rod(0.15e-3), 5e7, 20.0, 900.0
    e = side(m)
    a = stiffness(m, np.full(len(m.t), k)) + edge_mass(m, e, np.full(len(e), h))
    t = splu(a.tocsc()).solve(load(m, np.full(len(m.t), q)) + edge_load(m, e, np.full(len(e), h * 30.0)))
    exact = 30 + q * 2e-3 / (2 * h) + q * (2e-3**2 - m.p[:, 0] ** 2) / (4 * k)
    assert np.abs(t - exact).max() < 0.01 * (exact.max() - exact.min())


def test_cooling_rod_against_bessel_series():
    m, k, rc, h = rod(0.15e-3), 20.0, 4e6, 5000.0
    e = side(m)
    a = (stiffness(m, np.full(len(m.t), k)) + edge_mass(m, e, np.full(len(e), h))).tocsc()
    c = mass(m, np.full(len(m.t), rc)).tocsc()
    dt, n = 1e-3, 400
    lu, u = splu((c / dt + a).tocsc()), np.ones(len(m.p))
    for _ in range(n):
        u = lu.solve(c @ u / dt)
    exact = cooling(m.p[:, 0], n * dt, 2e-3, k / rc, h * 2e-3 / k)
    assert 0.1 < exact.min() < exact.max() < 0.9
    assert u == pytest.approx(exact, abs=2e-3)


def test_heat_in_equals_heat_out():
    h = Heat(scale=1.4)
    into, head, air = h.flows(h.steady()).values()
    assert into == pytest.approx(head + air, rel=1e-6)
    assert into > 0 < air < head


def test_no_gas_no_heat():
    """Everything around has 100 C, so the plug has 100 C."""
    h = Heat(load=replace(FULL, gas=100, head=100, outside=100), scale=2)
    assert h.steady() == pytest.approx(np.full(len(h.mesh.p), 100.0), abs=1e-6)


def test_longer_nose_and_more_load_are_hotter():
    t = [(h := Heat(Plug(nose=n), scale=1.5)).steady()[h.nose] for n in (8, 14, 18)]
    assert t[0] < t[1] < t[2]
    idle = Heat(load=IDLE, scale=1.5)
    assert idle.steady()[idle.nose] < t[1]


def test_warm_up_ends_at_the_steady_state():
    h = Heat(scale=2)
    u = h.run(steps(3000, 0.1, 1.3, 300))
    assert u[-1] == pytest.approx(h.steady(), abs=0.5)
    assert (np.diff(u[:, h.nose]) > -1e-9).all()


def test_reaches():
    t, c = np.array([0.0, 1, 2]), np.array([0.0, 10, 30])
    assert reaches(t, c, 20) == pytest.approx(1.5)
    assert reaches(t, c, 40) is None
    assert reaches(t, c, 0) == 0
