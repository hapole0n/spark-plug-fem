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


def test_borders_have_the_right_size():
    """Areas in contact with the head and with the gas, worked out from the dimensions of the plug."""
    h = Heat(scale=1.4)
    b, m = h.border, h.mesh
    r, dz = m.p[b.edges, 0], np.hypot(*(m.p[b.edges[:, 1]] - m.p[b.edges[:, 0]]).T)
    area = np.pi * r.sum(1) * dz * 1e6
    assert area[h.head_part].sum() == pytest.approx(2 * np.pi * 6.6 * 19 + np.pi * (9.2**2 - 6.6**2))
    end = b.radiates & (m.p[b.edges, 1].mean(1) > 19e-3 - 1e-9)
    ring, face = np.pi * (6.6**2 - 4.5**2), np.pi * (2.3**2 - 1.25**2)
    slope = np.pi * (2.3 + 2.3 + 1.3 * 1.5 / 13) * np.hypot(1.5, 1.3 * 1.5 / 13)
    pin = 2 * np.pi * 1.25 * 1.5 + np.pi * 1.25**2
    # the slope of the nose has no corner at 19 mm, so it is divided at the end of the next triangle
    assert area[end].sum() == pytest.approx(ring + face + slope + pin, rel=0.04)
    assert b.h[end] == pytest.approx(FULL.h_gas)
    assert FULL.pocket * FULL.h_gas <= b.h[b.radiates].min() < 0.4 * FULL.h_gas


def test_radiation_is_stefan_boltzmann():
    """The linear form gives sigma e (T^4 - Tw^4) for a surface at 700 C and walls at 120 C."""
    h = Heat(load=replace(FULL, h_gas=0.0, emissivity=0.6), scale=2)
    c, q = h._outside(np.full(len(h.mesh.p), 700.0))
    flux = (c * 700.0 - q)[h.border.radiates]
    assert flux == pytest.approx(0.6 * 5.670374e-8 * (973.15**4 - 393.15**4))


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
    u = h.run(steps(3000, 0.1, 1.15, 100))
    assert u[-1] == pytest.approx(h.steady(), abs=0.5)
    assert (np.diff(u[:, h.nose]) > -1e-3).all()


def heat_content(h, u):
    """Heat in J that the plug holds above 20 C: integral of density times c over the temperature, over the volume."""
    m, total = h.mesh, 0.0
    mean, r = u[m.t].mean(1), m.p[m.t, 0].mean(1)
    grid = np.linspace(20, 1100, 2000)
    for i, name in enumerate(m.names):
        part = m.region == i
        c = h.materials[name].c(grid) * h.materials[name].rho
        sums = np.concatenate([[0], np.cumsum((c[1:] + c[:-1]) / 2 * np.diff(grid))])
        total += (2 * np.pi * r * m.areas() * np.interp(mean, grid, sums))[part].sum()
    return total


def test_heat_that_came_in_is_in_the_plug():
    """Heat flow through the border added up over 10 s equals the heat content, about 1 kJ."""
    h = Heat(scale=1.4)
    t = steps(10, 0.02, 1.1, 0.4)
    u = h.run(t)
    net = np.array([a - b - c for a, b, c in (h.flows(x).values() for x in u)])
    came = ((net[1:] + net[:-1]) / 2 * np.diff(t)).sum()
    assert came > 500
    assert heat_content(h, u[-1]) == pytest.approx(came, rel=5e-3)


def test_smaller_steps_change_little():
    h = Heat(scale=2)
    a, b = (h.run(t)[-1, h.nose] for t in (steps(5), steps(5, 0.005, 1.03, 0.25)))
    assert a == pytest.approx(b, rel=2e-3)


def test_reaches():
    t, c = np.array([0.0, 1, 2]), np.array([0.0, 10, 30])
    assert reaches(t, c, 20) == pytest.approx(1.5)
    assert reaches(t, c, 40) is None
    assert reaches(t, c, 0) == 0
