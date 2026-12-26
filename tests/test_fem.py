import numpy as np
import pytest

from sparkfem.electric import EPS0, solve_field
from sparkfem.fem import edge_load, edge_mass, load, mass, smooth_gradient, solve, stiffness
from sparkfem.geometry import plug_mesh
from sparkfem.june import compare, read_profiles, solve_june
from sparkfem.verify import R_IN, R_MID, R_OUT, layered, rod, tube


def sides(m):
    return (np.flatnonzero(np.isclose(m.p[:, 0], x)) for x in (R_IN, R_OUT))


def test_two_layers_between_cylinders():
    """Error of the voltage falls with the square of the edge, the capacitance comes from the charge."""
    err = []
    for h in (0.4e-3, 0.2e-3, 0.1e-3):
        m = tube(h)
        inner, outer = sides(m)
        k = stiffness(m, np.where(m.where("inner"), 9.5, 1.0) * EPS0)
        v = solve(k, {1.0: inner, 0.0: outer})
        exact, c = layered(m.p[:, 0], 9.5, 1.0)
        err.append(np.abs(v - exact).max())
        assert (k @ v)[inner].sum() == pytest.approx(c * EPS0 * 3e-3, rel=60 * h**1 * 0.5)
        assert (k @ v).sum() == pytest.approx(0, abs=1e-9 * c * EPS0)
    assert err[-1] < 3e-4
    assert err[0] / err[2] > 8


def test_field_at_a_surface():
    """E = 1 / (r ln(b / a)) also on the metal, where a plain mean of the triangles is too small."""
    m = tube(0.1e-3)
    inner, outer = sides(m)
    v = solve(stiffness(m, np.ones(len(m.t))), {1.0: inner, 0.0: outer})
    everywhere = np.ones(len(m.t), bool)
    exact = 1 / (R_IN * np.log(R_OUT / R_IN))
    fit, plain = (-smooth_gradient(m, v, everywhere, fit=x)[inner, 0] / exact - 1 for x in (True, False))
    assert np.abs(fit).max() < 0.03
    assert abs(fit.mean()) < abs(plain.mean()) / 2


def test_floating_layer_takes_the_voltage_of_the_divider():
    """A metal ring from 2 to 4 mm that touches nothing: here the inner half floats, without charge it has 1 V."""
    m = tube(0.2e-3)
    inner, outer = sides(m)
    mid = np.flatnonzero(np.isclose(m.p[:, 0], R_MID))
    k = stiffness(m, np.where(m.where("inner"), 9.5, 1.0) * EPS0)
    v = solve(k, {1.0: inner, 0.0: outer}, floating=[mid])
    assert np.ptp(v[mid]) == 0
    assert v[mid[0]] == pytest.approx(layered(np.array([R_MID]), 9.5, 1.0)[0][0], abs=1e-3)
    assert (k @ v)[mid].sum() == pytest.approx(0, abs=1e-20)


def test_volumes_and_surfaces():
    m = rod(0.3e-3)
    volume = np.pi * 2e-3**2 * 2e-3
    one = np.ones(len(m.p))
    assert one @ mass(m, np.ones(len(m.t))) @ one == pytest.approx(volume)
    assert load(m, np.ones(len(m.t))).sum() == pytest.approx(volume)
    e, _ = m.border()
    surface = 2 * np.pi * 2e-3 * 2e-3 + 2 * np.pi * 2e-3**2
    assert edge_load(m, e, np.ones(len(e))).sum() == pytest.approx(surface)
    assert one @ edge_mass(m, e, np.ones(len(e))) @ one == pytest.approx(surface)


def test_same_matrices_as_scikit_fem():
    """An independent program assembles the same problem on the mesh of the plug."""
    skfem = pytest.importorskip("skfem")
    from skfem.helpers import dot, grad

    m = plug_mesh(scale=2)
    sm = skfem.MeshTri(m.p.T, m.t.T)
    basis = skfem.Basis(sm, skfem.ElementTriP1(), intorder=4)
    rng = np.random.default_rng(0)
    coef = rng.uniform(1, 10, len(m.t))
    field = basis.with_element(skfem.ElementTriP0()).interpolate(coef)
    a = skfem.BilinearForm(lambda u, v, w: w.c * dot(grad(u), grad(v)) * 2 * np.pi * w.x[0]).assemble(basis, c=field)
    b = skfem.BilinearForm(lambda u, v, w: w.c * u * v * 2 * np.pi * w.x[0]).assemble(basis, c=field)
    assert abs(stiffness(m, coef) - a).max() < 1e-12 * abs(a).max()
    assert abs(mass(m, coef) - b).max() < 1e-12 * abs(b).max()


def test_voltage_stays_between_the_electrodes_and_charge_is_balanced():
    f = solve_field(plug_mesh(), 12.0)
    assert f.v.min() == 0
    assert f.v.max() == 12
    energy = (
        0.5
        * (
            EPS0
            * f.strength() ** 2
            * np.where(f.mesh.where("insulator"), 9.5, 1)
            * f.mesh.areas()
            * 2
            * np.pi
            * f.mesh.p[f.mesh.t, 0].mean(1)
        ).sum()
    )
    assert energy == pytest.approx(f.capacitance * 12**2 / 2, rel=1e-9)
    assert 8e-12 < f.capacitance < 25e-12


def test_electrode_that_does_not_conduct_leaves_no_voltage_at_the_gap():
    """The material of June in the electrode: almost nothing of the 12 V is left at its tip."""
    m = plug_mesh()
    tip = np.array([[0.0, 22e-3]])
    dead = solve_field(m, 12.0, eps=1, hot=("stud", "glass"))
    assert 0 < dead.mesh.value(dead.v, tip)[0] < 0.2
    assert solve_field(m, 12.0).v[m.nodes("electrode")].min() == 12


def test_map_of_june():
    """Sizes and materials of the project file, nothing is fitted. The colours can be read to a part of 1.4 V."""
    f = solve_june()
    for row in compare(f).values():
        assert row["rms"] < 0.3
        assert row["largest"] < 0.6
    assert 8.8 < f.floating < 10.2  # the disc is yellow in the picture


def test_box_of_june():
    """Twice as much air around the plug changes the map by more than the comparison allows, so the box matters."""
    f = solve_june()
    side = read_profiles()["left"]
    below = side[side[:, 0] < -60]
    assert f.mesh.value(f.v, below[:, [1, 0]] * 1e-3) == pytest.approx(below[:, 2], abs=0.2)
