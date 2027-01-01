import numpy as np
import pytest

from sparkfem import Plug
from sparkfem import breakdown as b
from sparkfem.electric import Gap


@pytest.mark.parametrize("dx", [1, 3, 5, 10, 30])
def test_streamer_formula_agrees_with_measured_voltages(dx):
    """Formula of measured plane gaps in air, within 7 %."""
    assert b.uniform(dx) == pytest.approx(b.table(dx), rel=0.07)
    assert b.uniform(1.0, dx) == pytest.approx(b.uniform(dx, 1.0))


def test_paschen_minimum_of_air():
    d = np.geomspace(3e-3, 1, 4000)
    v = [b.paschen(x) for x in d if 15 * 750.06 * x / 10 > 1.05 * np.log(101)]
    assert 0.3 < min(v) < 0.4  # about 330 V


def test_integral_over_a_uniform_field_gives_the_formula():
    s = np.linspace(0, 1.2, 50)
    assert b.along(s, np.full(50, 1 / 1.2), 4.0) == pytest.approx(b.uniform(1.2, 4.0), rel=1e-9)


def test_growth_has_no_step():
    """Zero at 2.588 kV/(mm bar), and both branches meet at 7.943."""
    assert b.growth(np.array([1.0, 2.58, 2.6]), 1.0)[:2].tolist() == [0, 0]
    assert b.growth(np.array([2.6]), 1.0)[0] > 0
    low, high = b.growth(np.array([b.E_HIGH - 1e-9, b.E_HIGH + 1e-9]), 1.0)
    assert high == pytest.approx(low, rel=2e-3)
    assert b.growth(np.array([20.0]), 5.0)[0] == pytest.approx(5 * b.growth(np.array([4.0]), 1.0)[0])


def test_gap_of_the_plug():
    g = Gap(scale=1.2)
    x = g.spark(1.0)
    assert x.middle == pytest.approx(1.0, rel=0.01)  # 1 kV over 1 mm between two flat faces
    assert x.axis_kv == pytest.approx(b.uniform(1.0), rel=0.01)
    assert 2.0 < x.peak < 2.4
    assert g.spark(b.density(10, 600)).kv > 3 * x.kv


def test_field_lines_carry_the_whole_voltage():
    """The field added up along a line is the voltage between the electrodes, 1000 V."""
    for line in Gap(scale=1.2).lines:
        assert ((line.e[1:] + line.e[:-1]) / 2 * np.diff(line.s)).sum() == pytest.approx(1000, rel=3e-3)
        assert line.points[-1, 1] == pytest.approx(23e-3, abs=0.2e-3)


def test_field_at_the_edge_hardly_depends_on_the_mesh():
    a, c = (Gap(scale=s).spark(5.0).edge_kv for s in (2.0, 1.0))
    assert a == pytest.approx(c, rel=0.01)


def test_wider_gap_needs_more():
    a, c = (Gap(Plug(gap=x), scale=1.5).spark(5.0).kv for x in (0.7, 1.3))
    assert c > 1.4 * a
