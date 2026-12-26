import numpy as np
import pytest

from sparkfem import Plug
from sparkfem import breakdown as b
from sparkfem.electric import Gap


@pytest.mark.parametrize("dx", [0.5, 1, 3, 10, 30])
def test_streamer_formula_agrees_with_measured_voltages(dx):
    """Formula of measured plane gaps in air, within 9 %."""
    assert b.uniform(dx) == pytest.approx(b.table(dx), rel=0.09)
    assert b.uniform(1.0, dx) == pytest.approx(b.uniform(dx, 1.0))


def test_paschen_minimum_of_air():
    d = np.geomspace(3e-3, 1, 4000)
    v = [b.paschen(x) for x in d if 15 * 750.06 * x / 10 > 1.05 * np.log(101)]
    assert 0.3 < min(v) < 0.4  # about 330 V


def test_integral_over_a_uniform_field_gives_the_formula():
    s = np.linspace(0, 1.2, 50)
    assert b.along(s, np.full(50, 1 / 1.2), 4.0) == pytest.approx(b.uniform(1.2, 4.0), rel=1e-9)


def test_gap_of_the_plug():
    g = Gap(scale=1.2)
    x = g.spark(1.0)
    assert x.middle == pytest.approx(1.0, rel=0.01)  # 1 kV over 1 mm between two flat faces
    assert x.axis_kv == pytest.approx(b.uniform(1.0), rel=0.01)
    assert 1.6 < x.peak < 2.5
    assert g.spark(b.density(10, 600)).kv > 3 * x.kv


def test_wider_gap_needs_more():
    a, c = (Gap(Plug(gap=x), scale=1.5).spark(5.0).kv for x in (0.7, 1.3))
    assert c > 1.4 * a
