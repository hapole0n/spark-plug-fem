import numpy as np
import pytest

from sparkfem import Mesh, Plug, plug_mesh
from sparkfem.mesh import inside


@pytest.fixture(scope="module")
def mesh() -> Mesh:
    return plug_mesh()


def polygon_area(q) -> float:
    x, y = np.asarray(q).T
    return abs((x * np.roll(y, -1) - y * np.roll(x, -1)).sum()) / 2


def test_every_part_keeps_its_area(mesh):
    """The meshed area of a part is the area of its polygon, minus the parts that lie on top of it."""
    regions = {r.name: polygon_area(r.polygon) for r in Plug().regions()}
    regions["electrode"] -= regions["core"]
    regions["air"] -= sum(v for k, v in regions.items() if k != "air")
    for name, want in regions.items():
        assert mesh.areas()[mesh.where(name)].sum() == pytest.approx(want, rel=1e-9), name


def test_triangles_are_positive_and_not_flat(mesh):
    assert mesh.areas().min() > 0
    assert mesh.angles().min() > 8
    assert np.percentile(mesh.angles(), 1) > 25


@pytest.mark.parametrize("nose", [8, 12, 18])
@pytest.mark.parametrize("gap", [0.7, 1.5])
def test_other_dimensions_give_a_mesh(nose, gap):
    m = plug_mesh(Plug(nose=nose, gap=gap), scale=1.5)
    assert m.p[m.nodes("electrode"), 1].max() == pytest.approx(22e-3)
    assert m.p[m.nodes("ground"), 1].min() == pytest.approx((22 + gap) * 1e-3)


def test_impossible_dimensions_are_refused():
    with pytest.raises(ValueError, match="plug"):
        Plug(nose=40).regions()


def test_locate_and_interpolate_a_linear_function(mesh):
    rng = np.random.default_rng(1)
    x = rng.uniform([1e-4, -50e-3], [25e-3, 50e-3], (500, 2))
    u = 3 * mesh.p[:, 0] - 2 * mesh.p[:, 1]
    assert mesh.value(u, x) == pytest.approx(3 * x[:, 0] - 2 * x[:, 1], abs=1e-12)
    assert np.isnan(mesh.value(u, np.array([[1.0, 1.0]])))[0]


def test_inside():
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    assert inside(square, np.array([[0.5, 0.5], [1.5, 0.5], [-0.1, 0.2]])).tolist() == [True, False, False]
