"""Voltage map of the plug, its capacitance, the field in the gap and the voltage for a spark."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import breakdown
from .fem import gradient, smooth_gradient, solve, stiffness
from .geometry import EARTH, HOT, MM, Plug, plug_mesh
from .mesh import Mesh

EPS0 = 8.8541878128e-12
ALUMINA = 9.5
"""relative permittivity of the insulator, typical value for 95 % alumina"""


@dataclass
class Field:
    """Solution for 1 V or any other voltage u between the electrodes."""

    mesh: Mesh
    v: np.ndarray
    u: float
    capacitance: float
    floating: float | None = None

    def strength(self) -> np.ndarray:
        """Field in every triangle in V/m."""
        return np.hypot(*gradient(self.mesh, self.v).T)


def solve_field(
    mesh: Mesh,
    u: float = 1.0,
    eps: float = ALUMINA,
    hot: tuple[str, ...] = HOT,
    floating: tuple[str, ...] = (),
    earth: tuple[str, ...] = EARTH,
) -> Field:
    """hot parts get the voltage u, earth 0 V, a floating part takes the potential at which it carries no charge.

    A part that is in none of these lists does not conduct and has the permittivity eps, only the air has 1.
    """
    rel = np.where(mesh.where("air"), 1.0, eps)
    k = stiffness(mesh, EPS0 * rel)
    groups = [mesh.nodes(*floating)] if floating else []
    v = solve(k, {u: mesh.nodes(*hot), 0.0: mesh.nodes(*earth)}, floating=groups)
    charge = float((k @ v)[mesh.nodes(*hot)].sum())
    return Field(mesh, v, u, charge / u, float(v[groups[0][0]]) if groups else None)


@dataclass
class Line:
    """A field line: points (r, z) in m, length from its start in m, field in V/m."""

    points: np.ndarray
    s: np.ndarray
    e: np.ndarray


def field_lines(f: Field, starts: np.ndarray, step: float, fit: bool = True) -> list[Line]:
    """Follows the field from every start through the air until it meets a solid part (midpoint rule)."""
    air = f.mesh.where("air")
    e_node = -smooth_gradient(f.mesh, f.v, air, fit)

    def at(y: np.ndarray) -> np.ndarray:
        """Field at the points, nan outside of the air. The half with negative r is the mirror image."""
        side = np.where(y[:, 0] < 0, -1.0, 1.0)
        tri, lam = f.mesh.locate(np.column_stack([np.abs(y[:, 0]), y[:, 1]]), 40)
        e = np.einsum("nka,nk->na", e_node[f.mesh.t[tri]], lam)
        e[:, 0] *= side
        e[(tri < 0) | ~air[tri]] = np.nan
        return e

    x = np.array(starts, float)
    e = at(x)
    if np.isnan(e).any():
        raise ValueError("a field line has to start in the air")
    pts, mag = [[p.copy()] for p in x], [[float(np.hypot(*v))] for v in e]
    d = np.full(len(x), step)
    while (active := d > step / 20).any() and max(map(len, pts)) < 20000:
        half = at(x + (d / 2 / np.hypot(*e.T))[:, None] * e)
        new = x + (d / np.hypot(*half.T))[:, None] * half
        e_new = at(np.where(np.isnan(new), 1e3, new))
        ok = active & ~np.isnan(e_new).any(1)
        d[active & ~ok] /= 2  # the surface is closer than one step
        x[ok], e[ok] = new[ok], e_new[ok]
        for i in np.flatnonzero(ok):
            pts[i].append(x[i].copy())
            mag[i].append(float(np.hypot(*e[i])))
    out = []
    for p, m in zip(map(np.array, pts), mag, strict=True):
        length = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
        out.append(Line(p, length, np.array(m)))
    return out


@dataclass(frozen=True)
class Spark:
    """Result of `spark`: voltages in kV, fields for 1 kV in kV/mm."""

    axis_kv: float
    edge_kv: float
    peak: float
    middle: float

    @property
    def kv(self) -> float:
        return min(self.axis_kv, self.edge_kv)


class Gap:
    """Field in the gap for 1 kV, solved once, then the sparking voltage for any density of the gas."""

    def __init__(self, plug: Plug = Plug(), scale: float = 0.7, fit: bool = True):
        self.plug = plug
        self.field = solve_field(plug_mesh(plug, scale), 1000.0)
        step = min(plug.gap / 200, plug.edge / 25) * MM
        centre = np.array([plug.electrode - plug.edge, plug.tip - plug.edge])
        starts = [(0.0, plug.tip + step / MM / 10)]
        for a in np.radians([10, 20, 30, 45]):
            starts.append(tuple(centre + 1.004 * plug.edge * np.array([np.sin(a), np.cos(a)])))
        self.lines = field_lines(self.field, np.array(starts) * MM, step, fit)
        """the first one from the middle of the electrode, the others from its edge"""

    def spark(self, delta: float) -> Spark:
        kv = [breakdown.along(x.s / MM, x.e / 1e6, delta) for x in self.lines]
        peak = max(x.e.max() for x in self.lines[1:])
        return Spark(kv[0], min(kv[1:]), float(peak / 1e6), float(np.median(self.lines[0].e) / 1e6))
