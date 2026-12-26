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
    """hot parts get the voltage u, earth 0 V, a floating part takes the potential at which it carries no charge."""
    rel = np.where(mesh.where("insulator"), eps, 1.0)
    if "core" not in hot and "core" not in floating:
        rel[mesh.where("core")] = eps
    k = stiffness(mesh, EPS0 * rel)
    groups = [mesh.nodes(*floating)] if floating else []
    v = solve(k, {u: mesh.nodes(*hot), 0.0: mesh.nodes(*earth)}, floating=groups)
    charge = float((k @ v)[mesh.nodes(*hot)].sum())
    return Field(mesh, v, u, charge / u, float(v[groups[0][0]]) if groups else None)


def field_line(f: Field, start: np.ndarray, step: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Follows the field from a point in the air. Returns points, length in m and field in V/m."""
    air = f.mesh.where("air")
    e_node = -smooth_gradient(f.mesh, f.v, air)
    ground = set(np.flatnonzero(f.mesh.where(*EARTH)))
    is_air = air
    x = np.array(start, float)
    pts, mag = [x.copy()], []

    def at(y: np.ndarray) -> np.ndarray | None:
        tri, lam = f.mesh.locate(np.abs(y[None]) * [1, 1] if y[0] < 0 else y[None], 40)
        if tri[0] < 0 or tri[0] in ground or not is_air[tri[0]]:
            return None
        return (e_node[f.mesh.t[tri[0]]] * lam[0][:, None]).sum(0)

    e = at(x)
    while e is not None and len(pts) < 20000:
        n = np.hypot(*e)
        mag.append(n)
        half = at(x + step / 2 * e / n)
        if half is None:
            break
        x = x + step * half / np.hypot(*half)
        pts.append(x.copy())
        e = at(x)
    p = np.array(pts[: len(mag)])
    s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
    return p, s, np.array(mag)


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

    def __init__(self, plug: Plug = Plug(), scale: float = 0.7):
        self.plug = plug
        self.field = solve_field(plug_mesh(plug, scale), 1000.0)
        step = min(plug.gap / 200, plug.edge / 25) * MM
        centre = np.array([plug.electrode - plug.edge, plug.tip - plug.edge])
        starts = [np.array([0.0, plug.tip + step / MM / 10])]
        for a in np.radians([5, 20, 35, 50]):
            starts.append(centre + 1.004 * plug.edge * np.array([np.sin(a), np.cos(a)]))
        self.lines = [field_line(self.field, x * MM, step) for x in starts]

    def spark(self, delta: float) -> Spark:
        kv = [breakdown.along(s / MM, e / 1e6, delta) for _, s, e in self.lines]
        peak = max(e.max() for _, _, e in self.lines[1:])
        return Spark(kv[0], min(kv[1:]), float(peak / 1e6), float(np.median(self.lines[0][2]) / 1e6))
