"""Parametric cross section of a spark plug with an M14 thread. Dimensions are typical values, not one real product.

z runs along the axis: 0 is the sealing face of the shell, positive values lie in the combustion chamber, negative ones
outside of the engine. The bent ground electrode is not round, so in the electric model a disc of the same width stands
for it, and the thermal model leaves it out.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .mesh import Mesh, Region, make_mesh

MM = 1e-3
HOT = ("electrode", "core", "glass", "stud")
EARTH = ("shell", "ground")
SOLID = ("insulator", "shell", *HOT)


@dataclass(frozen=True)
class Plug:
    """All lengths in millimetres."""

    nose: float = 14.0
    """length of the insulator from its seat in the shell to its tip, decides about the heat range"""
    gap: float = 1.0
    edge: float = 0.1
    """radius of the edge of the centre electrode, grows when the plug wears out"""
    reach: float = 19.0
    electrode: float = 1.25
    core: float = 0.75
    insulator_out: float = 1.5
    electrode_out: float = 1.5

    @property
    def insulator_tip(self) -> float:
        return self.reach + self.insulator_out

    @property
    def tip(self) -> float:
        """z of the face of the centre electrode"""
        return self.insulator_tip + self.electrode_out

    @property
    def seat(self) -> float:
        """z where the insulator sits in the shell"""
        return self.insulator_tip - self.nose

    def regions(self, air: tuple[float, float, float] | None = (30.0, -84.0, 52.0)) -> list[Region]:
        """Polygons of the parts. air = (radius, lowest z, highest z) of the surrounding cylinder."""
        s, end, it, tip = self.seat, self.reach, self.insulator_tip, self.tip
        if not (s > -2 and self.nose >= 5 and 0 < self.edge < self.electrode and self.gap > 0):
            raise ValueError("these dimensions do not make a plug")
        rb, rc, e = self.electrode, self.core, self.edge
        quarter = np.linspace(0, np.pi / 2, 17)
        arc = [(rb - e + e * np.cos(a), tip - e + e * np.sin(a)) for a in quarter]
        g, w, q = tip + self.gap, 1.35, 0.2
        front = [(w - q + q * np.sin(a), g + q - q * np.cos(a)) for a in quarter]
        parts = {
            "ground": [(0, g), *front, (w, g + 1.3), (0, g + 1.3)],
            "shell": [
                (4.7, s),
                (3.93, s + 0.7),
                (3.93, s + 2.2),
                (4.5, s + 2.7),
                (4.5, end),
                (6.6, end),
                (6.6, 0),
                (9.2, 0),
                (9.2, -3),
                (8.4, -3),
                (8.4, -12),
                (7.6, -13),
                (7.2, -17),
                (5, -17),
                (5.7, -16),
                (5.7, -3),
                (4.7, -3),
            ],
            "insulator": [
                (rb, it),
                (2.3, it),
                (3.6, s + 1),
                (4.7, s),
                (4.7, -3),
                (5.7, -3),
                (5.7, -16),
                (5, -17),
                (5, -45),
                (2, -45),
                (2, -1),
                (rb, -1),
            ],
            "electrode": [(0, -3), (2, -3), (2, -1), (rb, -1), *arc, (0, tip)],
            "core": [(0, -1), (rc, -1), (rc, tip - 2.5), (0, tip - 2.5)],
            "glass": [(0, -15), (2, -15), (2, -3), (0, -3)],
            "stud": [(0, -54), (2.9, -54), (3.2, -53.7), (3.2, -45), (2, -45), (2, -15), (0, -15)],
        }
        out = [Region(k, tuple((float(r) * MM, float(z) * MM) for r, z in v)) for k, v in parts.items()]
        if air:
            r, a, b = (x * MM for x in air)
            out.insert(0, Region("air", ((0, a), (r, a), (r, b), (0, b))))
        return out


def plug_mesh(plug: Plug = Plug(), scale: float = 1.0, air: bool = True) -> Mesh:
    """Mesh of the plug. scale=0.5 halves every edge, which gives about four times more triangles."""
    regions = plug.regions() if air else [r for r in plug.regions(None) if r.name != "ground"]
    e, middle = plug.edge, 0.05 * plug.gap
    fine = [  # r and z of a round spot, its radius, length of the edges in it, all in mm
        (plug.electrode - e, plug.tip - e, 1.1 * e, 0.2 * e),
        (1.15, plug.tip + plug.gap + 0.2, 0.22, 0.04),
        (0.0, plug.tip + plug.gap / 2, 0.0, middle),
        (plug.electrode, plug.insulator_tip, 0.0, 0.12),
    ]

    def size(x: np.ndarray) -> np.ndarray:
        z = x[:, 1] / MM
        body = 0.45 + 0.25 * np.maximum(0, x[:, 0] / MM - 7) + 0.25 * np.maximum(0, np.maximum(z - 26, -56 - z))
        h = np.minimum(body, 5.0) * MM
        for r, zz, radius, least in fine:
            d = np.maximum(0, np.hypot(x[:, 0] / MM - r, z - zz) - radius)
            h = np.minimum(h, (least + 0.15 * d) * MM)
        return scale * h

    return make_mesh(regions, size)
