"""The voltage map of June 2026 again, with this solver.

The project file of that calculation names the parts, materials and voltages, and one picture shows the result. The CAD
model itself is not part of this repository. The outline below keeps only the main sizes of the metal parts, rounded.
The ceramic parts are missing on purpose: all of them had the permittivity 1 in June, so for the field they were air.
One of these parts was the centre electrode, see notes/2026-06-ansys.md.

data/june_profiles.csv holds the voltage along two lines in the air beside the plug, read from the colours of the
picture. z starts at the end of the terminal and runs towards the spark, r is the distance from the axis.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .electric import Field, solve_field
from .geometry import MM
from .mesh import Region, make_mesh

DATA = Path(__file__).resolve().parents[2] / "data" / "june_profiles.csv"
LENGTH = 137.0
"""length of the plug in mm"""
BOX = 56.9
"""radius in mm of a cylinder with the cross section of the box of air, three times 36.1 mm by three times 31.3 mm"""


def outline() -> list[Region]:
    """Metal parts and air. The air reaches one length of the plug beyond both ends, as in the project file."""
    parts = {
        "air": [(0, -LENGTH), (BOX, -LENGTH), (BOX, 2 * LENGTH), (0, 2 * LENGTH)],
        # terminal nut and the rod behind it, 12 V
        "stud": [(0, 0), (5.5, 0), (5.5, 17), (3.8, 17), (3.8, 26), (3.5, 28), (3.5, 75.5), (0, 75.5)],
        # the disc called Resistor, 0.4 mm away from the rod, it floats
        "disc": [(0, 75.9), (3.8, 75.9), (3.8, 78.4), (0, 78.4)],
        # shell with its hexagon as a circle, gasket ring, thread as a cylinder
        "shell": [(9.5, 60.6), (12.5, 65.1), (15.6, 65.6), (15.6, 76.1), (12.5, 76.1), (12.5, 81.8), (14.5, 81.8),
                  (14.5, 93.3), (10, 93.3), (10, 98.2), (14, 98.2), (14, 103.2), (10, 103.2), (10, 128.5), (7.7, 130.3),
                  (6, 130.3), (6, 119.1), (5, 118.1), (5, 116.1), (5.7, 115.4), (5.7, 89.6), (9.4, 80.6), (9.4, 60.6)],
        "ground": [(0, 134.9), (2.5, 134.9), (2.5, 136.8), (0, 136.8)],
    }  # fmt: skip
    return [Region(k, tuple((r * MM, z * MM) for r, z in v)) for k, v in parts.items()]


def solve_june(scale: float = 1.0) -> Field:
    """Nut and rod at 12 V, shell and ground electrode at 0 V, the disc without a connection."""

    def size(x: np.ndarray) -> np.ndarray:
        r, z = x.T / MM
        away = np.maximum(0, r - 15) + np.maximum(0, -z) + np.maximum(0, z - LENGTH)
        return scale * MM * np.minimum(np.minimum(8, 1.0 + 0.12 * away), 0.25 + 0.2 * np.hypot(r - 2, z - 75.7))

    return solve_field(make_mesh(outline(), size), 12.0, hot=("stud",), floating=("disc",), earth=("shell", "ground"))


def read_profiles(path: Path = DATA) -> dict[str, np.ndarray]:
    """side -> rows of z, r (mm) and volt."""
    out: dict[str, list[list[float]]] = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            out.setdefault(row["side"], []).append([float(row[k]) for k in ("z_mm", "r_mm", "volt")])
    return {k: np.array(v) for k, v in out.items()}


def compare(field: Field | None = None) -> dict[str, dict[str, float]]:
    """Difference between both calculations along the two lines in volts."""
    f = field or solve_june()
    out = {}
    for side, rows in read_profiles().items():
        d = f.mesh.value(f.v, np.stack([rows[:, 1], rows[:, 0]], 1) * MM) - rows[:, 2]
        out[side] = {"rms": float(np.sqrt((d**2).mean())), "largest": float(np.abs(d).max()), "points": len(rows)}
    return out
