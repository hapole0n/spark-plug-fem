"""The voltage map of June 2026 again, with this solver.

The project file of that calculation names the parts, materials and voltages, and one picture shows the result. The CAD
model itself is not used here. The outline below has only the sizes that can be read off the picture with its scale bar:
a rod at 12 V, a shell at 0 V, air around them. Permittivity 1 everywhere, as in the project file.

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
LENGTH, BOX = 145.0, 60.5
"""length of the plug and radius of a cylinder with the same cross section as the box of air, in mm"""


def outline() -> list[Region]:
    """Rod, shell and air. The air reaches one length of the plug beyond both ends, as in the project file."""
    parts = {
        "air": [(0, -LENGTH), (BOX, -LENGTH), (BOX, 2 * LENGTH), (0, 2 * LENGTH)],
        "stud": [(0, 0), (5.5, 0), (5.5, 30), (4, 30), (4, 74), (0, 74)],
        "shell": [
            (9, 58),
            (11, 58),
            (17.5, 63),
            (17.5, 74),
            (14, 78),
            (14, 120),
            (9.5, 126),
            (9.5, 136),
            (4, 140),
            (4, 145),
            (0, 145),
            (0, 87),
            (6, 85),
            (9, 80),
        ],
    }
    return [Region(k, tuple((r * MM, z * MM) for r, z in v)) for k, v in parts.items()]


def solve_june(scale: float = 1.0) -> Field:
    """Rod at 12 V, shell at 0 V, nothing else."""

    def size(x: np.ndarray) -> np.ndarray:
        z = x[:, 1] / MM
        away = np.maximum(0, x[:, 0] / MM - 15) + np.maximum(0, -z) + np.maximum(0, z - LENGTH)
        return scale * MM * np.minimum(8, 1.2 + 0.12 * away)

    return solve_field(make_mesh(outline(), size), 12.0, hot=("stud",), earth=("shell",))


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
