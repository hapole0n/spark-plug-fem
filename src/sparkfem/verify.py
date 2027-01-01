"""Problems with a known solution, for the tests and for the convergence chart."""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.special import j0, j1

from .mesh import Mesh, Region, make_mesh

R_IN, R_MID, R_OUT, HIGH = 1e-3, 2e-3, 4e-3, 3e-3


def tube(h: float) -> Mesh:
    """Two layers between the radii 1, 2 and 4 mm, 3 mm high."""
    regions = [
        Region(n, ((a, 0), (b, 0), (b, HIGH), (a, HIGH)))
        for n, a, b in (("inner", R_IN, R_MID), ("outer", R_MID, R_OUT))
    ]
    return make_mesh(regions, lambda x: np.full(len(x), h))


def rod(h: float, radius: float = 2e-3, high: float = 2e-3) -> Mesh:
    return make_mesh([Region("rod", ((0, 0), (radius, 0), (radius, high), (0, high)))], lambda x: np.full(len(x), h))


def layered(r: np.ndarray, e_in: float, e_out: float) -> tuple[np.ndarray, float]:
    """Voltage between two coaxial cylinders with two layers, inside 1 V, outside 0 V. Also 2 pi / sum(ln / e)."""
    a, b = np.log(R_MID / R_IN) / e_in, np.log(R_OUT / R_MID) / e_out
    v = np.where(r < R_MID, 1 - np.log(r / R_IN) / e_in / (a + b), np.log(R_OUT / r) / e_out / (a + b))
    return v, 2 * np.pi / (a + b)


def cooling(r: np.ndarray, t: float, radius: float, a: float, biot: float, terms: int = 40) -> np.ndarray:
    """Long rod, everywhere 1 at the start, cooled at the surface: series with Bessel functions (Carslaw and Jaeger)."""
    out = np.zeros_like(r, float)

    def g(x: float) -> float:
        return x * j1(x) - biot * j0(x)

    grid = np.linspace(1e-9, (terms + 1) * np.pi, 80 * terms)
    val = g(grid)
    for i in np.flatnonzero(val[:-1] * val[1:] < 0)[:terms]:
        m = brentq(g, grid[i], grid[i + 1])
        out += 2 * j1(m) / (m * (j0(m) ** 2 + j1(m) ** 2)) * j0(m * r / radius) * np.exp(-(m**2) * a * t / radius**2)
    return out
