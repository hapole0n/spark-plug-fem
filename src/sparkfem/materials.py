"""Material values. All of them are typical values, no sample was measured.

Alumina: shape of the curve as in tables for dense alumina (CRC Handbook; Incropera, Fundamentals of Heat and Mass
Transfer), scaled to 95 % alumina. Metals: Incropera, tables of thermophysical properties, and usual values for nickel
alloys with a few percent of other metals. Glass seal: an estimate for glass filled with metal and carbon.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

Curve = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class Material:
    """k in W/(m K) and c in J/(kg K) as functions of the temperature in C, density in kg/m3."""

    k: Curve
    c: Curve
    rho: float


def _table(t: list[float], y: list[float]) -> Curve:
    return lambda x: np.interp(x, t, y)


MATERIALS = {
    "insulator": Material(
        _table([20, 100, 200, 400, 600, 800, 1000], [24, 19, 15, 10, 7.6, 6.2, 5.4]),
        _table([20, 100, 200, 400, 600, 800, 1000], [780, 900, 1000, 1110, 1170, 1200, 1220]),
        3700,
    ),
    "electrode": Material(
        _table([20, 400, 800, 1000], [45, 42, 50, 54]), _table([20, 400, 1000], [450, 530, 600]), 8600
    ),
    "core": Material(
        _table([20, 400, 800, 1000], [395, 375, 355, 345]), _table([20, 400, 1000], [385, 415, 460]), 8930
    ),
    "shell": Material(
        _table([20, 200, 400, 600, 800], [52, 49, 43, 36, 29]), _table([20, 200, 400, 600], [470, 520, 600, 740]), 7850
    ),
    "glass": Material(_table([20, 1000], [3, 3]), _table([20, 1000], [800, 1000]), 3000),
}
MATERIALS["stud"] = MATERIALS["shell"]
