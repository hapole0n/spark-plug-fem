"""When does the gap break down. Air, distances in mm, voltages in kV.

Streamer criterion: an avalanche has to grow to about exp(9.15) electrons on its way through the gap. The growth in air
follows the formula of Petcharaks (thesis, ETH Zurich, 1995): a square law from 2.588 to 7.943 kV/(mm bar), a straight
line above. The same constants give the known sparking voltages of plane gaps, see tests.

Paschen's law with Townsend's constants for air (Kuffel, Zaengl, Kuffel, High Voltage Engineering) stands beside it as
a check. These constants belong to fields of 100 to 800 V/(cm Torr), that is 7.5 to 60 kV/(mm bar). A dense gas breaks
down at about 3, so there they give too much.

Pressure enters as the density of the gas: delta = p / 1 bar * 293 K / T.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

C, E_CRIT, A = 1.6053, 2.165, 0.2873  # mm bar / kV^2, kV / (mm bar), 1 / (mm bar)
E_HIGH, SLOPE, SHIFT = 7.943, 16.7766, 80.006  # kV / (mm bar), 1 / kV, 1 / (mm bar)
CRITICAL = 9.15


def density(p_bar: float, t_kelvin: float) -> float:
    """Density of the gas relative to 1 bar and 20 C."""
    return p_bar * 293.15 / t_kelvin


def growth(e: np.ndarray, delta: float) -> np.ndarray:
    """Effective ionisation coefficient in 1/mm for the field e in kV/mm, zero below the critical field."""
    x = np.asarray(e, float) / delta
    square = np.where(x > E_CRIT, np.maximum(0, C * (x - E_CRIT) ** 2 - A), 0)
    return np.where(x > E_HIGH, SLOPE * x - SHIFT, square) * delta


def uniform(gap: float, delta: float = 1.0) -> float:
    """Sparking voltage of a gap between parallel plates."""
    return gap * delta * (E_CRIT + np.sqrt((CRITICAL / (gap * delta) + A) / C))


def paschen(gap: float, delta: float = 1.0, gamma: float = 0.01) -> float:
    """Paschen's law, A = 15 1/(cm Torr), B = 365 V/(cm Torr)."""
    pd = 750.06 * delta * gap / 10
    return 365 * pd / (np.log(15 * pd) - np.log(np.log(1 + 1 / gamma))) / 1000


def table(gap: float, delta: float = 1.0) -> float:
    """Formula fitted to measured sparking voltages of plane gaps: 24.22 x + 6.08 sqrt(x), x in cm at 760 Torr."""
    x = gap * delta * 750.06 / 760 / 10
    return 24.22 * x + 6.08 * np.sqrt(x)


def along(s: np.ndarray, e_per_kv: np.ndarray, delta: float) -> float:
    """Voltage in kV at which the avalanche along a field line becomes critical.

    s: length along the line in mm, e_per_kv: field on it in kV/mm for 1 kV between the electrodes.
    """

    def lacking(u: float) -> float:
        a = growth(u * e_per_kv, delta)
        return float(((a[1:] + a[:-1]) / 2 * np.diff(s)).sum()) - CRITICAL

    high = 1.0
    while lacking(high) < 0:
        high *= 2
    return brentq(lacking, high / 2 if high > 1 else 1e-6, high)
