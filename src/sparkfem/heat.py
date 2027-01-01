"""Heat in the plug: conduction with values that change with temperature, gas on one side, cylinder head on the other.

The gas is described by its mean over the engine cycle, an effective temperature and a heat transfer coefficient.
Neither is measured. In the narrow space between nose and shell the gas moves less, so the coefficient falls towards the
seat. The nose and the electrode also radiate to the walls of the chamber. Contact resistances between the parts of the
plug are left out.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import splu

from .fem import edge_load, edge_mass, mass, stiffness
from .geometry import MM, Plug, plug_mesh
from .materials import MATERIALS, Material
from .mesh import Mesh

SIGMA = 5.670374e-8


@dataclass(frozen=True)
class Load:
    """Temperatures in C, coefficients in W/(m2 K)."""

    gas: float = 1050.0
    h_gas: float = 550.0
    head: float = 120.0
    h_thread: float = 8000.0
    outside: float = 60.0
    h_outside: float = 25.0
    pocket: float = 0.25
    """part of h_gas that is left at the bottom of the space around the nose"""
    emissivity: float = 0.6


FULL = Load()
PART = Load(gas=800.0, h_gas=300.0, head=105.0)
IDLE = Load(gas=600.0, h_gas=130.0, head=90.0)
LOADS = {"full load": FULL, "part load": PART, "idle": IDLE}
"""Three assumed states of the engine."""
CLEAN, GLOW = 500.0, 850.0
"""Usual limits for the nose in C: above the first soot burns off, above the second the nose may ignite the fuel."""


@dataclass
class Borders:
    """Edges in contact with something, with the coefficient h and the temperature on the other side."""

    edges: np.ndarray
    h: np.ndarray
    t: np.ndarray
    radiates: np.ndarray


def borders(mesh: Mesh, plug: Plug, load: Load) -> Borders:
    """Sorts the outer edges by their place."""
    e, _ = mesh.border()
    mid = mesh.p[e].mean(1) / MM
    e, mid = e[mid[:, 0] > 1e-9], mid[mid[:, 0] > 1e-9]
    r, z = mid.T
    pocket = (z > plug.seat) & (z < plug.reach - 1e-6) & (r < 4.6)
    chamber = z >= plug.reach - 1e-6
    head = (~pocket & (z > -1e-6) & (z < plug.reach)) & ((r > 6.59) | (z < 1e-6))
    h = np.full(len(e), load.h_outside)
    t = np.full(len(e), load.outside)
    depth = np.clip((plug.reach - z) / (plug.reach - plug.seat), 0, 1)
    h[chamber], t[chamber] = load.h_gas, load.gas
    h[pocket], t[pocket] = (load.h_gas * (1 - (1 - load.pocket) * depth))[pocket], load.gas
    h[head], t[head] = load.h_thread, load.head
    return Borders(e, h, t, chamber | pocket)


class Heat:
    """Temperature field of one plug under one load."""

    def __init__(
        self,
        plug: Plug = Plug(),
        load: Load = Load(),
        scale: float = 1.0,
        mesh: Mesh | None = None,
        swap: dict[str, Material] | None = None,
    ):
        self.plug, self.load = plug, load
        self.materials = MATERIALS | (swap or {})
        self.mesh = mesh or plug_mesh(plug, scale, air=False)
        self.border = borders(self.mesh, plug, load)
        ring = np.hypot(self.mesh.p[:, 0] - 2.3 * MM, self.mesh.p[:, 1] - plug.insulator_tip * MM)
        self.nose = int(ring.argmin())
        """node at the outer edge of the insulator tip"""
        self.tip = int(np.hypot(self.mesh.p[:, 0], self.mesh.p[:, 1] - plug.tip * MM).argmin())
        self.head_part = np.isclose(self.border.t, load.head) & (self.border.h == load.h_thread)

    def _values(self, u: np.ndarray, what: str) -> np.ndarray:
        mean = u[self.mesh.t].mean(1)
        out = np.empty(len(mean))
        for i, name in enumerate(self.mesh.names):
            m = self.mesh.region == i
            mat = self.materials[name]
            out[m] = mat.k(mean[m]) if what == "k" else mat.c(mean[m]) * mat.rho
        return out

    def _outside(self, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Coefficient and flux h T of every border edge, radiation made linear around the present temperature."""
        b = self.border
        h, q = b.h.copy(), b.h * b.t
        ts = u[b.edges].mean(1) + 273.15
        tw = self.load.head + 273.15
        hr = np.where(b.radiates, self.load.emissivity * SIGMA * (ts**2 + tw**2) * (ts + tw), 0)
        return h + hr, q + hr * self.load.head

    def _system(self, u: np.ndarray):
        h, q = self._outside(u)
        k = stiffness(self.mesh, self._values(u, "k")) + edge_mass(self.mesh, self.border.edges, h)
        return k.tocsc(), edge_load(self.mesh, self.border.edges, q)

    def steady(self, tol: float = 1e-6) -> np.ndarray:
        """Temperature after a long time."""
        u = np.full(len(self.mesh.p), 300.0)
        for _ in range(60):
            k, f = self._system(u)
            new = splu(k).solve(f)
            if np.abs(new - u).max() < tol:
                return new
            u = new
        raise RuntimeError("the temperature does not settle")

    def run(self, times: np.ndarray, start: float = 20.0) -> np.ndarray:
        """Temperatures at the given times, start everywhere at the first one.

        Backward differences of second order for steps of changing length, the first step is implicit Euler. Two passes
        for the values that depend on the temperature.
        """
        out = [np.full(len(self.mesh.p), float(start))]
        for i, dt in enumerate(np.diff(times)):
            w = dt / (times[i] - times[i - 1]) if i else 0.0
            older = out[-2] if i else out[-1]
            now, last, before = (1 + 2 * w) / (1 + w), 1 + w, w**2 / (1 + w)
            old = last * out[-1] - before * older
            new = out[-1] + w * (out[-1] - older)
            for _ in range(2):
                k, f = self._system(new)
                m = mass(self.mesh, self._values(new, "c")).tocsc() / dt
                new = splu((now * m + k).tocsc()).solve(f + m @ old)
            out.append(new)
        return np.array(out)

    def flows(self, u: np.ndarray) -> dict[str, float]:
        """Heat in W through the border: from the gas, to the head, to the air outside, radiated."""
        b = self.border
        h, q = self._outside(u)
        total = [
            edge_load(self.mesh, b.edges[m], q[m]).sum() - (edge_mass(self.mesh, b.edges[m], h[m]) @ u).sum()
            for m in (b.radiates, self.head_part, ~b.radiates & ~self.head_part)
        ]
        return {
            "in from the gas, radiation subtracted": float(total[0]),
            "to the head": float(-total[1]),
            "to the air outside": float(-total[2]),
        }


def steps(end: float, first: float = 0.02, grow: float = 1.06, most: float = 1.0) -> np.ndarray:
    """Times that begin with small steps and end with larger ones."""
    t, dt = [0.0], first
    while t[-1] < end:
        t.append(min(end, t[-1] + dt))
        dt = min(most, dt * grow)
    return np.array(t)


def reaches(times: np.ndarray, curve: np.ndarray, level: float) -> float | None:
    """First time at which the curve is at the level."""
    i = int((curve >= level).argmax())
    if curve[i] < level:
        return None
    return float(np.interp(level, curve[i - 1 : i + 1], times[i - 1 : i + 1])) if i else 0.0


__all__ = ["CLEAN", "FULL", "GLOW", "IDLE", "LOADS", "PART", "Borders", "Heat", "Load", "borders", "reaches", "steps"]
