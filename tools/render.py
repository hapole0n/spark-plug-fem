"""Three-dimensional cutaway view of the plug, by marching rays through the same outline that the solver uses.

The thread, the hexagon and the bent ground electrode are drawn only, the solver does not know them.
"""

from __future__ import annotations

import numpy as np

from sparkfem import Plug
from sparkfem.mesh import inside

PARTS = ("", "shell", "insulator", "electrode", "core", "glass", "stud", "strap")
STEP = 0.05


class View:
    """Hit points of all pixels. mm per pixel = scale, `centre` = z of the middle of the picture."""

    def __init__(self, plug: Plug, w: int, h: int, scale: float, centre: float, yaw=22.0, pitch=26.0, lift=0.0):
        self.plug = plug
        nr, nz = int(14 / STEP), int(82 / STEP)
        rr, zz = np.meshgrid((np.arange(nr) + 0.5) * STEP, -56 + (np.arange(nz) + 0.5) * STEP, indexing="ij")
        pts = np.stack([rr.ravel(), zz.ravel()], 1) * 1e-3
        grid = np.zeros(nr * nz, np.uint8)
        for reg in plug.regions(None):
            if reg.name in PARTS:
                grid[inside(reg.polygon, pts)] = PARTS.index(reg.name)
        self.grid = grid.reshape(nr, nz)
        y, p = np.radians(yaw), np.radians(pitch)
        # screen axes in body coordinates (x up, y to the viewer, z along the axis to the right)
        see = -np.array([np.sin(p), np.cos(p) * np.cos(y), np.cos(p) * np.sin(y)])
        right = np.array([0, -np.sin(y), np.cos(y)])
        up = np.cross(right, see)
        up = up if up[0] > 0 else -up
        self.see, self.up, self.right = see, up, right
        sx = (np.arange(w) + 0.5 - w / 2) * scale
        sy = (h / 2 - np.arange(h) - 0.5) * scale + lift
        gx, gy = np.meshgrid(sx, sy)
        start = np.array([0, 0, centre]) + gx[..., None] * right + gy[..., None] * up - 24 * see
        flat = start.reshape(-1, 3)
        t = np.full(len(flat), np.nan)
        todo = np.arange(len(flat))
        for d in np.arange(0, 48, 0.12):
            hit = self.solid(flat[todo] + d * see) > 0
            t[todo[hit]] = d
            todo = todo[~hit]
        ok = np.flatnonzero(~np.isnan(t))
        lo, hi = t[ok] - 0.12, t[ok].copy()
        for _ in range(7):
            mid = (lo + hi) / 2
            hit = self.solid(flat[ok] + mid[:, None] * see) > 0
            hi, lo = np.where(hit, mid, hi), np.where(hit, lo, mid)
        self.hit = np.full((h * w, 3), np.nan)
        self.hit[ok] = flat[ok] + hi[:, None] * see
        self.part = np.zeros(h * w, np.uint8)
        self.part[ok] = self.solid(self.hit[ok] + 0.004 * see)
        self.hit, self.part = self.hit.reshape(h, w, 3), self.part.reshape(h, w)
        self.shade()

    def solid(self, q: np.ndarray) -> np.ndarray:
        x, y, z = q.T
        r = np.hypot(x, y)
        phi = np.arctan2(y, x)
        rr = r.copy()
        th = (z > 0.4) & (z < 18.6) & (r > 5.2)
        wave = np.abs(((z / 1.25 + phi / (2 * np.pi)) % 1) - 0.5) * 2
        rr[th] = np.where(r[th] < 6.15 + 0.85 * wave[th], 6.0, 9.9)
        hx = (z > -12) & (z < -3) & (r > 6)
        sect = (phi + np.pi / 6) % (np.pi / 3) - np.pi / 6
        rr[hx] = np.where(r[hx] * np.cos(sect[hx]) < 8.0, 7.0, 13.0)
        i = np.minimum((rr / STEP).astype(int), self.grid.shape[0] - 1)
        j = ((z + 56) / STEP).astype(int)
        out = np.where((j >= 0) & (j < self.grid.shape[1]), self.grid[i, np.clip(j, 0, self.grid.shape[1] - 1)], 0)
        out[(x > 0) & (y > 0)] = 0
        g = self.plug.tip + self.plug.gap
        arm = (np.abs(y) < 1.3) & (
            ((z > g) & (z < g + 1.3) & (x < 1.2) & (x > -6.4)) | ((x < -5.1) & (x > -6.4) & (z >= 18.9) & (z < g + 1.3))
        )
        out[arm] = PARTS.index("strap")
        return out.astype(np.uint8)

    def shade(self) -> None:
        """Brightness of every pixel, and the dark lines between parts."""
        p = self.hit
        cut = (np.minimum(np.abs(p[..., 0]), np.abs(p[..., 1])) < 0.03) & (p[..., 0] > -0.03) & (p[..., 1] > -0.03)
        cut &= self.part != PARTS.index("strap")
        n = np.cross(np.gradient(p, axis=1), np.gradient(p, axis=0))
        with np.errstate(invalid="ignore", divide="ignore"):
            n = n / np.linalg.norm(n, axis=-1, keepdims=True)
            n *= np.where((n @ self.see) > 0, -1, 1)[..., None]
        light = -self.see * 0.55 + self.up * 0.75 - self.right * 0.25
        light = light / np.linalg.norm(light)
        with np.errstate(invalid="ignore"):
            b = 0.38 + 0.62 * np.clip(np.nan_to_num(n @ light, nan=0.4), 0, 1)
        flat = np.abs(p[..., 1]) < 0.03
        self.light = np.where(cut, np.where(flat, 1.0, 0.86), b)
        self.cut = cut
        edge = np.zeros(self.part.shape, bool)
        for ax in (0, 1):
            d = np.diff(self.part.astype(int), axis=ax) != 0
            edge |= np.pad(d, [(0, 1) if a == ax else (0, 0) for a in (0, 1)])
        self.edge = edge

    def rz(self) -> np.ndarray:
        """(r, z) in metres of every hit, thread and hexagon pulled back onto the outline of the solver."""
        r, z = np.hypot(self.hit[..., 0], self.hit[..., 1]), self.hit[..., 2]
        r = np.where((z > 0) & (z < 19), np.minimum(r, 6.55), r)
        r = np.where((z < -3) & (z > -12), np.minimum(r, 8.3), r)
        return np.stack([r, z], -1) * 1e-3
