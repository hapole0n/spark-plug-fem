"""Triangle mesh for regions bounded by straight lines, with a size that changes from place to place.

Points come from three sources: the lines (cut into pieces of the local size), a quadtree for the inside, and a few
rounds of smoothing. scipy joins them into triangles. The points inside keep a distance from the lines, therefore every
piece of a line is an edge of a triangle, and `make_mesh` checks that.
"""

from __future__ import annotations

import itertools
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import Delaunay, cKDTree

Size = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class Region:
    """A material inside a closed polygon of points (r, z) in metres. Later regions cover earlier ones."""

    name: str
    polygon: tuple[tuple[float, float], ...]


@dataclass
class Mesh:
    """Nodes (r, z) in metres, triangles with positive orientation and the name of the region of each triangle."""

    p: np.ndarray
    t: np.ndarray
    names: tuple[str, ...]
    region: np.ndarray
    _tree: cKDTree | None = field(default=None, repr=False)

    def where(self, *names: str) -> np.ndarray:
        """Mask of the triangles that belong to the named regions."""
        return np.isin(self.region, [self.names.index(n) for n in names if n in self.names])

    def nodes(self, *names: str) -> np.ndarray:
        """Numbers of the nodes that touch the named regions."""
        return np.unique(self.t[self.where(*names)])

    def areas(self) -> np.ndarray:
        a, b, c = (self.p[self.t[:, i]] for i in range(3))
        return 0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))

    def angles(self) -> np.ndarray:
        """Smallest angle of every triangle in degrees."""
        q = self.p[self.t]
        s = np.stack([np.linalg.norm(q[:, (i + 1) % 3] - q[:, (i + 2) % 3], axis=1) for i in range(3)], 1)
        cos = [
            (s[:, (i + 1) % 3] ** 2 + s[:, (i + 2) % 3] ** 2 - s[:, i] ** 2)
            / (2 * s[:, (i + 1) % 3] * s[:, (i + 2) % 3])
            for i in range(3)
        ]
        return np.degrees(np.arccos(np.clip(cos, -1, 1))).min(0)

    def part(self, *names: str) -> tuple[Mesh, np.ndarray]:
        """Mesh of the named regions only, and the numbers that its nodes have in the full mesh."""
        keep = self.where(*names)
        old, t = np.unique(self.t[keep], return_inverse=True)
        return Mesh(self.p[old], t.reshape(-1, 3), self.names, self.region[keep]), old

    def border(self) -> tuple[np.ndarray, np.ndarray]:
        """Edges that belong to one triangle only, and the number of that triangle."""
        e = np.sort(np.concatenate([self.t[:, [0, 1]], self.t[:, [1, 2]], self.t[:, [2, 0]]]), axis=1)
        _, first, count = np.unique(e, axis=0, return_index=True, return_counts=True)
        one = first[count == 1]
        return e[one], one % len(self.t)

    def locate(self, x: np.ndarray, near: int = 24) -> tuple[np.ndarray, np.ndarray]:
        """Triangle and barycentric coordinates for points x (n, 2). Points outside get -1."""
        if self._tree is None:
            self._tree = cKDTree(self.p[self.t].mean(1))
        x = np.atleast_2d(x)
        _, cand = self._tree.query(x, k=min(near, len(self.t)))
        a, b, c = (self.p[self.t[cand, i]] for i in range(3))
        det = (b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (c[..., 0] - a[..., 0]) * (b[..., 1] - a[..., 1])
        d = x[:, None] - a
        l1 = (d[..., 0] * (c[..., 1] - a[..., 1]) - (c[..., 0] - a[..., 0]) * d[..., 1]) / det
        l2 = ((b[..., 0] - a[..., 0]) * d[..., 1] - d[..., 0] * (b[..., 1] - a[..., 1])) / det
        lam = np.stack([1 - l1 - l2, l1, l2], -1)
        worst = lam.min(-1)
        pick = worst.argmax(1)
        rows = np.arange(len(x))
        tri = np.where(worst[rows, pick] > -1e-6, cand[rows, pick], -1)
        return tri, lam[rows, pick]

    def value(self, u: np.ndarray, x: np.ndarray) -> np.ndarray:
        """Nodal values u at the points x, nan outside of the mesh."""
        tri, lam = self.locate(x)
        return np.where(tri >= 0, (u[self.t[tri]] * lam).sum(1), np.nan)


def inside(polygon: Sequence[tuple[float, float]], x: np.ndarray) -> np.ndarray:
    """Even-odd test for points x (n, 2)."""
    q = np.asarray(polygon)
    hit = np.zeros(len(x), bool)
    for (x0, y0), (x1, y1) in zip(q, np.roll(q, -1, 0), strict=True):
        if y0 != y1:
            cross = (y0 > x[:, 1]) != (y1 > x[:, 1])
            hit ^= cross & (x[:, 0] < (x1 - x0) * (x[:, 1] - y0) / (y1 - y0) + x0)
    return hit


def _segments(regions: Sequence[Region]) -> np.ndarray:
    """All lines of all polygons, cut where a corner of another polygon lies on them, each line once."""
    corners = np.unique(np.round(np.concatenate([r.polygon for r in regions]), 12), axis=0)
    out = set()
    for reg in regions:
        q = np.round(np.asarray(reg.polygon), 12)
        for a, b in zip(q, np.roll(q, -1, 0), strict=True):
            d = b - a
            length = np.hypot(*d)
            if length == 0:
                continue
            s = (corners - a) @ d / length**2
            off = np.abs((corners[:, 0] - a[0]) * d[1] - (corners[:, 1] - a[1]) * d[0]) / length
            on = corners[(off < 1e-9) & (s > -1e-9) & (s < 1 + 1e-9)]
            on = on[np.argsort((on - a) @ d)]
            for u, v in itertools.pairwise(on):
                out.add(tuple(sorted((tuple(u), tuple(v)))))
    return np.array(sorted(out))


def _cut(a: np.ndarray, b: np.ndarray, size: Size) -> np.ndarray:
    """Points on the line from a to b at distances of about the local size, both ends included."""
    s = np.linspace(0, 1, 400)
    length = np.hypot(*(b - a))
    dens = length / size(a + s[:, None] * (b - a))
    total = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(s))])
    n = max(1, int(np.ceil(total[-1])))
    return a + np.interp(np.linspace(0, total[-1], n + 1), total, s)[:, None] * (b - a)


def _quadtree(lo: np.ndarray, hi: np.ndarray, size: Size) -> np.ndarray:
    """Centres of squares that are split until they are smaller than the local size."""
    h = min(hi - lo)
    nx, ny = np.ceil((hi - lo) / h).astype(int)
    cells = np.stack(np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij"), -1).reshape(-1, 2) * h + lo + h / 2
    done = []
    while len(cells):
        big = h > 1.05 * size(cells)
        done.append(cells[~big])
        h /= 2
        shift = np.array([[-1, -1], [-1, 1], [1, -1], [1, 1]]) * h / 2
        cells = (cells[big][:, None] + shift).reshape(-1, 2)
    return np.concatenate(done)


def make_mesh(regions: Sequence[Region], size: Size, smooth: int = 12) -> Mesh:
    """Mesh of all regions together. size(x) gives the wanted length of an edge at the points x."""
    lines = [_cut(a, b, size) for a, b in _segments(regions)]
    fixed = np.unique(np.round(np.concatenate(lines), 12), axis=0)
    seg = np.unique(np.concatenate([np.stack([ln[:-1], ln[1:]], 1) for ln in lines]), axis=0)
    mid = seg.mean(1)
    half = np.hypot(*(seg[:, 1] - seg[:, 0]).T) / 2
    near = cKDTree(mid)

    def free(x: np.ndarray) -> np.ndarray:
        """Points outside of the circles over the pieces of the lines, with some room."""
        d, i = near.query(x, k=min(6, len(mid)))
        return (d > 1.35 * half[i]).all(1)

    def in_any(x: np.ndarray) -> np.ndarray:
        return np.any([inside(r.polygon, x) for r in regions], axis=0)

    lo, hi = fixed.min(0), fixed.max(0)
    inner = _quadtree(lo, hi, size)
    inner = inner[in_any(inner) & free(inner)]
    n = len(fixed)
    p = np.concatenate([fixed, inner])
    for _ in range(smooth):
        t = Delaunay(p).simplices
        i, j = t[:, [0, 1, 2, 1, 2, 0]].ravel(), t[:, [1, 2, 0, 0, 1, 2]].ravel()
        w = np.bincount(i, minlength=len(p))
        new = np.stack([np.bincount(i, p[j, k], len(p)) for k in (0, 1)], 1) / np.maximum(w, 1)[:, None]
        new[:n] = p[:n]
        bad = np.ones(len(p), bool)
        bad[:n] = False
        bad[n:] = ~free(new[n:])
        new[bad] = p[bad]
        p = new
    t = Delaunay(p).simplices
    centre = p[t].mean(1)
    region = np.full(len(t), -1)
    names = tuple(dict.fromkeys(r.name for r in regions))
    for reg in regions:
        region[inside(reg.polygon, centre)] = names.index(reg.name)
    t, region = t[region >= 0], region[region >= 0]
    a, b, c = (p[t[:, i]] for i in range(3))
    det = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1])
    flat = np.abs(det) < 1e-9 * np.abs(det).max() * 1e-6
    t, region, det = t[~flat], region[~flat], det[~flat]
    t[det < 0] = t[det < 0][:, [0, 2, 1]]
    used, t = np.unique(t, return_inverse=True)
    mesh = Mesh(p[used], t.reshape(-1, 3), names, region)
    _check(mesh, seg)
    return mesh


def _check(mesh: Mesh, seg: np.ndarray) -> None:
    """Every piece of a line has to be an edge of a triangle, otherwise a material would leak over its border."""
    tree = cKDTree(mesh.p)
    d0, i = tree.query(seg[:, 0])
    d1, j = tree.query(seg[:, 1])
    e = np.sort(np.concatenate([mesh.t[:, [0, 1]], mesh.t[:, [1, 2]], mesh.t[:, [2, 0]]]), axis=1)
    have = set(map(tuple, e))
    lost = [k for k in range(len(seg)) if (min(i[k], j[k]), max(i[k], j[k])) not in have]
    if lost or max(d0.max(), d1.max()) > 1e-10:
        raise RuntimeError(f"{len(lost)} pieces of the borders are not in the mesh, first at {seg[lost[:1]].tolist()}")
