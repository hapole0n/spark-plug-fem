"""Linear triangles for problems with rotational symmetry: assembly, prescribed and floating nodes, gradients.

Every integral carries the factor 2 pi r, so stiffness is in F (electric) or W/K (heat) of the whole body.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy.sparse import csc_matrix, csr_matrix
from scipy.sparse.linalg import splu

from .mesh import Mesh


def shape_gradients(mesh: Mesh) -> tuple[np.ndarray, np.ndarray]:
    """Gradients of the three shape functions (triangles, 3, 2) and the areas."""
    q = mesh.p[mesh.t]
    area = mesh.areas()
    g = np.empty_like(q)
    for i in range(3):
        a, b = q[:, (i + 1) % 3], q[:, (i + 2) % 3]
        g[:, i, 0] = (a[:, 1] - b[:, 1]) / (2 * area)
        g[:, i, 1] = (b[:, 0] - a[:, 0]) / (2 * area)
    return g, area


def _matrix(mesh: Mesh, local: np.ndarray, conn: np.ndarray) -> csr_matrix:
    k = conn.shape[1]
    i, j = np.repeat(conn, k, 1).ravel(), np.tile(conn, (1, k)).ravel()
    n = len(mesh.p)
    return csr_matrix((local.ravel(), (i, j)), shape=(n, n))


def stiffness(mesh: Mesh, coef: np.ndarray) -> csr_matrix:
    """Integral of coef grad u grad v 2 pi r. coef: one value for each triangle."""
    g, area = shape_gradients(mesh)
    r = mesh.p[mesh.t, 0].mean(1)
    return _matrix(mesh, np.einsum("nia,nja->nij", g, g) * (2 * np.pi * r * area * coef)[:, None, None], mesh.t)


def mass(mesh: Mesh, coef: np.ndarray) -> csr_matrix:
    """Integral of coef u v 2 pi r, exact for the linear r."""
    r = mesh.p[mesh.t, 0]
    s = r.sum(1)
    local = np.empty((len(mesh.t), 3, 3))
    for i in range(3):
        for j in range(3):
            local[:, i, j] = (2 * s + 4 * r[:, i]) / 120 if i == j else (s + r[:, i] + r[:, j]) / 120
    return _matrix(mesh, local * (2 * mesh.areas() * coef * 2 * np.pi)[:, None, None], mesh.t)


def load(mesh: Mesh, density: np.ndarray) -> np.ndarray:
    """Integral of density v 2 pi r for a source that is constant in every triangle."""
    r = mesh.p[mesh.t, 0]
    part = (r.sum(1)[:, None] + r) / 24 * (2 * mesh.areas() * density * 2 * np.pi)[:, None]
    return np.bincount(mesh.t.ravel(), part.ravel(), len(mesh.p))


def edge_mass(mesh: Mesh, edges: np.ndarray, coef: np.ndarray) -> csr_matrix:
    """Integral of coef u v 2 pi r along border edges."""
    r = mesh.p[edges, 0]
    length = np.hypot(*(mesh.p[edges[:, 1]] - mesh.p[edges[:, 0]]).T)
    local = np.empty((len(edges), 2, 2))
    local[:, 0, 0] = 3 * r[:, 0] + r[:, 1]
    local[:, 1, 1] = r[:, 0] + 3 * r[:, 1]
    local[:, 0, 1] = local[:, 1, 0] = r.sum(1)
    return _matrix(mesh, local * (length * coef * 2 * np.pi / 12)[:, None, None], edges)


def edge_load(mesh: Mesh, edges: np.ndarray, flux: np.ndarray) -> np.ndarray:
    """Integral of flux v 2 pi r along border edges, flux constant on every edge."""
    r = mesh.p[edges, 0]
    length = np.hypot(*(mesh.p[edges[:, 1]] - mesh.p[edges[:, 0]]).T)
    part = np.stack([2 * r[:, 0] + r[:, 1], r[:, 0] + 2 * r[:, 1]], 1) * (length * flux * 2 * np.pi / 6)[:, None]
    return np.bincount(edges.ravel(), part.ravel(), len(mesh.p))


def solve(
    k: csr_matrix,
    fixed: dict[float, np.ndarray] | None = None,
    f: np.ndarray | None = None,
    floating: Sequence[np.ndarray] = (),
) -> np.ndarray:
    """Solves k u = f. fixed: value -> nodes. floating: groups of nodes with one common, unknown value and no charge."""
    n = k.shape[0]
    f = np.zeros(n) if f is None else f
    u = np.zeros(n)
    free = np.ones(n, bool)
    for value, nodes in (fixed or {}).items():
        u[nodes] = value
        free[nodes] = False
    column = np.full(n, -1)
    tied = np.zeros(n, bool)
    for nodes in floating:
        tied[nodes] = True
    single = free & ~tied
    column[single] = np.arange(single.sum())
    m = int(single.sum())
    for nodes in floating:
        if not free[nodes].all():
            raise ValueError("a floating part touches a part with a prescribed value")
        column[nodes] = m
        m += 1
    rows = np.flatnonzero(column >= 0)
    join = csr_matrix((np.ones(len(rows)), (rows, column[rows])), shape=(n, m))
    small = csc_matrix(join.T @ k @ join)
    return u + join @ splu(small).solve(join.T @ (f - k @ u))


def gradient(mesh: Mesh, u: np.ndarray) -> np.ndarray:
    """Gradient of u in every triangle."""
    g, _ = shape_gradients(mesh)
    return np.einsum("nia,ni->na", g, u[mesh.t])


def smooth_gradient(mesh: Mesh, u: np.ndarray, tri: np.ndarray, fit: bool = True) -> np.ndarray:
    """Gradient at the nodes from the triangles of the mask. Nodes that touch none of them get nan.

    A linear function is fitted to the gradients of the triangles around a node, two rings of them, near ones count
    more. fit=False takes the plain mean of the triangles that touch the node. It is too small at the surface of a
    conductor, because all triangles lie on one side.
    """
    n, g, centre = len(mesh.p), gradient(mesh, u)[tri], mesh.p[mesh.t[tri]].mean(1)
    t = mesh.t[tri]
    if not fit:
        w = np.repeat(mesh.areas()[tri], 3)
        total = np.bincount(t.ravel(), w, n)
        with np.errstate(invalid="ignore"):
            return np.stack([np.bincount(t.ravel(), w * np.repeat(g[:, k], 3), n) / total for k in (0, 1)], 1)
    touch = csr_matrix((np.ones(t.size), (t.ravel(), np.repeat(np.arange(len(t)), 3))), shape=(n, len(t)))
    near = ((touch @ touch.T) @ touch).tocoo()
    d = centre[near.col] - mesh.p[near.row]
    square = (d**2).sum(1)
    scale = np.sqrt(np.bincount(near.row, square, n) / np.maximum(np.bincount(near.row, minlength=n), 1))
    scale[scale == 0] = 1
    d = d / scale[near.row, None]
    w = 1 / (d**2).sum(1).clip(1e-3)
    basis = np.column_stack([np.ones(len(d)), d])
    normal = np.zeros((n, 3, 3))
    right = np.zeros((n, 3, 2))
    for a in range(3):
        for b in range(3):
            normal[:, a, b] = np.bincount(near.row, w * basis[:, a] * basis[:, b], n)
        for b in range(2):
            right[:, a, b] = np.bincount(near.row, w * basis[:, a] * g[near.col, b], n)
    out = np.full((n, 2), np.nan)
    good = np.bincount(near.row, minlength=n) >= 4
    out[good] = np.linalg.solve(normal[good], right[good])[:, 0]
    return out
