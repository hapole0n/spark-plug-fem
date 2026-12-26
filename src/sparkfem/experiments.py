"""Every number of the README. `sparkfem results` runs all of it and writes results.json."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace

import numpy as np

from . import breakdown, june
from .electric import EPS0, Gap, solve_field
from .fem import solve, stiffness
from .geometry import Plug, plug_mesh
from .heat import CLEAN, FULL, GLOW, LOADS, Heat, Load, reaches, steps
from .materials import MATERIALS, Material
from .verify import R_IN, R_OUT, layered, tube

IGNITION = (10.0, 600.0)
"""assumed pressure in bar and temperature in K at the moment of the spark"""
NOSES = (8.0, 10.0, 12.0, 14.0, 16.0, 18.0)


def r(x: float | None, digits: int = 4) -> float | None:
    """Rounded to significant digits."""
    return None if x is None else float(f"{x:.{digits}g}")


def compare_june() -> dict:
    """The map of June again, and what its settings do inside a plug with a gap."""
    rows = june.compare()
    mesh = plug_mesh()
    apart = solve_field(mesh, 12.0, eps=1.0, hot=("stud",), floating=("electrode", "core"))
    joined = solve_field(mesh, 12.0)
    return {
        "difference to Ansys beside the plug, V": {
            k: {a: b if a == "points" else r(b, 3) for a, b in v.items()} for k, v in rows.items()
        },
        "Ansys legend, V": [-0.0380444823106492, 12.065567670558],
        "own solution, V": [float(joined.v.min()), float(joined.v.max())],
        "voltage of the centre electrode when the way is interrupted, V": r(apart.floating, 3),
        "field in the gap at 12 V, kV/mm": r(12e-3 / Plug().gap, 3),
    }


def capacitance() -> dict:
    mesh = plug_mesh(scale=0.7)
    return {
        "alumina, pF": r(solve_field(mesh).capacitance * 1e12),
        "permittivity 1 as in June, pF": r(solve_field(mesh, eps=1.0).capacitance * 1e12),
    }


def spark() -> dict:
    """Voltage for a spark for new and worn plugs."""
    delta = breakdown.density(*IGNITION)
    out: dict = {"density at the spark": r(delta, 3)}
    rows = []
    for gap in (0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5):
        g = Gap(Plug(gap=gap))
        a, b = g.spark(1.0), g.spark(delta)
        rows.append(
            {
                "gap": gap,
                "at 1 bar, kV": r(a.kv, 3),
                "at the spark, kV": r(b.kv, 3),
                "from the edge, kV": r(b.edge_kv, 3),
                "from the middle, kV": r(b.axis_kv, 3),
                "parallel plates, kV": r(breakdown.uniform(gap, delta), 3),
                "Paschen, kV": r(breakdown.paschen(gap, delta), 3),
                "field at the edge / middle": r(b.peak / b.middle, 3),
            }
        )
    out["gaps"] = rows
    worn = Gap(Plug(gap=1.3, edge=0.4)).spark(delta)
    out["worn: gap 1.3 mm, edge 0.4 mm, kV"] = r(worn.kv, 3)
    c = capacitance()["alumina, pF"] * 1e-12
    kv = next(x["at the spark, kV"] for x in rows if x["gap"] == 1.0)
    out["energy in the capacitance of the plug, mJ"] = r(c * (kv * 1e3) ** 2 / 2 * 1e3, 2)
    out["12 V is smaller than needed by a factor of"] = r(kv * 1000 / 12, 2)
    return out


def nose() -> dict:
    """Temperature of the nose for its length and the load of the engine."""
    out: dict = {"nose, mm": list(NOSES)}
    for name, load in LOADS.items():
        temps = []
        for n in NOSES:
            h = Heat(Plug(nose=n), load)
            temps.append(round(float(h.steady()[h.nose])))
        out[name + ", C"] = temps
    h = Heat()
    u = h.steady()
    out["heat of the 14 mm plug at full load, W"] = {k: r(v, 4) for k, v in h.flows(u).items()}
    plain = Heat(swap={"core": MATERIALS["electrode"]})
    v = plain.steady()
    out["14 mm, full load, with and without copper in the electrode, C"] = {
        "nose": [round(float(u[h.nose])), round(float(v[h.nose]))],
        "electrode": [round(float(u[h.tip])), round(float(v[h.tip]))],
    }
    return out


def warm_up() -> dict:
    """From 20 C at full load."""
    out = {}
    times = steps(60)
    for n in (8.0, 14.0, 18.0):
        h = Heat(Plug(nose=n))
        c = h.run(times)[:, h.nose]
        out[f"nose {n:g} mm"] = {
            "to 500 C, s": r(reaches(times, c, CLEAN), 3),
            "to 850 C, s": r(reaches(times, c, GLOW), 3),
            "90 % of the rise, s": r(reaches(times, c, 20 + 0.9 * (c[-1] - 20)), 3),
            "after 60 s, C": round(float(c[-1])),
        }
    return out


def assumptions() -> dict:
    """How far the nose of the 14 mm plug moves at full load when one assumption changes by a fifth, in kelvin."""

    def temp(load: Load = FULL, swap: dict[str, Material] | None = None) -> float:
        h = Heat(load=load, swap=swap)
        return float(h.steady()[h.nose])

    def ceramic(f: float) -> dict[str, Material]:
        m = MATERIALS["insulator"]
        return {"insulator": replace(m, k=lambda t: f * m.k(t))}

    base = temp()
    out: dict = {"base, C": round(base)}
    for name, field in (
        ("gas temperature", "gas"),
        ("heat transfer from the gas", "h_gas"),
        ("contact with the head", "h_thread"),
        ("temperature of the head", "head"),
        ("emissivity", "emissivity"),
        ("gas around the nose", "pocket"),
    ):
        out[name] = [round(temp(replace(FULL, **{field: getattr(FULL, field) * f})) - base) for f in (0.8, 1.2)]
    out["conductivity of the ceramic"] = [round(temp(swap=ceramic(f)) - base) for f in (0.8, 1.2)]
    return out


def convergence() -> dict:
    """Error for the tube with two layers, and the values of the plug on finer and finer meshes."""
    tubes = []
    for h in (0.8e-3, 0.4e-3, 0.2e-3, 0.1e-3, 0.05e-3):
        m = tube(h)
        k = stiffness(m, np.where(m.where("inner"), 9.5, 1.0) * EPS0)
        inner, outer = (np.flatnonzero(np.isclose(m.p[:, 0], x)) for x in (R_IN, R_OUT))
        v = solve(k, {1.0: inner, 0.0: outer})
        exact, c = layered(m.p[:, 0], 9.5, 1.0)
        tubes.append(
            {
                "edge, mm": h * 1e3,
                "nodes": len(m.p),
                "largest error, V": r(np.abs(v - exact).max(), 3),
                "error of the capacitance": r(float((k @ v)[inner].sum()) / (c * EPS0 * 3e-3) - 1, 3),
            }
        )
    plugs = []
    delta = breakdown.density(*IGNITION)
    for s in (2.0, 1.4, 1.0, 0.7, 0.5):
        g = Gap(scale=s)
        h = Heat(scale=s)
        plugs.append(
            {
                "scale": s,
                "nodes": len(g.field.mesh.p),
                "capacitance, pF": r(g.field.capacitance * 1e12),
                "spark, kV": r(g.spark(delta).kv),
                "nose, C": r(float(h.steady()[h.nose]), 5),
            }
        )
    return {"tube": tubes, "plug": plugs}


ALL: dict[str, Callable[[], dict]] = {
    "june": compare_june,
    "capacitance": capacitance,
    "spark": spark,
    "nose": nose,
    "warm up": warm_up,
    "assumptions": assumptions,
    "convergence": convergence,
}
