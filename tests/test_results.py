"""The numbers on the page are the numbers of results.json, and results.json is what the code gives today."""

import json
import re
from pathlib import Path

import pytest

from sparkfem import Plug, breakdown, june, plug_mesh
from sparkfem.electric import Gap, solve_field
from sparkfem.experiments import IGNITION
from sparkfem.heat import CLEAN, IDLE, Heat, reaches, steps

ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / "results.json").read_text(encoding="utf-8"))


def test_june_again():
    for side, row in june.compare().items():
        assert row["rms"] == pytest.approx(R["june"]["difference to Ansys beside the plug, V"][side]["rms"], abs=0.02)


def test_capacitance_again():
    c = solve_field(plug_mesh()).capacitance * 1e12
    assert c == pytest.approx(R["capacitance"]["alumina, pF"], rel=0.01)


@pytest.mark.parametrize("gap", [0.7, 1.3])
def test_spark_again(gap):
    row = next(x for x in R["spark"]["gaps"] if x["gap"] == gap)
    g = Gap(Plug(gap=gap), scale=1.0)
    assert g.spark(breakdown.density(*IGNITION)).kv == pytest.approx(row["at the spark, kV"], rel=0.01)
    assert g.spark(1.0).kv == pytest.approx(row["at 1 bar, kV"], rel=0.01)


def test_nose_again():
    n = R["nose"]["nose, mm"]
    for heat, name in ((Heat(Plug(nose=14)), "full load, C"), (Heat(Plug(nose=8), IDLE), "idle, C")):
        assert heat.steady()[heat.nose] == pytest.approx(R["nose"][name][n.index(heat.plug.nose)], abs=2)


def test_warm_up_again():
    h = Heat(Plug(nose=14), scale=1.4)
    t = steps(9)
    row = R["warm up"]["nose 14 mm"]
    assert reaches(t, h.run(t)[:, h.nose], CLEAN) == pytest.approx(row["to 500 C, s"], rel=0.02)


@pytest.mark.parametrize("name", ["README.md", "README.pl.md"])
def test_page_shows_these_numbers(name):
    text = (ROOT / name).read_text(encoding="utf-8")
    text = re.sub(r"(\d),(\d)", r"\1.\2", text)
    n, i = R["nose"], R["nose"]["nose, mm"].index(14.0)
    copper = n["14 mm, full load, with and without copper in the electrode, C"]["nose"]
    wanted = [f"{n['full load, C'][i]} C", f"{n['part load, C'][i]} C", f"{copper[1]} C"]
    wanted += [f"| {x['gap']} mm | {x['at 1 bar, kV']:.1f} kV | {x['at the spark, kV']:.1f} kV |"
               for x in R["spark"]["gaps"] if x["gap"] in (0.7, 1.0, 1.3, 1.5)]  # fmt: skip
    wanted += [f"{R['spark']['worn: gap 1.3 mm, edge 0.4 mm, kV']:.1f} kV", f"{R['capacitance']['alumina, pF']:.1f} pF"]
    wanted += [f"{x['rms']:.2f}" for x in R["june"]["difference to Ansys beside the plug, V"].values()]
    wanted += [f"{R['warm up']['nose 14 mm']['to 500 C, s']:.1f} s"]
    assert [w for w in wanted if w not in text] == []
