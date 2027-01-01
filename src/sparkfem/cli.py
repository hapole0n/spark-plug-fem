"""Command line: sparkfem field | spark | heat | june | results."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from . import breakdown, june
from .electric import Gap
from .experiments import ALL
from .geometry import Plug
from .heat import CLEAN, GLOW, LOADS, Heat, reaches, steps


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="sparkfem", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("spark", help="field in the gap and voltage for a spark")
    s.add_argument("--gap", type=float, default=1.0, help="mm")
    s.add_argument("--edge", type=float, default=0.1, help="radius of the edge of the electrode, mm")
    s.add_argument("--pressure", type=float, default=10.0, help="bar")
    s.add_argument("--temperature", type=float, default=600.0, help="K")
    h = sub.add_parser("heat", help="temperature of the insulator nose")
    h.add_argument("--nose", type=float, default=14.0, help="length of the nose, mm")
    h.add_argument("--load", choices=[k.split()[0] for k in LOADS], default="full")
    h.add_argument("--seconds", type=float, default=0.0, help="also warm up from 20 C for this time")
    sub.add_parser("june", help="compare with the Ansys map of June 2026")
    a = sub.add_parser("results", help="calculate everything, takes some minutes")
    a.add_argument("--only", choices=list(ALL), nargs="+")
    a.add_argument("--out", type=Path, default=Path("results.json"))
    args = ap.parse_args(argv)

    if args.cmd == "spark":
        g = Gap(Plug(gap=args.gap, edge=args.edge))
        x = g.spark(breakdown.density(args.pressure, args.temperature))
        print(
            f"capacitance {g.field.capacitance * 1e12:.1f} pF, "
            f"field at the edge {x.peak / x.middle:.2f} times the field in the middle"
        )
        print(f"a spark needs {x.kv:.1f} kV (from the middle {x.axis_kv:.1f}, from the edge {x.edge_kv:.1f})")
    elif args.cmd == "heat":
        load = next(v for k, v in LOADS.items() if k.startswith(args.load))
        m = Heat(Plug(nose=args.nose), load)
        t = float(m.steady()[m.nose])
        word = (
            "too cold, soot stays"
            if t < CLEAN
            else "too hot, fuel may ignite too early"
            if t > GLOW
            else "in the usual range"
        )
        print(f"nose {t:.0f} C, {word}")
        if args.seconds:
            times = steps(args.seconds)
            c = m.run(times)[:, m.nose]
            at = reaches(times, c, CLEAN)
            print(
                f"after {args.seconds:g} s {c[-1]:.0f} C, {CLEAN:.0f} C "
                + (f"after {at:.1f} s" if at else "not reached")
            )
    elif args.cmd == "june":
        for side, row in june.compare().items():
            print(f"{side}: rms difference {row['rms']:.2f} V, largest {row['largest']:.2f} V, {row['points']} points")
    else:
        old = json.loads(args.out.read_text(encoding="utf-8")) if args.out.exists() else {}
        for name in args.only or ALL:
            print(name, flush=True)
            old[name] = ALL[name]()
            args.out.write_text(json.dumps(old, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
