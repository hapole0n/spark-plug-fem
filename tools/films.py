"""Pictures of the README, all calculated by the solver. python tools/films.py [banner parts noses map gap charts]

SPARKFEM_CACHE: folder for the warm-up runs and views, so that a second start is fast.
SPARKFEM_MP4: folder for mp4 films.
"""

from __future__ import annotations

import json
import os
import pickle
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools" / "style"), str(ROOT / "tools")]
import ostre  # noqa: E402
from okna import BLACK, GOLD, GREEN, NAVY, SCOPE, WHITE, Box, font  # noqa: E402
from render import PARTS, View  # noqa: E402

from sparkfem import Plug, breakdown, june, plug_mesh  # noqa: E402
from sparkfem.electric import Gap, solve_field  # noqa: E402
from sparkfem.experiments import IGNITION  # noqa: E402
from sparkfem.fem import smooth_gradient  # noqa: E402
from sparkfem.geometry import MM  # noqa: E402
from sparkfem.heat import CLEAN, GLOW, Heat, steps  # noqa: E402

OUT = ROOT / "docs" / "assets"
CACHE = Path(os.environ.get("SPARKFEM_CACHE", tempfile.gettempdir() + "/sparkfem"))
R = json.loads((ROOT / "results.json").read_text(encoding="utf-8")) if (ROOT / "results.json").exists() else {}
NIGHT = (6, 16, 30)
HEAT = np.array(
    [(40, 74, 170), (92, 86, 200), (160, 70, 170), (214, 66, 96), (240, 120, 40), (250, 190, 50), (255, 246, 170)],
    float,
)
HOT0, HOT1 = 100.0, 750.0
NATURAL = {
    "": NIGHT,
    "shell": (150, 156, 164),
    "insulator": (232, 230, 220),
    "electrode": (176, 172, 150),
    "core": (206, 122, 70),
    "glass": (92, 100, 104),
    "stud": (138, 144, 152),
    "strap": (150, 150, 156),
}
VOLT = np.array(
    [(10, 30, 110), (0, 90, 200), (0, 170, 200), (30, 180, 90), (170, 210, 40), (250, 200, 40), (235, 70, 40)], float
)
FIELD = np.array(
    [(6, 16, 30), (20, 50, 110), (30, 110, 160), (60, 180, 150), (240, 210, 80), (250, 130, 40), (255, 60, 60)], float
)


def ramp(x: np.ndarray, stops: np.ndarray) -> np.ndarray:
    """Colour for x between 0 and 1."""
    f = np.clip(np.nan_to_num(x), 0, 1) * (len(stops) - 1)
    i = np.minimum(f.astype(int), len(stops) - 2)
    return stops[i] + (stops[i + 1] - stops[i]) * (f - i)[..., None]


def cached(name: str, make):
    f = CACHE / f"{name}.pkl"
    if not f.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        f.write_bytes(pickle.dumps(make()))
    return pickle.loads(f.read_bytes())


def warm(nose: float, end=60.0):
    """Mesh, times and temperatures of the warm-up at full load."""

    def make():
        h = Heat(Plug(nose=nose))
        t = steps(end)
        return h.mesh, h.nose, t, h.run(t)

    return cached(f"warm_{nose:g}", make)


class Hot:
    """A cutaway view whose colours follow the temperature."""

    def __init__(self, nose: float, w: int, h: int, scale: float, centre: float, **kw):
        self.v = cached(
            f"view_{nose:g}_{w}_{h}_{scale}_{centre}", lambda: View(Plug(nose=nose), w, h, scale, centre, **kw)
        )
        self.mesh, self.nose, self.t, self.u = warm(nose)
        x = np.nan_to_num(self.v.rz().reshape(-1, 2))
        tri, lam = self.mesh.locate(x)
        near = cKDTree(self.mesh.p).query(x)[1]
        self.n = np.where(tri[:, None] >= 0, self.mesh.t[tri], near[:, None])
        self.l = np.where(tri[:, None] >= 0, lam, [1, 0, 0])
        self.base = np.array([NATURAL[p] for p in PARTS], float)[self.v.part]
        self.none = (self.v.part == 0) | (self.v.part == PARTS.index("strap"))

    def at(self, sec: float) -> np.ndarray:
        """Temperatures of all nodes at a time."""
        i = min(int(np.searchsorted(self.t, sec)), len(self.t) - 1)
        if i == 0:
            return self.u[0]
        f = (sec - self.t[i - 1]) / (self.t[i] - self.t[i - 1])
        return self.u[i - 1] + min(f, 1) * (self.u[i] - self.u[i - 1])

    def curve(self) -> np.ndarray:
        return self.u[:, self.nose]

    def picture(self, sec: float) -> Image.Image:
        u = (self.at(sec)[self.n] * self.l).sum(1).reshape(self.v.part.shape)
        a = np.clip((u - 60) / 90, 0, 1)
        a[self.none] = 0
        c = self.base + (ramp((u - HOT0) / (HOT1 - HOT0), HEAT) - self.base) * a[..., None]
        glow = np.clip((u - 500) / 300, 0, 1) * (a > 0)
        c = c * (self.v.light + (1 - self.v.light) * 0.6 * glow)[..., None]
        c[self.v.edge] *= 0.3
        c[self.v.part == 0] = NIGHT
        return Image.fromarray(np.clip(c, 0, 255).astype(np.uint8))


def label(im: Image.Image, x, y, txt, size=26, fill=WHITE, anchor="la", f="uib"):
    d = ImageDraw.Draw(im)
    d.text((x, y), txt, font=font(f, size), fill=fill, anchor=anchor, stroke_width=3, stroke_fill=NIGHT)


def scale_bar(im: Image.Image, x, y, w, h, stops, marks):
    """Horizontal colour scale with numbers below."""
    a = np.asarray(im).copy()
    a[y : y + h, x : x + w] = ramp(np.linspace(0, 1, w), stops)[None].astype(np.uint8)
    im = Image.fromarray(a)
    for frac, txt in marks:
        label(im, x + frac * w, y + h + 4, txt, 22, anchor="ma", f="ui")
    return im


MP4 = {
    "banner": "plug_warms_up",
    "noses": "three_nose_lengths",
    "voltage": "voltage_map",
    "gap": "spark_in_two_gaps",
}


def save(name: str, frames: list[np.ndarray], ms: list[int], quality=80):
    # kmax=1: every frame is a full one. Otherwise the encoder leaves out small changes and old blocks stay visible.
    size = ostre.zapisz(frames, OUT / f"{name}.webp", ms, quality, kmax=1)
    print(name, len(frames), "frames", round(size / 1e6, 2), "MB", flush=True)
    folder = os.environ.get("SPARKFEM_MP4")
    if folder:
        h, w = frames[0].shape[:2]
        Path(folder).mkdir(parents=True, exist_ok=True)
        cmd = [
            "ffmpeg",
            "-y",
            "-v",
            "error",
            "-f",
            "rawvideo",
            "-pix_fmt",
            "rgb24",
            "-s",
            f"{w}x{h}",
            "-r",
            "20",
            "-i",
            "-",
            "-c:v",
            "libx264",
            "-crf",
            "17",
            "-pix_fmt",
            "yuv420p",
            "-movflags",
            "+faststart",
            "-map_metadata",
            "-1",
            str(Path(folder) / f"{MP4[name]}.mp4"),
        ]
        raw = b"".join(f.tobytes() * max(1, round(m / 50)) for f, m in zip(frames, ms, strict=True))
        subprocess.run(cmd, input=raw, check=True)


TIMES = np.concatenate([[0, 0, 0], np.linspace(0.25, 10, 40), np.linspace(10.8, 24, 18), [24] * 14])


def banner():
    hot = Hot(14, 712, 424, 0.0735, 1.5)
    curve = hot.curve()
    frames = []
    for sec in TIMES:
        s = ostre.Ostry(840, 280)
        c = s.window(8, 8, 236, 264, "spark-plug-fem", "glow", status=["simulation", "not measured"])
        s.text(c.x + 8, c.y + 4, "Spark plug", "h1s", NAVY)
        s.lines(
            c.x + 9,
            c.y + 46,
            ["from cold to full load,", "calculated with finite", "elements in Python"],
            "lead",
            step=19,
        )
        s.lines(c.x + 9, c.y + 112, ["tip of the ceramic", "now"], "ui", step=15)
        now = float(np.interp(sec, hot.t, curve))
        s.sunken(Box(c.x + 8, c.y + 146, 212, 50), SCOPE)
        s.text(c.x + 208, c.y + 149, f"{now:.0f} C", "h1", GREEN if now >= CLEAN else (255, 150, 70), anchor="ra")
        p = s.window(
            252,
            8,
            364,
            264,
            f"cut.exe - {sec:4.1f} s",
            "camera",
            status=["typical dimensions and values", "M14, nose 14 mm"],
        )
        im = hot.picture(sec)
        im = scale_bar(im, 34, 368, 250, 14, HEAT, [(0, "100"), (0.615, "500"), (1, "750 C")])
        b = Box(p.x, p.y + 1, 356, 212)
        s.foto(b, im)
        g = s.window(624, 8, 208, 264, "tip.csv", "chart", status="gas 1050 C, head 120 C")
        plot = Box(g.x + 30, g.y + 8, 164, g.h - 30)
        chart(s, plot, hot, curve, sec)
        frames.append(s.gotowa())
    save("banner", frames, [90] * (len(frames) - 1) + [900])
    return frames


def chart(s, b: Box, hot: Hot, curve, sec, end=24.0, top=950.0):
    """The curve of the tip with the band in which a plug keeps itself clean."""
    s.rect(Box(b.x - 1, b.y - 1, b.w + 2, b.h + 2), BLACK)
    s.rect(b, SCOPE)

    def y(t):
        return round(b.b - 1 - t / top * (b.h - 1))

    s.rect(Box(b.x, y(GLOW), b.w, y(CLEAN) - y(GLOW)), (14, 74, 48))
    s.text(b.x + 5, y(GLOW) - 15, "ignites the fuel", "small", (255, 140, 90))
    s.text(b.x + 5, y(GLOW) + 2, "burns off its soot", "small", (120, 230, 160))
    s.text(b.r - 4, y(CLEAN) + 3, "soot stays", "small", (150, 176, 190), anchor="ra")
    for t in (0, 250, 500, 850):
        s.text(b.x - 4, y(t) - 6, str(t), "small", anchor="ra")
    for t in (0, 10, 20):
        x = b.x + int(t / end * b.w)
        s.text(x if t else x + 1, b.b + 2, f"{t} s", "small", anchor="ma" if t else "la")
    ts = np.linspace(0, max(sec, 1e-3), 200)
    pts = [(b.x + int(t / end * (b.w - 1)), y(v)) for t, v in zip(ts, np.interp(ts, hot.t, curve), strict=True)]
    s.d.line(pts, fill=GOLD, width=2)
    px, py = pts[-1]
    s.d.rectangle([px - 2, py - 2, px + 2, py + 2], fill=WHITE)


def parts():
    """The whole plug in its natural colours, with the names of its parts."""
    w, h = 1632, 560
    v = cached(f"view_parts_{w}", lambda: View(Plug(), w, h, 0.053, -15.5, lift=-0.6))
    c = np.array([NATURAL[p] for p in PARTS], float)[v.part] * v.light[..., None]
    c[v.edge] *= 0.3
    c[v.part == 0] = NIGHT
    im = Image.fromarray(np.clip(c, 0, 255).astype(np.uint8))
    d = ImageDraw.Draw(im)

    def spot(x, y, z):
        """Pixel of a point of the plug, x up, y to the viewer, z along the axis, in mm."""
        q = np.array([x, y, z + 15.5])
        return w / 2 + q @ v.right / 0.053, h / 2 - (q @ v.up + 0.6) / 0.053

    for txt, at, to in (
        ("terminal", (150, 60), (1.5, 0, -50)),
        ("insulator, ceramic", (420, 60), (3.6, 0, -34)),
        ("steel shell", (850, 40), (6.6, 0, -9)),
        ("seat of the ceramic", (1090, 90), (4.3, 0, 6.6)),
        ("nose", (1330, 140), (2.0, 0, 15)),
        ("glass seal with resistor", (560, 505), (0, 1.0, -9)),
        ("electrode with copper core", (960, 505), (0, 0.4, 8)),
        ("gap", (1290, 505), (-0.3, 0, 22.5)),
        ("ground electrode", (1500, 505), (-2.5, 1.3, 23.6)),
    ):
        px, py = spot(*to)
        d.line([(at[0], at[1] + (14 if at[1] < 300 else -14)), (px, py)], fill=WHITE, width=3)
        d.ellipse([px - 6, py - 6, px + 6, py + 6], fill=GOLD, outline=NIGHT)
        label(im, *at, txt, 26, anchor="mm")
    s = ostre.Ostry(840, 336)
    b = s.window(8, 8, 824, 320, "parts.exe", "glow", status=["typical M14 plug, 78 mm long", "a quarter is cut away"])
    s.foto(Box(b.x, b.y + 1, 816, 270), im.crop((0, 10, w, 550)))
    OUT.mkdir(parents=True, exist_ok=True)
    Image.fromarray(s.gotowa()).save(OUT / "parts.png", optimize=True)


def noses():
    """Short, middle and long nose under the same load."""
    size = (528, 460)
    all_ = [
        (n, Hot(n, *size, 0.058, 10.0, lift=0.6), t)
        for n, t in ((8.0, "short nose, cold plug"), (14.0, "middle"), (18.0, "long nose, hot plug"))
    ]
    frames = []
    for sec in TIMES:
        s = ostre.Ostry(840, 316)
        for i, (n, hot, title) in enumerate(all_):
            now = float(np.interp(sec, hot.t, hot.curve()))
            c = s.window(8 + 276 * i, 8, 272, 300, f"nose {n:g} mm", "glow", status=title)
            im = hot.picture(sec)
            label(im, 16, 10, f"{now:.0f} C", 60, (130, 240, 160) if now >= CLEAN else (255, 180, 110))
            if i == 0:
                label(im, 18, 424, f"{sec:.1f} s at full load", 24, f="ui")
            s.foto(Box(c.x, c.y + 1, 264, 230), im)
            word = "burns off its soot" if now >= CLEAN else "soot stays"
            s.text(c.x + 8, c.y + 237, word, "leadb", (0, 110, 50) if now >= CLEAN else (170, 60, 0))
        frames.append(s.gotowa())
    save("noses", frames, [90] * (len(frames) - 1) + [900])


class Flat:
    """Section of the plug seen from the side, axis horizontal, w x h pixels."""

    def __init__(self, mesh, w, h, z0, z1, mid=0.5):
        k = (z1 - z0) / w
        z = z0 + (np.arange(w) + 0.5) * k
        x = (h * mid - np.arange(h) - 0.5) * k
        self.k, self.z0, self.h, self.mid = k, z0, h, mid
        zz, xx = np.meshgrid(z, x)
        q = np.stack([np.abs(xx).ravel(), zz.ravel()], 1) * MM
        self.tri, self.lam = mesh.locate(q)
        self.mesh, self.shape = mesh, (h, w)
        part = np.where(self.tri >= 0, mesh.region[self.tri], -1).reshape(h, w)
        self.name = part
        e = np.zeros((h, w), bool)
        e[:, 1:] |= part[:, 1:] != part[:, :-1]
        e[1:] |= part[1:] != part[:-1]
        self.edge = e

    def nodes(self, u):
        return np.where(self.tri >= 0, (u[self.mesh.t[self.tri]] * self.lam).sum(1), np.nan).reshape(self.shape)

    def px(self, r, z):
        return (z - self.z0) / self.k, self.h * self.mid - r / self.k


def volt_map():
    """The materials of June in this plug, and the same plug with an electrode that conducts."""
    plug, w, h = Plug(), 1632, 300
    mesh = plug_mesh(plug)
    fl = Flat(mesh, w, h, -56, 28)
    tip = np.array([[0.0, plug.tip * MM]])
    june_like = solve_field(mesh, 12.0, eps=1.0, hot=("stud", "glass"))
    cases = [
        ("materials of June 2026: the centre electrode does not conduct", june_like),
        ("now: electrode of nickel and copper, insulator of alumina", solve_field(mesh, 12.0)),
    ]
    maps = [(title, fl.nodes(f.v), float(mesh.value(f.v, tip)[0])) for title, f in cases]
    frames = []
    for f in np.concatenate([np.linspace(0, 1, 34), np.ones(26)]):
        s = ostre.Ostry(840, 402)
        for i, (title, v, end) in enumerate(maps):
            status = [f"terminal {12 * f:4.1f} V", f"tip of the electrode {end * f:4.2f} V", "1 V from line to line"]
            c = s.window(8, 8 + 196 * i, 824, 190, title, "glow", active=bool(i), status=status)
            x = v * f
            im = ramp(x / 12, VOLT)
            level = np.floor(x + 1e-9)
            ring = np.zeros(x.shape, bool)
            ring[1:] |= level[1:] != level[:-1]
            ring[:, 1:] |= level[:, 1:] != level[:, :-1]
            im[ring] *= 0.55
            im[fl.edge] = (10, 14, 30)
            pic = Image.fromarray(im.astype(np.uint8))
            label(pic, 14, 12, "terminal", 24)
            label(pic, fl.px(0, 22.5)[0], 256, "gap", 24, anchor="ma")
            if f > 0.5:
                ImageDraw.Draw(pic).line([(1000, 268), fl.px(0, 4)], fill=WHITE, width=3)
                label(pic, 992, 256, "centre electrode", 24, anchor="ra")
            s.foto(Box(c.x, c.y + 1, 816, 143), pic.crop((0, 7, w, 293)))
        frames.append(s.gotowa())
    save("voltage", frames, [80] * (len(frames) - 1) + [1500])


def gap():
    """Two gaps under the same rising voltage."""
    delta = breakdown.density(*IGNITION)
    sets = []
    w, h = 800, 520
    for g in (0.7, 1.3):
        x = cached(f"gap_{g:g}", lambda g=g: Gap(Plug(gap=g)))
        kv = x.spark(delta).kv
        near = [breakdown.along(line.s / MM, line.e / 1e6, delta) for line in x.lines]
        fl = Flat(x.field.mesh, w, h, 18.6, 25.0)
        e = fl.nodes(np.hypot(*smooth_gradient(x.field.mesh, x.field.v, x.field.mesh.where("air")).T) / 1e6)
        sets.append((g, kv, fl, e, x.lines[int(np.argmin(near))].points / MM, x.spark(delta).peak))
    rng = np.random.default_rng(3)
    frames, ms = [], []
    top = 22.0
    volts = np.concatenate([np.linspace(0, top, 70), [top] * 12])
    flash = [None, None]
    for n, u in enumerate(volts):
        s = ostre.Ostry(840, 370)
        for i, (g, kv, fl, e, line, peak) in enumerate(sets):
            c = s.window(
                8 + 414 * i, 8, 410, 296, f"gap {g} mm", "glow", status=f"needs {kv:.1f} kV at 10 bar and 600 K"
            )
            over = u >= kv
            if over and flash[i] is None:
                flash[i] = n
            now = min(u, kv)
            im = ramp(e * now / 40, FIELD)
            for part, colour in (
                ("insulator", NATURAL["insulator"]),
                ("electrode", (168, 170, 176)),
                ("core", NATURAL["core"]),
                ("shell", (130, 136, 144)),
                ("ground", (150, 152, 158)),
            ):
                im[fl.name == fl.mesh.names.index(part)] = colour
            im[fl.edge] = (12, 16, 26)
            pic = Image.fromarray(im.astype(np.uint8))
            d = ImageDraw.Draw(pic)
            if over:
                age = n - flash[i]
                pts = np.array([fl.px(r, z) for r, z in line[:: max(1, len(line) // 14)]] + [fl.px(*line[-1])])
                pts[1:-1] += rng.normal(0, 5, (len(pts) - 2, 2))
                q = [tuple(p) for p in pts]
                for width, col in (
                    (22 if age < 3 else 12, (90, 110, 255)),
                    (10 if age < 3 else 6, (190, 210, 255)),
                    (4, WHITE),
                ):
                    d.line(q, fill=col, width=width, joint="curve")
            label(
                pic,
                14,
                24,
                "spark" if over else f"{peak * now:.0f} kV/mm at the edge",
                30,
                (190, 210, 255) if over else WHITE,
            )
            s.foto(Box(c.x + 1, c.y + 1, 400, 248 - 1), pic.crop((0, 13, w, 507)))
        s.window(8, 312, 824, 50, "voltage at the plug", "power")
        s.progress(Box(16, 336, 640, 20), u / top)
        s.text(668, 336, f"{u:4.1f} kV", "leadb", NAVY)
        s.text(824, 338, "sparks are drawn", "small", anchor="ra")
        frames.append(s.gotowa())
        ms.append(80)
    ms[-1] = 1200
    save("gap", frames, ms)


def charts():
    from wykres import CRUST, GRAY, NAVY, RED, TEAL, okno, plt
    from wykres import GREEN as LEAF

    # June
    f = june.solve_june()
    fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.5), sharey=True)
    for a, (side, rows) in zip(ax, june.read_profiles().items(), strict=True):
        z = np.linspace(rows[:, 0].min(), rows[:, 0].max(), 200)
        a.plot(
            z,
            f.mesh.value(f.v, np.stack([np.full(200, rows[0, 1]), z], 1) * MM),
            color=NAVY,
            label="this solver, sizes from the project file",
        )
        a.plot(rows[:, 0], rows[:, 2], "o", ms=3.4, color=RED, label="Ansys, June 2026, from the colours")
        a.axvspan(0, june.LENGTH, color="#e8eef4", zorder=0)
        a.set_title(f"{rows[0, 1]:.0f} mm beside the axis, {side}")
        a.set_xlabel("mm from the end of the terminal, plug shaded")
    ax[0].set_ylabel("V")
    ax[0].legend(loc="upper right", fontsize=8.5)
    okno(
        fig,
        OUT / "june.png",
        "june.csv",
        "chart",
        status=[
            "rms difference "
            + " and ".join(f"{x['rms']:.2f} V" for x in R["june"]["difference to Ansys beside the plug, V"].values())
        ],
    )
    # spark
    rows = R["spark"]["gaps"]
    g = [x["gap"] for x in rows]
    fig, a = plt.subplots(figsize=(8.2, 3.7))
    a.plot(g, [x["Paschen, kV"] for x in rows], "--", color=GRAY, label="Paschen's law, parallel plates")
    a.plot(g, [x["parallel plates, kV"] for x in rows], color=TEAL, label="streamer formula, parallel plates")
    a.plot(g, [x["at the spark, kV"] for x in rows], "o-", color=RED, label="this plug, sharp edge 0.1 mm")
    a.plot(g, [x["at 1 bar, kV"] for x in rows], "o-", color=NAVY, label="this plug on the bench, 1 bar and 20 C")
    a.set(
        xlabel="gap, mm",
        ylabel="kV",
        ylim=(0, None),
        title="Voltage for a spark, 10 bar and 600 K unless said otherwise",
    )
    a.legend(fontsize=8.5)
    okno(fig, OUT / "spark.png", "spark.csv", "chart", status=["calculated for dry air, no fuel"])
    # nose
    fig, a = plt.subplots(figsize=(8.2, 3.7))
    n = R["nose"]["nose, mm"]
    a.axhspan(CLEAN, GLOW, color="#d8f0de", zorder=0)
    a.text(8.05, 815, "burns off its soot, does not ignite the fuel", fontsize=9, color="#0b6b35", va="top")
    for name, col in (("full load", RED), ("part load", CRUST), ("idle", NAVY)):
        y = R["nose"][name + ", C"]
        a.plot(n, y, "o-", color=col)
        a.text(18.15, y[-1], name, color=col, va="center")
    a.set(xlabel="length of the nose, mm", ylabel="tip of the ceramic, C", ylim=(0, 900), xlim=(7.7, 19.6))
    okno(fig, OUT / "nose.png", "nose.csv", "chart", status=["gas temperatures and heat transfer are assumed"])
    # convergence
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.2, 3.5))
    t = R["convergence"]["tube"]
    h, e = np.array([x["edge, mm"] for x in t]), np.array([x["largest error, V"] for x in t])
    a.loglog(h, e, "o-", color=NAVY, label="this solver")
    a.loglog(h, e[-1] * (h / h[-1]) ** 2, "--", color=GRAY, label="square of the edge")
    a.set(xlabel="edge of a triangle, mm", ylabel="largest error for 1 V", title="Coaxial tube with two layers")
    a.set_xticks(h, [f"{x:g}" for x in h])
    a.set_xticks([], minor=True)
    a.legend(fontsize=8.5)
    p = R["convergence"]["plug"]
    nodes = [x["nodes"] for x in p]
    for key, against, col, line, name in (
        ("capacitance, pF", "capacitance, pF", TEAL, "o-", "capacitance"),
        ("nose, C", "nose, C", LEAF, "o-", "temperature of the nose"),
        ("spark, kV", "spark, kV", RED, "o-", "voltage for a spark"),
        ("spark with the plain mean of the field, kV", "spark, kV", GRAY, "o--", "the same, plain mean of the field"),
    ):
        b.semilogx(nodes, [100 * (x[key] / p[-1][against] - 1) for x in p], line, color=col, label=name)
    b.set(xlabel="nodes", ylabel="% from the finest mesh", title="The plug")
    b.set_xticks([2000, 5000, 10000, 20000], ["2000", "5000", "10 000", "20 000"])
    b.set_xticks([], minor=True)
    b.legend(fontsize=8.5)
    okno(fig, OUT / "convergence.png", "mesh.csv", "chart")


ALL = {"banner": banner, "parts": parts, "noses": noses, "map": volt_map, "gap": gap, "charts": charts}

if __name__ == "__main__":
    for name in sys.argv[1:] or ALL:
        ALL[name]()
