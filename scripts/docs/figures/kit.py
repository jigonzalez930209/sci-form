"""Drawing kit shared by the algorithm figures."""

from __future__ import annotations

import json
import math
from pathlib import Path

import generate_animated_svgs as g

DATA = json.loads((Path(__file__).resolve().parents[1] / "figure_data.json").read_text(encoding="utf-8"))
FIGURES: dict = {}

BLUE, TEAL, VIOLET, WARM, ROSE = ("var(--sf-accent)", "var(--sf-accent2)", "var(--sf-violet)", "var(--sf-warm)", "var(--sf-rose)")
INK, MUTED, LINE, SOFT = "var(--sf-ink)", "var(--sf-muted)", "var(--sf-line)", "var(--sf-soft)"
STEP = [BLUE, TEAL, VIOLET, WARM, ROSE, BLUE]
ELEMENT = {"C": "#64748b", "O": "#e11d48", "N": "#2563eb", "H": "#cbd5e1", "F": "#16a34a", "S": "#ca8a04", "Cl": "#16a34a",
           "Fe": "#d97706", "Pt": "#7c3aed", "M": "#7c3aed", "L": "#0d9488"}
SYMBOL = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 16: "S", 17: "Cl", 26: "Fe", 78: "Pt"}


def figure(slug: str, height: int):
    def register(fn):
        FIGURES[slug] = (height, fn)
        return fn
    return register


def f1(v: float) -> str:
    return f"{v:.1f}".rstrip("0").rstrip(".") if v % 1 else str(int(v))


class Canvas:
    """Collects SVG fragments; every size is in the 720-wide user space."""

    def __init__(self, slug: str) -> None:
        self.slug, self.parts = slug, []

    def add(self, *fragments: str) -> None:
        self.parts.extend(fragments)

    # -- basics ---------------------------------------------------------
    def text(self, x, y, s, size=13, fill=INK, anchor="middle", weight=600, mono=False, rotate=None, cls=""):
        self.add(g.text(round(x, 1), round(y, 1), s, size=size, fill=fill, anchor=anchor, weight=weight, mono=mono, rotate=rotate, cls=cls))

    def note(self, x, y, s, size=12, anchor="middle", fill=MUTED, weight=500):
        self.text(x, y, s, size=size, fill=fill, anchor=anchor, weight=weight)

    def lines(self, x, y, rows, size=12.5, lh=18, anchor="start", fill=MUTED, weight=500, mono=False):
        for i, row in enumerate(rows):
            s, color = row if isinstance(row, tuple) else (row, fill)
            self.text(x, y + i * lh, s, size=size, fill=color, anchor=anchor, weight=650 if color != fill else weight, mono=mono)

    def rect(self, x, y, w, h, fill="var(--sf-card)", stroke=LINE, sw=1.2, rx=8, opacity=None, cls=""):
        self.add(g.rect(round(x, 1), round(y, 1), round(w, 1), round(h, 1), rx=rx, fill=fill, stroke=stroke, sw=sw, opacity=opacity, cls=cls))

    def dot(self, x, y, r=4, fill=BLUE, stroke=None, sw=1.4, opacity=None, cls=""):
        self.add(g.circle(round(x, 1), round(y, 1), r, fill=fill, stroke=stroke, sw=sw, opacity=opacity, cls=cls))

    def path(self, d, stroke=LINE, sw=1.6, fill="none", dash=None, opacity=None, cls=""):
        self.add(g.path(d, stroke=stroke, sw=sw, fill=fill, dash=dash, opacity=opacity, cls=cls))

    def line(self, pts, stroke=LINE, sw=1.6, dash=None, opacity=None, cls="", close=False, fill="none"):
        d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + (" Z" if close else "")
        self.path(d, stroke=stroke, sw=sw, dash=dash, opacity=opacity, cls=cls, fill=fill)

    def draw(self, pts, stroke=BLUE, sw=2.4):
        """A curve that draws itself once."""
        self.line(pts, stroke=stroke, sw=sw, cls="sf-draw")

    def arrow(self, x1, y1, x2, y2, color=LINE, sw=2, head=7, dash=None, flow=False):
        a = math.atan2(y2 - y1, x2 - x1)
        bx, by = x2 - head * math.cos(a), y2 - head * math.sin(a)
        self.line([(x1, y1), (bx, by)], stroke=color, sw=sw, dash=dash, cls="sf-flow" if flow else "")
        self.head(x2, y2, a, color, head)

    def head(self, x, y, angle, color, size=7):
        p = [(x, y)] + [(x - size * math.cos(angle + s * 0.5) * 1.15, y - size * math.sin(angle + s * 0.5) * 1.15) for s in (1, -1)]
        self.line(p, stroke=color, sw=0.6, fill=color, close=True)

    def arc_arrow(self, d, end, angle, color=LINE, sw=2, flow=True, move=False):
        self.path(d, stroke=color, sw=sw, cls="sf-flow" if flow else "")
        self.head(*end, angle, color)
        if move:
            self.add(g.particle(d, fill=color, r=3))

    def particle(self, d, color=BLUE, dur=2.8, delay=0, r=3):
        self.add(g.particle(d, fill=color, r=r, dur=dur, delay=delay))

    def badge(self, n, x, y, r=10):
        self.dot(x, y, r, fill=STEP[(n - 1) % len(STEP)])
        self.text(x, y + 4.2, str(n), size=11.5, fill="#fff", weight=700)

    def panel(self, x, y, w, h, title="", n=None):
        self.rect(x, y, w, h, rx=12)
        tx = x + 14
        if n:
            self.badge(n, x + 20, y + 20)
            tx = x + 37
        if title:
            self.text(tx, y + 24.5, title, size=13, anchor="start", weight=700)

    def pill(self, x, y, w, s, color=BLUE, size=12, h=24):
        self.add(g.pill(x, y, w, s, color=color, size=size, h=h))

    # -- plots ----------------------------------------------------------
    def plot(self, x, y, w, h, xr, yr, xlabel="", ylabel="", xt=(), yt=(), logy=False, fx=str, fy=str):
        """Axes with ticks; returns the two data → canvas maps."""
        fwd = math.log10 if logy else (lambda v: v)
        a, b = fwd(yr[0]), fwd(yr[1])
        sx = lambda v: x + (v - xr[0]) / (xr[1] - xr[0]) * w
        sy = lambda v: y + h - (fwd(v) - a) / (b - a) * h
        self.line([(x, y), (x, y + h), (x + w, y + h)], sw=1.2)
        for t in xt:
            self.line([(sx(t), y + h), (sx(t), y + h + 4)], sw=1)
            self.note(sx(t), y + h + 17, fx(t), size=11.5)
        for t in yt:
            self.line([(x - 4, sy(t)), (x, sy(t))], sw=1)
            self.note(x - 7, sy(t) + 4, fy(t), size=11.5, anchor="end")
        if xlabel:
            self.note(x + w / 2, y + h + (33 if xt else 18), xlabel)
        if ylabel:
            self.note(x + 6, y - 8, ylabel, anchor="start")
        return sx, sy

    def bars(self, x, y, w, h, vals, colors, vmax=None, gap=0.25):
        vmax = vmax or max(vals)
        bw = w / len(vals)
        for i, v in enumerate(vals):
            c = colors if isinstance(colors, str) else colors[i % len(colors)]
            bh = h * v / vmax
            self.rect(x + i * bw + bw * gap / 2, y + h - bh, bw * (1 - gap), bh, fill=c, stroke="none", rx=2, opacity=0.85)

    def heat(self, x, y, cell, M, lo="var(--sf-soft)", color=BLUE, vmax=None, fmt=None, gap=1.5, size=11, diverging=None):
        vmax = vmax or max(abs(v) for r in M for v in r) or 1
        for i, row in enumerate(M):
            for j, v in enumerate(row):
                cx, cy = x + j * cell, y + i * cell
                self.rect(cx, cy, cell - gap, cell - gap, fill=lo, stroke="none", rx=2)
                self.rect(cx, cy, cell - gap, cell - gap, fill=diverging if diverging and v < 0 else color, stroke="none", rx=2, opacity=round(min(1, abs(v) / vmax) * 0.8, 3))
                if fmt:
                    self.text(cx + (cell - gap) / 2, cy + (cell - gap) / 2 + size * 0.36, fmt(v), size=size, weight=600)

    # -- chemistry ------------------------------------------------------
    def atom(self, x, y, el, r=12, label=None, color=None, cls=""):
        self.dot(x, y, r, fill=color or ELEMENT.get(el, MUTED), stroke="var(--sf-line)", sw=0.8, cls=cls)
        s = el if label is None else label
        if s:
            self.text(x, y + r * 0.37, s, size=round(max(10.5, r * 0.95), 1), fill="#1e293b" if el == "H" and not color else "#fff", weight=700)

    def bond(self, p, q, order=1, color=LINE, sw=2.6, dash=None):
        dx, dy = q[0] - p[0], q[1] - p[1]
        n = math.hypot(dx, dy) or 1
        ox, oy = -dy / n * 3, dx / n * 3
        for k in ([0] if order == 1 else [-1, 1] if order == 2 else [-1.6, 0, 1.6]):
            self.line([(p[0] + k * ox, p[1] + k * oy), (q[0] + k * ox, q[1] + k * oy)], stroke=color, sw=sw if order == 1 else sw * 0.8, dash=dash)

    def molecule(self, atoms, bonds, r=12, labels=None, colors=None):
        """atoms: (x, y, element); bonds: (i, j[, order])."""
        for b in bonds:
            self.bond(atoms[b[0]], atoms[b[1]], b[2] if len(b) > 2 else 1)
        for i, (x, y, el) in enumerate(atoms):
            self.atom(x, y, el, r * (0.72 if el == "H" else 1), label=None if not labels else labels.get(i, el), color=(colors or {}).get(i))


def project(points, cx, cy, scale, yaw=0.5, pitch=0.35):
    """Orthographic view; returns (x, y, depth) per point."""
    out = []
    for x, y, z in points:
        x1, z1 = x * math.cos(yaw) + z * math.sin(yaw), -x * math.sin(yaw) + z * math.cos(yaw)
        y1, z2 = y * math.cos(pitch) - z1 * math.sin(pitch), y * math.sin(pitch) + z1 * math.cos(pitch)
        out.append((cx + scale * x1, cy - scale * y1, z2))
    return out


def ball_stick(c: Canvas, elements, points, bonds, cx, cy, scale, yaw=0.5, pitch=0.35, r=11, colors=None, labels=True):
    """Depth-sorted ball-and-stick view of a real conformer."""
    P = project(points, cx, cy, scale, yaw, pitch)
    for b in bonds:
        c.bond(P[b[0]], P[b[1]])
    for i in sorted(range(len(P)), key=lambda i: P[i][2]):
        el = SYMBOL.get(elements[i], "C")
        c.atom(P[i][0], P[i][1], el, r * (0.68 if el == "H" else 1), label=None if labels and el != "H" else "", color=(colors or {}).get(i))
    return P


def contours(f, xr, yr, levels, nx=60, ny=45):
    """Marching-squares segments chained into polylines, one list per level."""
    xs = [xr[0] + (xr[1] - xr[0]) * i / nx for i in range(nx + 1)]
    ys = [yr[0] + (yr[1] - yr[0]) * j / ny for j in range(ny + 1)]
    F = [[f(x, y) for x in xs] for y in ys]
    result = []
    for lv in levels:
        segs = []
        for j in range(ny):
            for i in range(nx):
                corner = [(xs[i], ys[j], F[j][i]), (xs[i + 1], ys[j], F[j][i + 1]), (xs[i + 1], ys[j + 1], F[j + 1][i + 1]), (xs[i], ys[j + 1], F[j + 1][i])]
                cut = []
                for k in range(4):
                    (x0, y0, a), (x1, y1, b) = corner[k], corner[(k + 1) % 4]
                    if (a < lv) != (b < lv):
                        t = (lv - a) / (b - a)
                        cut.append((round(x0 + t * (x1 - x0), 5), round(y0 + t * (y1 - y0), 5)))
                for k in range(0, len(cut) - 1, 2):
                    segs.append((cut[k], cut[k + 1]))
        ends: dict = {}
        for s in segs:
            for p in s:
                ends.setdefault(p, []).append(s)
        used, chains = set(), []
        for s in segs:
            if s in used:
                continue
            used.add(s)
            chain = list(s)
            for tail in (True, False):
                while True:
                    p = chain[-1] if tail else chain[0]
                    nxt = next((q for q in ends[p] if q not in used), None)
                    if nxt is None:
                        break
                    used.add(nxt)
                    o = nxt[1] if nxt[0] == p else nxt[0]
                    chain.append(o) if tail else chain.insert(0, o)
            chains.append(chain)
        result.append(chains)
    return result


def draw_surface(c: Canvas, f, xr, yr, box, levels, color=LINE, nx=60, ny=45, sw=1):
    """Contour map in ``box`` = (x, y, w, h); returns the data → canvas map."""
    x, y, w, h = box
    m = lambda p: (x + (p[0] - xr[0]) / (xr[1] - xr[0]) * w, y + h - (p[1] - yr[0]) / (yr[1] - yr[0]) * h)
    for k, chains in enumerate(contours(f, xr, yr, levels, nx, ny)):
        for chain in chains:
            if len(chain) > 3:
                c.line([m(p) for p in chain], stroke=color, sw=sw, opacity=round(0.85 - 0.55 * k / max(1, len(levels) - 1), 2))
    return m
