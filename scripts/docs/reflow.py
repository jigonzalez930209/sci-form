"""Stack the panels of a wide drawing in rows, so that its text is readable.

The page column is 688 px wide. A 900 or 1100 unit drawing shown there has
6-7 px text. The panels are drawn side by side in the generator; here each one
is moved, with everything inside it, to its place in a narrower drawing.
"""

from __future__ import annotations

import html
import re

ELEMENT = re.compile(r"<(rect|circle|polygon|path|text|g)\b.*?(?:/>|</\1>)", re.S)
NUM = re.compile(r"-?\d+(?:\.\d+)?(?:e-?\d+)?")
SEG = re.compile(r"([MLHVCSQTAZmlhvcsqtaz])([^MLHVCSQTAZmlhvcsqtaz]*)")
MARGIN, GAP = 14, 14


def num(tag: str, name: str, default: float = 0.0) -> float:
    m = re.search(rf'\s{name}="(-?[\d.e-]+)"', tag)
    return float(m.group(1)) if m else default


def elements(body: str) -> list[str]:
    out, i = [], 0
    while True:
        i = body.find("<", i)
        if i < 0:
            return out
        name = re.match(r"<([\w]+)", body[i:]).group(1)
        end = body.index(">", i) + 1
        if body[end - 2] != "/":
            depth, j = 1, end
            while depth:
                m = re.compile(rf"<{name}\b[^>]*?(/?)>|</{name}>").search(body, j)
                depth += -1 if m.group(0).startswith("</") else 0 if m.group(1) else 1
                j = m.end()
            end = j
        out.append(body[i:end])
        i = end


def path_box(d: str) -> tuple:
    xs, ys, x, y = [], [], 0.0, 0.0
    for c, args in SEG.findall(d):
        v = [float(n) for n in NUM.findall(args)]
        ox, oy = (x, y) if c.islower() else (0.0, 0.0)
        c = c.upper()
        if c == "H":
            points = [(ox + n, y) for n in v]
        elif c == "V":
            points = [(x, oy + n) for n in v]
        elif c == "A":
            points = [(ox + v[k + 5], oy + v[k + 6]) for k in range(0, len(v), 7)]
        else:
            points = [(ox + p, oy + q) for p, q in zip(v[::2], v[1::2])]
        if points:
            x, y = points[-1]
            xs += [p for p, _ in points]
            ys += [q for _, q in points]
    return min(xs), min(ys), max(xs), max(ys)


def text_width(e: str) -> float:
    s = html.unescape(re.sub(r"<[^>]+>", "", e))
    return len(s) * num(e, "font-size", 12) * (0.6 if "monospace" in e else 0.56)


def box(e: str) -> tuple | None:
    """Rough bounding box: enough to tell which panel an element is in."""
    t = re.match(r"<(\w+)", e).group(1)
    head = e[: e.index(">") + 1]
    if t == "rect":
        x, y = num(head, "x"), num(head, "y")
        return x, y, x + num(head, "width"), y + num(head, "height")
    if t == "circle":
        if "<animateMotion" in e:
            return path_box(re.search(r'path="([^"]+)"', e).group(1))
        x, y, r = num(head, "cx"), num(head, "cy"), num(head, "r")
        return x - r, y - r, x + r, y + r
    if t == "path":
        return path_box(re.search(r'\sd="([^"]+)"', head).group(1))
    if t == "polygon":
        v = [float(n) for n in NUM.findall(re.search(r'points="([^"]+)"', head).group(1))]
        return min(v[::2]), min(v[1::2]), max(v[::2]), max(v[1::2])
    if t == "text":
        x, y, s, w = num(head, "x"), num(head, "y"), num(head, "font-size", 12), text_width(e)
        if "rotate(-90" in head:
            return x - s, y - w / 2, x, y + w / 2
        x0 = x - {"start": 0, "middle": w / 2, "end": w}[re.search(r'text-anchor="(\w+)"', head).group(1)]
        return x0, y - s * 0.8, x0 + w, y + s * 0.2
    if t == "g":
        inner = [b for b in map(box, elements(e[len(head):-4])) if b]
        return min(b[0] for b in inner), min(b[1] for b in inner), max(b[2] for b in inner), max(b[3] for b in inner)
    return None


def panels(els: list[str]) -> list[tuple]:
    """The cards of a drawing: large rects that are not inside another one."""
    found = []
    for e in els:
        if e.startswith("<rect"):
            b = box(e)
            if b[2] - b[0] >= 120 and b[3] - b[1] >= 90 and not any(p[0] <= b[0] and p[1] <= b[1] and p[2] >= b[2] and p[3] >= b[3] for p in found):
                found.append(b)
    return found


# Rows of panels for each drawing. A panel is its number in drawing order, or an
# explicit region (x0, y0, x1, y1). "3f" folds a tall list panel into two
# columns; "3c" keeps the panel's own width.
_FIVE = [[0, 1, 2], [3, 4]]
_FOUR = [[0, 1], [2, 3]]
_THREE = [[0, 1], [2]]
_SIDE = [[0], ["1f"]]
_SIX = [[0, 1], [2, 3], [4, 5]]
LAYOUT = {
    "ani-architecture": _FIVE, "distance-geometry-pipeline": _FIVE, "eht-pipeline": _FIVE,
    "ir-hessian-pipeline": _FIVE, "kabsch-alignment": _FIVE, "validation-pipeline": _FIVE,
    "distance-geometry-matrix": _FOUR, "hf3c-architecture": _FOUR, "materials-assembly": _FOUR,
    "nmr-pipeline": _FOUR, "smiles-pipeline": _FOUR, "uvvis-stda-pipeline": _FOUR, "population-lowdin": _FOUR,
    "mmff94-energy-terms": _SIX, "uff-energy-terms": _SIX,
    "experimental-alpb": _THREE, "experimental-cga": _THREE, "experimental-cpm": _THREE, "experimental-d4": _THREE,
    "experimental-eeq": _THREE, "experimental-mbh": _THREE, "experimental-sdr": _THREE, "population-mulliken": _THREE,
    "validation-double-bond": _THREE, "validation-tetrahedral": _THREE,
    "etkdg-pipeline": [[1], [0, 2]], "force-fields-overview": [[0], [1, 2]], "embedding-eigendecomp": [[0], [1, 2]],
    "benchmarks-rmsd": _SIDE, "benchmarks-timing": _SIDE, "dos-smearing": _SIDE, "pm3-scf-diis": _SIDE,
    "force-fields-torsion": _SIDE, "experimental-gsm": [["0c"], ["1f"]], "esp-grid": [["0c"], ["1f"]],
    "broadening-functions": [[0], [1]], "dipole-vector": [[0], [1]], "gradient-central-difference": [[0], [1]],
    "materials-unit-cell": [[0], [1]], "smarts-pattern": [[0], [1]], "smiles-phenol": [[0], [1]],
    "transport-arrow": [[0], [1]], "experimental-kpm": [["0f"], [1]], "experimental-riemannian": [[0], [1]],
    "spectroscopy-overview": [["0f"], [1], [2], [3]],
    "bounds-matrix-1-4": [[0, 1], [(490, 52, 890, 312)]],
    "bounds-matrix-overview": [["0c"], [(380, 52, 890, 384)]],
    "bounds-matrix-triangle": [[(20, 32, 440, 330)], [(450, 56, 890, 330)]],
}
MIN_WIDTH = 600
READABLE = 9.2 / 688  # smallest font, in units of the drawing's width


def shift(items: list[str], dx: float, dy: float) -> str:
    return f'<g transform="translate({dx:.1f},{dy:.1f})">{"".join(items)}</g>'


def grow_text(els: list[str], width: float) -> list[str]:
    least = READABLE * width
    fix = lambda m: f'font-size="{max(float(m.group(1)), least):.4g}"'
    return [re.sub(r'font-size="([\d.]+)"', fix, e) for e in els]


def wrapped(e: str, width: float, y: float) -> tuple[list[str], float]:
    """A line of text centred in the drawing, on as many lines as it needs."""
    s, size = html.unescape(re.sub(r"<[^>]+>", "", e)), num(e, "font-size", 12)
    n = max(1, -(-text_width(e) // (width - 2 * MARGIN)))
    words, lines = s.split(" "), [""]
    for w in words:
        if lines[-1] and len(lines[-1]) + len(w) > len(s) / n + (4 if n > 1 else 9999) and len(lines) < n + 1:
            lines.append("")
        lines[-1] += (" " if lines[-1] else "") + w
    head = re.sub(r'text-anchor="\w+"', 'text-anchor="middle"', re.sub(r'\sx="[^"]+"', f' x="{width / 2:.1f}"', e[: e.index(">") + 1]))
    out = []
    for k, ln in enumerate(lines):
        out.append(re.sub(r'\sy="[^"]+"', f' y="{y + size * (0.9 + 1.35 * k):.1f}"', head) + html.escape(ln.strip(" ·"), quote=False) + "</text>")
    return out, y + size * 1.35 * len(lines)


def inside(b: tuple, p: tuple) -> bool:
    x, y = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2
    return p[0] <= x <= p[2] and p[1] <= y <= p[3]


def fold(items: list[str], b: tuple, top: float) -> tuple[list[str], list[str], float]:
    """Split a tall panel at the gap nearest its middle that no element crosses."""
    boxes = [box(e) for e in items]
    mid, best = (top + max(q[3] for q in boxes)) / 2, None
    for k in range(int(top) + 30, int(b[3]) - 10):
        if not any(q[1] - 1 < k < q[3] + 1 for q in boxes):
            above, below = max((q[3] for q in boxes if q[3] <= k), default=k), min((q[1] for q in boxes if q[1] >= k), default=k)
            score = abs(k - mid) - 6 * (below - above)  # a wide gap separates two topics
            if best is None or score < best[0]:
                best = (score, k)
    cut = best[1]
    return [e for e, q in zip(items, boxes) if q[3] <= cut], [e for e, q in zip(items, boxes) if q[1] >= cut], cut


def reflow(slug: str, w: int, h: int, body: str) -> tuple[int, int, str]:
    rows = LAYOUT.get(slug)
    if rows is None:
        return w, h, "".join(grow_text(elements(body), w))
    els = elements(body)
    fixed = [e for e in els if e.startswith(("<defs", "<style"))]
    els = [e for e in els if not e.startswith(("<defs", "<style"))]
    cards = panels(els)
    regions = []
    for row in rows:
        for spec in row:
            k = spec if isinstance(spec, (int, tuple)) else int(spec[:-1])
            regions.append((spec, k if isinstance(k, tuple) else cards[k], spec[-1] if isinstance(spec, str) else ""))
    held = {spec: [] for spec, _, _ in regions}
    head, foot, flows = [], [], False
    ytop = min(b[1] for _, b, _ in regions)
    for e in els:
        b = box(e)
        home = [spec for spec, r, _ in regions if inside(b, r)]
        if home:
            held[home[0]].append(e)
        elif e.startswith("<text") and b[3] <= ytop + 6 and num(e, "font-size", 12) >= 10 and abs((b[0] + b[2]) / 2 - w / 2) < 60:
            head.append(e)
        elif "marker-end" in e or "<animateMotion" in e:
            flows = flows or "marker-end" in e
        else:
            far = lambda r: max(r[0] - b[2], b[0] - r[2], 0) + max(r[1] - b[3], b[1] - r[3], 0)
            spec, r, _ = min(regions, key=lambda q: far(q[1]))
            if far(r) <= 26 and b[2] - b[0] <= r[2] - r[0]:
                held[spec].append(e)
            elif e.startswith("<text"):
                foot.append(e)
            else:
                raise ValueError(f"{slug}: nowhere to put {e[:90]}")
    size = lambda spec: next((b[2] - b[0], b[3] - b[1]) for s, b, _ in regions if s == spec)
    width = max(MIN_WIDTH, *(sum(size(s)[0] for s in row) + GAP * (len(row) - 1) + 2 * MARGIN for row in rows))
    out, y = list(fixed), 14.0
    for e in head:
        lines, y = wrapped(grow_text([e], width)[0], width, y)
        out += lines
    y += 10
    for row in rows:
        spare = width - 2 * MARGIN - GAP * (len(row) - 1) - sum(size(s)[0] for s in row)
        x, tall, placed = MARGIN, 0.0, []
        for spec in row:
            b, flag = next((b, f) for s, b, f in regions if s == spec)
            pw = b[2] - b[0] + (0 if flag == "c" else spare / len(row))
            if flag == "c":
                x += spare / len(row) / 2
            items = grow_text(held[spec], width)
            frame = [e for e in items if e.startswith("<rect") and box(e) == b]
            strip = [e for e in items if e.startswith("<rect") and abs(num(e, "width") - (b[2] - b[0] - 3)) < 0.6 and num(e, "height") < 6]
            items = [e for e in items if e not in frame and e not in strip]
            if flag == "f":
                left, right, cut = fold(items, b, b[1])
                lb, rb = [box(e) for e in left], [box(e) for e in right]
                half = pw / 2
                # Left-aligned lists keep their edge; the second column starts
                # level with the first.
                moved = [(left, x - b[0], -b[1]), (right, x + half - b[0], min(q[1] for q in rb) * -1 + min(q[1] for q in lb) - b[1])]
                ph = max(max(q[3] for q in lb) - b[1], max(q[3] for q in rb) - min(q[1] for q in rb) + min(q[1] for q in lb) - b[1]) + 14
            else:
                boxes = [box(e) for e in items]
                low = max(q[3] for q in boxes)
                ph = low - b[1] + 14 if frame and flag != "c" else max(b[3], low + 4) - b[1]
                # The heading keeps its corner; the picture is centred.
                extra = (pw - (b[2] - b[0])) / 2
                corner = [e for e, q in zip(items, boxes) if extra > 2 and q[3] <= b[1] + 47 and q[0] <= b[0] + 60 and ((e.startswith("<text") and ('text-anchor="start"' in e or 'fill="#fff"' in e)) or (e.startswith("<rect") and q[2] < b[0] + 60))]
                moved = [(corner, x - b[0], -b[1]), ([e for e in items if e not in corner], x - b[0] + extra, -b[1])]
            tall = max(tall, ph)
            placed.append((x, pw, frame, strip, moved))
            x += pw + GAP + (spare / len(row) / 2 if flag == "c" else 0)
        for k, (px, pw, frame, strip, moved) in enumerate(placed):
            for e in frame + strip:
                q = box(e)
                dy = y + q[1] - box(frame[0])[1]
                e = re.sub(r'\sx="[^"]+"', f' x="{px + (1.5 if e in strip else 0):.1f}"', e, count=1)
                e = re.sub(r'\sy="[^"]+"', f' y="{dy:.1f}"', e, count=1)
                e = re.sub(r'\swidth="[^"]+"', f' width="{pw - (3 if e.count("height=") and q[3] - q[1] < 6 else 0):.1f}"', e, count=1)
                out.append(re.sub(r'\sheight="[^"]+"', f' height="{tall if q[3] - q[1] > 6 else q[3] - q[1]:.1f}"', e, count=1))
            out += [shift(items, dx, y + dy) for items, dx, dy in moved if items]
            if flows and k:
                out.append(f'<path d="M{px - GAP + 1:.1f},{y + tall / 2:.1f} L{px - 1:.1f},{y + tall / 2:.1f}" stroke="var(--sf-line)" stroke-width="1.6" fill="none" class="sf-flow" marker-end="url(#sf-{slug}-arrow)"/>')
        y += tall + GAP
        if flows and row is rows[0] and [len(r) for r in rows] == [1, 1]:
            out.append(f'<path d="M{width / 2:.1f},{y - GAP + 1:.1f} L{width / 2:.1f},{y - 1:.1f}" stroke="var(--sf-line)" stroke-width="1.6" fill="none" class="sf-flow" marker-end="url(#sf-{slug}-arrow)"/>')
    for e in foot:
        lines, y = wrapped(grow_text([e], width)[0], width, y)
        out += lines
        y += 4
    return round(width), round(y + 8), "".join(out)


if __name__ == "__main__":
    import sys
    from pathlib import Path

    for slug in sys.argv[1:]:
        t = (Path(__file__).resolve().parents[2] / f"docs/public/svg/{slug}.svg").read_text()
        t = t[t.index("</defs>") + 7: t.rindex("</svg>")]
        els = elements(t)[1:]
        els = [e for e in els if not e.startswith(("<defs", "<style"))]
        P = panels(els)
        print(slug, [tuple(round(v) for v in p) for p in P])
        for e in els:
            b = box(e)
            cx, cy = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2
            if not any(p[0] <= cx <= p[2] and p[1] <= cy <= p[3] for p in P):
                print("   ", [round(v) for v in b], re.sub(r"<[^>]+>", "", e)[:70] or e[:40])
