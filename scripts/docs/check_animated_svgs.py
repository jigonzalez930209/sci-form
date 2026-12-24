#!/usr/bin/env python3
"""Check the documentation diagrams for the invariants the theme relies on.

- every ``<SvgDiagram src="/svg/...">`` reference resolves;
- each SVG has the shared ``sf-d`` theme class and the dark-mode override;
- no SVG paints a hard-coded white canvas;
- each SVG contains at least one visible animation;
- no rectangle, circle or text extends outside its viewBox.

Exit code is non-zero on the first failed invariant.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
SVG_DIR = DOCS / "public" / "svg"


def fail(message: str) -> None:
    print(f"FAIL: {message}")
    sys.exit(1)


SHAPE = re.compile(r"<(g|/g|rect|circle|text)\b([^>]*)>")


def attribute(tag: str, name: str) -> float:
    match = re.search(rf'(?:^|\s){name}="(-?[\d.]+)"', tag)
    return float(match.group(1)) if match else 0.0


def extent(body: str) -> tuple[float, float]:
    """Largest x and y drawn, with the translation of the enclosing groups."""
    offsets, max_x, max_y = [(0.0, 0.0)], 0.0, 0.0
    for kind, tag in SHAPE.findall(body):
        dx, dy = offsets[-1]
        if kind == "/g":
            offsets.pop()
        elif kind == "g":
            move = re.search(r'translate\((-?[\d.]+)[ ,]+(-?[\d.]+)\)', tag)
            offsets.append((dx + float(move.group(1)), dy + float(move.group(2))) if move else (dx, dy))
        elif kind == "circle":
            r = attribute(tag, "r")
            max_x, max_y = max(max_x, dx + attribute(tag, "cx") + r), max(max_y, dy + attribute(tag, "cy") + r)
        else:  # a text is measured by its anchor; check_svg_layout.py has the real widths
            w, h = attribute(tag, "width"), attribute(tag, "height")
            max_x, max_y = max(max_x, dx + attribute(tag, "x") + w), max(max_y, dy + attribute(tag, "y") + h)
    return max_x, max_y


def main() -> None:
    referenced: set[str] = set()
    for page in DOCS.rglob("*.md"):
        if ".vitepress" in page.parts:
            continue
        for match in re.finditer(r'<SvgDiagram\s+src="/svg/([^"]+)"', page.read_text(encoding="utf-8")):
            referenced.add(match.group(1))

    missing = sorted(name for name in referenced if not (SVG_DIR / name).exists())
    if missing:
        fail(f"missing SVG files: {missing}")

    files = sorted(SVG_DIR.glob("*.svg"))
    if not files:
        fail("no SVG files found")

    for path in files:
        text = path.read_text(encoding="utf-8")
        name = path.name
        if '<svg class="sf-d"' not in text:
            fail(f"{name}: missing the sf-d theme class")
        if "html.dark .sf-d" not in text:
            fail(f"{name}: missing the dark-mode palette")
        if re.search(r'<rect[^>]*fill="white"', text) or re.search(r'<rect[^>]*fill="#fff', text):
            fail(f"{name}: hard-coded white rectangle")
        body = text.split("</defs>", 1)[-1]
        if not re.search(r"sf-(flow|pulse|float|spin|draw|halo|blink|rise)|animateMotion", body):
            fail(f"{name}: no visible animation")

        viewbox = re.search(r'viewBox="0 0 (\d+) (\d+)"', text)
        if not viewbox:
            fail(f"{name}: missing viewBox")
        width, height = map(int, viewbox.groups())
        max_x, max_y = extent(body)
        if max_x > width + 1 or max_y > height + 1:
            fail(f"{name}: content ({max_x:.1f}, {max_y:.1f}) exceeds viewBox ({width}, {height})")

    print(f"OK: {len(referenced)} references, {len(files)} animated theme-aware SVGs, no white canvas, no overflow")


if __name__ == "__main__":
    main()
