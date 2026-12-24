"""Rates, networks and reaction paths."""

from __future__ import annotations

import math

import generate_animated_svgs as g

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, STEP, TEAL, VIOLET, WARM, Canvas, draw_surface, figure)


@figure("transition-state-theory", 268)
def tst(c: Canvas):
    d = DATA["transition-state-theory"]
    c.panel(16, 6, 344, 256, "Free-energy profile", 1)
    x0, base = 48, 196
    prof = lambda t: 118 * math.exp(-((t - 0.5) / 0.16) ** 2) - 40 / (1 + math.exp(-(t - 0.62) / 0.045)) if t > 0 else 0
    pts = [(x0 + 285 * i / 90, base - prof(i / 90)) for i in range(91)]
    top = min(pts, key=lambda p: p[1])
    c.line([(x0, base), (top[0] + 10, base)], dash="4 4", sw=1)
    c.draw(pts, BLUE, 2.8)
    c.arrow(top[0], base, top[0], top[1] + 4, WARM)
    c.text(top[0] - 6, 212, "ΔG‡ = 0.6 eV", fill=WARM, size=12.5)
    c.line([(300, base), (338, base)], dash="4 4", sw=1)
    c.arrow(322, base, 322, pts[-1][1] - 2, VIOLET)
    c.text(352, base - 8, "ΔG_rxn = −0.2 eV", size=12, fill=VIOLET, anchor="end")
    c.dot(top[0], top[1], 5, ROSE)
    c.text(top[0] + 12, top[1] + 2, "‡", size=17, fill=ROSE, anchor="start")
    c.text(x0 + 16, base + 18, "reactant", size=12.5)
    c.text(312, 254, "product", size=12.5)
    c.arrow(x0, 232, 134, 232, TEAL)
    c.arrow(288, 232, 154, 232, ROSE)
    c.text(94, 250, "k_f", fill=TEAL)
    c.text(224, 250, "k_r = k_f / K", fill=ROSE, size=12.5)
    c.panel(372, 6, 332, 256, "Rate against temperature", 2)
    sx, sy = c.plot(428, 52, 258, 160, (250, 600), (1e-6, 1e11), "T (K)", "", (300, 400, 500, 600), (1e-5, 1, 1e5, 1e10), logy=True,
                    fy=lambda v: {1e-5: "10⁻⁵", 1: "1", 1e5: "10⁵", 1e10: "10¹⁰"}[v])
    for k, (g_, col) in enumerate(zip((0.4, 0.6, 0.8), (TEAL, BLUE, VIOLET))):
        c.draw([(sx(t), sy(v)) for t, v in zip(d["T"], d["k"][k])], col)
        c.text(sx(520), sy(d["k"][k][27]) + 17, f"{g_} eV", size=12, fill=col, anchor="start")
    one = d["one"]["forward_rate_s_inv"]
    c.dot(sx(298.15), sy(one), 5, ROSE)
    c.text(sx(262), sy(1e8) - 4, f"k_f(298 K) = {one:.0f} s⁻¹", size=12.5, fill=ROSE, anchor="start")


@figure("kmc", 300)
def kmc(c: Canvas):
    d = DATA["kmc"]
    k, n0 = d["k"], [40, 20, 0]
    c.panel(16, 6, 250, 288, "One event", 2)
    a = [k[0] * n0[0], k[1] * n0[1], k[2] * n0[1]]
    tot = sum(a)
    c.note(34, 56, "state: 40 A, 20 B", anchor="start")
    x, names, cols = 34, ("A→B", "B→A", "B→C"), (BLUE, TEAL, VIOLET)
    r2 = 0.86
    for v, nm, col in zip(a, names, cols):
        w = 214 * v / tot
        c.rect(x, 72, w - 1.5, 30, fill=col, stroke="none", rx=3, opacity=0.85)
        x += w
    c.lines(34, 124, [(f"a₁ = k₁·n_A = {a[0]:.0f} s⁻¹", BLUE), (f"a₂ = k₂·n_B = {a[1]:.0f} s⁻¹", TEAL), (f"a₃ = k₃·n_B = {a[2]:.0f} s⁻¹", VIOLET)], size=12.5)
    px = 34 + 214 * r2
    c.arrow(px, 54, px, 71, ROSE)
    c.text(px, 49, "r₂·a₀", size=12, fill=ROSE)
    c.badge(3, 44, 196)
    c.text(62, 200, f"τ = −ln(r₁)/a₀ ≈ {1 / tot * 1e6:.0f} µs on average", size=12, anchor="start")
    c.badge(4, 44, 228)
    c.text(62, 232, "r₂·a₀ lands in a₂ → B→A fires", size=12, anchor="start")
    c.note(34, 260, "a longer bar is hit more often;", anchor="start")
    c.note(34, 277, "the clock advances by τ, not by a fixed Δt", anchor="start", size=11.5)
    c.panel(278, 6, 426, 288, "Counts against time: 60 molecules, seed 7", 5)
    T = 0.02
    sx, sy = c.plot(318, 58, 366, 180, (0, T), (0, 60), "time (ms)", "molecules", (0, 0.005, 0.01, 0.015, 0.02), (0, 20, 40, 60), fx=lambda v: f"{v * 1000:.0f}", fy=str)
    for s_, col, nm in zip(range(3), (BLUE, WARM, VIOLET), "ABC"):
        pts, last = [], None
        for t, n in zip(d["t"], d["n"]):
            if t > T:
                break
            if last is not None:
                pts.append((sx(t), sy(last)))
            pts.append((sx(t), sy(n[s_])))
            last = n[s_]
        pts.append((sx(T), sy(last)))
        c.draw(pts, col, 2)
        c.text(676, sy(last) - (7 if nm != "A" else -16), nm, fill=col, size=14)


@figure("microkinetic-networks", 292)
def microkinetics(c: Canvas):
    d = DATA["microkinetic-networks"]
    c.panel(16, 6, 262, 280, "Network and rates", 1)
    for x, s, col in ((52, "A", BLUE), (147, "B", WARM), (242, "C", VIOLET)):
        c.dot(x, 88, 19, col)
        c.text(x, 94, s, size=17, fill="#fff")
    kf, kr = zip(*d["k"])
    for i, x in enumerate((74, 169)):
        c.arrow(x, 82, x + 51, 82, TEAL)
        c.arrow(x + 51, 95, x, 95, LINE)
        c.text(x + 25, 73, f"{kf[i]:.0f}", size=12.5, fill=TEAL)
        c.note(x + 25, 112, f"{kr[i]:.0f}")
    c.note(147, 133, "k_f above, k_r below, in s⁻¹ (HTST, 298 K)", size=11.5)
    c.badge(3, 42, 164)
    c.text(60, 168, "one ODE per species", anchor="start")
    c.lines(34, 194, [("dA/dt = −k₁A + k₋₁B", BLUE), ("dB/dt = +k₁A − k₋₁B − k₂B + k₋₂C", WARM), ("dC/dt = +k₂B − k₋₂C", VIOLET)], size=12)
    c.note(34, 262, "A + B + C is conserved", anchor="start")
    c.panel(290, 6, 414, 280, "Populations against time", 4)
    T = 0.02
    sx, sy = c.plot(334, 58, 348, 172, (0, T), (0, 1), "time (ms)", "population", (0, 0.005, 0.01, 0.015, 0.02), (0, 0.5, 1), fx=lambda v: f"{v * 1000:.0f}", fy=f"{{}}".format)
    for i, col, nm in ((1, BLUE, "A"), (2, WARM, "B"), (3, VIOLET, "C")):
        c.draw([(sx(f[0]), sy(f[i])) for f in d["frames"]], col)
        c.text(674, sy(d["frames"][-1][i]) + (-8 if nm != "A" else 14), nm, fill=col, size=14)
    c.note(508, 76, "smooth curves: averages, not single molecules", size=12)


@figure("neb-paths", 372)
def neb(c: Canvas):
    xr, yr = (-1.45, 1.1), (-0.35, 1.95)
    E = lambda x, y: min(g.muller_brown(x, y), 60)
    c.panel(16, 6, 440, 360, "Müller–Brown model surface", 1)
    m = draw_surface(c, E, xr, yr, (30, 40, 412, 300), [-140, -120, -100, -80, -60, -40, -20, 0, 30], nx=64, ny=54)
    A, B = (-0.558, 1.442), (0.623, 0.028)
    n = 11
    line = [(A[0] + (B[0] - A[0]) * i / (n - 1), A[1] + (B[1] - A[1]) * i / (n - 1)) for i in range(n)]
    band, k, h = list(line), 60.0, 2e-4
    snaps = {}
    for it in range(1, 401):
        new = list(band)
        for i in range(1, n - 1):
            gx, gy = g.mb_grad(*band[i])
            step = [h * (-gr + k * (band[i + 1][q] - 2 * band[i][q] + band[i - 1][q])) for q, gr in enumerate((gx, gy))]
            step = [max(-0.05, min(0.05, s)) for s in step]
            new[i] = (band[i][0] + step[0], band[i][1] + step[1])
        band = new
        if it in (12, 400):
            snaps[it] = list(band)
    c.line([m(p) for p in line], stroke=MUTED, sw=1.6, dash="5 5")
    c.line([m(p) for p in snaps[12]], stroke=WARM, sw=1.6, opacity=0.7)
    for p in line[1:-1]:
        c.dot(*m(p), 3.4, MUTED)
    for p in snaps[12][1:-1]:
        c.dot(*m(p), 3.4, WARM)
    for i in (3, 5, 7):
        p, q = m(line[i]), m(snaps[400][i])
        c.arrow(*p, p[0] + 0.8 * (q[0] - p[0]), p[1] + 0.8 * (q[1] - p[1]), ROSE, sw=1.5, head=6)
    c.draw([m(p) for p in snaps[400]], BLUE, 2.6)
    for p in snaps[400]:
        c.dot(*m(p), 5, BLUE)
    saddle = m((-0.822, 0.624))
    c.path(f"M{saddle[0] - 6:.1f},{saddle[1] - 6:.1f} l12,12 M{saddle[0] + 6:.1f},{saddle[1] - 6:.1f} l-12,12", stroke=ROSE, sw=2.6)
    c.text(saddle[0] - 10, saddle[1] + 22, "saddle", size=12.5, fill=ROSE)
    c.text(m(A)[0] - 14, m(A)[1] - 10, "reactant", size=12.5)
    c.text(m(B)[0] + 12, m(B)[1] + 24, "product", size=12.5)
    c.panel(468, 6, 236, 168, "Force on one image", 3)
    P = [(496, 128), (584, 80), (676, 118)]
    c.line(P, dash="3 3", sw=1.4)
    for p in P:
        c.dot(*p, 7, BLUE)
    c.arrow(584, 80, 584, 128, ROSE)
    c.text(577, 142, "−∇E", size=12.5, fill=ROSE)
    c.arrow(577, 80, 540, 97, TEAL)
    c.arrow(591, 80, 634, 95, TEAL)
    c.text(644, 82, "k(x₊ − x)", size=12, fill=TEAL)
    c.text(524, 82, "k(x₋ − x)", size=12, fill=TEAL)
    c.note(586, 162, "full gradient + full spring", size=11.5)
    c.panel(468, 184, 236, 182, "Energy along the band", 4)
    es = [[E(*p) for p in b] for b in (line, snaps[400])]
    sx, sy = c.plot(506, 222, 184, 104, (0, n - 1), (-150, 40), "image", "", (0, 5, 10), (-150, -50, 40), fy=lambda v: str(v))
    c.line([(sx(i), sy(e)) for i, e in enumerate(es[0])], stroke=MUTED, dash="5 5")
    c.draw([(sx(i), sy(e)) for i, e in enumerate(es[1])], BLUE)
    c.line([(506, sy(-40.7)), (690, sy(-40.7))], stroke=ROSE, dash="2 4", sw=1.4)
    c.text(688, sy(-40.7) - 5, "saddle −41", size=11.5, fill=ROSE, anchor="end")


@figure("reaction-networks", 292)
def reaction_network(c: Canvas):
    d = DATA["reaction-networks"]
    sm = [s["smiles"] for s in d["species"]]
    pos = {0: (92, 146), 1: (300, 62), 2: (300, 112), 3: (300, 210), 4: (512, 166), 5: (512, 226), 6: (512, 268)}
    c.panel(16, 6, 580, 280, "Graph discovered from CCO with four rules", 2)
    for e in d["edges"]:
        x0, y0 = pos[e["reactants"][0]]
        jx = x0 + 100
        ys = [pos[p][1] for p in e["products"]]
        jy = sum(ys) / len(ys)
        col = STEP[d["edges"].index(e) + 1]
        c.line([(x0 + 46, y0), (jx, jy)], stroke=col, sw=2, cls="sf-flow")
        for p in e["products"]:
            c.arrow(jx, jy, pos[p][0] - 48, pos[p][1], col, sw=2)
        c.dot(jx, jy, 4.5, col)
        c.text(jx - 2, jy - 11 if jy < y0 or e["rule"] == "oxidation 2" else jy + 22, e["rule"], size=12, fill=col, anchor="middle")
    for i, (x, y) in pos.items():
        c.rect(x - 46, y - 16, 92, 32, rx=16, stroke=BLUE if i == 0 else LINE, sw=2 if i == 0 else 1.3, fill="var(--sf-card)")
        c.text(x, y + 4.5, sm[i], size=12.5, mono=True)
    c.badge(1, 92, 116)
    c.badge(3, 440, 62)
    c.note(457, 60, "same canonical", size=11.5, anchor="start")
    c.note(457, 75, "SMILES → one node", size=11.5, anchor="start")
    c.panel(606, 6, 98, 280, "", None)
    c.badge(4, 655, 30)
    for i, e in enumerate(d["edges"]):
        y = 82 + i * 46
        col = STEP[i + 1]
        c.line([(620, y + 14), (636, y + 12), (655, y + 14 - 18 * e["barrier_ev"]), (674, y + 12), (690, y + 14)], stroke=col, sw=2)
        c.text(655, y + 27, f"{e['barrier_ev']} eV", size=11.5, fill=col)
    c.note(655, 276, "barriers", size=11.5)


@figure("smirks-adapter", 216)
def smirks(c: Canvas):
    def acid(x, y, anion):
        A = [(x, y, "C"), (x + 46, y - 24, "C"), (x + 46, y - 72, "O"), (x + 92, y, "O")]
        c.molecule(A, [(0, 1), (1, 2, 2), (1, 3)], r=14, labels={3: "O⁻" if anion else "O"}, colors={0: "#94a3b8"})
        if not anion:
            c.bond((x + 105, y - 7), (x + 122, y - 17))
            c.atom(x + 126, y - 19, "H", 9)
        c.dot(x + 46, y - 24, 19, "none", stroke=BLUE, sw=2, cls="sf-pulse")
        c.dot(x + 92, y, 19, "none", stroke=VIOLET, sw=2, cls="sf-pulse")
        c.text(x + 22, y - 36, ":1", fill=BLUE)
        c.text(x + 92, y + 34, ":2", fill=VIOLET)
    c.panel(16, 6, 688, 204, "", None)
    c.text(140, 34, "[C:1](=O)[OH:2]", size=13.5, mono=True)
    c.text(560, 34, "[C:1](=O)[O-:2]", size=13.5, mono=True)
    acid(76, 144, False)
    acid(496, 144, True)
    c.badge(1, 36, 30)
    c.badge(5, 456, 30)
    c.arrow(262, 112, 452, 112, WARM, sw=2.6, head=10, flow=True)
    c.badge(4, 357, 92)
    c.lines(284, 138, [("atom :2: H 1 → 0", VIOLET), ("atom :2: charge 0 → −1", VIOLET), "atom :1 and C=O unchanged"], size=12.5)
    c.note(140, 200, "CC(=O)O")
    c.note(560, 200, DATA["smirks-adapter"]["products"][0])


@figure("reaction-dynamics-1d", 250)
def dynamics_1d(c: Canvas):
    c.panel(16, 6, 688, 238, "Energy per frame (schematic): A···B–C → A–B···C", 4)
    E = lambda t: 95 * math.exp(-((t - 0.52) / 0.13) ** 2) - 28 / (1 + math.exp(-(t - 0.6) / 0.05)) + 14 * math.exp(-((t - 0.18) / 0.1) ** 2) * -1
    X = lambda t: 50 + 620 * t
    pts = [(X(i / 100), 166 - E(i / 100)) for i in range(101)]
    for a, b, col, s in ((0, 0.3, BLUE, "approach"), (0.3, 0.72, WARM, "reaction (simplified NEB)"), (0.72, 1, TEAL, "departure")):
        c.rect(X(a), 44, X(b) - X(a) - 2, 142, fill=col, stroke="none", opacity=0.09, rx=4)
        c.text((X(a) + X(b)) / 2, 58, s, size=12, fill=col)
    c.draw(pts, INK, 2.4)
    top = min(pts, key=lambda p: p[1])
    c.dot(*top, 6, ROSE, cls="sf-pulse")
    c.badge(5, top[0] + 32, top[1] + 12)
    c.text(top[0] + 48, top[1] + 16, "TS = highest frame", size=12.5, fill=ROSE, anchor="start")
    for t, dl, dr in ((0.06, 40, 17), (0.32, 24, 18), (0.52, 21, 22), (0.72, 17, 28), (0.93, 17, 44)):
        x = X(t)
        l, r = (x - dl, 208), (x + dr, 208)
        c.bond(l, (x, 208), dash=None if dl < 20 else "2 4")
        c.bond((x, 208), r, dash=None if dr < 20 else "2 4")
        c.atom(*l, "N", 9, label="A")
        c.atom(x, 208, "C", 9, label="B")
        c.atom(*r, "O", 9, label="C")
    c.note(360, 236, "atom numbers follow the map, so A, B and C keep their identity in every frame")


@figure("alpha-gsm", 330)
def gsm(c: Canvas):
    xr, yr = (-1.45, 1.1), (-0.35, 1.95)
    E = lambda x, y: min(g.muller_brown(x, y), 60)
    path = g.mb_string(13, 3000)
    boxes = ((16, "Seed: 3 nodes", 2), (248, "Grow from both ends", 3), (480, "Climb to the saddle", 4))
    top = max(range(1, len(path) - 1), key=lambda i: g.muller_brown(*path[i]))
    for x, t, n in boxes:
        c.panel(x, 6, 224, 224, t, n)
        m = draw_surface(c, E, xr, yr, (x + 10, 38, 204, 182), [-140, -110, -80, -50, -20, 20], nx=44, ny=38)
        P = [m(p) for p in path]
        if n == 2:
            mid = ((P[0][0] + P[-1][0]) / 2, (P[0][1] + P[-1][1]) / 2)
            c.line([P[0], mid, P[-1]], stroke=BLUE, sw=2.2, dash="5 4")
            for p in (P[0], mid, P[-1]):
                c.dot(*p, 5.5, BLUE)
            c.text(P[0][0] - 2, P[0][1] - 10, "R", size=14)
            c.text(P[-1][0] + 10, P[-1][1] + 14, "P", size=14)
        elif n == 3:
            for part, col, d in ((P[:5], TEAL, 1), (P[-5:], VIOLET, -1)):
                c.line(part, stroke=col, sw=2.4)
                for p in part:
                    c.dot(*p, 4.6, col)
            c.line([P[4], P[-5]], stroke=MUTED, dash="3 5", sw=1.4)
            c.arrow(P[4][0], P[4][1], P[5][0] + 3, P[5][1] + 6, TEAL)
            c.arrow(P[-5][0], P[-5][1], P[-6][0] - 5, P[-6][1], VIOLET)
        else:
            c.draw(P, BLUE, 2.4)
            for i, p in enumerate(P):
                c.dot(*p, 4, BLUE)
            c.dot(*P[top], 9, "none", stroke=ROSE, sw=2.6, cls="sf-pulse")
            c.text(P[top][0] - 30, P[top][1] + 14, "TS", size=13.5, fill=ROSE, anchor="start")
    c.panel(16, 238, 688, 86, "", None)
    c.badge(5, 36, 258)
    es = [g.muller_brown(*p) for p in path]
    sx = lambda i: 262 + 400 * i / (len(es) - 1)
    sy = lambda e: 310 - (e + 150) / 115 * 56
    c.text(54, 263, "energies per node", anchor="start")
    c.note(36, 288, f"forward barrier {max(es) - es[0]:.0f}", anchor="start", size=12.5)
    c.note(36, 306, f"reverse barrier {max(es) - es[-1]:.0f} (model units)", anchor="start", size=12.5)
    c.draw([(sx(i), sy(e)) for i, e in enumerate(es)], BLUE)
    for i, e in enumerate(es):
        c.dot(sx(i), sy(e), 4 if i != top else 6, ROSE if i == top else BLUE)


@figure("alpha-reaction-dynamics", 268)
def reaction_dynamics(c: Canvas):
    c.panel(16, 6, 214, 256, "Pick the method", 2)
    c.rect(34, 50, 178, 34, fill=SOFT, stroke=BLUE, rx=8)
    c.text(123, 72, "do any bonds change?", size=12.5, fill=BLUE)
    c.arrow(78, 86, 78, 118, TEAL)
    c.arrow(168, 86, 168, 118, WARM)
    c.text(62, 106, "no", size=12.5, fill=TEAL)
    c.text(188, 106, "yes", size=12.5, fill=WARM)
    c.lines(78, 138, [("UFF", TEAL), ("MMFF94", TEAL), ("PM3", TEAL)], anchor="middle", lh=20, size=13)
    c.lines(168, 138, [("PM3", WARM), ("GFN1 · GFN2", WARM), ("HF-3c", WARM)], anchor="middle", lh=20, size=13)
    c.note(123, 222, "a force field cannot break", size=11.5)
    c.note(123, 238, "a bond it was built with", size=11.5)
    c.panel(242, 6, 462, 256, "Climbing-image NEB between relaxed endpoints", 4)
    X = lambda t: 274 + 400 * t
    lin = lambda t: 150 * math.sin(math.pi * t) ** 1.2 - 24 * t
    mep = lambda t: 96 * math.exp(-((t - 0.52) / 0.17) ** 2) - 24 * t
    Y = lambda e: 204 - e
    c.line([(X(i / 60), Y(lin(i / 60))) for i in range(61)], stroke=MUTED, dash="5 5")
    c.text(X(0.24), Y(lin(0.24)) - 8, "IDPP start", size=12, fill=MUTED, anchor="end")
    c.draw([(X(i / 60), Y(mep(i / 60))) for i in range(61)], BLUE)
    for i in range(9):
        t = i / 8
        c.dot(X(t), Y(mep(t)), 5, BLUE)
        if 0 < i < 8 and i != 4:
            c.arrow(X(t), Y(lin(t)) + 4, X(t), Y(mep(t)) - 7, TEAL, sw=1.3, head=5)
    c.dot(X(0.5), Y(mep(0.5)), 8, ROSE, cls="sf-pulse")
    c.text(X(0.5), 250, "climbing image: spring off, tangent force inverted", size=12, fill=ROSE)
    c.badge(3, X(0) + 6, 232)
    c.text(X(0) + 22, 236, "relaxed", size=12, anchor="start")
    c.badge(5, 278, 58)
    c.note(296, 62, "a barrier is reported only", anchor="start", size=11.5)
    c.note(296, 77, "if the band converged", anchor="start", size=11.5)
