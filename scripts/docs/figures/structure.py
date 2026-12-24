"""Graphs, rings, stereochemistry, conformers, cells and coordination."""

from __future__ import annotations

import math

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, TEAL, VIOLET, WARM, Canvas, ball_stick, figure, project)

CLASS = [BLUE, TEAL, VIOLET, WARM, ROSE, "#0891b2", "#65a30d"]


def ring(cx, cy, r, n=6, start=-90):
    return [(cx + r * math.cos(math.radians(start + 360 * i / n)), cy + r * math.sin(math.radians(start + 360 * i / n))) for i in range(n)]


def skeleton(c, pts, bonds, ranks=None, r=11, labels=None):
    for b in bonds:
        c.bond(pts[b[0]], pts[b[1]], b[2] if len(b) > 2 else 1)
    for i, p in enumerate(pts):
        c.dot(*p, r, CLASS[ranks[i] % len(CLASS)] if ranks else "#64748b")
        c.text(p[0], p[1] + 4, str(labels[i] if labels else ranks[i]), size=12, fill="#fff", weight=700)


def toluene(cx, cy, r=36):
    p = ring(cx, cy, r)
    return [(cx, cy - 2 * r)] + p, [(0, 1)] + [(1 + i, 1 + (i + 1) % 6, 2 if i % 2 else 1) for i in range(6)]


@figure("canonical-smiles", 276)
def canonical(c: Canvas):
    # Ranks of toluene: degree first, then neighbours (CH3 0, CH 1-3, C-ipso 4).
    stages = ((16, "Rank by local invariants", 1, [0, 2, 1, 1, 1, 1, 1], "CH₃ < CH < C (heavy atoms)"),
              (190, "Refine with neighbours", 2, [0, 4, 3, 2, 1, 2, 3], "ortho, meta, para split"),
              (364, "Break the ties", 3, [0, 6, 4, 2, 1, 3, 5], "one atom chosen, re-refined"))
    for x, t, n, ranks, cap in stages:
        c.panel(x, 6, 166, 264, t, n) if len(t) < 19 else (c.panel(x, 6, 166, 264, "", n), c.text(x + 36, 26, t.rsplit(" ", 2 if n == 1 else 1)[0], anchor="start", size=12.5), c.text(x + 36, 42, " ".join(t.rsplit(" ", 2 if n == 1 else 1)[1:]), anchor="start", size=12.5))
        p, b = toluene(x + 83, 168)
        skeleton(c, p, b, ranks)
        c.note(x + 83, 244, cap)
    c.panel(538, 6, 166, 264, "Write from rank 0", 4)
    for i, s in enumerate(("Cc1ccccc1", "c1ccccc1C", "c1cc(C)ccc1")):
        c.text(621, 66 + 22 * i, s, size=13, mono=True, fill=MUTED)
    c.arrow(621, 120, 621, 158, BLUE, flow=True)
    c.rect(552, 164, 138, 34, fill=SOFT, stroke=BLUE)
    c.text(621, 186, "Cc1ccccc1", size=14, mono=True, fill=BLUE)
    c.lines(621, 226, ["three input orders,", "one string"], anchor="middle", size=12)


@figure("cif-io", 270)
def cif(c: Canvas):
    c.panel(16, 6, 236, 258, "NaCl as CIF text", 1)
    rows = [("_cell_length_a   5.640(1)", BLUE), ("_cell_length_b   5.640", BLUE), ("_cell_length_c   5.640", BLUE), ("_cell_angle_alpha 90", BLUE), ("loop_", MUTED), ("_atom_site_label", MUTED), ("_atom_site_fract_x …", MUTED), ("Na1  0.0  0.0  0.0", VIOLET), ("Cl1  0.5  0.5  0.5", TEAL)]
    for i, (s, col) in enumerate(rows):
        c.text(32, 60 + 21 * i, s, size=12, mono=True, fill=col, anchor="start", weight=550)
    c.panel(300, 6, 236, 258, "Cell and fractional sites", 3)
    O, a, b, h = (344, 218), (104, 0), (44, -34), (0, -112)
    P = lambda x, y, z: (O[0] + x * a[0] + y * b[0], O[1] + y * b[1] + z * h[1])
    E = [((0, 0, 0), (1, 0, 0)), ((0, 0, 0), (0, 1, 0)), ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 1, 0)), ((1, 0, 0), (1, 0, 1)), ((0, 1, 0), (1, 1, 0)), ((0, 1, 0), (0, 1, 1)), ((0, 0, 1), (1, 0, 1)), ((0, 0, 1), (0, 1, 1)), ((1, 1, 0), (1, 1, 1)), ((1, 0, 1), (1, 1, 1)), ((0, 1, 1), (1, 1, 1))]
    for p, q in E:
        c.line([P(*p), P(*q)], sw=1.4, dash="4 4" if p == (0, 1, 0) or q == (0, 1, 0) else None)
    for i in range(8):
        c.atom(*P(i & 1, i >> 1 & 1, i >> 2), "Na", 9, label="", color="#7c3aed")
    c.atom(*P(.5, .5, .5), "Cl", 15, color="#0d9488")
    c.text(*[P(.5, 0, 0)[0], 238], "a", fill=BLUE)
    c.text(P(1, .5, 0)[0] + 14, P(1, .5, 0)[1] + 8, "b", fill=BLUE)
    c.text(P(0, 0, .5)[0] - 14, P(0, 0, .5)[1], "c", fill=BLUE)
    c.note(418, 256, "a point outside, 1.25, is wrapped to 0.25", size=11.5)
    c.arrow(256, 100, 296, 100, BLUE, flow=True)
    c.arrow(296, 170, 256, 170, WARM, flow=True)
    c.text(276, 90, "parse", size=12, fill=BLUE)
    c.text(276, 190, "write", size=12, fill=WARM)
    c.panel(548, 6, 156, 258, "Rejected input", 2)
    for i, (s, t) in enumerate((("a = 0", "length must be > 0"), ("α = 180°", "angles in (0°, 180°)"), ("volume = 0", "flat cell"), ("Na1, Na1", "repeated label"))):
        c.text(562, 62 + 50 * i, s, size=13, fill=ROSE, anchor="start")
        c.note(562, 79 + 50 * i, t, anchor="start")


@figure("conformer-ensembles", 306)
def butina(c: Canvas):
    d = DATA["conformer-ensembles"]
    A = d["cl"]["assignments"]
    order = sorted(range(14), key=lambda i: (A[i], i))
    c.panel(16, 6, 318, 294, "Kabsch RMSD of 14 embeddings", 2)
    M = [[d["M"][i][j] for j in order] for i in order]
    s = 15.5
    for i in range(14):
        c.rect(48, 48 + i * s, 6, s - 1.5, fill=CLASS[A[order[i]]], stroke="none", rx=1)
        for j in range(14):
            near = M[i][j] <= d["cl"]["rmsd_cutoff"]
            c.rect(58 + j * s, 48 + i * s, s - 1.5, s - 1.5, fill=BLUE if near else SOFT, stroke="none", rx=2, opacity=round(0.9 - 0.45 * M[i][j], 2) if near else 0.9)
    c.note(168, 286, "blue: RMSD ≤ 1.45 Å · rows ordered by cluster")
    c.panel(346, 6, 358, 294, "Butina: densest centroid first", 3)
    cent = d["cl"]["centroid_indices"]
    for k, (cx, cy, R) in enumerate(((436, 116, 56), (574, 96, 42), (548, 200, 32), (650, 176, 22))):
        mem = [i for i in range(14) if A[i] == k]
        c.dot(cx, cy, R, CLASS[k], opacity=0.13)
        c.dot(cx, cy, R, "none", stroke=CLASS[k], sw=1.6)
        rest = [i for i in mem if i != cent[k]]
        for q, i in enumerate(rest):
            t = 2 * math.pi * q / len(rest) + 0.4
            c.line([(cx, cy), (cx + R * .68 * math.cos(t), cy + R * .68 * math.sin(t))], sw=1)
            c.dot(cx + R * .68 * math.cos(t), cy + R * .68 * math.sin(t), 5, CLASS[k], opacity=0.75)
        c.dot(cx, cy, 8.5, CLASS[k], stroke=INK, sw=1.8)
        c.text(cx, cy + R + 16, f"{len(mem)}", fill=CLASS[k])
    c.badge(4, 372, 270)
    c.note(388, 274, "outlined: the representative returned, 4 of 14", anchor="start")


@figure("conformer-uff-search", 286)
def uff_search(c: Canvas):
    c.panel(16, 6, 330, 274, "Torsion moves on one bond", 2)
    F = lambda p: 1.6 * (1 + math.cos(math.radians(3 * p))) + 1.2 * (1 + math.cos(math.radians(p)))
    sx, sy = c.plot(52, 62, 276, 146, (0, 360), (0, 6), "torsion φ (°)", "UFF energy (schematic)", (0, 120, 240, 360))
    c.draw([(sx(p), sy(F(p))) for p in range(0, 361, 4)], INK, 2.2)
    for a, b in ((25, 95), (95, 62)):
        c.arrow(sx(a), sy(F(a)) - 6, sx(b), sy(F(b)) - 8, VIOLET, dash="4 3")
    c.dot(sx(25), sy(F(25)), 5, WARM)
    c.dot(sx(66), sy(F(66)), 6, TEAL)
    c.dot(sx(180), sy(F(180)), 6, TEAL)
    c.dot(sx(294), sy(F(294)), 6, TEAL)
    c.note(190, 266, "random jumps first, then greedy refinement", size=12)
    d = DATA["conformer-uff-search"]["conformers"]
    c.panel(358, 6, 346, 274, "Butane: conformers ranked by energy", 3)
    E = [x["energy_kcal_mol"] for x in d]
    lo = min(E)
    sx, sy = c.plot(400, 62, 286, 150, (0, 12), (0, max(E) - lo), "rank", "E − E_min (kcal/mol)", (), range(0, int(max(E) - lo) + 1, max(1, round((max(E) - lo) / 4))))
    c.bars(400, 62, 286, 150, [max(0.05, e - lo) for e in E], BLUE, vmax=max(E) - lo)
    c.badge(4, 384, 256)
    c.note(400, 260, "pairs closer than the RMSD threshold share a cluster", anchor="start", size=11.5)


@figure("getaway", 282)
def getaway(c: Canvas):
    d = DATA["getaway"]
    h = d["r"]["leverages"]
    c.panel(16, 6, 250, 270, "Leverage of each atom (ethanol)", 2)
    cen = [sum(p[k] for p in d["xyz"]) / 9 for k in range(3)]
    X = [[p[k] - cen[k] for k in range(3)] for p in d["xyz"]]
    P = project(X, 140, 152, 48, 0.9, 0.55)
    for b in d["bonds"]:
        c.bond(P[b[0]], P[b[1]])
    for i in sorted(range(9), key=lambda i: P[i][2]):
        c.line([(140, 152), P[i][:2]], sw=0.9, dash="2 3")
        c.dot(P[i][0], P[i][1], 7 + 20 * h[i], BLUE if d["e"][i] == 1 else ROSE if d["e"][i] == 8 else MUTED, opacity=0.85)
        c.text(P[i][0], P[i][1] + 4, f"{h[i]:.2f}"[1:], size=11, fill="#fff")
    c.dot(140, 152, 3, INK)
    c.note(141, 262, "size = h_ii: far from the centroid, large")
    c.panel(278, 6, 212, 270, "Leverages", 3)
    names = [{6: "C", 8: "O", 1: "H"}[z] for z in d["e"]]
    c.bars(300, 52, 172, 160, h, [MUTED if n == "C" else ROSE if n == "O" else BLUE for n in names])
    for i, n in enumerate(names):
        c.text(300 + 172 * (i + .5) / 9, 228, n, size=12)
    c.note(384, 260, f"Σ h_ii = rank(X) = {sum(h):.0f}")
    c.panel(502, 6, 202, 270, "HAT_k", 4)
    v = d["r"]["hat_autocorrelation"][:5]
    c.bars(524, 52, 160, 160, v, VIOLET)
    for i in range(5):
        c.text(540 + 32 * i, 228, str(i + 1), size=12)
        if v[i]:
            c.text(540 + 32 * i, 212 - 160 * v[i] / max(v) - 5, f"{v[i]:.1f}", size=11.5, fill=VIOLET)
    c.note(604, 246, "bonds between the pair")
    c.note(604, 264, "longest path here: 4")


@figure("whim", 276)
def whim(c: Canvas):
    d = DATA["whim"]
    c.panel(16, 6, 330, 264, "Principal axes of toluene", 3)
    n = len(d["xyz"])
    cen = [sum(p[k] for p in d["xyz"]) / n for k in range(3)]
    X = [[p[k] - cen[k] for k in range(3)] for p in d["xyz"]]
    lam = d["r"]["unit"]["lambda_"]
    V = lambda v, s: project([[a * s for a in v]], 181, 146, 40, 0.35, 0.95)[0][:2]
    ball_stick(c, d["e"], X, d["bonds"], 181, 146, 40, 0.35, 0.95, r=8, labels=False)
    for v, l, col, nm in (((1, 0, 0), lam[0], BLUE, "λ₁"), ((0, 1, 0), lam[1], TEAL, "λ₂"), ((0, 0, 1), lam[2], ROSE, "λ₃")):
        k = 1.7 * math.sqrt(l) + (0.8 if nm == "λ₃" else 0)
        p, q = V(v, k), V(v, -k)
        c.arrow(*q, *p, col, sw=2.4)
        L = V(v, k + 0.45)
        c.text(L[0], L[1] + 4, nm, size=14, fill=col)
    c.note(181, 258, "λ = variance along each axis; λ₃ ≈ 0, flat")
    for x, key, t in ((358, "unit", "Unit weights"), (536, "mass", "Mass weights")):
        r = d["r"][key]
        c.panel(x, 6, 168, 264, t, 4 if key == "unit" else 1)
        c.bars(x + 24, 60, 120, 140, r["nu"], [BLUE, TEAL, ROSE], vmax=0.75)
        c.line([(x + 20, 200), (x + 148, 200)])
        for i in range(3):
            c.text(x + 44 + 40 * i, 200 - 140 * r["nu"][i] / 0.75 - 6, f"{r['nu'][i]:.2f}", size=12)
            c.text(x + 44 + 40 * i, 218, "ν" + "₁₂₃"[i], size=13)
        c.note(x + 84, 246, f"Σλ = {sum(r['lambda_']):.2f} Å²")


@figure("rdf-descriptors", 292)
def rdf(c: Canvas):
    d = DATA["rdf-descriptors"]
    r = d["r"]
    c.panel(16, 6, 216, 280, "All 36 pairs of ethanol", 1)
    P = project(d["xyz"], 124, 150, 48, 0.3, 0.3)
    for i in range(9):
        for j in range(i):
            c.line([P[i][:2], P[j][:2]], stroke=BLUE, sw=0.8, opacity=0.35)
    ball_stick(c, d["e"], d["xyz"], [], 124, 150, 48, 0.3, 0.3, r=11)
    c.note(124, 268, "each pair adds one Gaussian")
    c.panel(244, 6, 460, 280, "Σ w_i w_j exp(−β (r_k − r_ij)²)", 4)
    U = r["rdf_unweighted"]
    top = max(U) * 1.12
    sx, sy = c.plot(284, 56, 402, 170, (0, 5), (0, top), "r (Å)", "unweighted, β = 100 Å⁻²", (0, 1, 2, 3, 4, 5), (0, 4, 8) if top > 8 else (0, 2, 4))
    c.draw([(sx(x), sy(y)) for x, y in zip(r["radii"], U)], BLUE, 2.2)
    for i in range(9):
        for j in range(i):
            q = math.dist(d["xyz"][i], d["xyz"][j])
            if q < 5:
                c.line([(sx(q), 226), (sx(q), 219)], stroke=WARM, sw=1.2)
    c.text(sx(1.12), sy(max(u for x, u in zip(r["radii"], U) if x < 1.3)) - 8, "O–H, C–H", size=12, fill=BLUE)
    c.text(sx(1.45), sy(max(u for x, u in zip(r["radii"], U) if 1.3 < x < 1.6)) - 8, "C–C, C–O", size=11.5, fill=BLUE)
    c.badge(3, 270, 270)
    c.note(286, 274, "orange ticks: the distances · curve sampled at 200 grid points", anchor="start")


@figure("framework-optimization", 276)
def optimize(c: Canvas):
    d = DATA["framework-optimization"]["hist"]
    f = lambda x, y: 1.4 * (x - 0.1 * y) ** 2 + 9 * (y - 0.35 * x * x + 0.2) ** 2
    from .kit import draw_surface
    c.panel(16, 6, 316, 264, "Direction and step (model surface)", 2)
    m = draw_surface(c, f, (-1.7, 1.7), (-0.9, 1.3), (28, 48, 292, 176), [0.15, 0.7, 1.8, 3.6, 6.2, 10])
    g = lambda x, y: (2.8 * (x - 0.1 * y) - 6.3 * x * (y - 0.35 * x * x + 0.2), -0.28 * (x - 0.1 * y) + 18 * (y - 0.35 * x * x + 0.2))

    def walk(bfgs):
        x, H, path = [-1.45, 1.05], [[1, 0], [0, 1]], [(-1.45, 1.05)]
        G = g(*x)
        for _ in range(14):
            p = [-(H[i][0] * G[0] + H[i][1] * G[1]) for i in (0, 1)] if bfgs else [-G[0], -G[1]]
            t, n = 1.0, math.hypot(*p)
            t = min(1.0, 0.6 / n) if n else 0
            while f(x[0] + t * p[0], x[1] + t * p[1]) > f(*x) + 1e-4 * t * (p[0] * G[0] + p[1] * G[1]) and t > 1e-6:
                t *= 0.5
            s = [t * p[0], t * p[1]]
            x = [x[0] + s[0], x[1] + s[1]]
            N = g(*x)
            y = [N[0] - G[0], N[1] - G[1]]
            G, sy = N, s[0] * y[0] + s[1] * y[1]
            path.append(tuple(x))
            if sy > 1e-10:
                Hy = [H[i][0] * y[0] + H[i][1] * y[1] for i in (0, 1)]
                k = (1 + (y[0] * Hy[0] + y[1] * Hy[1]) / sy) / sy
                H = [[H[i][j] + k * s[i] * s[j] - (Hy[i] * s[j] + s[i] * Hy[j]) / sy for j in (0, 1)] for i in (0, 1)]
        return path
    for bf, col in ((False, WARM), (True, BLUE)):
        q = [m(p) for p in walk(bf)]
        c.line(q, stroke=col, sw=2)
        for p in q:
            c.dot(*p, 2.8, col)
    c.text(60, 254, "BFGS", fill=BLUE, anchor="start")
    c.text(118, 254, "steepest descent", fill=WARM, anchor="start")
    c.panel(344, 6, 360, 264, "Largest force on ethanol, UFF", 4)
    xs = [h[0] for h in d]
    lo = min(min(h[1][0], h[2][0]) for h in d)
    a, b = 10 ** math.floor(math.log10(lo)), 10
    sx, sy = c.plot(394, 56, 290, 158, (0, xs[-1]), (a, b), "max_iter", "max |F| (eV/Å)", [x for x in (0, 20, 40, 60, 80, 100, 150, 200) if x <= xs[-1]], [10.0 ** k for k in range(round(math.log10(a)), 2)], logy=True, fy=lambda v: f"{v:g}")
    for k, col in ((1, BLUE), (2, WARM)):
        c.draw([(sx(h[0]), sy(h[k][0])) for h in d], col)
        for h in d:
            c.dot(sx(h[0]), sy(h[k][0]), 2.6, col)


@figure("hapticity", 276)
def hapticity(c: Canvas):
    d = DATA["hapticity"]
    c.panel(16, 6, 330, 264, "Contacts inside the cutoff (ferrocene)", 2)
    P = project([[p[0], p[2], p[1]] for p in d["xyz"]], 181, 146, 46, 0.25, 0.32)
    for i in list(range(1, 6)) + list(range(11, 16)):
        c.line([P[0][:2], P[i][:2]], stroke=WARM, sw=1.3, dash="4 3")
    for s in (1, 11):
        for k in range(5):
            c.bond(P[s + k], P[s + (k + 1) % 5])
            c.bond(P[s + k], P[s + 5 + k], sw=1.8)
    for i in sorted(range(21), key=lambda i: P[i][2]):
        c.atom(P[i][0], P[i][1], {26: "Fe", 6: "C", 1: "H"}[d["e"][i]], 16 if i == 0 else 9 if d["e"][i] == 6 else 5, label="Fe" if i == 0 else "")
    c.text(320, 78, "η⁵", size=17, fill=TEAL)
    c.text(320, 226, "η⁵", size=17, fill=TEAL)
    c.panel(358, 6, 346, 128, "Distance test", 2)
    c.atom(396, 78, "Fe", 17)
    c.atom(556, 78, "C", 13)
    c.line([(413, 78), (543, 78)], stroke=WARM, dash="4 3")
    c.text(478, 68, "r = 2.05 Å", fill=WARM, size=12.5)
    c.note(376, 118, "cutoff: r_cov(Fe) + r_cov(C) + 0.8 Å", anchor="start")
    c.panel(358, 144, 346, 126, "Group, then classify", 3)
    for k, (cx, n) in enumerate(((400, 5), (486, 6), (572, 5))):
        R = ring(cx, 202, 21, n)
        hit = {0: range(5), 1: range(6), 2: (0, 1, 2)}[k]
        for i in range(n):
            c.bond(R[i], R[(i + 1) % n], sw=2)
        for i in range(n):
            c.dot(*R[i], 5, WARM if i in hit else LINE)
        c.text(cx, 206, ("η⁵", "η⁶", "η³")[k], size=13)
    c.badge(4, 382, 250)
    c.note(398, 254, "one metal between two η⁵ rings: metallocene", anchor="start")


def polyhedron(c, cx, cy, dirs, s, name, cn, hot=False):
    P = project(dirs, cx, cy, s, 0.5, 0.35)
    O = (cx, cy)
    for i in sorted(range(len(P)), key=lambda i: P[i][2]):
        front = P[i][2] > 0
        if not front:
            c.bond(O, P[i])
            c.atom(P[i][0], P[i][1], "L", 7, label="")
    c.atom(cx, cy, "M", 11)
    for i in range(len(P)):
        if P[i][2] > 0:
            c.bond(O, P[i])
            c.atom(P[i][0], P[i][1], "L", 8, label="")
    c.text(cx, cy + 62, name, size=12.5, fill=BLUE if hot else INK)
    c.note(cx, cy + 78, f"CN {cn}")


S3 = math.sqrt(3) / 2
T = 1 / math.sqrt(3)
IDEAL = [("linear", [(1, 0, 0), (-1, 0, 0)]),
         ("trigonal", [(1, 0, 0), (-.5, 0, S3), (-.5, 0, -S3)]),
         ("tetrahedral", [(T, T, T), (T, -T, -T), (-T, T, -T), (-T, -T, T)]),
         ("square planar", [(1, 0, 0), (-1, 0, 0), (0, 0, 1), (0, 0, -1)]),
         ("trig. bipyramid", [(0, 1, 0), (0, -1, 0), (1, 0, 0), (-.5, 0, S3), (-.5, 0, -S3)]),
         ("octahedral", [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)])]


@figure("metal-topology", 190)
def coordination(c: Canvas):
    c.panel(16, 6, 688, 178, "Ideal geometries the metal → ligand vectors are compared with", 4)
    for i, (n, dirs) in enumerate(IDEAL):
        polyhedron(c, 74 + 114.4 * i, 90, dirs, 40, n, len(dirs))


@figure("metal-topology-detection", 262)
def detection(c: Canvas):
    d = DATA["metal-topology"]["r"]["metal_centers"][0]
    c.panel(16, 6, 218, 250, "PtCl₄: ligands in range", 3)
    c.dot(125, 138, 84, "none", stroke=WARM, sw=1.4)
    for k in range(4):
        a = math.radians(45 + 90 * k)
        p = (125 + 62 * math.cos(a), 138 + 62 * math.sin(a))
        c.bond((125, 138), p)
        c.atom(*p, "Cl", 13)
    c.atom(125, 138, "Pt", 17)
    c.note(125, 244, "r ≤ 1.3 (r_M + r_L) + 0.25 Å")
    c.panel(246, 6, 206, 250, "Unit vectors", 4)
    c.dot(349, 138, 58, "none", stroke=LINE, sw=1.2)
    for k in range(4):
        a = math.radians(45 + 90 * k)
        c.arrow(349, 138, 349 + 58 * math.cos(a), 138 + 58 * math.sin(a), VIOLET)
    c.path("M363,124 A20,20 0 0 1 363,152", stroke=WARM, sw=1.8)
    c.text(388, 143, "90°", fill=WARM, size=12.5)
    c.note(349, 244, "lengths no longer matter")
    c.panel(464, 6, 240, 250, "Best match, CN 4", 5)
    polyhedron(c, 524, 112, IDEAL[3][1], 36, "square planar", 4, hot=True)
    polyhedron(c, 644, 112, IDEAL[2][1], 36, "tetrahedral", 4)
    c.rect(480, 208, 90, 28, fill=SOFT, stroke=BLUE)
    c.text(525, 227, f"score {d['geometry_score']:.2f}", fill=BLUE)
    c.note(644, 227, "rejected")


@figure("periodic-molecules", 290)
def periodic(c: Canvas):
    m = DATA["periodic-molecules"]["m"]
    A, B = m["cell"]["lattice"][0][:2], m["cell"]["lattice"][1][:2]
    s, ox, oy = 41, 168, 194
    W = lambda x, y: (ox + s * x, oy - s * y)
    at = lambda k, i, j: W(m["cart_coords"][k][0] + i * A[0] + j * B[0], m["cart_coords"][k][1] + i * A[1] + j * B[1])
    c.panel(16, 6, 390, 278, "Graphene: two atoms per cell", 3)
    inside = lambda p: 34 < p[0] < 390 and 44 < p[1] < 244
    for i in range(-3, 5):
        for j in range(-2, 4):
            for b in m["bonds"]:
                p, q = at(0, i, j), at(1, i + b["image"][0], j + b["image"][1])
                if inside(p) and inside(q):
                    c.bond(p, q, sw=2, color=LINE)
    for i in range(-4, 6):
        for j in range(-3, 5):
            for k in (0, 1):
                p = at(k, i, j)
                if inside(p):
                    c.dot(*p, 6, "#94a3b8")
    c.line([W(0, 0), W(*A), W(A[0] + B[0], A[1] + B[1]), W(*B)], stroke=BLUE, sw=2, fill=BLUE, opacity=0.35, close=True)
    c.line([W(0, 0), W(*A), W(A[0] + B[0], A[1] + B[1]), W(*B)], stroke=BLUE, sw=2, close=True)
    for b in m["bonds"]:
        cross = any(b["image"])
        c.bond(at(0, 0, 0), at(1, *b["image"][:2]), color=WARM if cross else TEAL, sw=3.4)
    c.dot(*at(0, 0, 0), 9, BLUE)
    c.dot(*at(1, 0, 0), 9, TEAL)
    c.badge(4, 40, 264)
    c.note(56, 268, "orange: bonds to images (−1 −1 0) and (0 −1 0), 1.42 Å", anchor="start")
    g = DATA["periodic-molecules"]["g"]
    c.panel(418, 6, 286, 278, f"Equivalent positions, {g['symbol']} (№ {g['number']})", 2)
    x0, y0, w, h = 446, 58, 230, 128
    c.rect(x0, y0, w, h, fill=SOFT, rx=0)
    x, y = 0.18, 0.2
    pos = [(x, y, "x, y, z"), (-x, y + .5, "−x, y+½, −z+½"), (-x, -y, "−x, −y, −z"), (x, -y + .5, "x, −y+½, z+½")]
    for k, (a, b, t) in enumerate(pos):
        a, b = a % 1, b % 1
        px, py = x0 + a * w, y0 + h - b * h
        c.line([(px - 7, py + 6), (px + 9, py + 6), (px - 7, py - 9)] if k in (0, 3) else [(px + 7, py + 6), (px - 9, py + 6), (px + 7, py - 9)], stroke="none", fill=(BLUE, TEAL, VIOLET, WARM)[k], close=True)
        c.text(444 + (k % 2) * 118, 220 + 24 * (k // 2), t, size=12, fill=(BLUE, TEAL, VIOLET, WARM)[k], anchor="start")
    c.note(561, 272, "one site in, four sites out", size=12)


def fused(cx, cy, r):
    dx = r * math.sqrt(3) / 2
    a, b = ring(cx - dx, cy, r), ring(cx + dx, cy, r)
    return [a[1], a[2], a[3], a[4], a[5], a[0], b[0], b[1], b[2], b[3]], [(i, i + 1) for i in range(5)] + [(5, 0), (0, 6), (6, 7), (7, 8), (8, 9), (9, 1)]


@figure("sssr", 252)
def sssr(c: Canvas):
    for x, t, n in ((16, "Molecular graph", 1), (250, "Drop an edge, walk back", 2), (484, "Independent minimum", 3)):
        c.panel(x, 6, 220, 240, t, n)
    p, b = fused(126, 124, 42)
    skeleton(c, p, b, labels=[3, 8, 7, 6, 5, 4, 2, 1, 0, 9], r=10)
    c.note(126, 226, "naphthalene: 11 edges, 10 atoms")
    p, b = fused(360, 124, 42)
    for i, j in b:
        hot = i < 6 and j < 6
        c.bond(p[i], p[j], color=TEAL if hot else LINE, sw=3.4 if hot else 2.4)
    c.line([p[2], p[3]], stroke="var(--sf-card)", sw=5)
    c.line([p[2], p[3]], stroke=ROSE, sw=2.4, dash="4 4")
    for q in p:
        c.dot(*q, 6, "#64748b")
    c.note(360, 208, "the shortest way back closes")
    c.note(360, 226, "a ring candidate: 5 + 1 = 6 edges")
    p, b = fused(594, 124, 42)
    c.line(p[:6], stroke="none", fill=BLUE, opacity=0.25, close=True)
    c.line([p[0], p[6], p[7], p[8], p[9], p[1]], stroke="none", fill=VIOLET, opacity=0.25, close=True)
    for i, j in b:
        c.bond(p[i], p[j], sw=2.4)
    for q in p:
        c.dot(*q, 6, "#64748b")
    c.text(558, 129, "6", size=17, fill=BLUE)
    c.text(631, 129, "6", size=17, fill=VIOLET)
    c.note(594, 208, "11 − 10 + 1 = 2 rings kept;")
    c.note(594, 226, "the 10-ring is their sum")


def alanine(c, cx, cy):
    """CIP view of L-alanine: H behind, N > C(=O) > CH3 anticlockwise."""
    P = [(cx, cy - 58), (cx - 54, cy + 34), (cx + 54, cy + 34)]
    for p in P:
        c.bond((cx, cy), p)
    c.bond((cx, cy), (cx + 16, cy + 6), dash="2 2")
    c.atom(cx, cy, "C", 14)
    for p, t, col, n in zip(P, ("NH₂", "COOH", "CH₃"), ("#2563eb", "#e11d48", "#64748b"), "123"):
        c.dot(*p, 20, col)
        c.text(p[0], p[1] + 4, t, size=11, fill="#fff", weight=700)
        c.text(p[0] + (30 if n != "2" else -30), p[1] - 12, n, size=14)
    c.arc_arrow(f"M{cx - 26:.1f},{cy - 58:.1f} A64,64 0 0 0 {cx - 62:.1f},{cy + 8:.1f}", (cx - 62, cy + 12), math.pi * 0.52, ROSE)


def butene(c, cx, cy):
    p = [(cx - 78, cy + 26), (cx - 28, cy - 4), (cx + 28, cy + 4), (cx + 78, cy - 26)]
    c.bond(p[0], p[1])
    c.bond(p[1], p[2], 2)
    c.bond(p[2], p[3])
    for q, t in zip(p, ("CH₃", "C", "C", "CH₃")):
        c.dot(*q, 17 if len(t) > 1 else 12, "#64748b")
        c.text(q[0], q[1] + 4, t, size=11, fill="#fff", weight=700)


@figure("stereochemistry", 262)
def stereo(c: Canvas):
    c.panel(16, 6, 222, 250, "L-alanine, H pointing away", 1)
    alanine(c, 127, 132)
    c.text(127, 214, "1 → 2 → 3 anticlockwise: S", size=12.5, fill=ROSE)
    c.note(127, 234, "priority: N > C(O,O,O) > C(H,H,H)", size=11.5)
    c.panel(250, 6, 222, 250, "Signed volume", 3)
    O = (361, 148)
    V = [(-52, 48, BLUE, "v₁"), (66, 30, TEAL, "v₂"), (4, -62, VIOLET, "v₃")]
    c.line([(O[0] + v[0], O[1] + v[1]) for v in V], stroke=LINE, fill=SOFT, close=True, opacity=0.8)
    for dx, dy, col, n in V:
        c.arrow(*O, O[0] + dx, O[1] + dy, col, sw=2.4)
        c.text(O[0] + dx * 1.22, O[1] + dy * 1.16 + 4, n, fill=col, size=14)
    c.dot(*O, 6, "#94a3b8")
    c.text(361, 54, "v₁ · (v₂ × v₃)", size=13.5)
    c.note(361, 234, "< 0 → R  ·  > 0 → S  ·  v_i = r_i − r₄")
    c.panel(484, 6, 220, 250, "(E)-2-butene", 2)
    butene(c, 594, 130)
    c.line([(594, 62), (594, 196)], stroke=WARM, dash="5 4")
    c.note(594, 214, "high-priority groups on")
    c.note(594, 232, "opposite sides: E (same side: Z)")


@figure("rings-stereo", 246)
def rings_stereo(c: Canvas):
    c.panel(16, 6, 168, 234, "Rings", 1)
    p, b = fused(100, 124, 34)
    c.line(p[:6], stroke="none", fill=BLUE, opacity=0.25, close=True)
    c.line([p[0], p[6], p[7], p[8], p[9], p[1]], stroke="none", fill=VIOLET, opacity=0.25, close=True)
    for i, j in b:
        c.bond(p[i], p[j], sw=2.4)
    c.text(71, 129, "6", size=16, fill=BLUE)
    c.text(130, 129, "6", size=16, fill=VIOLET)
    c.note(100, 222, "naphthalene: 2 rings")
    c.panel(194, 6, 178, 234, "R / S centre", 2)
    alanine(c, 283, 122)
    c.note(283, 222, "L-alanine: S")
    c.panel(382, 6, 152, 234, "E / Z bond", 3)
    q = [(408, 144), (440, 118), (476, 126), (508, 100)]
    c.bond(q[0], q[1])
    c.bond(q[1], q[2], 2)
    c.bond(q[2], q[3])
    for i, z in enumerate(q):
        c.dot(*z, 8 if i in (1, 2) else 12, "#64748b" if i in (1, 2) else TEAL)
    c.line([(458, 74), (458, 172)], stroke=WARM, dash="5 4")
    c.note(458, 222, "2-butene: E")
    c.panel(544, 6, 160, 234, "Chiral axis", 4)
    for cx, k, col in ((594, 0.38, BLUE), (654, 1, ROSE)):
        R = [(cx + (x - cx) * k, y) for x, y in ring(cx, 124, 34)]
        c.line(R, stroke=col, sw=2.4, close=True)
    c.line([(594 + 11, 124), (654 - 30, 124)], sw=2.6)
    c.line([(558, 124), (581, 124)], dash="3 3")
    c.arc_arrow("M606,86 A14,30 0 0 1 616,92", (620, 98), 1.1, WARM, flow=False)
    c.note(624, 222, "biaryl, blocked rotation")


@figure("surface-area", 280)
def sasa(c: Canvas):
    c.panel(16, 6, 330, 268, "Points on the inflated spheres", 3)
    A = [(132, 156, 44), (222, 132, 40)]
    pr = 26
    for x, y, r in A:
        c.dot(x, y, r, "#94a3b8", opacity=0.45)
        c.dot(x, y, r + pr, "none", stroke=LINE, sw=1.2)
    for i, (x, y, r) in enumerate(A):
        X, Y, R = A[1 - i]
        for k in range(44):
            t = 2 * math.pi * k / 44
            p = (x + (r + pr) * math.cos(t), y + (r + pr) * math.sin(t))
            bur = math.dist(p, (X, Y)) < R + pr
            c.dot(*p, 2.4 if bur else 3.4, ROSE if bur else TEAL, opacity=0.7 if bur else 1)
    t = math.radians(-128)
    c.dot(132 + (44 + pr) * math.cos(t), 156 + (44 + pr) * math.sin(t), pr, BLUE, opacity=0.18, stroke=BLUE)
    c.text(132 + (44 + pr) * math.cos(t) - 8, 156 + (44 + pr) * math.sin(t) - 2, "1.4 Å", size=11.5, fill=BLUE)
    c.text(110, 160, "r_vdW", size=12)
    c.text(204, 262, "accessible", size=12.5, fill=TEAL, anchor="end")
    c.text(218, 262, "buried", size=12.5, fill=ROSE, anchor="start")
    d = DATA["surface-area"]["CCO"]
    c.panel(358, 6, 346, 268, "Ethanol: area per atom", 4)
    nm = ["C", "C", "O"] + ["H"] * 6
    c.bars(380, 56, 304, 156, d["atom_sasa"], [MUTED if n == "C" else ROSE if n == "O" else BLUE for n in nm])
    for i, n in enumerate(nm):
        X = 380 + 304 * (i + .5) / 9
        c.text(X, 228, n, size=12.5)
        c.text(X, 212 - 156 * d["atom_sasa"][i] / max(d["atom_sasa"]) - 5, f"{d['atom_sasa'][i]:.0f}", size=11.5)
    c.note(531, 258, f"total {d['total_sasa']:.1f} Å², 960 points per sphere")


@figure("embedding-pipeline", 300)
def embedding(c: Canvas):
    # Butane carbons: ideal 1-2, 1-3 distances and the free 1-4 range.
    lo = [[0, 1.51, 2.50, 2.65], [1.51, 0, 1.51, 2.50], [2.50, 1.51, 0, 1.51], [2.65, 2.50, 1.51, 0]]
    up = [[0, 1.53, 2.58, 3.95], [1.53, 0, 1.53, 2.58], [2.58, 1.53, 0, 1.53], [3.95, 2.58, 1.53, 0]]
    c.panel(16, 6, 206, 288, "Bounds, butane C atoms", 2)
    s = 44
    for i in range(4):
        c.text(34, 78 + s * i, f"C{i + 1}", size=12)
        c.text(66 + s * i, 52, f"C{i + 1}", size=12)
        for j in range(4):
            x, y = 45 + s * j, 58 + s * i
            wide = abs(i - j) == 3
            c.rect(x, y, s - 2, s - 2, fill=WARM if wide else BLUE if i != j else SOFT, stroke="none", rx=3, opacity=0.75 if wide else 0.35 if i != j else 1)
            if i != j:
                c.text(x + 21, y + 26, f"{(up if j > i else lo)[i][j]:.2f}", size=11.5)
    c.lines(119, 254, ["upper limit above the diagonal,", "lower limit below"], anchor="middle", size=11.5)
    c.panel(234, 6, 226, 288, "Pick a distance per pair", 3)
    for k, (t, a, b, v) in enumerate((("1–2 bond", 1.51, 1.53, 1.52), ("1–3 angle", 2.50, 2.58, 2.53), ("1–4 torsion", 2.65, 3.95, 3.40))):
        y = 78 + 58 * k
        X = lambda d: 256 + (d - 1.2) / 3 * 184
        c.note(256, y - 14, t, anchor="start", size=12)
        c.line([(256, y), (440, y)], sw=1.2)
        c.rect(X(a), y - 6, max(5, X(b) - X(a)), 12, fill=WARM if k == 2 else BLUE, stroke="none", rx=3, opacity=0.45)
        c.dot(X(v), y, 4.5, INK, cls="sf-pulse")
    c.badge(4, 262, 246)
    c.lines(278, 250, ["G_ij = ½ (d²_i0 + d²_j0 − d²_ij)", "0 = centroid; keep the top 3 axes"], size=11.5)
    c.panel(472, 6, 232, 288, "Coordinates, refinement", 5)
    raw = [(506, 126), (546, 78), (606, 112), (668, 70)]
    fin = [(506, 232), (554, 202), (608, 232), (656, 202)]
    for P, col in ((raw, "#94a3b8"), (fin, "#64748b")):
        for a, b in zip(P, P[1:]):
            c.bond(a, b, dash="4 4" if P is raw else None)
        for p in P:
            c.atom(*p, "C", 12, color=col)
    c.arrow(588, 134, 588, 184, BLUE, flow=True)
    c.badge(6, 610, 160)
    c.note(588, 268, "force-field terms repair", size=12)
    c.note(588, 284, "angles and torsions", size=12)
