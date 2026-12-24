"""Alpha- and beta-tier methods."""

from __future__ import annotations

import math

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, TEAL, VIOLET, WARM, Canvas, figure, project)

GAMMA_H, GAMMA_O = 0.8203, 1.0898  # Å⁻¹, crates/ff/src/forcefield/reaxff/eem.rs
MINUS = lambda s: s.replace("-", "−")


@figure("alpha-dft", 280)
def dft(c: Canvas):
    d = DATA["alpha-dft"]
    c.panel(16, 6, 262, 268, "Becke grid round each atom", 3)
    O, H = (146, 116), ((90, 176), (202, 176))
    cells = ((O, BLUE, 7), (H[0], TEAL, 5), (H[1], VIOLET, 5))
    for k, (p, col, shells) in enumerate(cells):
        for s in range(1, shells + 1):
            r = 5 + 1.25 * s * s
            n = 6 + 4 * s
            for i in range(n):
                t = 2 * math.pi * (i + 0.5 * (s % 2)) / n
                q = (p[0] + r * math.cos(t), p[1] + r * math.sin(t))
                near = min(range(3), key=lambda j: math.dist(q, cells[j][0]))
                if near == k and 24 < q[0] < 270 and 42 < q[1] < 246:
                    c.dot(*q, 1.9, col)
    c.atom(*O, "O", 9)
    for p in H:
        c.atom(*p, "H", 7, label="")
    c.note(147, 264, f"{d['n_grid_points']:,} points for water".replace(",", " "))
    c.panel(290, 6, 226, 268, "SCF loop", 4)
    box = ((403, 66, "density ρ(r)", BLUE), (456, 142, "J + V_xc[ρ]", TEAL), (350, 142, "orbitals", VIOLET))
    for x, y, t, col in ((403, 66, "density ρ(r)", BLUE), (457, 146, "J + V_xc[ρ]", TEAL), (349, 146, "orbitals", VIOLET)):
        c.rect(x - 49, y - 17, 98, 34, fill=SOFT, stroke=col)
        c.text(x, y + 5, t, size=13, fill=col)
    c.arrow(430, 85, 448, 126, BLUE, flow=True)
    c.arrow(407, 146, 400, 146, TEAL)
    c.arrow(358, 127, 376, 86, VIOLET, flow=True)
    c.lines(403, 200, ["DIIS mixes earlier Fock matrices", f"water: {d['scf_iterations']} iterations"], anchor="middle", size=12)
    c.note(403, 252, f"{d['n_basis']} basis functions (minimal)", size=12)
    c.panel(528, 6, 176, 268, "PBE, water (Ha)", 5)
    for k, (t, v, col) in enumerate((("Coulomb", d["coulomb_energy"], TEAL), ("XC", d["xc_energy"], WARM), ("total", d["total_energy_hartree"], INK))):
        c.note(544, 72 + 46 * k, t, anchor="start", size=12.5)
        c.text(690, 72 + 46 * k, MINUS(f"{v:.3f}"), size=14, fill=col, anchor="end")
        c.line([(544, 86 + 46 * k), (690, 86 + 46 * k)], sw=0.8)
    c.lines(616, 226, ["Mulliken charge of O:", (MINUS(f"{d['mulliken_charges'][0]:.2f}"), ROSE)], anchor="middle", size=12.5)


@figure("alpha-eem", 262)
def eem(c: Canvas):
    c.panel(16, 6, 330, 250, "Augmented linear system (water)", 3)
    lab = ("O", "H", "H", "λ")
    x0, y0, s = 66, 70, 38
    for i in range(4):
        c.text(x0 + s * i + 18, y0 - 8, lab[i], size=12.5)
        c.text(x0 - 12, y0 + s * i + 23, lab[i], size=12.5)
        for j in range(4):
            edge = i == 3 or j == 3
            t = "0" if i == j == 3 else "1" if edge else "2η" if i == j else "J"
            c.rect(x0 + s * j, y0 + s * i, s - 2, s - 2, fill=WARM if edge else BLUE if i == j else TEAL, stroke="none", rx=3, opacity=0.25 if edge else 0.6 if i == j else 0.35)
            c.text(x0 + s * j + 18, y0 + s * i + 23, t, size=13)
    c.text(236, y0 + 80, "·", size=20)
    for i, t in enumerate(("q_O", "q_H", "q_H", "λ")):
        c.text(258, y0 + s * i + 23, t, size=13)
        c.text(312, y0 + s * i + 23, ("−χ_O", "−χ_H", "−χ_H", "0")[i], size=13, fill=VIOLET if i < 3 else WARM)
    c.text(284, y0 + 80, "=", size=16)
    c.note(181, 244, "the last row enforces Σ q = 0")
    c.panel(358, 6, 346, 250, "Shielded Coulomb term J", 3)
    sx, sy = c.plot(400, 58, 286, 134, (0, 5), (0, 20), "distance (Å)", "J (eV/e²)", (0, 1, 2, 3, 4, 5), (0, 10, 20))
    c.line([(sx(r), sy(14.4 / r)) for r in [0.72 + 0.05 * i for i in range(86)]], stroke=MUTED, dash="5 4")
    c.draw([(sx(r), sy(14.4 / (r ** 3 + (GAMMA_O * GAMMA_H) ** -1.5) ** (1 / 3))) for r in [0.05 * i for i in range(101)]], TEAL)
    c.text(sx(1.12), sy(17), "14.4 / r", size=12.5, fill=MUTED, anchor="start")
    c.text(sx(2.1), sy(9.4), "14.4 / (r³ + γ⁻³)^⅓", size=12.5, fill=TEAL, anchor="start")
    c.note(543, 246, f"γ = {(GAMMA_O * GAMMA_H) ** 0.5:.2f} Å⁻¹ for O–H; J stays finite at r = 0", size=12)


@figure("alpha-mlff", 284)
def mlff(c: Canvas):
    v = DATA["alpha-mlff"]["aevs"]
    c.panel(16, 6, 190, 272, "Neighbour atoms", 2)
    O = (111, 138)
    for r, col, t in ((82, BLUE, "5.2 Å"), (55, VIOLET, "3.5 Å")):
        c.dot(*O, r, col, opacity=0.1)
        c.dot(*O, r, "none", stroke=col, sw=1.4)
    N = [(148, 112), (84, 104), (90, 184), (166, 168), (52, 148)]
    for p in N:
        c.line([O, p], sw=1.2)
        c.dot(*p, 6, "#94a3b8")
    c.path("M126,127 A18,18 0 0 0 99,123", stroke=WARM, sw=2)
    c.text(112, 112, "θ", size=13, fill=WARM)
    c.dot(*O, 10, ROSE, cls="sf-pulse")
    c.lines(111, 244, [("5.2 Å: radial terms", BLUE), ("3.5 Å: angular terms", VIOLET)], anchor="middle", size=12)
    c.panel(218, 6, 226, 272, "Radial functions × f_c", 2)
    fc = lambda r: 0.5 * (1 + math.cos(math.pi * r / 5.2)) if r < 5.2 else 0
    sx, sy = c.plot(242, 52, 186, 74, (0, 5.4), (0, 1.02), "r (Å)", "", (0, 2, 4))
    for i in range(16):
        s = 0.9 + 0.25 * i
        c.line([(sx(r), sy(math.exp(-16 * (r - s) ** 2) * fc(r))) for r in [s - 0.55 + 0.05 * k for k in range(23)] if 0 <= r <= 5.4], stroke=BLUE, sw=1.4, opacity=0.8)
    c.line([(sx(r), sy(fc(r))) for r in [0.1 * k for k in range(54)]], stroke=WARM, dash="4 3")
    for q, (row, t) in enumerate(((v[0], "O"), (v[1], "H"))):
        y = 186 + 34 * q
        c.text(230, y + 16, t, size=12.5)
        top = max(row)
        for i, a in enumerate(row):
            c.rect(242 + 5.9 * i, y, 5, 22, fill=SOFT, stroke="none", rx=0)
            c.rect(242 + 5.9 * i, y, 5, 22, fill=BLUE if i < 16 else VIOLET, stroke="none", rx=0, opacity=round((a / top) ** 0.4, 3) if a > 1e-6 else 0)
    c.note(331, 268, "32 values per atom of water")
    c.panel(456, 6, 248, 272, "Network of each element", 3)
    L = [(490, 5), (536, 4), (582, 3), (624, 1)]
    P = [[(x, 118 + (i - (n - 1) / 2) * 24) for i in range(n)] for x, n in L]
    for a, b in zip(P, P[1:]):
        for p in a:
            for q in b:
                c.line([p, q], sw=0.7)
    for k, col in enumerate(P):
        for p in col:
            c.dot(*p, 6, (BLUE, TEAL, TEAL, ROSE)[k])
    c.text(664, 122, "E_i", size=14, fill=ROSE)
    c.text(580, 206, "E = Σ E_i", size=14)
    c.badge(4, 484, 238)
    c.lines(500, 236, ["F = −(E(+h) − E(−h)) / 2h", "you supply the weights"], size=12)


@figure("eri-boys", 280)
def eri(c: Canvas):
    d = DATA["eri-boys"]
    c.panel(16, 6, 216, 268, "Boys function", 2)
    sx, sy = c.plot(48, 58, 168, 158, (0, 15), (0, 1), "T", "F_n(T)", (0, 5, 10, 15), (0, 0.5, 1), fy=lambda v: f"{v:g}")
    for n, col in enumerate((BLUE, TEAL, VIOLET)):
        c.draw([(sx(x), sy(y)) for x, y in zip(d["x"], d["f"][n])], col, 2.2)
    c.text(sx(3.2), sy(0.56), "F₀, used for (ss|ss)", size=12, fill=BLUE, anchor="start")
    c.text(sx(4.2), sy(0.17), "F₁, F₂", size=12, fill=VIOLET, anchor="start")
    c.panel(244, 6, 210, 268, "Two charge clouds", 3)
    for x, col, a, b in ((300, BLUE, "a", "b"), (398, VIOLET, "c", "d")):
        for r, o in ((38, .12), (26, .2), (14, .35)):
            c.dot(x, 126, r, col, opacity=o)
        c.text(x, 131, f"{a}{b}", size=13)
    c.line([(312, 126), (386, 126)], stroke=WARM, dash="4 3")
    c.text(349, 116, "PQ", size=12.5, fill=WARM)
    c.lines(349, 200, ["T = pq/(p + q) · |PQ|²", "each pair product is one", "Gaussian of exponent p"], anchor="middle", size=12)
    c.badge(1, 266, 62)
    c.note(282, 66, "ShellPairData: p, P, K", anchor="start", size=12)
    c.panel(466, 6, 238, 268, "Integrals to skip", 4)
    R = d["R"]
    sx, sy = c.plot(512, 58, 176, 158, (0, 6), (1e-12, 100), "a–b separation (Bohr)", "", (0, 2, 4, 6), (1e-12, 1e-6, 1), logy=True, fy=lambda v: {1e-12: "10⁻¹²", 1e-6: "10⁻⁶", 1: "1"}[v])
    c.draw([(sx(r), sy(max(1e-12, v * v))) for r, v in zip(R, d["q"])], ROSE, 2.2)
    for r, v in zip(R, d["eri"]):
        if v >= 1e-12:
            c.dot(sx(r), sy(v), 3, INK)
    c.line([(512, sy(1e-10)), (688, sy(1e-10))], stroke=WARM, dash="5 4")
    c.text(518, sy(1e-10) - 6, "cut-off", size=12, fill=WARM, anchor="start")
    c.text(sx(2.5), sy(3), "Q_ab · Q_cd", size=12.5, fill=ROSE, anchor="start")


@figure("cga-dihedral", 262)
def cga(c: Canvas):
    c.panel(16, 6, 420, 250, "The subtree turns about the bond A → B", 3)
    A, B = (150, 172), (262, 140)
    ux, uy = 112 / math.hypot(112, 32), -32 / math.hypot(112, 32)
    c.line([(A[0] - 84 * ux, A[1] - 84 * uy), (B[0] + 130 * ux, B[1] + 130 * uy)], stroke=WARM, dash="6 5")
    c.bond((92, 114), A)
    c.bond(A, B)
    cen = (B[0] + 44 * ux, B[1] + 44 * uy)
    pts = []
    for k, op in ((0, 0.35), (1, 0.6), (2, 1)):
        t = math.radians(-105 + 62 * k)
        p = (cen[0] + 20 * math.cos(t), cen[1] + 66 * math.sin(t))
        pts.append(p)
        c.line([B, p], stroke=LINE, sw=2.6, opacity=op)
        c.dot(*p, 12, TEAL, opacity=op)
    c.path(f"M{pts[0][0] + 16:.1f},{pts[0][1]:.1f} Q{cen[0] + 62:.1f},{cen[1] - 30:.1f} {pts[2][0] + 18:.1f},{pts[2][1] - 12:.1f}", stroke=VIOLET, cls="sf-flow")
    c.head(pts[2][0] + 17, pts[2][1] - 10, 2.0, VIOLET)
    c.atom(92, 114, "C", 12, label="")
    c.atom(*A, "C", 15, label="A")
    c.atom(*B, "C", 15, label="B")
    c.text(376, 118, "θ", size=16, fill=VIOLET)
    c.badge(1, 40, 226)
    c.note(56, 230, "axis fixed; only the listed atoms move", anchor="start")
    c.panel(448, 6, 256, 250, "One motor, two motions", 2)
    for k, (t, s, col) in enumerate((("T(−A)", "bring A to the origin", BLUE), ("R(θ)", "rotor about the axis", VIOLET), ("T(A)", "move back", BLUE))):
        y = 48 + 46 * k
        c.rect(464, y, 74, 32, fill=SOFT, stroke=col)
        c.text(501, y + 21, t, size=13, fill=col)
        c.note(550, y + 21, s, anchor="start", size=12)
    c.text(576, 208, "M = T(A) R T(−A)", size=13.5)
    c.text(576, 232, "P′ = M P M̃", size=13.5, fill=TEAL)


@figure("sdr-embedding", 290)
def sdr(c: Canvas):
    c.panel(16, 6, 320, 278, "Alternating projections (2 × 2 slice)", 3)
    # Slice G = [[x, y], [y, 1]]: PSD when x >= y^2; one distance fixes x + 1 - 2y = d^2.
    X = lambda x, y: (106 + x * 112, 222 - y * 118)
    reg = [(y * y, y) for y in [-0.05 + 1.45 * i / 60 for i in range(61)]]
    c.line([X(*p) for p in reg] + [X(1.96, -0.05)], stroke="none", fill=BLUE, opacity=0.14, close=True)
    c.line([X(*p) for p in reg], stroke=BLUE, sw=2.2)
    d2 = 0.12
    c.line([X(2 * y - 1 + d2, y) for y in (0.18, 1.38)], stroke=WARM, sw=2.2)
    p = (-0.62, 0.62)
    path = [p]
    for _ in range(9):
        best = min((y for y in [-0.05 + 1.45 * i / 1400 for i in range(1401)]), key=lambda y: (y * y - p[0]) ** 2 + (y - p[1]) ** 2)
        if p[0] < p[1] ** 2:
            p = (best * best, best)
            path.append(p)
        t = (p[0] - (2 * p[1] - 1 + d2)) / 5
        p = (p[0] - t, p[1] + 2 * t)
        path.append(p)
    c.line([X(*q) for q in path], stroke=ROSE, sw=1.7)
    for q in path:
        c.dot(*X(*q), 2.8, ROSE)
    c.text(*X(*path[0])[:1], X(*path[0])[1] - 10, "start", size=12, fill=ROSE)
    c.text(262, 196, "PSD cone", size=13, fill=BLUE)
    c.text(150, 72, "distances hold", size=12.5, fill=WARM, anchor="start")
    c.note(176, 270, "they meet at a matrix that satisfies both")
    r = DATA["sdr-embedding"]
    c.panel(348, 6, 356, 278, "Cyclohexane ring from 15 distances", 4)
    xyz = r["r"]["coords"]
    P = project([xyz[3 * i:3 * i + 3] for i in range(6)], 526, 140, 58, 0.15, 1.05)
    for i, j, dist in r["pairs"]:
        c.line([P[i][:2], P[j][:2]], stroke=WARM, sw=0.9, dash="3 4") if dist > 2 else c.bond(P[i], P[j])
    for q in P:
        c.atom(q[0], q[1], "C", 13)
    c.note(526, 240, "solid 1.50 Å · dashed: the other 9 distances")
    c.note(526, 262, "largest distance error 2 · 10⁻¹⁵ Å (exact input)")


@figure("riemannian-psd", 258)
def psd(c: Canvas):
    d = DATA["riemannian-psd"]
    M = lambda k: [d[k][3 * i:3 * i + 3] for i in range(3)]
    f = lambda v: MINUS(f"{v:.2f}")
    c.panel(16, 6, 190, 246, "Symmetric input", 1)
    c.heat(36, 60, 50, M("M"), color=BLUE, diverging=ROSE, vmax=1.3, fmt=f, size=12.5)
    c.note(111, 238, "not positive semidefinite")
    c.panel(218, 6, 284, 246, "Eigenvalues", 3)
    sy = lambda v: 172 - 58 * v
    c.line([(240, sy(0)), (484, sy(0))], sw=1.3)
    for x0, k, col, t in ((250, 0, BLUE, "before"), (374, 1, TEAL, "after")):
        for i, v in enumerate(d["eig"][k]):
            v = 0 if abs(v) < 1e-9 else v
            y = min(sy(v), sy(0))
            c.rect(x0 + 34 * i, y, 28, max(1.6, abs(58 * v)), fill=ROSE if v < 0 else col, stroke="none", rx=2, opacity=0.85)
            c.text(x0 + 14 + 34 * i, y - 6 if v >= 0 else sy(v) + 15, f(v) if v else "0", size=12, fill=ROSE if v < 0 or not v else INK)
        c.text(x0 + 48, 236, t, size=12.5, fill=col)
    c.panel(514, 6, 190, 246, "Nearest PSD matrix", 4)
    c.heat(534, 60, 50, M("P"), color=TEAL, diverging=ROSE, vmax=1.3, fmt=f, size=12.5)
    c.note(609, 238, f"distance {d['d']:.3f} = |−0.474|")


@figure("cpm-overview", 270)
def cpm(c: Canvas):
    d = DATA["cpm-overview"]
    c.panel(16, 6, 270, 258, "Molecule wired to an electrode", 1)
    c.rect(34, 60, 30, 142, fill="#94a3b8", stroke="none", rx=3)
    c.text(49, 220, "μ", size=16, fill=WARM)
    O = (178, 124)
    H = ((146, 172), (218, 172))
    for p in H:
        c.bond(O, p)
    for p, y in ((O, 100), (H[0], 160), (H[1], 190)):
        c.path(f"M66,{y} Q110,{y} {p[0] - 14},{p[1]}", stroke=WARM, cls="sf-flow")
    c.atom(*O, "O", 17)
    for p in H:
        c.atom(*p, "H", 13)
    c.note(150, 246, "each atom takes the charge that costs μ")
    c.panel(298, 6, 406, 258, "Water in a dielectric of 78.5: charge against μ", 4)
    lo, hi = d["mu"][0], d["mu"][-1]
    sx, sy = c.plot(342, 58, 340, 144, (lo, hi), (-2, 1), "μ (eV)", "charge (e)", (0, 2, 4, 6, 8, 10), (-2, -1, 0, 1), fx=lambda v: MINUS(str(v)), fy=lambda v: MINUS(str(v)))
    c.line([(342, sy(0)), (682, sy(0))], dash="4 4", sw=1)
    c.draw([(sx(m), sy(q)) for m, q in zip(d["mu"], d["Q"])], INK, 2.6)
    for i, col in ((0, ROSE), (1, BLUE)):
        c.line([(sx(m), sy(q[i])) for m, q in zip(d["mu"], d["q"])], stroke=col, sw=2)
    C = (d["Q"][-1] - d["Q"][0]) / (hi - lo)
    z = lo - d["Q"][0] / C
    c.dot(sx(z), sy(0), 5, WARM)
    c.text(sx(z) - 6, sy(0) - 10, f"neutral at {z:.1f}", size=12, fill=WARM, anchor="end")
    q0 = d["Q"][0] + C * (4.44 - lo)
    c.line([(sx(4.44), sy(-2)), (sx(4.44), sy(q0))], stroke=WARM, dash="3 4")
    c.line([(sx(m), sy(q)) for m, q in zip(d["mu"], d["Qmol"])], stroke=TEAL, sw=2.6)
    c.text(sx(1.9), sy(0) - 9, "molecular: neutral", size=12, fill=TEAL)
    c.dot(sx(4.44), sy(q0), 4, WARM)
    c.text(sx(4.44) + 6, sy(-1.35), "SHE, 4.44", size=12, fill=WARM, anchor="start")
    c.text(sx(4.7), sy(-1.7), f"total Q, slope C = {C:.2f} e/eV", size=12.5, anchor="start")
    c.text(sx(0.2), sy(-0.2), "one H", size=12, fill=BLUE, anchor="start")
    c.text(sx(1.2), sy(-0.85), "O", size=12, fill=ROSE)
    c.note(512, 254, "total, O and H without a gap; green: with the PM3 gap", size=12)


@figure("kpm-density", 282)
def kpm(c: Canvas):
    d = DATA["kpm-density"]
    c.panel(16, 6, 330, 270, "Occupation step from Chebyshev terms", 3)
    sx, sy = c.plot(54, 58, 274, 150, (-1, 1), (-0.12, 1.15), "scaled energy", "occupation", (-1, 0, 1), (0, 1), fx=lambda v: MINUS(str(v)))
    mu = -0.1
    th = math.acos(mu)

    def step(x, M):
        t, N = math.acos(max(-1, min(1, x))), M + 1
        s = 1 - th / math.pi
        for n in range(1, M + 1):
            g = ((N - n) * math.cos(math.pi * n / N) + math.sin(math.pi * n / N) / math.tan(math.pi / N)) / N
            s += -2 * math.sin(n * th) / (n * math.pi) * g * math.cos(n * t)
        return s
    for M, col, w in ((8, MUTED, 1.6), (25, TEAL, 1.9), (100, BLUE, 2.5)):
        c.draw([(sx(x), sy(step(x, M))) for x in [-1 + 2 * i / 200 for i in range(201)]], col, w)
    c.line([(sx(mu), 58), (sx(mu), 208)], stroke=WARM, dash="4 4")
    c.badge(2, sx(mu) + 15, 72)
    c.text(sx(mu) + 30, 76, "Fermi level", size=12, fill=WARM, anchor="start")
    for k, (t, col) in enumerate((("8 terms", MUTED), ("25", TEAL), ("100", BLUE))):
        c.text((110, 180, 226)[k], 262, t, size=12.5, fill=col)
    c.panel(358, 6, 346, 270, "Mulliken charges of water (EHT)", 4)
    base = 118
    c.line([(380, base), (686, base)], sw=1.3)
    for i, t in enumerate(("O", "H", "H")):
        x = 408 + 98 * i
        for k, (v, col) in enumerate(((d["exact"]["mulliken_charges"][i], MUTED), (d["mull"]["mulliken_charges"][i], BLUE))):
            h = 76 * v
            c.rect(x + 34 * k, base - max(h, 0), 30, abs(h), fill=col, stroke="none", rx=2, opacity=0.85)
        v = d["mull"]["mulliken_charges"][i]
        c.text(x + 32, base - 76 * v + (17 if v < 0 else -7), MINUS(f"{v:.4f}"), size=12.5)
        c.text(x + 32, 226, t, size=13)
    c.text(462, 262, "diagonalised", size=12.5, fill=MUTED)
    c.text(590, 262, "KPM, 100 terms", size=12.5, fill=BLUE)


@figure("mbh-pipeline", 268)
def mbh(c: Canvas):
    d = DATA["mbh-pipeline"]
    w = DATA["whim"]
    c.panel(16, 6, 292, 256, "Toluene: one block, nine free atoms", 2)
    P = project(w["xyz"], 156, 138, 40, 0.0, 0.0)
    R = P[1:7]
    c.line([p[:2] for p in R], stroke=BLUE, fill=BLUE, opacity=0.25, close=True)
    for b in w["bonds"]:
        c.bond(P[b[0]], P[b[1]])
    for i, p in enumerate(P):
        c.dot(p[0], p[1], 9 if w["e"][i] == 6 else 6.5, BLUE if 1 <= i <= 6 else WARM)
    c.text(38, 246, "rigid ring: 6 DOF", size=12.5, fill=BLUE, anchor="start")
    c.text(294, 246, "free: 3 DOF each", size=12.5, fill=WARM, anchor="end")
    c.panel(320, 6, 186, 256, "Projection L", 3)
    x0, y0, s = 344, 52, 3.4
    c.rect(x0, y0, 33 * s, 45 * s, fill=SOFT, stroke=LINE, rx=0)
    c.rect(x0, y0, 6 * s, 18 * s, fill=BLUE, stroke="none", rx=0, opacity=0.8)
    for k in range(27):
        c.rect(x0 + (6 + k) * s, y0 + (18 + k) * s, s, s, fill=WARM, stroke="none", rx=0)
    c.text(x0 + 33 * s / 2, y0 + 45 * s + 18, f"{d['n_dof_reduced']} columns", size=12.5)
    c.text(x0 + 33 * s + 16, y0 + 45 * s / 2, f"{d['n_dof_full']} rows", size=12.5, rotate=90)
    c.panel(518, 6, 186, 256, "Hessian to compute", 4)
    for x, n, col in ((536, d["n_dof_full"], LINE), (536, d["n_dof_reduced"], TEAL)):
        k = 3.2
        c.rect(x, 52, n * k, n * k, fill=col, stroke=col, rx=0, opacity=0.35 if col == LINE else 0.6)
    c.text(536 + 53, 108, f"{d['n_dof_reduced']}²", size=15)
    c.text(660, 208 - 14, f"{d['n_dof_full']}²", size=13, fill=MUTED)
    c.badge(5, 540, 230)
    c.note(556, 234, "then frequencies", anchor="start", size=12)
