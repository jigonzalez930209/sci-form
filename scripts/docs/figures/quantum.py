"""Wave-function methods, solvation, QM/MM and thermodynamic cycles."""

from __future__ import annotations

import math

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, TEAL, VIOLET, WARM, Canvas, ball_stick, figure)

MINUS = lambda s: s.replace("-", "−")


def level(c, x, y, w=54, color=INK, spins="", label="", side=1):
    """One orbital level with its electrons drawn as arrows."""
    c.line([(x - w / 2, y), (x + w / 2, y)], stroke=color, sw=2.4)
    for k, s in enumerate(spins):
        dx = (k - (len(spins) - 1) / 2) * 14
        col = BLUE if s == "u" else ROSE
        c.arrow(x + dx, y + (10 if s == "u" else -10), x + dx, y - (11 if s == "u" else -11), col, sw=2, head=6)
    if label:
        c.text(x + side * (w / 2 + 7), y + 4, label, size=12, anchor="start" if side > 0 else "end")


def cycle_box(c, x, y, w, label, color):
    c.rect(x, y, w, 36, fill=SOFT, stroke=color)
    c.text(x + w / 2, y + 23, label, size=14, fill=color)


@figure("configuration-interaction", 292)
def cisd(c: Canvas):
    d = DATA["configuration-interaction"]
    c.panel(16, 6, 262, 280, "Reference and excitations", 3)
    for x, nm, occ in ((62, "RHF", ("ud", "ud", "")), (148, "single", ("ud", "u", "d")), (234, "double", ("ud", "", "ud"))):
        for k, s in enumerate(occ):
            level(c, x, 214 - 56 * k, 48, spins=s)
        c.text(x, 252, nm, size=12.5)
    c.line([(24, 130), (270, 130)], dash="4 4", sw=1)
    c.note(30, 124, "virtual", anchor="start", size=11.5)
    c.arc_arrow("M172,152 Q190,128 172,108", (172, 106), -2.3, WARM, flow=False)
    c.panel(290, 6, 178, 280, "CI matrix", 4)
    x0, y0, w = 312, 66, (22, 48, 66)
    pos = [0, 22, 70]
    val = [[0.9, 0, 0.5], [0, 0.8, 0.45], [0.5, 0.45, 0.8]]
    for i in range(3):
        for j in range(3):
            zero = i + j == 1
            c.rect(x0 + pos[j], y0 + pos[i], w[j] - 2, w[i] - 2, fill=SOFT if zero else BLUE if i == j else VIOLET, stroke="none", rx=2, opacity=1 if zero else val[i][j])
    for k, t in enumerate(("0", "S", "D")):
        c.text(x0 + pos[k] + w[k] / 2, y0 - 6, t, size=12.5)
        c.text(x0 - 9, y0 + pos[k] + w[k] / 2 + 4, t, size=12.5)
    c.lines(379, 228, ["⟨RHF|H|single⟩ = 0", "(Brillouin theorem)", f"water: {d['n_csfs']} determinants"], anchor="middle", size=12)
    c.panel(480, 6, 224, 280, "States of water", 5)
    sx, sy = c.plot(522, 58, 66, 196, (0, 1), (0, 15.5), "", "ΔE (eV)", (), (0, 5, 10, 15))
    c.line([(530, sy(0)), (586, sy(0))], stroke=INK, sw=3)
    c.text(594, sy(0) - 2, "ground state", size=12, anchor="start")
    for e in d["exc"]:
        bright = e["oscillator_strength"] > 1e-4
        c.line([(530, sy(e["energy_ev"])), (586, sy(e["energy_ev"]))], stroke=WARM if bright else MUTED, sw=2.6 if bright else 1.8)
    b = d["exc"][1]
    c.arrow(558, sy(0) - 3, 558, sy(b["energy_ev"]) + 3, WARM)
    c.lines(596, sy(b["energy_ev"]) + 4, [(f"{b['energy_ev']:.2f} eV", WARM), (f"f = {b['oscillator_strength']:.4f}", WARM), "grey: f ≈ 0"], size=12)


@figure("mp2", 280)
def mp2(c: Canvas):
    d = DATA["mp2"]
    c.panel(16, 6, 262, 268, "One pair term: i, j → a, b", 3)
    Y = dict(i=214, j=176, a=112, b=74)
    for k, y in Y.items():
        c.line([(70, y), (216, y)], stroke=BLUE if k in "ij" else VIOLET, sw=2.4)
        c.text(58, y + 4, k, size=14, fill=BLUE if k in "ij" else VIOLET, anchor="end")
    c.arrow(112, 212, 112, 116, WARM, flow=True)
    c.arrow(174, 174, 174, 78, WARM, flow=True)
    c.text(218, 199, "occupied", size=11.5, fill=BLUE, anchor="start")
    c.text(218, 97, "virtual", size=11.5, fill=VIOLET, anchor="start")
    c.line([(24, 144), (270, 144)], dash="4 4", sw=1)
    c.note(147, 254, "gap ε_i + ε_j − ε_a − ε_b < 0: lowers E")
    c.panel(290, 6, 226, 268, "Quarter transforms", 2)
    for k, (t, s) in enumerate((("(μν|λσ)", "N⁴"), ("(iν|λσ)", "n_o N³"), ("(ia|λσ)", "n_o n_v N²"), ("(ia|jσ)", "n_o² n_v N"), ("(ia|jb)", "n_o² n_v²"))):
        w = (150, 128, 100, 76, 56)[k]
        y = 50 + 43 * k
        c.rect(370 - w / 2, y, w, 26, fill=SOFT, stroke=TEAL, rx=6)
        c.text(370, y + 18, t, size=12.5)
        c.note(446, y + 18, s, anchor="start", size=11.5)
        if k:
            c.arrow(370, y - 15, 370, y - 2, TEAL, head=6)
    c.panel(528, 6, 176, 268, "Water, STO-3G", 4)
    for y, t, v, col in ((86, "E(RHF)", d["hf_energy_hartree"], INK), (166, "E(RHF) + E(MP2)", d["total_energy_hartree"], BLUE)):
        c.line([(556, y), (640, y)], stroke=col, sw=3)
        c.text(556, y - 9, t, size=12, anchor="start", fill=col)
        c.text(556, y + 18, MINUS(f"{v:.4f} Ha"), size=12.5, anchor="start")
    c.arrow(664, 88, 664, 164, WARM)
    c.lines(616, 218, [(MINUS(f"{d['correlation_energy_kcal_mol']:.1f} kcal/mol"), WARM), "of correlation"], anchor="middle")


@figure("hybrid-dft", 270)
def pbe0(c: Canvas):
    d = DATA["hybrid-dft"]
    c.panel(16, 6, 300, 258, "What PBE0 replaces", 3)
    for y, t, parts in ((74, "PBE", ((1, TEAL, "PBE exchange 100 %"),)), (142, "PBE0", ((0.25, WARM, "HF 25 %"), (0.75, TEAL, "PBE exchange 75 %")))):
        c.text(34, y - 8, t, size=13, anchor="start")
        x = 34
        for f, col, lab in parts:
            c.rect(x, y, 200 * f - 2, 34, fill=col, stroke="none", rx=4, opacity=0.8)
            c.text(x + 100 * f - 1, y + 21, lab if f > 0.3 else "25 %", size=12, fill="#fff")
            x += 200 * f
        c.rect(238, y, 60, 34, fill=VIOLET, stroke="none", rx=4, opacity=0.8)
        c.text(268, y + 21, "PBE corr.", size=11, fill="#fff")
    c.text(34, 196, "exact exchange, from K", size=12, fill=WARM, anchor="start")
    c.lines(34, 226, ["semilocal exchange is scaled by 1 − a on the", "grid, so nothing is counted twice"], size=12)
    c.panel(328, 6, 376, 258, "Orbital energies of water (Kohn–Sham, STO-3G)", 4)
    lo, hi = -28, 15
    sx, sy = c.plot(374, 56, 316, 176, (0, 1), (lo, hi), "", "ε (eV)", (), (-20, -10, 0, 10), fy=lambda v: MINUS(str(v)))
    for x, k, g in ((440, "pbe", d["pbe"]["gap"]), (600, "pbe0", d["pbe0"]["gap"])):
        e = d[k]["orbital_energies_ev"]
        for i, v in enumerate(e):
            if v > lo:
                c.line([(x - 34, sy(v)), (x + 34, sy(v))], stroke=BLUE if i < 5 else ROSE, sw=2.6)
        c.arrow(x + 12, sy(e[4]), x + 12, sy(e[5]) + 2, WARM, head=6)
        c.text(x + 40, sy((e[4] + e[5]) / 2) + 4, f"{g:.1f} eV", size=12.5, fill=WARM, anchor="start")
        c.text(x, 250, k.upper(), size=13)
    for i in range(1, 7):
        a, b = d["pbe"]["orbital_energies_ev"][i], d["pbe0"]["orbital_energies_ev"][i]
        c.line([(474, sy(a)), (566, sy(b))], dash="3 4", sw=1)


@figure("open-shell-hf", 296)
def open_shell(c: Canvas):
    d = DATA["open-shell-hf"]
    u, r = d["uhf"], d["rohf"]
    c.panel(16, 6, 420, 284, "Valence orbitals of the CH₃ radical", 1)
    sx, sy = c.plot(70, 56, 350, 196, (0, 1), (-1.0, 0.8), "", "ε (Ha)", (), (-0.8, -0.4, 0, 0.4, 0.8), fy=lambda v: MINUS(f"{v:g}"))
    for x, e, n, s, t, col in ((140, u["alpha_orbital_energies"], 5, "u", "UHF α", BLUE), (240, u["beta_orbital_energies"], 4, "d", "UHF β", ROSE), (360, r["alpha_orbital_energies"], 5, "", "ROHF", TEAL)):
        seen = []
        for i, v in enumerate(e):
            if not -1 < v < 0.8:
                continue
            k = sum(abs(v - q) < 1e-3 for q in seen)
            pair = sum(abs(v - q) < 1e-3 for q in e) > 1
            seen.append(v)
            X = x + (0 if not pair else -20 + 40 * k)
            spin = s if i < n else ""
            if t == "ROHF":
                spin = "ud" if i < 4 else "u" if i == 4 else ""
            level(c, X, sy(v), 34, spins=spin, color=col if i < 5 else MUTED)
        c.text(x, 274, t, size=13, fill=col)
    a, b = u["alpha_orbital_energies"][4], u["beta_orbital_energies"][4]
    c.line([(160, sy(a)), (220, sy(b))], stroke=WARM, dash="4 4")
    c.text(182, sy(0.12), "SOMO", size=12, fill=WARM, anchor="end")
    c.panel(448, 6, 256, 134, "Spin expectation ⟨S²⟩", 3)
    for y, nm, v, col in ((62, "exact", 0.75, MUTED), (88, "UHF", u["s2_expectation"], BLUE), (114, "ROHF", r["s2_expectation"], TEAL)):
        c.text(498, y + 4, nm, size=12.5, anchor="end", fill=col)
        w = 40 + (v - 0.75) * 5000
        c.rect(506, y - 8, w, 16, fill=col, stroke="none", rx=3, opacity=0.8)
        c.text(512 + w, y + 4, f"{v:.4f}", size=12.5, anchor="start")
    c.panel(448, 150, 256, 140, "ROHF shares the orbitals", 4)
    c.lines(466, 196, [(MINUS(f"UHF    {u['total_energy']:.4f} Ha"), BLUE), (MINUS(f"ROHF  {r['total_energy']:.4f} Ha"), TEAL)], size=13, lh=22)
    c.lines(466, 246, ["ROHF lies slightly higher and has", "no spin contamination"], size=12)


@figure("uhf-scf", 250)
def uhf_loop(c: Canvas):
    c.panel(16, 6, 688, 238)
    for y, s, col in ((76, "α", BLUE), (172, "β", ROSE)):
        for x, w, t in ((150, 104, f"P^{s}"), (322, 104, f"F^{s} = H + J − K^{s}"), (516, 150, f"F^{s} C = S C ε")):
            w = {150: 92, 322: 150, 516: 134}[x]
            c.rect(x, y - 20, w, 40, fill=SOFT, stroke=col)
            c.text(x + w / 2, y + 5, t, size=13, fill=col)
        c.arrow(472, y, 514, y, col, flow=True)
    c.badge(2, 150, 56)
    c.badge(3, 322, 56)
    c.badge(4, 516, 56)
    for y, col in ((76, BLUE), (172, ROSE)):
        for y2 in (76, 172):
            c.arrow(243, y, 320, y2 + (0 if y == y2 else 9 if y2 < y else -9), col, sw=1.8, dash=None if y == y2 else "5 4")
    c.note(330, 128, "J uses P^α + P^β", size=12, anchor="start")
    c.path("M650,76 H672 V214 H196 V194", stroke=LINE, cls="sf-flow")
    c.path("M650,172 H672", stroke=LINE)
    c.head(196, 193, -math.pi / 2, LINE)
    c.badge(5, 430, 214)
    c.note(446, 206, "new densities, until ΔE and ΔP are small", anchor="start", size=11.5)
    c.badge(1, 44, 124)
    c.lines(62, 116, ["geometry,", "charge,", "multiplicity"], size=12, lh=16)


@figure("wiberg-mayer", 262)
def bond_orders(c: Canvas):
    d = DATA["wiberg-mayer"]
    c.panel(16, 6, 226, 250, "Blocks of the atom pair A–B", 3)
    x0, y0, s = 62, 62, 18
    for i in range(8):
        for j in range(8):
            A, B = i < 4, j < 4
            hit = A != B
            c.rect(x0 + s * j, y0 + s * i, s - 1.5, s - 1.5, fill=VIOLET if hit else SOFT, stroke="none", rx=2, opacity=(0.35 + 0.5 * ((i * 3 + j * 5) % 7) / 7) if hit else 1)
    for k, t in enumerate("AB"):
        c.text(x0 + 36 + 72 * k, 54, t, size=13.5)
        c.text(50, y0 + 40 + 72 * k, t, size=13.5)
    c.lines(129, 226, ["Mayer Σ (PS)_μν (PS)_νμ", "Wiberg Σ |P_μν|², Löwdin basis"], anchor="middle", size=12)
    c.panel(254, 6, 450, 250, "Bond orders computed with EHT", 4)
    sx, sy = c.plot(292, 52, 392, 152, (0, 1), (0, 3.2), "", "", (), (0, 1, 2, 3))
    for k, (m, t) in enumerate((("CC", "C–C, ethane"), ("C=C", "C=C, ethene"), ("C#C", "C≡C, ethyne"), ("C=O", "C=O, methanal"))):
        X = 341 + 98 * k
        for q, (key, col) in enumerate((("wiberg", BLUE), ("mayer", VIOLET))):
            v = d[m][key][0]
            c.rect(X - 32 + 33 * q, sy(v), 30, 204 - sy(v), fill=col, stroke="none", rx=3, opacity=0.85)
            c.text(X - 17 + 33 * q, sy(v) - 5, f"{v:.2f}", size=11.5, fill=col)
        c.text(X, 222, t, size=11.5)
    c.text(430, 246, "Wiberg", fill=BLUE, size=12.5)
    c.text(520, 246, "Mayer", fill=VIOLET, size=12.5)


@figure("eht-gradient", 268)
def eht_gradient(c: Canvas):
    d = DATA["eht-gradient"]
    E = [x["energy"] for x in d["E"]]
    c.panel(16, 6, 336, 256, "Symmetric O–H stretch of water", 1)
    lo, hi = min(E), max(E)
    sx, sy = c.plot(62, 56, 274, 154, (0.8, 1.5), (lo - 5, hi + 5), "O–H distance (Å)", "E (eV)", (0.8, 1.0, 1.2, 1.4), (), fx=str)
    pts = [(sx(r), sy(e)) for r, e in zip(d["R"], E)]
    c.draw(pts, BLUE)
    k = 12
    for q, col in ((k - 5, WARM), (k + 5, WARM), (k, INK)):
        c.dot(*pts[q], 5, col)
    a, b = pts[k - 5], pts[k + 5]
    m = (b[1] - a[1]) / (b[0] - a[0])
    c.line([(a[0] - 26, a[1] - 26 * m), (b[0] + 26, b[1] + 26 * m)], stroke=WARM, dash="5 4")
    c.text(a[0] + 10, a[1] - 6, "−h", size=12.5, fill=WARM, anchor="start")
    c.text(b[0] + 9, b[1] - 6, "+h", size=12.5, fill=WARM, anchor="start")
    c.badge(3, 214, 82)
    c.text(230, 87, "slope of the chord", size=12, fill=WARM, anchor="start")
    c.panel(364, 6, 340, 256, "One vector per atom (0.8 Å)", 2)
    from math import cos, sin
    A, r = d["a"], 88
    O = (534, 104)
    H = [(O[0] + r * sin(A), O[1] + r * cos(A)), (O[0] - r * sin(A), O[1] + r * cos(A))]
    for p in H:
        c.bond(O, p)
    g = d["grad"]["gradients"]
    for p, v, rad in zip([O] + H, g, (15, 11, 11)):          # y points down on screen, as the H atoms do in d
        n = math.hypot(v[0], v[1])
        ux, uy = -v[0] / n, -v[1] / n
        c.arrow(p[0] + ux * (rad + 2), p[1] + uy * (rad + 2), p[0] + ux * (rad + 38), p[1] + uy * (rad + 38), TEAL, sw=2.6)
    c.atom(*O, "O", 15)
    for p in H:
        c.atom(*p, "H", 11)
    c.note(534, 236, "arrows: −gradient, 6N energies for N atoms")


@figure("implicit-solvation", 296)
def solvation(c: Canvas):
    d = DATA["implicit-solvation"]
    gb = d["gb"]
    geo = DATA["getaway"]
    c.panel(16, 6, 254, 284, "Cavity in a dielectric", 3)
    from .kit import project
    P = project(geo["xyz"], 143, 144, 40, 0.3, 0.3)
    c.rect(28, 42, 230, 206, fill=BLUE, stroke="none", opacity=0.12)
    for p, R in zip(P, gb["born_radii"]):
        c.dot(p[0], p[1], 40 * R * 0.62 + 10, "var(--sf-card)")
    ball_stick(c, geo["e"], geo["xyz"], geo["bonds"], 143, 144, 40, 0.3, 0.3, r=11)
    c.text(40, 62, "ε = 78.5", size=12.5, fill=BLUE, anchor="start")
    c.note(143, 272, "R_i: how deeply atom i is buried")
    c.panel(282, 6, 204, 284, "Still kernel", 4)
    sx, sy = c.plot(318, 60, 152, 150, (0, 8), (0, 0.72), "r_ij (Å)", "1 / f  (R = 1.5 Å)", (0, 4, 8), (0, 0.3, 0.6))
    R2 = 2.25
    c.line([(sx(r), sy(1 / r)) for r in [1.45 + 0.1 * i for i in range(66)]], stroke=MUTED, dash="4 4")
    c.draw([(sx(r), sy(1 / math.sqrt(r * r + R2 * math.exp(-r * r / (4 * R2))))) for r in [0.1 * i for i in range(81)]], VIOLET)
    c.text(sx(3.0), sy(0.52), "1 / r", size=12, fill=MUTED, anchor="start")
    c.lines(384, 262, ["r → 0: Born self-energy, 1/R_i", "r large: plain Coulomb"], anchor="middle", size=11.5)
    c.panel(498, 6, 206, 284, "Ethanol in water", 4)
    vals = [("non-polar", gb["nonpolar_energy_kcal_mol"], TEAL), ("GB", gb["electrostatic_energy_kcal_mol"], VIOLET), ("total", gb["total_energy_kcal_mol"], INK)]
    sy = lambda v: 66 - v * 24
    c.line([(516, 66), (690, 66)], sw=1.4)
    top = 0
    for k, (t, v, col) in enumerate(vals):
        x = 522 + 58 * k
        a, b = (top, top + v) if k < 2 else (0, v)
        c.rect(x, sy(a), 44, sy(b) - sy(a), fill=col, stroke="none", rx=3, opacity=0.8)
        c.text(x + 22, sy(b) + 17, MINUS(f"{v:.2f}"), size=12.5, fill=col)
        c.note(x + 22, 58, t, size=11.5)
        top += v
    c.note(601, 272, "kcal/mol")


@figure("qmmm", 274)
def qmmm(c: Canvas):
    d = DATA["qmmm"]
    s, r = d["sys"], d["r"]
    c.panel(16, 6, 420, 262, "Water (QM) next to a point-charge water (MM)", 1)
    m = lambda p: (122 + 62 * p[0], 160 - 62 * p[1])
    Q, M = [m(p) for p in s["qm_positions"]], [m(p) for p in s["mm_positions"]]
    c.dot(134, 138, 82, BLUE, opacity=0.13)
    c.dot(134, 138, 82, "none", stroke=BLUE, sw=1.6)
    for a in Q:
        for b in M:
            c.line([a, b], stroke=WARM, sw=1, dash="3 4", opacity=0.8)
    for p, q in ((Q[0], Q[1]), (Q[0], Q[2])):
        c.bond(p, q)
    for p, z, q in zip(Q, s["qm_elements"], r["qm_charges"]):
        c.atom(*p, "O" if z == 8 else "H", 16 if z == 8 else 12)
    for p, z, q in zip(M, s["mm_elements"], s["mm_charges"]):
        c.dot(*p, 15 if z == 8 else 11, "none", stroke=ROSE if q < 0 else TEAL, sw=2)
        c.text(p[0], p[1] + 5, "−" if q < 0 else "+", size=16, fill=ROSE if q < 0 else TEAL)
    for p, q, dx, dy, an in ((Q[0], r["qm_charges"][0], 0, 34, "middle"), (Q[1], r["qm_charges"][1], 4, -18, "middle"), (M[0], s["mm_charges"][0], -4, 34, "middle"), (M[1], s["mm_charges"][1], 16, 4, "start")):
        c.text(p[0] + dx, p[1] + dy, MINUS(f"{q:+.2f}"), size=12, anchor=an)
    c.badge(2, 66, 242)
    c.note(82, 246, "QM charges: Mulliken, SCF in vacuum", anchor="start")
    c.panel(448, 6, 256, 262, "Energy terms (kcal/mol)", 4)
    for k, (t, v, col, note) in enumerate((("E_QM", r["qm_energy_kcal_mol"], BLUE, "unchanged by the MM part"), ("E_QM–MM", r["qm_mm_energy_kcal_mol"], WARM, "orange lines: k_C q_i q_m / r"), ("E_MM–MM", r["mm_mm_energy_kcal_mol"], ROSE, "among the point charges"))):
        y = 74 + 62 * k
        c.text(466, y, t, size=13.5, fill=col, anchor="start")
        c.text(690, y, MINUS(f"{v:,.1f}").replace(",", " "), size=13.5, anchor="end")
        c.note(466, y + 18, note, anchor="start", size=12)
        c.line([(462, y + 30), (690, y + 30)], sw=0.8)
    c.note(576, 252, "MM charges do not polarise the QM part", size=11.5)


def cycle(c, x, w, left, right, dg_g, dg_l, col, solv=True):
    cycle_box(c, x + 16, 58, 100, left + " (g)", col)
    cycle_box(c, x + w - 116, 58, 100, right + " (g)", col)
    cycle_box(c, x + 16, 168, 100, left + " (aq)", col)
    cycle_box(c, x + w - 116, 168, 100, right + " (aq)", col)
    c.arrow(x + 120, 76, x + w - 120, 76, col, flow=True)
    c.arrow(x + 120, 186, x + w - 120, 186, col, flow=True)
    c.arrow(x + 66, 98, x + 66, 165, TEAL)
    c.arrow(x + w - 66, 98, x + w - 66, 165, TEAL)
    c.text(x + w / 2, 68, dg_g, size=12.5, fill=col)
    c.text(x + w / 2, 208, dg_l, size=12.5, fill=col)


@figure("redox-pka", 266)
def redox_pka(c: Canvas):
    d = DATA["redox-pka"]
    c.panel(16, 6, 436, 254, "Thermodynamic cycle for an acid", 4)
    cycle(c, 16, 436, "HA", "A⁻", "SCF energies", "ΔG_dep", BLUE)
    c.badge(2, 234, 92)
    c.badge(3, 110, 132)
    c.text(126, 136, "ALPB ΔG_solv(HA)", size=12, fill=TEAL, anchor="start")
    c.text(358, 152, "ΔG_solv(A⁻)", size=12, fill=TEAL, anchor="end")
    c.note(234, 240, "plus the proton: G(H⁺, aq) = −265.9 kcal/mol")
    c.panel(464, 6, 240, 254, "Read off the result", 4)
    c.text(584, 74, "pKa = ΔG_dep / (RT ln 10)", size=13)
    c.note(584, 94, "1.36 kcal/mol = 1 pKa unit")
    c.line([(480, 112), (688, 112)], sw=0.9)
    c.lines(480, 138, [("formic acid against acetic acid", INK), f"ΔG  {d['delta_g_kcal_mol']:.1f} and {d['reference']['delta_g_kcal_mol']:.1f} kcal/mol"], size=12.5, lh=20)
    c.text(480, 190, f"pKa = {d['pka']:.2f}", size=17, fill=BLUE, anchor="start")
    c.note(590, 190, "(measured 3.75)", anchor="start", size=12)
    c.lines(480, 222, ["the couple Ox / Red uses the same", "cycle: E = −ΔG / (nF)"], size=12)


@figure("relative-pka", 270)
def relative_pka(c: Canvas):
    d = DATA["redox-pka"]
    R = d["reference"]
    scale = 1.364
    c.panel(16, 6, 336, 258, "Two deprotonations, same method", 1)
    sy = lambda g: 226 - (g - 126) * 17
    for x, nm, base, g, col, n in ((56, "HCOOH", "HCOO⁻", d["delta_g_kcal_mol"], BLUE, 1), (206, "CH₃COOH", "CH₃COO⁻", R["delta_g_kcal_mol"], TEAL, 2)):
        c.line([(x, 226), (x + 100, 226)], stroke=INK, sw=2.6)
        c.line([(x, sy(g)), (x + 100, sy(g))], stroke=col, sw=2.8)
        c.arrow(x + 50, 222, x + 50, sy(g) + 3, col)
        c.text(x + 50, 246, nm, size=12.5)
        c.text(x + 50, sy(g) - 9, base + " + H⁺", size=12.5, fill=col)
        c.text(x + 58, 190, f"{g:.1f}", size=12.5, fill=col, anchor="start")
        c.badge(n, x + 28, 186)
    c.panel(364, 6, 340, 258, "Only the difference enters", 3)
    y = 132
    sx = lambda p: 392 + (p - 0) * 48
    c.line([(392, y), (680, y)], sw=1.8)
    for p in range(0, 7):
        c.line([(sx(p), y - 4), (sx(p), y + 4)], sw=1.2)
        c.note(sx(p), y + 20, str(p))
    c.dot(sx(R["pka"]), y, 7, TEAL)
    c.dot(sx(d["pka"]), y, 7, BLUE)
    c.text(sx(R["pka"]), y - 40, "reference", size=12.5, fill=TEAL)
    c.text(sx(R["pka"]), y - 24, "4.76", size=12.5, fill=TEAL)
    c.text(sx(d["pka"]), y - 24, f"{d['pka']:.2f}", size=12.5, fill=BLUE)
    c.path(f"M{sx(R['pka']):.1f},{y + 28} Q{sx(3):.1f},{y + 58} {sx(d['pka']) + 4:.1f},{y + 30}", stroke=WARM, cls="sf-flow")
    c.head(sx(d["pka"]) + 2, y + 28, -2.5, WARM)
    c.text(sx(3), y + 66, MINUS(f"ΔΔG / 1.364 = {(d['delta_g_kcal_mol'] - R['delta_g_kcal_mol']) / scale:.2f}"), size=12.5, fill=WARM)
    c.lines(534, 230, ["the proton term and most of the method", "error are the same on both sides and cancel"], anchor="middle", size=12)


@figure("relative-redox", 270)
def relative_redox(c: Canvas):
    d = DATA["relative-redox"]
    R = d["reference"]
    c.panel(16, 6, 336, 258, "Two reductions, n = 2", 1)
    sy = lambda g: 226 - (g - 40) * 1.55
    for x, nm, red, g, col, n in ((44, "benzoquinone", "dianion", d["delta_g_kcal_mol"], BLUE, 1), (204, "methylquinone", "dianion", R["delta_g_kcal_mol"], TEAL, 2)):
        c.line([(x, 226), (x + 112, 226)], stroke=INK, sw=2.6)
        c.line([(x, sy(g)), (x + 112, sy(g))], stroke=col, sw=2.8)
        c.arrow(x + 56, 222, x + 56, sy(g) + 3, col)
        c.text(x + 56, 246, nm, size=12.5)
        c.text(x + 56, sy(g) - 9, red, size=12.5, fill=col)
        c.text(x + 64, 196, f"{g:.1f}", size=12.5, fill=col, anchor="start")
        c.badge(n, x + 32, 192)
    c.note(120, 60, "ΔG in kcal/mol", size=11.5)
    c.panel(364, 6, 340, 258, "Shift on the potential scale", 3)
    y, sx = 132, lambda v: 420 + v * 190
    c.line([(392, y), (684, y)], sw=1.8)
    for v in (0, 0.5, 1.0):
        c.line([(sx(v), y - 4), (sx(v), y + 4)], sw=1.2)
        c.note(sx(v), y + 20, f"{v:g} V")
    c.dot(sx(0), y, 7, TEAL)
    c.dot(sx(d["potential_vs_reference_v"]), y, 7, BLUE)
    c.text(sx(0), y - 38, "E_ref", size=13, fill=TEAL)
    c.text(sx(0), y - 22, "0.00", size=12.5, fill=TEAL)
    c.text(sx(d["potential_vs_reference_v"]), y - 22, f"{d['potential_vs_reference_v']:.2f}", size=12.5, fill=BLUE)
    c.arrow(sx(0) + 12, y - 14, sx(d["potential_vs_reference_v"]) - 12, y - 14, WARM, flow=True)
    c.text(534, 188, "−ΔΔG / (nF), F = 23.06 kcal/(mol·V)", size=12.5, fill=WARM)
    c.lines(534, 222, ["the electron scale cancels; protons are", "not included: this is E for Ox + 2 e⁻ → Red²⁻"], anchor="middle", size=12)
