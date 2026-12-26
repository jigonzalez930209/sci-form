"""Spectroscopies: EPR, fluorescence, IR assignment, NMR, Raman, VCD, XPS."""

from __future__ import annotations

import math

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, TEAL, VIOLET, WARM, Canvas, figure)

MINUS = lambda s: s.replace("-", "−")


@figure("epr", 268)
def epr(c: Canvas):
    d = DATA["epr"]
    c.panel(16, 6, 214, 256, "Spin density of CH₃", 2)
    O = (123, 142)
    H = [(O[0] + 68 * math.cos(a), O[1] + 68 * math.sin(a)) for a in (-math.pi / 2, math.pi / 6, 5 * math.pi / 6)]
    c.dot(*O, 40, BLUE, opacity=0.35)
    for p in H:
        c.bond(O, p)
        c.dot(*p, 20, ROSE, opacity=0.4)
    c.atom(*O, "C", 13)
    for p in H:
        c.atom(*p, "H", 9)
    c.text(38, 222, "ρ > 0: excess α", size=12, fill=BLUE, anchor="start")
    c.text(38, 242, "ρ < 0: excess β at H", size=12, fill=ROSE, anchor="start")
    c.panel(242, 6, 220, 256, "Fermi-contact coupling", 3)
    vals = [("H atom", d["H"]["entries"][0]["a_iso_mhz"], INK), ("C, CH₃", d["CH3"]["entries"][0]["a_iso_mhz"], BLUE), ("H, CH₃", d["CH3"]["entries"][1]["a_iso_mhz"], ROSE)]
    y0, k = 208, 0.09
    c.line([(258, y0), (446, y0)], sw=1.4)
    for i, (t, v, col) in enumerate(vals):
        x = 268 + 60 * i
        c.rect(x, y0 - max(0, v * k), 40, abs(v * k), fill=col, stroke="none", rx=3, opacity=0.85)
        c.text(x + 20, y0 - v * k - 7 if v > 0 else y0 - 7, MINUS(f"{v:.1f}"), size=12, fill=col)
        c.text(x + 20, 240, t, size=12)
    c.note(400, 66, "A_iso, MHz", size=12)
    c.panel(474, 6, 230, 256, "What it looks like", 4)
    c.line([(490, 176), (690, 176)], sw=1)
    pts = []
    for i in range(241):
        x = -3 + 6 * i / 240
        pts.append((490 + 200 * i / 240, 142 - 230 * sum(w * -(x - q) * math.exp(-((x - q) / 0.13) ** 2) for q, w in ((-1.5, 1), (-0.5, 3), (0.5, 3), (1.5, 1)))))
    c.draw(pts, VIOLET, 1.9)
    c.arrow(573, 196, 557, 196, WARM, head=5)
    c.arrow(557, 196, 573, 196, WARM, head=5) if abs(573 - 557) > 20 else c.arrow(560, 196, 574, 196, WARM, head=5)
    c.text(566, 214, "|A_iso|", size=12, fill=WARM)
    c.note(589, 234, "three equal H: 1 : 3 : 3 : 1", size=12)
    c.note(589, 250, "(sketch; not an output)", size=11.5)


@figure("fluorescence", 286)
def fluorescence(c: Canvas):
    d = DATA["fluorescence"]
    c.panel(16, 6, 296, 274, "Vertical singlets of methanal", 2)
    sx, sy = c.plot(58, 56, 90, 200, (0, 1), (0, 12.5), "", "E (eV)", (), (0, 4, 8, 12))
    X = (70, 170)
    c.line([(X[0], sy(0)), (X[1], sy(0))], stroke=INK, sw=3)
    c.text(178, sy(0) - 2, "S₀", size=12.5, anchor="start")
    em = min((e for e in d["excitations"] if e["oscillator_strength"] >= 1e-3), key=lambda e: e["energy_ev"])
    for e in d["excitations"]:
        hot = e is em
        bright = e["oscillator_strength"] >= 1e-3
        y = sy(e["energy_ev"])
        c.line([(X[0], y), (X[1], y)], stroke=WARM if hot else BLUE if bright else MUTED, sw=3 if hot else 2)
        dy = {True: -4, False: 4}[hot] + (6 if abs(e["energy_ev"] - 5.4538) < 1e-3 else 0)
        c.text(178, y + dy, f"f = {e['oscillator_strength']:.2f}" if bright else "dark, f < 10⁻³", size=12, fill=WARM if hot else BLUE if bright else MUTED, anchor="start")
    c.arrow(96, sy(0) - 3, 96, sy(em["energy_ev"]) + 4, BLUE)
    c.arrow(142, sy(em["energy_ev"]) + 3, 142, sy(0) - 4, WARM, flow=True)
    c.lines(178, 212, [("S₁ is dark, so the first", MUTED), ("bright state emits", MUTED)], size=11.5, lh=15)
    c.panel(324, 6, 380, 274, "Two different envelopes", 3)
    sx, sy = c.plot(350, 56, 336, 144, (3.6, 7.4), (0, 1.08), "photon energy (eV)", "", (4, 5, 6, 7))
    t = max(b for a, b in d["absorption"] if a < 7.4)
    for key, col, k in (("absorption", BLUE, 1 / t), ("emission", WARM, 1)):
        c.draw([(sx(a), sy(b * k)) for a, b in d[key] if 3.6 <= a <= 7.4], col, 2.2)
    c.text(sx(6.05), sy(0.72), "absorption ∝ f", size=12, fill=BLUE, anchor="start")
    c.text(sx(4.95), sy(0.72), "emission ∝ n² E³ |μ|²", size=12, fill=WARM, anchor="end") if sx(4.95) > 480 else c.lines(362, 86, [("emission", WARM), ("∝ n² E³ |μ|²", WARM)], size=12, lh=16)
    c.badge(4, 350, 260)
    c.note(366, 264, f"radiative lifetime {d['tau']:.1f} ns; no Stokes shift unless you give one", anchor="start", size=11.5)


@figure("ir-peak-assignment", 270)
def assign(c: Canvas):
    c.panel(16, 6, 688, 258, "One peak at 1715 cm⁻¹, acetone", 2)
    sx = lambda v: 60 + (v - 1660) / 120 * 600
    base = 196
    for lo, hi, t, col, ok in ((1700, 1725, "C=O, acid", TEAL, True), (1705, 1725, "C=O, ketone", BLUE, True), (1735, 1750, "C=O, ester", LINE, False)):
        m = (lo + hi) / 2
        q = lambda v: 1 - abs(v - m) / ((hi - lo) / 2 + 1)
        c.line([(sx(lo), base), (sx(lo), base - 110 * q(lo)), (sx(m), base - 110), (sx(hi), base - 110 * q(hi)), (sx(hi), base)], stroke=col, sw=2, fill=col if ok else "none", close=True, opacity=0.9 if not ok else 0.45)
    c.line([(60, base), (660, base)], sw=1.4)
    for v in range(1660, 1781, 20):
        c.line([(sx(v), base), (sx(v), base + 4)], sw=1)
        c.note(sx(v), base + 18, str(v), size=11.5)
    c.line([(sx(1715), base), (sx(1715), 62)], stroke=ROSE, sw=2.4)
    c.text(sx(1715), 54, "peak", size=12.5, fill=ROSE)
    c.dot(sx(1715), base - 110, 5, BLUE)
    c.dot(sx(1715), base - 110 * (1 - 2.5 / 13.5), 5, TEAL)
    c.text(sx(1717), 80, "ketone 1.00", size=12.5, fill=BLUE, anchor="start")
    c.text(sx(1698), base - 60, "carboxylic acid 0.81", size=12.5, fill=TEAL, anchor="end")
    c.text(sx(1753), base - 50, "ester: range", size=12, fill=MUTED, anchor="start")
    c.text(sx(1753), base - 34, "misses the peak", size=12, fill=MUTED, anchor="start")
    c.badge(4, 40, 246)
    c.note(56, 250, "height at the peak = match_quality; the largest one is the confidence (wavenumber in cm⁻¹)", anchor="start", size=12)


PT = {}
for z in range(1, 119):
    if z <= 2:
        PT[z] = (0, 0 if z == 1 else 17)
    elif z <= 18:
        r = 1 if z <= 10 else 2
        k = z - (3 if r == 1 else 11)
        PT[z] = (r, k if k < 2 else k + 10)
    elif z <= 54:
        r = 3 if z <= 36 else 4
        PT[z] = (r, z - (19 if r == 3 else 37))
    else:
        r = 5 if z <= 86 else 6
        k = z - (55 if r == 5 else 87)
        PT[z] = (r, k) if k < 2 else (r + 2.35, k) if k < 17 else (r, k - 14)
SYM = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
       "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()


@figure("nmr-all", 392)
def nmr_all(c: Canvas):
    d = {int(k): v for k, v in DATA["nmr-all"].items()}
    c.panel(16, 6, 688, 380, f"{sum(map(len, d.values()))} isotopes of {sum(map(bool, d.values()))} elements in the registry", 1)
    s = 36
    for z, (r, k) in PT.items():
        x, y = 36 + s * k, 42 + s * r - (0 if r < 7 else 6)
        n = len(d.get(z, []))
        c.rect(x, y, s - 3, s - 3, fill=(SOFT, BLUE, TEAL, VIOLET)[min(n, 3)], stroke="none", rx=4, opacity=0.85 if n else 0.6)
        c.text(x + (s - 3) / 2, y + (15 if n else 21), SYM[z - 1], size=12, fill="#fff" if n else MUTED)
        if n:
            c.text(x + (s - 3) / 2, y + 28, str(d[z][0]) if n == 1 else f"×{n}", size=11, fill="#fff", weight=500)
    for k, (col, t) in enumerate(((BLUE, "one isotope (mass shown)"), (TEAL, "two"), (VIOLET, "three or more"))):
        x = 122 + (0, 190, 252)[k]
        c.rect(x, 60, 12, 12, fill=col, stroke="none", rx=2)
        c.text(x + 18, 71, t, size=12, anchor="start")


@figure("nmr-boltzmann-j", 280)
def boltzmann_j(c: Canvas):
    d = DATA["nmr-boltzmann-j"]
    kt = 0.001987204 * 298.15
    lo = min(d["E"])
    w = [math.exp(-(e - lo) / kt) for e in d["E"]]
    Z = sum(w)
    w = [x / Z for x in w]
    i = max((k for k, a in enumerate(d["avg"]) if a["n_bonds"] == 3), key=lambda k: max(d["each"][k]) - min(d["each"][k]))
    J, avg = d["each"][i], d["avg"][i]["j_hz"]
    order = sorted(range(len(w)), key=lambda k: d["E"][k])[:10]
    c.panel(16, 6, 218, 268, "Karplus ³J(φ)", 1)
    K = lambda a: 7.76 * math.cos(a) ** 2 - 1.10 * math.cos(a) + 1.40
    sx, sy = c.plot(50, 58, 170, 158, (0, 180), (0, 11), "H–C–C–H angle (°)", "J (Hz)", (0, 90, 180), (0, 5, 10))
    c.draw([(sx(a), sy(K(math.radians(a)))) for a in range(0, 181, 4)], BLUE)
    c.panel(246, 6, 458, 268, "Ethanol: the ten lowest of 20 conformers", 2)
    for k, q in enumerate(order):
        x = 292 + 39 * k
        c.rect(x, 126 - 74 * w[q] / max(w), 26, 74 * w[q] / max(w) + 0.8, fill=TEAL, stroke="none", rx=2, opacity=0.85)
        c.dot(x + 13, 232 - J[q] * 6.2, 5, WARM)
    c.line([(284, 127), (686, 127)], sw=1.1)
    c.line([(284, 232), (686, 232)], sw=1.1)
    c.line([(284, 232 - avg * 6.2), (686, 232 - avg * 6.2)], stroke=VIOLET, dash="6 4", sw=2)
    c.text(520, 66, "weight w_i", size=12.5, fill=TEAL)
    c.text(520, 82, f"(largest {max(w):.2f})", size=12, fill=TEAL)
    c.text(268, 186, "J_i", size=12.5, fill=WARM)
    c.badge(3, 560, 254)
    c.text(576, 258, f"⟨J⟩ = {avg:.1f} Hz", size=12.5, fill=VIOLET, anchor="start")
    c.note(292, 258, "conformers, by increasing energy", size=12, anchor="start")


@figure("raman", 276)
def raman(c: Canvas):
    d = DATA["raman"]
    c.panel(16, 6, 330, 264, "Polarisability along two CO₂ modes", 3)
    for y, t, f, col, cap in ((92, "symmetric", (0, 16, 32), BLUE, "α grows and shrinks: Raman active"), (196, "bend", (0, 0, 0), MUTED, "α(+δ) = α(−δ): derivative zero")):
        for k, x in enumerate((74, 181, 288)):
            e = (-1, 0, 1)[k]
            a = 38 + (7 * e if col == BLUE else 0)
            c.add(f'<ellipse cx="{x}" cy="{y}" rx="{a}" ry="17" style="fill:{col};opacity:.22"/>')
            dx, dy = (24 + 5 * e, 0) if col == BLUE else (24, 6 * e)
            for s in (-1, 1):
                c.bond((x, y - dy / 2), (x + s * dx, y + dy / 2), sw=2)
            c.dot(x, y - dy / 2, 6, "#64748b")
            for s in (-1, 1):
                c.dot(x + s * dx, y + dy / 2, 6.5, "#e11d48")
        c.text(181, y - 28, t + " stretch" if t == "symmetric" else t, size=12.5)
        c.note(181, y + 40, cap, size=12)
    c.note(74, 262, "−δ", size=12)
    c.note(181, 262, "equilibrium", size=12)
    c.note(288, 262, "+δ", size=12)
    c.panel(358, 6, 346, 264, "CO₂, GFN2-xTB modes", 4)
    m = d["modes"]
    top = max(x["activity"] for x in m)
    fm = max(x["frequency_cm1"] for x in m) * 1.15
    sx, sy = c.plot(396, 60, 286, 150, (0, fm), (0, top * 1.12), "wavenumber (cm⁻¹)", "activity (Å⁴/amu)", [v for v in (0, 500, 1000, 1500, 2000, 2500) if v < fm], (0, 20, 40))
    G = lambda v: sum(x["activity"] * math.exp(-((v - x["frequency_cm1"]) / 26) ** 2) for x in m)
    c.draw([(sx(fm * i / 400), sy(G(fm * i / 400))) for i in range(401)], BLUE, 2)
    b = max(m, key=lambda x: x["activity"])
    c.text(sx(b["frequency_cm1"]) + 12, sy(top) + 14, f"{b['frequency_cm1']:.0f} cm⁻¹", size=12.5, fill=BLUE, anchor="start")
    c.text(sx(b["frequency_cm1"]) + 12, sy(top) + 32, f"ρ = {b['depolarization']:.2f}", size=12.5, fill=BLUE, anchor="start")
    for x in m:
        c.line([(sx(x["frequency_cm1"]), 210), (sx(x["frequency_cm1"]), 202)], stroke=WARM, sw=1.8)
    c.note(539, 258, "orange: the modes; bends and asymmetric are silent", size=11.5)


@figure("vcd-roa", 280)
def vcd(c: Canvas):
    d = DATA["vcd-roa"]
    c.panel(16, 6, 230, 268, "μ′ and m of one mode", 2)
    O = (120, 158)
    c.arc_arrow(f"M{O[0] - 44},{O[1] + 4} A44,15 0 1 0 {O[0] + 30},{O[1] - 11}", (O[0] + 27, O[1] - 13), -2.6, WARM)
    c.arrow(*O, O[0], O[1] - 84, WARM, sw=2.8)
    c.text(O[0] - 10, O[1] - 76, "m", size=15, fill=WARM, anchor="end")
    c.arrow(*O, O[0] + 62, O[1] - 60, BLUE, sw=2.8)
    c.text(O[0] + 72, O[1] - 58, "μ′", size=15, fill=BLUE)
    c.dot(*O, 5, INK)
    c.badge(3, 170, 172)
    c.lines(131, 222, ["charge moving round the origin gives m;", "R_k = μ′ · m > 0 for this angle"], anchor="middle", size=11.5)
    c.panel(258, 6, 446, 268, "VCD of two enantiomers", 4)
    lo, hi = 200, 1800
    G = lambda S, v: sum(r * math.exp(-((v - f) / 22) ** 2) for f, r in S)
    sp = [lo + (hi - lo) * i / 320 for i in range(321)]
    top = max(abs(G(d["a"], v)) for v in sp) * 1.1
    sx, sy = c.plot(286, 60, 400, 150, (lo, hi), (-top, top), "wavenumber (cm⁻¹), GFN2-xTB modes", "", (400, 800, 1200, 1600))
    c.line([(286, sy(0)), (686, sy(0))], sw=1, dash="4 4")
    for k, col in (("a", BLUE), ("b", ROSE)):
        c.draw([(sx(v), sy(G(d[k], v))) for v in sp], col, 1.9)
    c.text(330, 262, "molecule", size=12.5, fill=BLUE)
    c.text(430, 262, "mirror image", size=12.5, fill=ROSE)
    c.note(570, 262, "same modes, opposite signs", size=12)


@figure("xps", 270)
def xps(c: Canvas):
    d = DATA["xps"]["r"]["bindings"]
    pk = lambda z: sorted((b["binding_energy_ev"] for b in d if b["element"] == z), reverse=True)
    c.panel(16, 6, 236, 258, "Koopmans: E_b ≈ −ε", 3)
    for y, t in ((54, "vacuum, 0"), (108, "valence levels"), (206, "1s core level")):
        if t.startswith("valence"):
            for q in (0, 9, 17):
                c.line([(60, y + q), (140, y + q)], stroke=BLUE, sw=2)
        else:
            c.line([(60, y), (140, y)], stroke=INK if y > 100 else MUTED, sw=2.6, dash=None if y > 100 else "5 4")
        c.text(148, y + (13 if t.startswith("val") else 4), t, size=12, anchor="start")
    c.dot(90, 206, 5, ROSE)
    c.dot(112, 206, 5, "none", stroke=ROSE)
    c.arrow(112, 200, 112, 44, ROSE, flow=True)
    c.arrow(40, 206, 40, 54, WARM)
    c.text(32, 134, "E_b", size=13, fill=WARM, rotate=-90)
    c.note(134, 244, "the other electrons are frozen")
    els = sorted({b["element"] for b in d if b["element"] > 1})
    c.panel(264, 6, 440, 258, "Core levels, atom by atom", 4)
    nm = {6: "C 1s", 7: "N 1s", 8: "O 1s", 9: "F 1s"}
    w = 400 / len(els)
    for k, z in enumerate(els):
        E = pk(z)
        lo, hi = min(E) - 3, max(E) + 3
        x0 = 284 + w * k
        ww = w - 18
        sx = lambda v: x0 + ww * (hi - v) / (hi - lo)
        c.line([(x0, 204), (x0 + ww, 204)], sw=1.2)
        G = lambda v: sum(math.exp(-((v - e) / 0.45) ** 2) for e in E)
        g = max(G(lo + (hi - lo) * i / 160) for i in range(161))
        c.draw([(sx(hi - (hi - lo) * i / 160), 204 - 118 * G(hi - (hi - lo) * i / 160) / g) for i in range(161)], (BLUE, ROSE, TEAL, VIOLET)[k], 2.2)
        last = None
        for e in sorted(set(round(e, 1) for e in E), reverse=True):
            y = 204 - 118 * G(e) / g - 7
            if last is None or abs(sx(e) - last) > 34:
                c.text(sx(e), y, f"{e:.1f}", size=12)
                last = sx(e)
        c.text(x0 + ww / 2, 224, nm[z], size=13, fill=(BLUE, ROSE, TEAL, VIOLET)[k])
    c.note(484, 250, "binding energy in eV, increasing to the left; STO-3G, no relaxation", size=12)
