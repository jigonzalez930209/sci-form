"""Molecular dynamics, enhanced sampling, free energies, GCMC and RISM."""

from __future__ import annotations

import math
import random

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, TEAL, VIOLET, WARM, Canvas, figure)

DEG = 180 / math.pi


@figure("enhanced-sampling", 330)
def metadynamics(c: Canvas):
    d = DATA["enhanced-sampling"]
    grid, fes = d["grid"], d["fes"]
    lo = min(fes)
    F = [v - lo for v in fes]
    ymax = max(v + b for v, b in zip(F, d["bias"][2])) * 1.04
    c.panel(16, 6, 444, 318, "Bias filling the butane torsion (UFF, 300 K, γ = 8)", 3)
    sx, sy = c.plot(56, 58, 386, 204, (-180, 180), (0, ymax), "torsion φ (°)", "F(φ) and F + bias (kcal/mol)", (-180, -60, 60, 180), (0, 5, 10))
    X = [sx(a * DEG) for a in grid]
    pts = [(x, sy(v)) for x, v in zip(X, F)]
    prev = pts
    for k, (col, lab) in enumerate(((WARM, "20 Gaussians"), (VIOLET, "200"), (TEAL, "all"))):
        cur = [(x, sy(v + b)) for x, v, b in zip(X, F, d["bias"][k])]
        c.line(prev + cur[::-1], stroke="none", fill=col, opacity=0.18, close=True)
        c.line(cur, stroke=col, sw=1.8)
        prev = cur
        c.rect(262 + (0, 104, 148)[k], 40, 11, 11, fill=col, stroke="none", rx=2, opacity=0.7)
        c.text(277 + (0, 104, 148)[k], 50, lab, size=12, fill=col, anchor="start")
    c.draw(pts, INK, 2.6)
    c.panel(472, 6, 232, 152, "Gaussian height decays", 3)
    h = d["heights"]
    sx2, sy2 = c.plot(512, 56, 176, 60, (0, d["total"]), (0, 0.25), "Gaussian number", "h (kcal/mol)", (0, 800, 1600), (0, 0.25))
    c.draw([(sx2(12 * i), sy2(v)) for i, v in enumerate(h)], WARM, 1.8)
    c.panel(472, 168, 232, 156, "The torsion visits every well", 4)
    sx3, sy3 = c.plot(512, 206, 176, 72, (0, 200), (-180, 180), "time (ps)", "", (0, 100, 200), (-180, 0, 180))
    for i, v in enumerate(d["cv"]):
        c.dot(sx3(200 * i / len(d["cv"])), sy3(v * DEG), 1.5, BLUE)
    c.badge(5, 60, 308)
    c.note(76, 312, "black: F recovered from the bias, F = −γ/(γ−1)·V_b", anchor="start")


@figure("metadynamics-reweighting", 262)
def reweighting(c: Canvas):
    rng = random.Random(4)
    xs = [-1.5 + 3 * i / 24 for i in range(25)]
    F = lambda x: 2.2 * (x * x - 1) ** 2 + 0.5 * x          # kT, model double well
    V = lambda x: -0.75 * F(x) + 2.0
    n = [math.exp(-(F(x) + V(x))) for x in xs]
    n = [v * (1 + rng.uniform(-0.12, 0.12)) for v in n]
    w = [v * math.exp(V(x)) for v, x in zip(n, xs)]
    boxes = ((16, "Biased histogram", 1, n, BLUE), (248, "× w = exp(bias/k_BT)", 2, w, TEAL))
    for x, t, k, vals, col in boxes:
        c.panel(x, 6, 224, 250, t, k)
        c.bars(x + 18, 48, 190, 160, vals, col)
        c.line([(x + 14, 208), (x + 212, 208)])
        c.note(x + 112, 226, "collective variable s")
    c.note(128, 244, "almost flat: the bias hides the wells", size=11.5)
    c.note(360, 244, "unbiased populations", size=11.5)
    c.panel(480, 6, 224, 250, "F = −k_BT ln Σw", 3)
    f = [-math.log(v) for v in w]
    lo = min(f)
    sx, sy = c.plot(514, 56, 176, 150, (-1.5, 1.5), (0, 6.5), "s", "k_BT", (), (0, 2, 4, 6))
    ref = [F(x) for x in [-1.42 + 2.84 * i / 80 for i in range(81)]]
    c.draw([(sx(-1.42 + 2.84 * i / 80), sy(min(6.4, v - min(ref)))) for i, v in enumerate(ref)], VIOLET, 2)
    for x, v in zip(xs, f):
        v = v - lo
        if v < 6.2 and abs(x) < 1.42:
            e = 0.16 + 0.05 * v
            c.line([(sx(x), sy(v - e)), (sx(x), sy(v + e))], stroke=WARM, sw=1.6)
            c.dot(sx(x), sy(v), 2.6, WARM)
    c.badge(4, 506, 240)
    c.note(522, 244, "bars: spread between blocks", anchor="start", size=11.5)


@figure("free-energy", 300)
def free_energy(c: Canvas):
    d = DATA["free-energy"]
    ks, mu, cols = [1.0, 2.0, 4.0], [0.0, 0.6, 1.2], (BLUE, TEAL, VIOLET)
    c.panel(16, 6, 336, 288, "Three λ states sampled separately", 1)
    sx, sy = c.plot(36, 58, 298, 98, (-3, 3), (0, 8), "", "u(x)", ())
    for k, m, col in zip(ks, mu, cols):
        pts = [(sx(x), sy(0.5 * k * (x - m) ** 2)) for x in [-3 + 6 * i / 90 for i in range(91)] if 0.5 * k * (x - m) ** 2 < 8]
        c.line(pts, stroke=col, sw=2.2)
    sx, sy = c.plot(36, 180, 298, 72, (-3, 3), (0, 0.85), "configuration x", "", ())
    for i, (k, m, col) in enumerate(zip(ks, mu, cols)):
        p = [(sx(x), sy(math.sqrt(k / (2 * math.pi)) * math.exp(-0.5 * k * (x - m) ** 2))) for x in [-3 + 6 * j / 90 for j in range(91)]]
        c.line([(36, 252)] + p + [(334, 252)], stroke=col, fill=col, opacity=0.35, sw=1.6, close=True)
        c.text((76, 185, 294)[i], 288, f"λ{i} (k = {k:.0f})", size=12, fill=col)
    c.note(96, 200, "the samples overlap", size=11.5)
    c.panel(364, 6, 164, 288, "Overlap matrix", 5)
    O = [[300 * v for v in r] for r in d["mbar"]["overlap"]]
    c.heat(392, 62, 40, O, color=BLUE, fmt=lambda v: f"{v:.2f}", size=12)
    for i in range(3):
        c.text(411 + 40 * i, 56, f"λ{i}", size=12, fill=cols[i])
    c.lines(446, 206, ["off-diagonal > 0:", "states share samples", "≈ 0: ΔF is not", "trustworthy, add λ"], anchor="middle", size=12)
    c.panel(540, 6, 164, 288, "ΔF, MBAR", 4)
    sx, sy = c.plot(580, 56, 108, 176, (-0.3, 2.3), (0, 0.8), "λ state", "ΔF (k_BT)", (0, 1, 2), (0, 0.4, 0.8))
    c.line([(sx(i), sy(v)) for i, v in enumerate(d["exact"])], stroke=MUTED, dash="5 4", sw=1.6)
    for i, v in enumerate(d["mbar"]["delta_f_kbt"]):
        c.dot(sx(i), sy(v), 5, cols[i])
        if i:
            c.text(sx(i) - 9, sy(v) - 8, f"{v:.2f}", size=12, fill=cols[i], anchor="end")
    c.note(622, 284, "dashed: exact ½ ln k", size=11.5)


@figure("gcmc", 316)
def gcmc(c: Canvas):
    d = DATA["gcmc"]
    c.panel(16, 6, 330, 304, "Trial moves in a rigid host", 2)
    X0, Y0, s = 46, 46, 62
    for i in range(5):
        for j in range(4):
            c.dot(X0 + i * s, Y0 + j * s + 6, 17, "#94a3b8", opacity=0.75)
    pore = lambda i, j: (X0 + (i + 0.5) * s, Y0 + (j + 0.5) * s + 6)
    for i, j in ((0, 0), (1, 2), (3, 2), (2, 1)):
        c.dot(*pore(i, j), 9, BLUE)
    a = pore(3, 0)
    c.dot(*a, 9, "none", stroke=TEAL, sw=2.2, cls="sf-pulse")
    c.arrow(a[0] + 34, a[1] - 24, a[0] + 9, a[1] - 6, TEAL)
    c.text(a[0], a[1] + 25, "insert", size=12.5, fill=TEAL)
    b = pore(0, 0)
    c.arrow(b[0], b[1], b[0] - 27, b[1] + 26, ROSE)
    c.text(b[0] + 22, b[1] + 25, "delete", size=12.5, fill=ROSE)
    p = pore(1, 2)
    c.arrow(p[0] + 9, p[1], p[0] + 45, p[1], WARM)
    c.dot(p[0] + 56, p[1], 9, "none", stroke=WARM, sw=1.8)
    c.text(p[0] + 30, p[1] - 14, "translate", size=12.5, fill=WARM)
    q = pore(3, 2)
    c.dot(q[0] + 9, q[1] + 5, 6, BLUE)
    c.arc_arrow(f"M{q[0] - 14:.1f},{q[1] + 10:.1f} A17,17 0 1 1 {q[0] + 12:.1f},{q[1] - 12:.1f}", (q[0] + 14, q[1] - 9), 0.9, VIOLET)
    c.text(q[0], q[1] + 27, "rotate", size=12.5, fill=VIOLET)
    c.badge(4, 38, 262)
    c.note(56, 266, "favourable ΔU and fugacity → accept", anchor="start")
    c.note(56, 284, "otherwise accepted with a Metropolis", anchor="start")
    c.note(56, 300, "probability; N fluctuates", anchor="start")
    c.panel(358, 6, 346, 304, "Isotherm of this model host, 300 K", 5)
    P = d["points"]
    top = max(x["mean_loading"] for x in P)
    ymax = 1.0 if top < 1 else math.ceil(top)
    sx, sy = c.plot(400, 58, 284, 184, (0, 125), (0, ymax), "pressure (bar)", "⟨N⟩ per cell", (0, 40, 80, 120), (0, ymax / 2, ymax), fy=lambda v: f"{v:g}")
    c.draw([(sx(0), sy(0))] + [(sx(x["pressure_bar"]), sy(x["mean_loading"])) for x in P], BLUE)
    for x in P:
        X, m, e = sx(x["pressure_bar"]), x["mean_loading"], x["standard_error"]
        c.line([(X, sy(m - e)), (X, sy(m + e))], stroke=BLUE, sw=1.4)
        c.dot(X, sy(m), 4, BLUE)
    k = P[0]["mean_loading"] / P[0]["pressure_bar"]
    c.line([(sx(0), sy(0)), (sx(ymax / k), sy(ymax))] if ymax / k < 125 else [(sx(0), sy(0)), (sx(125), sy(125 * k))], stroke=MUTED, dash="4 4")
    c.note(sx(28), sy(ymax) + 10, "Henry slope", anchor="start", size=12)
    c.note(531, 300, "loading bends down as the pores fill", size=12)


@figure("rism", 304)
def rism(c: Canvas):
    d = DATA["rism"]
    c.panel(16, 6, 236, 292, "g(r), central slice", 5)
    S, n = d["slice"], len(d["slice"])
    cell = 204 / n
    for i in range(n):
        j = 0
        while j < n:                       # merge equal neighbours: smaller file
            v = round(max(-1, min(1, (S[i][j] - 1) / 0.6)) * 6)
            k = j
            while k + 1 < n and round(max(-1, min(1, (S[i][k + 1] - 1) / 0.6)) * 6) == v:
                k += 1
            if v:
                c.rect(32 + j * cell, 46 + i * cell, (k - j + 1) * cell + 0.3, cell + 0.3, fill=BLUE if v > 0 else ROSE, stroke="none", rx=0, opacity=round(abs(v) / 6 * 0.85, 2))
            j = k + 1
    c.dot(134, 148, 13, "#64748b")
    c.text(134, 152.5, "u", size=13, fill="#fff")
    c.lines(134, 272, [("blue: solvent enriched, g > 1", BLUE), ("red: depleted, g < 1", ROSE)], anchor="middle", size=12)
    c.panel(264, 6, 440, 142, "One iteration", 4)
    for x, col, t, s in ((284, TEAL, "real space", "KH closure → c(r)"), (524, VIOLET, "k-space", "h(k) = c(k)·χ(k)")):
        c.rect(x, 46, 160, 56, fill=SOFT, stroke=col)
        c.text(x + 80, 68, t, fill=col)
        c.text(x + 80, 89, s, size=13)
    c.badge(2, 300, 63)
    c.badge(3, 542, 63)
    c.arrow(446, 62, 521, 62, BLUE, flow=True)
    c.arrow(521, 88, 446, 88, BLUE, flow=True)
    c.text(484, 54, "FFT", size=12, fill=BLUE)
    c.text(484, 104, "FFT⁻¹", size=12, fill=BLUE)
    c.note(484, 132, f"t = h − c is mixed until it stops changing: {d['iterations']} iterations here")
    c.panel(264, 158, 440, 140, "", None)
    c.text(280, 182, "g along a grid axis (LJ solute, model χ)", anchor="start", size=13)
    sx, sy = c.plot(302, 196, 384, 62, (0, 8), (0, 1.8), "distance (Å)", "", (0, 2, 4, 6, 8), (0, 1))
    c.line([(302, sy(1)), (686, sy(1))], dash="4 4", sw=1)
    c.draw([(sx((i + 0.5) * d["h"]), sy(v)) for i, v in enumerate(d["line"])], BLUE)


@figure("molecular-dynamics", 306)
def verlet(c: Canvas):
    c.panel(16, 6, 688, 142, "One velocity-Verlet step", 3)
    P0, P1 = (92, 118), (300, 78)
    c.path(f"M40,136 Q{P0[0] + 80},{P0[1] - 32} {P1[0]},{P1[1]} T420,58", stroke=LINE, dash="4 5")
    c.dot(*P0, 13, BLUE)
    c.dot(*P1, 13, BLUE, opacity=0.75)
    c.arrow(105, 113, 206, 78, TEAL, sw=2.4)
    c.text(150, 76, "v Δt", fill=TEAL)
    c.arrow(206, 78, 284, 78, ROSE, sw=2.4)
    c.text(246, 68, "½ a Δt²", fill=ROSE)
    c.text(92, 96, "x", size=14, anchor="end")
    c.text(320, 100, "x′", size=14)
    for i, (t, col) in enumerate((("1  x′ = x + v Δt + ½ a Δt²", TEAL), ("2  a′ = −∇U(x′) / m", ROSE), ("3  v′ = v + ½ (a + a′) Δt", VIOLET))):
        c.text(442, 90 + 22 * i, t, size=13, fill=col, anchor="start")
    c.note(442, 62, "one new force evaluation per step", anchor="start")
    c.panel(16, 158, 688, 142, "Energy of ethanol, NVE, Δt = 0.5 fs", 5)
    f = DATA["molecular-dynamics"]["nve"]["f"]
    top = max(a[1] + a[2] for a in f) * 1.12
    sx, sy = c.plot(56, 198, 520, 62, (0, 200), (0, top), "time (fs)", "", (0, 50, 100, 150, 200), (0, round(top)), fy=lambda v: f"{v:g}")
    for i, col, lab in ((1, BLUE, "potential"), (2, WARM, "kinetic")):
        c.draw([(sx(a[0]), sy(a[i])) for a in f], col, 1.8)
        c.text(590, 230 + 17 * i, lab, fill=col, size=12.5, anchor="start")
    c.line([(sx(a[0]), sy(a[1] + a[2])) for a in f], stroke=INK, sw=2.4)
    c.text(590, sy(f[-1][1] + f[-1][2]) + 4, "total", size=12.5, anchor="start")
    c.note(590, sy(f[-1][1] + f[-1][2]) + 20, f"drift {DATA['molecular-dynamics']['nve']['energy_drift_percent']:.1f} %".replace("-", "−"), anchor="start", size=11.5)


@figure("md-nve-propagation", 246)
def ensembles(c: Canvas):
    d = DATA["molecular-dynamics"]
    for x, key, t, col, n in ((16, "nve", "NVE: starts at rest", BLUE, 3), (366, "nvt", "NVT: thermostat at 300 K, τ = 50 fs", ROSE, 4)):
        c.panel(x, 6, 338, 234, t, n)
        f = d[key]["f"]
        sx, sy = c.plot(x + 44, 56, 278, 112, (0, 200), (0, 600), "time (fs)", "T (K)", (0, 100, 200), (0, 300, 600))
        c.draw([(sx(a[0]), sy(min(600, a[3]))) for a in f], col, 1.8)
        half = f[len(f) // 2:]
        mean = sum(a[3] for a in half) / len(half)
        c.line([(sx(100), sy(mean)), (sx(200), sy(mean))], stroke=INK, sw=2, dash="6 4")
        c.text(sx(198), sy(mean) - 8 if key == "nve" else sy(600) + 6, f"mean of the last 100 fs: {mean:.0f} K", size=12, anchor="end")
    c.note(185, 226, "energy moves between U and K; the total is fixed", size=12)
    c.note(535, 226, "each step rescales v towards a random canonical energy", size=12)
