"""Descriptors, fingerprints, charges and small statistical models."""

from __future__ import annotations

import math

from .kit import (BLUE, DATA, INK, LINE, MUTED, ROSE, SOFT, TEAL, VIOLET, WARM, Canvas, figure)
from .structure import ring

MINUS = lambda s: s.replace("-", "−")


def grown(c, cx, cy, s, smiles_atoms, bonds, r=12, colors=None, labels=None):
    pts = [(cx + s * x, cy - s * y, el) for x, y, el in smiles_atoms]
    c.molecule(pts, bonds, r=r, colors=colors, labels=labels)
    return pts


def benzene_with(cx, cy, r):
    return ring(cx, cy, r), [(i, (i + 1) % 6, 2 if i % 2 else 1) for i in range(6)]


def salicylic(c, cx, cy, r=34, hot=()):
    p, b = benzene_with(cx, cy, r)
    at = [(x, y, "C") for x, y in p]
    at += [(p[1][0] + r * .87, p[1][1] - r * .5, "C"), (p[1][0] + r * .87, p[1][1] - r * 1.5, "O"), (p[1][0] + r * 1.74, p[1][1], "O"), (p[2][0] + r * .87, p[2][1] + r * .5, "O")]
    b += [(1, 6), (6, 7, 2), (6, 8), (2, 9)]
    for i in hot:
        c.dot(at[i][0], at[i][1], 18, WARM, opacity=0.3, cls="sf-pulse")
    c.molecule(at, b, r=10, labels={i: "" for i in range(7)})
    return at


@figure("active-learning", 296)
def conformal(c: Canvas):
    d = DATA["active-learning"]
    q = d["q"]["radius"]
    c.panel(16, 6, 440, 284, "Prediction ± q, and where the trees disagree", 3)
    lo, hi = -1.6, 3.4
    sx, sy = c.plot(48, 50, 392, 150, (0, 3), (lo, hi), "", "", (), (-1, 0, 1, 2, 3), fy=lambda v: MINUS(str(v)))
    G, M = d["grid"], d["mean"]
    c.line([(sx(x), sy(min(hi, m + q))) for x, m in zip(G, M)] + [(sx(x), sy(max(lo, m - q))) for x, m in reversed(list(zip(G, M)))], stroke="none", fill=BLUE, opacity=0.18, close=True)
    c.line([(sx(x), sy(t)) for x, t in zip(G, d["truth"])], stroke=MUTED, dash="5 4")
    c.draw([(sx(x), sy(m)) for x, m in zip(G, M)], BLUE)
    for x, y in zip(d["X"], d["y"]):
        c.dot(sx(x[0] if isinstance(x, list) else x), sy(y), 3.6, INK)
    S = d["spread"]
    k = max(range(len(S)), key=lambda i: S[i])
    top = max(S)
    c.line([(48, 262)] + [(sx(x), 262 - 34 * s / top) for x, s in zip(G, S)] + [(440, 262)], stroke=WARM, fill=WARM, opacity=0.35, close=True)
    c.line([(sx(G[k]), 54), (sx(G[k]), 262)], stroke=ROSE, dash="4 4")
    c.badge(4, sx(G[k]), 216)
    c.text(sx(G[k]) - 16 if G[k] > 2 else sx(G[k]) + 16, 220, "next query", size=12.5, fill=ROSE, anchor="end" if G[k] > 2 else "start")
    c.note(54, 280, "committee spread (orange) · dashed: true function", anchor="start", size=12)
    c.panel(468, 6, 236, 284, "Calibration residuals", 2)
    R = sorted(d["res"])
    sx, sy = c.plot(506, 56, 180, 150, (0, len(R)), (0, max(R) * 1.05), "rank of |y − μ̂|", "", (), (0, 0.5, 1) if max(R) > 1 else (0, 0.4, 0.8))
    for i, r in enumerate(R):
        c.rect(sx(i) + 0.4, sy(r), 2.2, 206 - sy(r), fill=TEAL if r <= q else ROSE, stroke="none", rx=0)
    c.line([(506, sy(q)), (686, sy(q))], stroke=VIOLET, dash="5 4", sw=2)
    c.text(512, sy(q) - 7, f"q = {q:.2f}", size=13, fill=VIOLET, anchor="start")
    c.lines(586, 256, [f"{d['q']['n_calibration']} held-out points,", f"coverage target {100 * d['q']['coverage']:.0f} %"], anchor="middle", size=12)


@figure("empirical-pka", 268)
def pka(c: Canvas):
    d = DATA["empirical-pka"]
    s = d["O=C(O)c1ccccc1O"]["acidic_sites"]
    g = d["NCC(=O)O"]
    c.panel(16, 6, 262, 256, "Sites that match a rule", 2)
    at = salicylic(c, 104, 146, 36, hot=(8, 9))
    c.text(at[8][0] + 17, at[8][1] - 16, "COOH", size=12, fill=WARM)
    c.text(at[9][0] + 4, at[9][1] + 28, "phenol", size=12, fill=WARM)
    c.note(147, 248, "salicylic acid")
    c.panel(290, 6, 414, 256, "Estimate on the pH scale", 3)
    sx = lambda p: 316 + p * 26
    y = 138
    for a, b, col in ((0, 7, ROSE), (7, 14, BLUE)):
        c.rect(sx(a), y - 6, sx(b) - sx(a), 12, fill=col, stroke="none", rx=0, opacity=0.25)
    for p in range(0, 15, 2):
        c.note(sx(p), y + 24, str(p), size=12)
    rows = [(s[0], "COOH", -1, 0), (s[1], "phenol OH", -1, 0), (g["basic_sites"][0], "glycine NH₂", 1, 0)]
    for r, t, up, _ in rows:
        X = sx(r["estimated_pka"])
        c.dot(X, y, 6.5, WARM if up < 0 else TEAL)
        c.line([(X, y + up * 8), (X, y + up * (30 if up < 0 else 44))], stroke=WARM if up < 0 else TEAL)
        Y = y + (-52 if up < 0 else 58)
        c.text(X, Y, t, size=12.5, fill=WARM if up < 0 else TEAL)
        c.text(X, Y + 16, f"{r['estimated_pka']:.1f}", size=12.5, fill=WARM if up < 0 else TEAL)
    c.text(316, 70, "acidic sites", size=12, fill=WARM, anchor="start")
    c.badge(4, 316, 240)
    c.note(332, 244, f"confidence {s[0]['confidence']:.2f}, {s[1]['confidence']:.2f}, {g['basic_sites'][0]['confidence']:.2f}: weight of the rule", anchor="start", size=12)


@figure("property-ensemble", 268)
def ensemble(c: Canvas):
    d = DATA["property-ensemble"]
    c.panel(16, 6, 196, 256, "Three LogP proxies", 2)
    m, s = d["logp"], d["logp_std"]
    sx = lambda v: 114 + (v - m) * 62
    G = [(-2 * s + 4 * s * i / 60) for i in range(61)]
    c.line([(sx(m + g), 178 - 88 * math.exp(-(g / s) ** 2 / 2)) for g in G], stroke=BLUE, fill=BLUE, opacity=0.3, close=True)
    c.line([(32, 178), (196, 178)], sw=1.2)
    c.line([(sx(m), 178), (sx(m), 84)], stroke=BLUE, sw=2.4)
    c.arrow(sx(m), 192, sx(m + s), 192, WARM, head=5)
    c.arrow(sx(m), 192, sx(m - s), 192, WARM, head=5)
    c.text(114, 72, f"mean {m:.2f}", size=13, fill=BLUE)
    c.text(114, 212, f"std {s:.2f}", size=12.5, fill=WARM)
    c.note(114, 246, "spread lowers confidence", size=12)
    c.panel(224, 6, 270, 256, "Aspirin, one value per property", 3)
    for k, (t, v) in enumerate((("LogP", f"{m:.2f} ± {s:.2f}"), ("log S (mol/L)", MINUS(f"{d['log_solubility']:.2f}")), ("TPSA", f"{d['tpsa']:.1f} Å²"), ("acidic pKa", f"{d['pka_acidic']:.1f}"), ("basic pKa", "null: no nitrogen"), ("BBB score", f"{d['bbb_score']:.2f}"), ("Veber rule", "passes"))):
        y = 62 + 28 * k
        c.note(240, y, t, anchor="start", size=12.5)
        c.text(478, y, v, size=12.5, anchor="end", fill=MUTED if "null" in v else INK)
        if k:
            c.line([(240, y - 18), (478, y - 18)], sw=0.7)
    c.panel(506, 6, 198, 256, "Confidence", 4)
    a = math.pi * (1 - d["confidence"])
    arc = lambda t0, t1, col, w: c.line([(605 + 66 * math.cos(math.pi - (math.pi) * (t0 + (t1 - t0) * i / 40)), 160 - 66 * math.sin(math.pi * (t0 + (t1 - t0) * i / 40))) for i in range(41)], stroke=col, sw=w)
    arc(0, 1, LINE, 11)
    arc(0, d["confidence"], TEAL, 11)
    c.text(605, 156, f"{d['confidence']:.2f}", size=22, fill=TEAL)
    c.lines(605, 196, ["LogP agreement and", "molecule size;", "not calibrated"], anchor="middle", size=12)


@figure("tree-models", 300)
def trees(c: Canvas):
    d = DATA["tree-models"]
    for x, t, n in ((16, "One tree: steps", 2), (250, "Forest: the average", 3), (484, "Boosting: 1, 10, 60 trees", 4)):
        c.panel(x, 6, 220, 288, t, n)
        ys = d["ys"]
        sx, sy = c.plot(x + 34, 56, 172, 168, (0, 3), (-0.7, 1.7), "x", "", (0, 1, 2, 3), (0, 1))
        for a, b in zip(d["xs"], ys):
            c.dot(sx(a), sy(b), 2.6, MUTED, opacity=0.75)
        P = lambda v: [(sx(a), sy(b)) for a, b in zip(d["grid"], v)]
        if n == 2:
            c.draw(P(d["one"]), WARM, 2.2)
            c.note(x + 110, 280, "each leaf predicts its mean")
        elif n == 3:
            for q in d["trees"]:
                c.line(P(q), stroke=TEAL, sw=0.9, opacity=0.5)
            c.draw(P(d["forest"]), BLUE, 2.6)
            c.note(x + 110, 280, "thin: trees on bootstrap samples")
        else:
            for k, col, w in (("1", MUTED, 1.5), ("10", VIOLET, 1.8), ("60", ROSE, 2.4)):
                c.draw(P(d["boost"][k]), col, w)
            c.note(x + 110, 280, "each tree fits what is left over")


@figure("descriptors", 278)
def descriptors(c: Canvas):
    q = DATA["gasteiger-charges"][-1]
    c.panel(16, 6, 220, 266, "Gasteiger: ethanol", 1)
    p = [(62, 150), (118, 118), (178, 150)]
    for a, b in zip(p, p[1:]):
        c.bond(a, b)
    c.arrow(76, 124, 104, 108, WARM, flow=True)
    c.arrow(134, 108, 166, 124, WARM, flow=True)
    for a, el, v in zip(p, "CCO", q):
        c.atom(*a, el, 16)
        c.text(a[0], a[1] + 36, MINUS(f"{v:+.3f}"), size=12.5, fill=ROSE if v < -0.2 else INK)
    c.lines(126, 232, ["electrons drift to oxygen until", "the transfer is below 10⁻¹⁰"], anchor="middle", size=12)
    c.panel(248, 6, 214, 266, "TPSA: paracetamol", 3)
    P, b = benzene_with(340, 148, 28)
    at = [(x, y, "C") for x, y in P] + [(P[3][0], P[3][1] + 32, "O"), (P[0][0], P[0][1] - 32, "N"), (P[0][0] + 30, P[0][1] - 47, "C"), (P[0][0] + 60, P[0][1] - 32, "O"), (P[0][0] + 30, P[0][1] - 72, "C")]
    for i in (6, 7, 9):
        c.dot(at[i][0], at[i][1], 17, ROSE, opacity=0.25)
    c.molecule(at, b + [(3, 6), (0, 7), (7, 8), (8, 9, 2), (8, 10)], r=9, labels={i: "" for i in (0, 1, 2, 3, 4, 5, 8, 10)})
    c.lines(262, 236, ["OH 20.23 + NH 12.03 + C=O 17.07", "= 49.33 Å²"], size=12)
    c.panel(474, 6, 230, 266, "ECFP: circles round an atom", 4)
    P, b = benzene_with(589, 122, 28)
    at = [(x, y, "C") for x, y in P] + [(P[1][0] + 25, P[1][1] - 14, "O")]
    for r, col in ((66, VIOLET), (40, TEAL), (14, WARM)):
        c.dot(P[1][0], P[1][1], r, col, opacity=0.15)
        c.dot(P[1][0], P[1][1], r, "none", stroke=col)
    c.molecule(at, b + [(1, 6)], r=8, labels={i: "" for i in range(7)})
    B = [0, 1, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0]
    for i, v in enumerate(B):
        c.rect(496 + 15.6 * i, 212, 14, 18, fill=VIOLET if v else SOFT, stroke="none", rx=2)
    c.note(589, 254, "radius 0, 1, 2 → one bit each")


@figure("ml-descriptors", 264)
def ml(c: Canvas):
    d, p = DATA["ml-descriptors"]["d"], DATA["ml-descriptors"]["p"]
    c.panel(16, 6, 214, 252, "Paracetamol", 1)
    P, b = benzene_with(116, 146, 32)
    at = [(x, y, "C") for x, y in P] + [(P[3][0], P[3][1] + 34, "O"), (P[0][0], P[0][1] - 34, "N"), (P[0][0] + 32, P[0][1] - 50, "C"), (P[0][0] + 64, P[0][1] - 34, "O"), (P[0][0] + 32, P[0][1] - 84, "C")]
    at = [(x, y + 12, e) for x, y, e in at]
    c.molecule(at[:10] + [(at[8][0] + 30, at[8][1] - 26, "C")], b + [(3, 6), (0, 7), (7, 8), (8, 9, 2), (8, 10)], r=10, labels={i: "" for i in (0, 1, 2, 3, 4, 5, 8, 10)})
    c.arrow(234, 132, 254, 132, BLUE)
    c.panel(258, 6, 246, 252, "Descriptors", 2)
    rows = [("molecular weight", f"{d['molecular_weight']:.1f}"), ("donors / acceptors", f"{d['n_hbd']} / {d['n_hba']}"), ("rings / aromatic atoms", f"{d['n_rings']} / {d['n_aromatic']}"), ("rotatable bonds", str(d["n_rotatable_bonds"])), ("Fsp³", f"{d['fsp3']:.3f}"), ("Wiener index", f"{d['wiener_index']:.0f}"), ("Balaban J", f"{d['balaban_j']:.2f}")]
    for k, (t, v) in enumerate(rows):
        c.note(274, 62 + 27 * k, t, anchor="start", size=12.5)
        c.text(488, 62 + 27 * k, v, size=12.5, anchor="end")
        if k:
            c.line([(274, 44 + 27 * k), (488, 44 + 27 * k)], sw=0.7)
    c.arrow(508, 132, 528, 132, BLUE)
    c.panel(532, 6, 172, 252, "Proxy models", 4)
    for k, (t, v) in enumerate((("LogP", f"{p['logp']:.2f}"), ("log S", MINUS(f"{p['log_solubility']:.2f}")), ("molar refr.", f"{p['molar_refractivity']:.1f}"), ("Lipinski", "0 violations" if not p["lipinski_violations"] else f"{p['lipinski_violations']} violations"))):
        c.note(546, 68 + 48 * k, t, anchor="start", size=12)
        c.text(546, 87 + 48 * k, v, size=14, fill=VIOLET, anchor="start")


@figure("ecfp-tanimoto", 290)
def ecfp(c: Canvas):
    d = DATA["ecfp-tanimoto"]
    c.panel(16, 6, 230, 278, "Environments of one atom", 2)
    at = [(x, y) for x, y in ring(112, 150, 34)]
    A = at[1]
    for r, col, t in ((84, VIOLET, "2"), (52, TEAL, "1"), (18, WARM, "0")):
        c.dot(*A, r, col, opacity=0.13)
        c.dot(*A, r, "none", stroke=col, sw=1.5)
    salicylic(c, 112, 150, 34)
    for r, col, t in ((84, VIOLET, "radius 2"), (52, TEAL, "radius 1"), (18, WARM, "radius 0")):
        c.text((40, 116, 196)[("radius 0", "radius 1", "radius 2").index(t)] + 8, 272, t, size=12, fill=col)
    c.panel(258, 6, 276, 278, "Folded to 128 bits", 3)
    a, b = set(d["bits"]["aspirin"]), set(d["bits"]["salicylic"])
    for k, (nm, S) in enumerate((("aspirin", a), ("salicylic acid", b))):
        y0 = 66 + 92 * k
        c.text(274, y0 - 9, nm, size=12.5, anchor="start")
        for i in range(128):
            on = i in S
            c.rect(274 + 7.6 * (i % 32), y0 + 13 * (i // 32), 6.4, 11, fill=(VIOLET if i in a & b else BLUE) if on else SOFT, stroke="none", rx=1)
    c.text(274, 248, f"common {len(a & b)}", size=12.5, fill=VIOLET, anchor="start")
    c.text(370, 248, "only one of them", size=12.5, fill=BLUE, anchor="start")
    c.note(274, 270, "(1024 bits in the matrix on the right)", size=11.5, anchor="start")
    c.panel(546, 6, 158, 278, "Tanimoto", 4)
    c.heat(566, 74, 40, d["T"], color=BLUE, vmax=1, fmt=lambda v: f"{v:.2f}", size=12)
    for k, t in enumerate(("asp", "sal", "caf")):
        c.text(585 + 40 * k, 66, t, size=12)
    c.lines(625, 220, ["aspirin, salicylic", "acid, caffeine"], anchor="middle", size=12)


@figure("gasteiger-charges", 280)
def gasteiger(c: Canvas):
    H = DATA["gasteiger-charges"]
    c.panel(16, 6, 216, 268, "χ(q) of each atom", 2)
    sx, sy = c.plot(48, 58, 168, 158, (-0.5, 0.5), (4, 20), "charge q", "χ (eV)", (-0.5, 0, 0.5), (5, 10, 15), fx=lambda v: MINUS(f"{v:g}"))
    for a, b, k, col, t in ((7.98, 9.18, 1.88, MUTED, "C sp³"), (14.18, 12.92, 1.39, ROSE, "O sp³"), (7.17, 6.24, -0.56, BLUE, "H")):
        q = [-0.5 + 0.02 * i for i in range(51)]
        c.draw([(sx(x), sy(a + b * x + k * x * x)) for x in q if 4 <= a + b * x + k * x * x <= 20], col, 2.1)
    c.text(sx(-0.05), sy(16.2), "O sp³", size=12, fill=ROSE)
    c.text(sx(0.24), sy(12.4), "C sp³", size=12, fill=MUTED)
    c.text(sx(0.36), sy(7.5), "H", size=12, fill=BLUE)
    c.panel(244, 6, 170, 268, "Along each bond", 3)
    c.bond((284, 138), (374, 138), sw=3)
    c.atom(284, 138, "C", 19)
    c.atom(374, 138, "O", 19)
    c.arrow(306, 116, 354, 116, WARM, flow=True)
    c.text(329, 104, "Δq", size=13, fill=WARM)
    c.lines(329, 186, ["Δq = (χ_O − χ_C) / χ⁺_C", "× damping ½, ¼, ⅛ …"], anchor="middle", size=12)
    c.badge(4, 262, 232)
    c.note(278, 236, "the sum stays constant", anchor="start", size=12)
    c.panel(426, 6, 278, 268, "Ethanol, charge by iteration", 5)
    n = len(H)
    sx, sy = c.plot(474, 58, 196, 158, (1, n), (-0.45, 0.15), "iteration", "q (e)", (1, 4, 8, 12), (-0.4, -0.2, 0), fy=lambda v: MINUS(f"{v:g}"))
    for i, (t, col) in enumerate((("CH₃", MUTED), ("CH₂", TEAL), ("O", ROSE))):
        c.draw([(sx(k + 1), sy(h[i])) for k, h in enumerate(H)], col, 2.2)
        c.text(674, sy(H[-1][i]) + (4 if i != 1 else -1), t, size=12, fill=col, anchor="start")


@figure("uff-aromatic-heuristic", 262)
def aromatic(c: Canvas):
    d = DATA["uff-aromatic-heuristic"]
    c.panel(16, 6, 330, 250, "Aromatic bonds counted", 3)
    for k, (cx, m, t) in enumerate(((74, "c1ccccc1", "benzene"), (178, "c1ccc2ccccc2c1", "naphthalene"), (292, "C1CCCCC1", "cyclohexane"))):
        R = 25
        rings = [ring(cx, 120, R)] if k != 1 else [ring(cx - R * .87, 120, R), ring(cx + R * .87, 120, R)]
        for P in rings:
            c.line(P, stroke=WARM if k < 2 else LINE, sw=3, close=True)
            for x, y in P:
                c.dot(x, y, 4, "#64748b")
        c.text(cx, 172, t, size=12.5)
        c.text(cx, 192, f"{d[m]['aromatic_bond_count']} bonds", size=12.5, fill=WARM if k < 2 else MUTED)
    c.note(181, 236, "−0.08 kcal/mol per aromatic bond")
    c.panel(358, 6, 346, 250, "Correction to the UFF energy", 4)
    y0 = 78
    for k, (m, t) in enumerate((("c1ccccc1", "benzene"), ("Cc1ccccc1", "toluene"), ("c1ccc2ccccc2c1", "naphthalene"), ("C1CCCCC1", "cyclohexane"))):
        r = d[m]
        y = y0 + 36 * k
        c.note(376, y, t, anchor="start", size=12.5)
        c.text(520, y, f"{r['raw_energy_kcal_mol']:.2f}", size=12.5, anchor="end")
        c.text(596, y, MINUS(f"{r['aromatic_stabilization_kcal_mol']:.2f}").replace("−0.00", "0.00"), size=12.5, fill=WARM, anchor="end")
        c.text(686, y, f"{r['corrected_energy_kcal_mol']:.2f}", size=12.5, fill=BLUE, anchor="end")
        c.line([(376, y + 12), (686, y + 12)], sw=0.7)
    for x, t in ((520, "raw UFF"), (596, "term"), (686, "corrected")):
        c.note(x, 54, t, anchor="end", size=12)
    c.note(531, 236, "a ranking aid, not a resonance energy")


@figure("mlip", 236)
def mlip(c: Canvas):
    c.panel(16, 6, 688, 224)
    c.lines(40, 96, [("elements", BLUE), ("positions, Å", BLUE), ("cell (optional)", BLUE)], size=13, lh=22)
    for x, t, rows, n in ((190, "input gate", ("3N finite", "Z in 1…118", "elements covered"), 2), (506, "output gate", ("energy finite", "N forces, finite", "stress if declared"), 4)):
        c.line([(x, 58), (x, 172)], stroke=TEAL if n == 2 else WARM, sw=5)
        c.badge(n, x, 50)
        c.text(x, 192, t, size=12.5, fill=TEAL if n == 2 else WARM)
        c.lines(x + 12, 88, rows, size=12, lh=20)
    c.rect(336, 66, 142, 94, fill=SOFT, stroke=VIOLET)
    c.badge(3, 336, 66)
    c.text(407, 96, "your model", size=14, fill=VIOLET)
    c.lines(407, 118, ["callback, or", "ONNX checkpoint"], anchor="middle", size=12)
    c.arrow(148, 114, 182, 114, BLUE, flow=True)
    c.arrow(304, 114, 332, 114, BLUE, flow=True)
    c.arrow(480, 114, 500, 114, VIOLET, flow=True)
    c.arrow(622, 114, 640, 114, WARM, flow=True)
    c.lines(646, 100, [("E, F", INK), "kcal/mol", "and Å"], size=12.5, lh=18)
    c.badge(1, 250, 214)
    c.note(266, 218, "manifest: elements, cutoff, licence, unit (eV is converted)", anchor="start", size=12)

