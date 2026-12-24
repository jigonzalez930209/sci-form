#!/usr/bin/env python3
"""Fit of `GEOMETRY_PARAMS` and `KAPPA` in crates/qm/src/eht/surface.rs.

Least squares on experimental bond lengths and angles, approximate harmonic
force constants and the energy of stretched bonds, with a penalty that keeps
the orbital parameters near the standard ones. The 40 molecules below are the
ones of crates/qm/tests/fixtures/eht_geometries.json without `held_out`; the
other 12 are the validation set of crates/qm/tests/eht_geometry.rs. The
penalty strength (1.4) was chosen over 0.7 looking at those 12, so they are
not a fully blind test.

    OMP_NUM_THREADS=1 .venv-validation/bin/python scripts/validation/fit_eht_surface.py

Prints the fitted table beside the one in the Rust source. Needs numpy, scipy
and pyscf (overlap integrals only). Takes a few minutes on 12 cores.
"""

import re
from math import factorial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pyscf import gto
from scipy.linalg import eigh
from scipy.optimize import least_squares

SRC = Path(__file__).resolve().parents[2] / "crates/qm/src"
BOHR, HARTREE, COULOMB = 0.5291772109, 27.211386, 14.3996
PENALTY = 1.4

SYMBOL = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}
# Starting point: (n, s level, s exponent, p level, p exponent), eV and 1/bohr.
START = {
    5: (2, -15.2, 1.3, -8.5, 1.3),
    6: (2, -21.4, 1.625, -11.4, 1.625),
    7: (2, -26.0, 1.95, -13.4, 1.95),
    8: (2, -32.3, 2.275, -14.8, 2.275),
    9: (2, -40.0, 2.425, -18.1, 2.425),
    14: (3, -17.3, 1.383, -9.2, 1.383),
    15: (3, -18.6, 1.6, -14.0, 1.6),
    16: (3, -20.0, 1.817, -11.0, 1.817),
    17: (3, -26.3, 2.183, -14.2, 1.733),
    35: (4, -22.07, 2.588, -13.1, 2.131),
    53: (5, -18.0, 2.679, -12.7, 2.322),
}
VALENCE = {1: 1, 5: 3, 6: 4, 7: 5, 8: 6, 9: 7, 14: 4, 15: 5, 16: 6, 17: 7, 35: 7, 53: 7}


def rust_tables():
    """STO-3G expansions and GFN1 hardness (eV) as the library uses them."""
    text = (SRC / "xtb/sto_overlap.rs").read_text()
    sto = {}
    for m in re.finditer(r"static STO3G_(\d)([SPD]): \[\(f64, f64\); 3\] = \[(.*?)\];", text, re.S):
        pairs = re.findall(r"\(([-\d.e+]+), ([-\d.e+]+)\)", m[3])
        sto[int(m[1]), "SPD".index(m[2])] = [(float(a), float(c)) for a, c in pairs]
    text = (SRC / "xtb/gfn1_params.rs").read_text()
    rows = re.findall(r"\bz: (\d+),.*?\bhubbard: ([\d.]+)", text, re.S)
    return sto, {int(z): float(u) * HARTREE for z, u in rows}


STO, HARDNESS = rust_tables()


def slater_potential(n, zeta, r):
    """Potential at distance r of one electron in a normalized Slater ns orbital."""
    x, m = 2 * zeta * r, 2 * n
    outer = (1 - np.exp(-x) * sum(x**k / factorial(k) for k in range(m + 1))) / r
    return outer + 2 * zeta / m * np.exp(-x) * sum(x**k / factorial(k) for k in range(m))


def repulsion(orbitals, a, b, r):
    """Nucleus of b with the neutral atom a, in hartree (r in bohr)."""
    left, screened = VALENCE[a], 0.0
    for n, l, _, zeta in orbitals[a]:
        count = min(left, 2 if l == 0 else 6)
        left -= count
        screened += count * slater_potential(n, zeta, r)
    return VALENCE[b] * (VALENCE[a] / r - screened)


def energy(geometry, orbitals, kappa):
    """Energy (eV) of the surface in surface.rs, at zero electronic temperature."""
    zs = [z for z, _ in geometry]
    x = np.array([p for _, p in geometry], float)
    names = [f"{SYMBOL[z]}{i}" for i, z in enumerate(zs)]
    basis = {
        name: [[l] + [[a * zeta**2, c] for a, c in STO[n, l]] for n, l, _, zeta in orbitals[z]]
        for name, z in zip(names, zs)
    }
    mol = gto.M(atom=list(zip(names, x)), basis=basis, spin=None, verbose=0, unit="A")
    overlap = mol.intor("int1e_ovlp")
    functions = [(i, e) for i, z in enumerate(zs) for _, l, e, _ in orbitals[z] for _ in range(2 * l + 1)]
    atom = np.array([i for i, _ in functions])
    level = np.array([e for _, e in functions])
    total = level[:, None] + level
    delta = (level[:, None] - level) / total
    k = 1 + kappa + delta**2 - delta**4 * kappa
    h0 = np.where(atom[:, None] == atom, 0, 0.5 * k * overlap * total)
    np.fill_diagonal(h0, level)

    r = np.linalg.norm(x[:, None] - x, axis=-1)
    u = np.array([HARDNESS[z] for z in zs])
    radius = COULOMB * 0.5 * (1 / u[:, None] + 1 / u)
    gamma = COULOMB / np.sqrt(r**2 + radius**2)
    np.fill_diagonal(gamma, u)

    valence = np.array([VALENCE[z] for z in zs], float)
    n_occ = int(valence.sum()) // 2
    charge, history = np.zeros(len(zs)), []
    for _ in range(300):
        potential = (gamma @ charge)[atom]
        _, c = eigh(h0 + 0.5 * overlap * (potential[:, None] + potential), overlap)
        density = 2 * c[:, :n_occ] @ c[:, :n_occ].T
        new = np.bincount(atom, (density * overlap).sum(1), len(zs)) - valence
        residual = new - charge
        if np.abs(residual).max() < 1e-9:
            charge = new
            break
        history = [*history, (charge, residual)][-6:]
        m = len(history)
        if m == 1:
            charge = charge + 0.3 * residual
            continue
        errors = np.array([e for _, e in history])
        system = np.ones((m + 1, m + 1))
        system[:m, :m], system[m, m] = errors @ errors.T, 0
        weights = np.linalg.lstsq(system, np.r_[np.zeros(m), 1], rcond=None)[0][:m]
        charge = sum(w * (q + 0.4 * e) for w, (q, e) in zip(weights, history))
    result = (density * h0).sum() + 0.5 * charge @ gamma @ charge
    for i in range(len(zs)):
        for j in range(i):
            d = r[i, j] / BOHR
            both = repulsion(orbitals, zs[i], zs[j], d) + repulsion(orbitals, zs[j], zs[i], d)
            result += 0.5 * HARTREE * both
    return result


# ─── Molecules as functions of their internal coordinates (Å, degrees) ────


def cone(x, z, r, angle, sign=1, phase=0.0):
    """Three atoms z around the x axis, bonded to an atom at (x, 0, 0)."""
    a = np.radians(angle)
    turns = [2 * np.pi * k / 3 + phase for k in range(3)]
    return [(z, [x + sign * r * np.cos(a), r * np.sin(a) * np.cos(t), r * np.sin(a) * np.sin(t)]) for t in turns]


def diatomic(a, b):
    return lambda r: [(a, [0, 0, 0]), (b, [r, 0, 0])]


def bent(c, z):
    def build(r, angle):
        h = np.radians(angle / 2)
        return [(c, [0, 0, 0])] + [(z, [r * np.cos(h), s * r * np.sin(h), 0]) for s in (1, -1)]

    return build


def pyramid(c, z):
    def build(r, angle):
        axis = np.degrees(np.arcsin(np.sin(np.radians(angle) / 2) * 2 / np.sqrt(3)))
        return [(c, [0, 0, 0]), *cone(0, z, r, axis)]

    return build


def tetrahedron(c, z):
    corners = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    return lambda r: [(c, [0, 0, 0])] + [(z, [r / np.sqrt(3) * a for a in t]) for t in corners]


def methyl(x):
    return lambda r, rh, a: [(6, [0, 0, 0]), (x, [-r, 0, 0]), *cone(0, 1, rh, 180 - a)]


def linear(z):
    return lambda r: [(6, [0, 0, 0]), (z, [r, 0, 0]), (z, [-r, 0, 0])]


def carbonyl(x, z, both=False):
    def build(r, rz, angle):
        a = np.radians(180 - angle)
        atoms = [(6, [0, 0, 0]), (x, [r, 0, 0])]
        atoms += [(z, [-rz * np.cos(a), s * rz * np.sin(a), 0]) for s in (1, -1)]
        if both:
            atoms += [(z, [r + rz * np.cos(a), s * rz * np.sin(a), 0]) for s in (1, -1)]
        return atoms

    return build


def ethane(r, rh, a):
    return [
        (6, [0, 0, 0]),
        (6, [-r, 0, 0]),
        *cone(0, 1, rh, 180 - a),
        *cone(-r, 1, rh, 180 - a, sign=-1, phase=np.pi / 3),
    ]


def methanol(r, roh, a):
    b = np.radians(180 - a)
    oh = (1, [-r - roh * np.cos(b), 0, roh * np.sin(b)])
    return [(6, [0, 0, 0]), (8, [-r, 0, 0]), oh, *cone(0, 1, 1.096, 70, phase=np.pi)]


def boron_trifluoride(r):
    turns = [2 * np.pi * k / 3 for k in range(3)]
    return [(5, [0, 0, 0])] + [(9, [r * np.cos(t), r * np.sin(t), 0]) for t in turns]


def benzene(r, rh):
    ring = []
    for t in (np.pi * k / 3 for k in range(6)):
        ring += [(z, [d * np.cos(t), d * np.sin(t), 0]) for z, d in ((6, r), (1, r + rh))]
    return ring


def zmatrix(text):
    number = {s: z for z, s in SYMBOL.items()}

    def build(*values):
        atoms = gto.format_atom(gto.from_zmatrix(text.format(*values)), unit=1)
        return [(number[s], list(p)) for s, p in atoms]

    return build


METHYLAMINE = """C
N 1 {0}
H 2 1.010 1 110.3
H 2 1.010 1 110.3 3 115
H 1 1.099 2 114 3 57
H 1 1.099 2 109 3 177
H 1 1.099 2 109 3 -62"""
HYDRAZINE = """N
N 1 {0}
H 1 1.008 2 109
H 1 1.008 2 109 3 113
H 2 1.008 1 109 3 90
H 2 1.008 1 109 3 -157"""
PEROXIDE = "O\nO 1 {0}\nH 1 0.965 2 {1}\nH 2 0.965 1 {1} 3 112"

# name: builder, experimental values, force constants (eV/Å², eV/degree²) of the
# symmetric displacement.
MOLECULES = {
    "H2": (diatomic(1, 1), [0.741], [36]),
    "N2": (diatomic(7, 7), [1.098], [143]),
    "CO": (diatomic(6, 8), [1.128], [119]),
    "HF": (diatomic(9, 1), [0.917], [60]),
    "HCl": (diatomic(17, 1), [1.275], [32]),
    "HBr": (diatomic(35, 1), [1.414], [26]),
    "HI": (diatomic(53, 1), [1.609], [20]),
    "F2": (diatomic(9, 9), [1.412], [29]),
    "Cl2": (diatomic(17, 17), [1.988], [20]),
    "I2": (diatomic(53, 53), [2.666], [11]),
    "H2O": (bent(8, 1), [0.958, 104.5], [105, 0.0014]),
    "H2S": (bent(16, 1), [1.336, 92.1], [53, 0.0014]),
    "OF2": (bent(8, 9), [1.405, 103.1], [50, 0.003]),
    "SCl2": (bent(16, 17), [2.014, 102.8], [32, 0.003]),
    "NH3": (pyramid(7, 1), [1.012, 106.7], [130, 0.004]),
    "PH3": (pyramid(15, 1), [1.42, 93.5], [60, 0.004]),
    "NF3": (pyramid(7, 9), [1.365, 102.4], [90, 0.012]),
    "PF3": (pyramid(15, 9), [1.57, 97.8], [100, 0.01]),
    "CH4": (tetrahedron(6, 1), [1.087], [134]),
    "SiH4": (tetrahedron(14, 1), [1.48], [72]),
    "CF4": (tetrahedron(6, 9), [1.323], [230]),
    "SiF4": (tetrahedron(14, 9), [1.554], [170]),
    "BF3": (boron_trifluoride, [1.313], [165]),
    "CO2": (linear(8), [1.16], [210]),
    "CS2": (linear(16), [1.553], [100]),
    "HCN": (lambda r, rh: [(6, [0, 0, 0]), (7, [r, 0, 0]), (1, [-rh, 0, 0])], [1.153, 1.065], [117, 39]),
    "C2H2": (
        lambda r, rh: [(6, [0, 0, 0]), (6, [r, 0, 0]), (1, [-rh, 0, 0]), (1, [r + rh, 0, 0])],
        [1.203, 1.063],
        [99, 74],
    ),
    "C2H4": (carbonyl(6, 1, both=True), [1.339, 1.086, 121.2], [59, 130, 0.004]),
    "CH2O": (carbonyl(8, 1), [1.205, 1.111, 121.9], [80, 60, 0.003]),
    "COF2": (carbonyl(8, 9), [1.170, 1.317, 126.0], [85, 80, 0.008]),
    "C2H6": (ethane, [1.535, 1.094, 111.2], [28, 180, 0.01]),
    "C6H6": (benzene, [1.397, 1.084], [290, 190]),
    "CH3F": (methyl(9), [1.383, 1.087, 108.7], [36, 95, 0.005]),
    "CH3Cl": (methyl(17), [1.776, 1.085, 108.6], [21, 95, 0.004]),
    "CH3Br": (methyl(35), [1.934, 1.082, 107.7], [18, 95, 0.004]),
    "CH3I": (methyl(53), [2.132, 1.084, 107.5], [14, 95, 0.004]),
    "CH3OH": (methanol, [1.427, 0.956, 108.9], [33, 50, 0.0015]),
    "CH3NH2": (zmatrix(METHYLAMINE), [1.471], [32]),
    "H2O2": (zmatrix(PEROXIDE), [1.464, 99.4], [27, 0.004]),
    "N2H4": (zmatrix(HYDRAZINE), [1.446], [30]),
}
# Energy above the minimum (eV): linear water and H2S, planar ammonia.
BARRIERS = {"H2O": ([0.958, 180.0], 1.35), "NH3": ([1.012, 119.99], 0.25), "H2S": ([1.336, 180.0], 2.7)}

# ─── Fit ──────────────────────────────────────────────────────────────────

# theta: kappa + 1, H exponent, then (s exponent, p exponent, s and p level scales).
CENTRE = np.array([1.75, 1.3] + [v for _, _, zs, _, zp in START.values() for v in (zs, zp, 1.0, 1.0)])
SCALE = np.array([0.3, 0.4] + [0.8, 0.8, 0.25, 0.25] * len(START))


def orbitals_of(theta):
    orbitals = {1: [(1, 0, -13.6, theta[1])]}
    for (z, (n, es, _, ep, _)), (zs, zp, fs, fp) in zip(START.items(), theta[2:].reshape(-1, 4)):
        orbitals[z] = [(n, 0, es * fs, zs), (n, 1, ep * fp, zp)]
    return orbitals


def molecule_residuals(job):
    name, theta = job
    build, x0, force = MOLECULES[name]
    x0, orbitals = np.array(x0, float), orbitals_of(theta)
    at = lambda x: energy(build(*x), orbitals, theta[0] - 1)  # noqa: E731
    e0, out = at(x0), []
    for j, (value, k) in enumerate(zip(x0, force)):
        is_angle = value > 10
        step = np.zeros_like(x0)
        step[j] = h = 3.0 if is_angle else 0.03
        plus, minus = at(x0 + step), at(x0 - step)
        # Distance to the minimum along the coordinate, and the curvature.
        out.append(np.arcsinh((plus - minus) / (2 * h) / k / (4.0 if is_angle else 0.02)))
        out.append(0.35 * np.arcsinh((plus + minus - 2 * e0) / h**2 / k - 1))
        if not is_angle:
            # At +35 % the bond must cost at least 60 % of a Morse curve of 4 eV per bond.
            depth = 4.0 * max(1, round(k / 45))
            wanted = 0.6 * depth * (1 - np.exp(-np.sqrt(k / 2 / depth) * 0.35 * value)) ** 2
            step[j] = 0.35 * value
            out.append(0.7 * min(0, (at(x0 + step) - e0) / wanted - 1))
    if name in BARRIERS:
        x, height = BARRIERS[name]
        out.append((at(np.array(x)) - e0 - height) / 0.4)
    return out


def main():
    lower = np.where(SCALE > 0.26, CENTRE - 3 * SCALE, CENTRE - SCALE)
    upper = np.where(SCALE > 0.26, CENTRE + 3 * SCALE, CENTRE + SCALE)
    lower[0] = 1.2
    with Pool(12) as pool:

        def residuals(theta):
            parts = pool.map(molecule_residuals, [(name, theta) for name in MOLECULES], chunksize=1)
            return np.r_[[r for part in parts for r in part], PENALTY * (theta - CENTRE) / SCALE]

        fit = least_squares(
            residuals,
            CENTRE,
            x_scale=SCALE,
            diff_step=0.01,
            max_nfev=11,
            xtol=1e-3,
            ftol=1e-3,
            bounds=(lower, upper),
        )
    source = (SRC / "eht/surface.rs").read_text()
    print(f"cost {fit.cost:.3f}; KAPPA {fit.x[0] - 1:.3f}, in the source {re.search(r'KAPPA: f64 = ([0-9.]+)', source)[1]}")
    for z, shells in orbitals_of(fit.x).items():
        print(f"{SYMBOL[z]:2}", "  ".join(f"{level:8.3f} {zeta:6.3f}" for _, _, level, zeta in shells))
    table = source[source.index("const GEOMETRY_PARAMS") :]
    print("\nIn the source:\n" + table[: table.index("];")])


if __name__ == "__main__":
    main()
