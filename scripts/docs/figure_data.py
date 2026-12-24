#!/usr/bin/env python3
"""Compute the numbers drawn in the algorithm figures with a released sci-form.

    pip install sci-form-rs
    python3 scripts/docs/figure_data.py            # every entry
    python3 scripts/docs/figure_data.py kmc rism   # only these

Writes ``scripts/docs/figure_data.json``, which ``algorithm_figures.py`` reads,
so drawing the SVGs needs no compiled package. Toy inputs (one-dimensional
functions, model networks) are defined here and named as such in the figure.
"""

from __future__ import annotations

import json
import math
import random
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import sci_form as s

warnings.simplefilter("ignore", DeprecationWarning)
OUT = Path(__file__).with_name("figure_data.json")
ENTRIES = {}


def entry(fn):
    ENTRIES[fn.__name__.removeprefix("d_").replace("_", "-")] = fn
    return fn


def rnd(value, digits=5):
    """Round floats recursively (significant digits) to keep the JSON small."""
    if isinstance(value, float):
        return float(f"{value:.{digits}g}")
    if isinstance(value, dict):
        return {k: rnd(v, digits) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [rnd(v, digits) for v in value]
    return value


def mol(smiles, seed=42):
    m = s.embed(smiles, seed)
    return list(m.elements), list(m.coords)


def xyz(coords):
    return [list(coords[i:i + 3]) for i in range(0, len(coords), 3)]


def bonds(smiles):
    return [[b[0], b[1], str(b[2])] for b in s.embed(smiles, 42).bonds]


def fit_tree(xs, ys, depth, leaf=1):
    """One-feature regression tree (least-squares splits); only for the 1D figures."""
    mean = sum(ys) / len(ys)
    best = None
    for cut in sorted(set(xs))[:-1]:
        lo = [b for a, b in zip(xs, ys) if a <= cut]
        hi = [b for a, b in zip(xs, ys) if a > cut]
        if min(len(lo), len(hi)) < leaf:
            continue
        sse = sum((b - sum(g) / len(g)) ** 2 for g in (lo, hi) for b in g)
        if best is None or sse < best[0]:
            nxt = min(a for a in xs if a > cut)
            best = (sse, cut, (cut + nxt) / 2)
    if depth == 0 or best is None:
        return lambda x: mean
    cut, mid = best[1], best[2]
    side = [fit_tree([a for a in xs if (a > cut) == hi], [b for a, b in zip(xs, ys) if (a > cut) == hi], depth - 1, leaf) for hi in (False, True)]
    return lambda x: side[x > mid](x)


@entry
def d_active_learning():
    f = lambda x: math.sin(3 * x) + 0.5 * x
    rng = random.Random(3)
    X = [[x] for x in (0.05, 0.2, 0.3, 0.42, 0.55, 0.7, 0.85, 1.0, 1.15, 1.3, 2.35, 2.5, 2.65, 2.8, 2.95)]
    y = [f(x[0]) + rng.gauss(0, 0.05) for x in X]
    trees = []
    for _ in range(40):
        pick = [rng.randrange(len(X)) for _ in X]
        trees.append(fit_tree([X[i][0] for i in pick], [y[i] for i in pick], 4))
    predict = lambda x: [t(x) for t in trees]
    grid = [[3 * i / 90] for i in range(91)]
    votes = [predict(g[0]) for g in grid]
    mean = [sum(v) / len(v) for v in votes]
    spread = [math.sqrt(sum((a - m) ** 2 for a in v) / len(v)) for v, m in zip(votes, mean)]
    cal = [[rng.uniform(0, 3)] for _ in range(60)]
    cy = [f(x[0]) + rng.gauss(0, 0.05) for x in cal]
    cp = [sum(predict(x[0])) / len(trees) for x in cal]
    q = json.loads(s.conformal_calibrate(cp, cy, 0.9))
    return dict(X=[x[0] for x in X], y=y, grid=[g[0] for g in grid], mean=mean, truth=[f(g[0]) for g in grid],
                res=sorted(abs(a - b) for a, b in zip(cp, cy)), q=q, spread=spread)


@entry
def d_canonical_smiles():
    return {k: s.to_canonical_smiles(k) for k in ("OCC", "C(O)C", "CCO", "Cc1ccccc1", "c1ccccc1C", "c1cc(C)ccc1")}


@entry
def d_configuration_interaction():
    e, c = mol("O")
    r = s.compute_cisd(e, c, n_states=5)
    return {k: getattr(r, k) for k in dir(r) if k[0] != "_" and isinstance(getattr(r, k), (int, float, bool))} | dict(
        exc=[{k: getattr(x, k) for k in dir(x) if k[0] != "_" and not callable(getattr(x, k))} for x in r.excitations])


@entry
def d_conformer_ensembles():
    r = [s.embed("CCCCCC", 42 + i) for i in range(14)]
    cs = [m.coords for m in r]
    M = s.compute_rmsd_matrix(cs)
    b = s.butina_cluster(cs, 1.45)
    return dict(M=[list(x) for x in M], cl={k: getattr(b, k) for k in dir(b) if k[0] != "_" and not callable(getattr(b, k))})


@entry
def d_empirical_pka():
    out = {}
    for m in ("O=C(O)c1ccccc1O", "NCC(=O)O"):
        r = s.compute_empirical_pka(m)
        out[m] = {k: [{a: getattr(x, a) for a in dir(x) if a[0] != "_"} for x in getattr(r, k)] for k in ("acidic_sites", "basic_sites")}
    return out


@entry
def d_kmc():
    step = lambda n, g, r, p: {"step": {"step_id": n, "activation_free_energy_ev": g, "reaction_free_energy_ev": 0.0, "prefactor_s_inv": None},
                               "reactants": r, "products": p}
    cfg = dict(species=[dict(id="A", initial_count=60), dict(id="B", initial_count=0), dict(id="C", initial_count=0)],
               steps=[step("A->B", 0.60, [[0, 1]], [[1, 1]]), step("B->A", 0.62, [[1, 1]], [[0, 1]]), step("B->C", 0.63, [[1, 1]], [[2, 1]])],
               state=dict(temperature_k=298.15, pressure_bar=1.0), max_events=400, max_time_s=1.0, seed=7, frame_stride=1)
    r = json.loads(s.run_kinetic_monte_carlo(json.dumps(cfg)))
    k = [json.loads(json.dumps(getattr(s.compute_htst_rate(g, 0.0, 298.15), "forward_rate_s_inv", None))) for g in (0.60, 0.62, 0.63)]
    return dict(k=k, t=[f["time_s"] for f in r["frames"]], n=[f["counts"] for f in r["frames"]], events=r["events"][:12])


@entry
def d_microkinetic_networks():
    st = lambda n, g, r: dict(step_id=n, activation_free_energy_ev=g, reaction_free_energy_ev=r, prefactor_s_inv=None)
    net = dict(species=["A", "B", "C"], steps=[st("A->B", 0.60, -0.02), st("B->C", 0.62, -0.05)],
               stoichiometry=[[[0, -1.0], [1, 1.0]], [[1, -1.0], [2, 1.0]]], initial_populations=[1.0, 0.0, 0.0],
               total_time_s=0.02, n_frames=60, state=dict(temperature_k=298.15, pressure_bar=1.0))
    k = [(r.forward_rate_s_inv, r.reverse_rate_s_inv) for r in (s.compute_htst_rate(0.60, -0.02, 298.15), s.compute_htst_rate(0.62, -0.05, 298.15))]
    a, b, c = 1.0, 0.0, 0.0
    n, dt, frames = 6000, 0.02 / 6000, []
    for i in range(n + 1):          # same mass-action ODEs, for the drawn curves
        if i % 100 == 0:
            frames.append([i * dt, a, b, c])
        r1, r2 = k[0][0] * a - k[0][1] * b, k[1][0] * b - k[1][1] * c
        a, b, c = a - dt * r1, b + dt * (r1 - r2), c + dt * r2
    return dict(k=k, frames=frames, diagnostics=json.loads(s.solve_microkinetic_network(json.dumps(net), 60)))


@entry
def d_enhanced_sampling():
    e, c = mol("CCCC")
    cfg = dict(cv=dict(kind="dihedral", i=0, j=1, k=2, l=3), height_kcal_mol=0.25, sigma=0.3, bias_factor=8.0, pace_steps=250,
               temperature_k=300.0, dt_fs=0.5, friction_ps_inv=5.0, max_steps=400000, seed=42, grid_min=-math.pi, grid_max=math.pi, grid_bins=73, trace_stride=1000)
    r = json.loads(s.run_uff_metadynamics("CCCC", c, json.dumps(cfg)))
    grid = [-math.pi + i * 2 * math.pi / 72 for i in range(73)]
    bias = []                      # bias after 15, 150 and all Gaussians (periodic CV)
    for m in (20, 200, len(r["gaussians"])):
        bias.append([sum(g["height_kcal_mol"] * math.exp(-0.5 * (((x - g["center"] + math.pi) % (2 * math.pi) - math.pi) / g["sigma"]) ** 2)
                         for g in r["gaussians"][:m]) for x in grid])
    return dict(grid=grid, bias=bias, fes=r["free_energy"]["values"], heights=[g["height_kcal_mol"] for g in r["gaussians"]][::12], total=len(r["gaussians"]),
                cv=[p["cv"] for p in r["cv_trace"]][::3])


@entry
def d_free_energy():
    rng = random.Random(5)
    ks, mu = [1.0, 2.0, 4.0], [0.0, 0.6, 1.2]
    samples = []
    for i in range(3):
        for _ in range(300):
            x = rng.gauss(mu[i], 1 / math.sqrt(ks[i]))
            samples.append(dict(origin_state=i, reduced_potentials=[0.5 * k * (x - m) ** 2 for k, m in zip(ks, mu)]))
    out = dict(mbar=json.loads(s.estimate_free_energy(json.dumps(samples), "mbar", json.dumps(dict(n_states=3)))))
    out["exact"] = [0.5 * math.log(k / ks[0]) for k in ks]
    return out


@entry
def d_gcmc():
    a = 12.0
    atoms = [dict(position=[x * a / 2, y * a / 2, z * a / 2], epsilon_kcal_mol=0.45, sigma_angstrom=3.4, charge=0.0)
             for x in range(2) for y in range(2) for z in range(2)]
    fw = dict(cell=dict(lattice=[[a, 0, 0], [0, a, 0], [0, 0, a]]), atoms=atoms)
    cfg = dict(temperature_k=300.0, pressures_bar=[1, 3, 6, 10, 20, 35, 50, 80, 120], equilibration_steps=40000, production_steps=120000, sample_interval=20)
    return json.loads(s.compute_gcmc_isotherm(json.dumps(fw), json.dumps(dict(epsilon_kcal_mol=0.294, sigma_angstrom=3.73, charge=0.0)), json.dumps(cfg)))


@entry
def d_rism():
    n, L, T, rho = 32, 16.0, 300.0, 0.02
    kT = 0.0019872 * T
    bu = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                d = [(c + 0.5) * L / n - L / 2 for c in (i, j, k)]
                r = max(math.sqrt(sum(x * x for x in d)), 1.5)
                sr = (3.2 / r) ** 6
                bu.append(4 * 0.25 * (sr * sr - sr) / kT)
    chi = []                       # model susceptibility of a dense liquid: chi(0) small, peak at the packing distance
    fr = lambda i: (i if i <= n // 2 else i - n) * 2 * math.pi / L
    for i in range(n):
        for j in range(n):
            for k in range(n):
                q = math.sqrt(fr(i) ** 2 + fr(j) ** 2 + fr(k) ** 2)
                chi.append(1 - 0.75 * math.exp(-(q / 1.3) ** 2) + 0.7 * math.exp(-((q - 2.1) / 0.45) ** 2))
    r = json.loads(s.solve_3d_rism(bu, chi, json.dumps(dict(nx=n, ny=n, nz=n, box_length_angstrom=L, temperature_k=T,
              bulk_density_angstrom3=rho, max_iterations=200, mixing=0.5, tolerance=1e-6))))
    g = r.pop("g")
    m = n // 2
    r.update(slice=[[g[(i * n + j) * n + m] for j in range(n)] for i in range(n)], line=[g[(m * n + m) * n + k] for k in range(m, n)], h=L / n)
    return {k: v for k, v in r.items() if not (isinstance(v, list) and len(v) > 1000)}


def pub(obj):
    """Public plain attributes of a result object, as JSON-ready values."""
    out = {}
    for k in dir(obj):
        if k[0] == "_":
            continue
        v = getattr(obj, k)
        if callable(v):
            continue
        out[k] = conv(v)
    return out


def conv(v):
    if isinstance(v, (int, float, str, bool, type(None))):
        return v
    if isinstance(v, dict):
        return {str(k): conv(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [conv(x) for x in v]
    if hasattr(v, "tolist"):
        return conv(v.tolist())
    return pub(v)


METHYL = ([6, 1, 1, 1], [0, 0, 0, 1.079, 0, 0, -0.5395, 0.934441, 0, -0.5395, -0.934441, 0])
CO2 = ([6, 8, 8], [0, 0, 0, 1.16, 0, 0, -1.16, 0, 0])


@entry
def d_epr():
    out = {}
    for name, (e, c) in dict(CH3=METHYL, H=([1], [0.0, 0.0, 0.0])).items():
        out[name] = json.loads(s.compute_epr_hyperfine(e, c))
    return out


@entry
def d_open_shell_hf():
    drop = lambda r: {k: v for k, v in r.items() if "coefficients" not in k}
    return dict(uhf=drop(pub(s.compute_uhf(*METHYL, 0, 2))), rohf=drop(pub(s.compute_rohf(*METHYL, 0, 2))))


@entry
def d_fluorescence():
    e, c = mol("C=O")
    r = pub(s.compute_fluorescence(e, c, e_max=12.0))
    a = pub(s.compute_stda_uvvis(e, c, e_max=12.0))
    thin = lambda x, y: [[round(p, 3), round(q, 4)] for p, q in list(zip(x, y))[::4]]
    top = max(a["absorptivity"])
    return dict(emission=thin(r["energies_ev"], r["intensity"]), absorption=thin(a["energies_ev"], [v / top for v in a["absorptivity"]]),
                excitations=a["excitations"], e_abs=r["absorption_energy_ev"], e_em=r["emission_energy_ev"], tau=r["radiative_lifetime_ns"], kasha=r["kasha"])


@entry
def d_framework_optimization():
    e, c = mol("CCO")
    c = [x + 0.12 * math.sin(7.3 * i) for i, x in enumerate(c)]
    hist = []
    for n in (1, 2, 3, 4, 6, 8, 10, 14, 18, 24, 30, 40, 60, 90):
        r = [pub(s.optimize_framework("CCO", c, method=m, max_iter=n, force_tol=0.02)) for m in ("bfgs", "steepest_descent")]
        hist.append([n] + [[x[k] for k in ("energy", "max_force", "n_iterations", "converged") if k in x] for x in r])
    return dict(hist=hist, keys=[k for k in r[0] if k != "coords"])


@entry
def d_getaway():
    e, c = mol("CCO")
    return dict(r=pub(s.compute_getaway(e, c)), xyz=xyz(c), e=e, bonds=bonds("CCO"))


@entry
def d_whim():
    e, c = mol("Cc1ccccc1")
    return dict(r={w: pub(s.compute_whim(e, c, w)) for w in ("unit", "mass")}, xyz=xyz(c), e=e, bonds=bonds("Cc1ccccc1"))


def ferrocene():
    e, c = [26], [0.0, 0.0, 0.0]
    for z in (1.65, -1.65):
        for i in range(5):
            a = 2 * math.pi * i / 5
            e.append(6)
            c += [1.215 * math.cos(a), 1.215 * math.sin(a), z]
        for i in range(5):
            a = 2 * math.pi * i / 5
            e.append(1)
            c += [2.295 * math.cos(a), 2.295 * math.sin(a), z]
    return e, c


@entry
def d_hapticity():
    e, c = ferrocene()
    return dict(r=pub(s.detect_hapticity(e, c)), xyz=xyz(c), e=e)


@entry
def d_metal_topology():
    e, c = [78, 17, 17, 17, 17], [0, 0, 0, 2.3, 0, 0, -2.3, 0, 0, 0, 2.3, 0, 0, -2.3, 0]
    return dict(r=pub(s.compute_topology(e, [float(x) for x in c])))


@entry
def d_hybrid_dft():
    e, c = mol("O")
    keep = lambda r: {k: v for k, v in r.items() if "coefficients" not in k and k != "density"}
    return dict(pbe0=keep(json.loads(s.compute_pbe0_energy(e, c))), pbe=pub(s.alpha.alpha_compute_dft(e, c, "pbe")))


@entry
def d_implicit_solvation():
    e, c = mol("CCO")
    q = s.compute_charges("CCO").charges
    return dict(np=pub(s.compute_nonpolar_solvation(e, c)), gb=pub(s.compute_gb_solvation(e, c, q)), sasa=pub(s.compute_sasa(e, c)), q=q, e=e)


@entry
def d_ir_peak_assignment():
    e, c = mol("CC(C)=O")
    return pub(s.assign_peaks([2960.0, 1715.0, 1420.0, 1360.0, 1220.0], [0.6, 1.0, 0.4, 0.5, 0.5], e))


@entry
def d_molecular_dynamics():
    e, c = mol("CCO")
    out = {}
    for name, r in dict(nve=s.compute_md_trajectory("CCO", c, 400, 0.5, 42),
                        nvt=s.compute_md_trajectory_nvt("CCO", c, 400, 0.5, 42, 300.0, 50.0)).items():
        d = pub(r)
        fr = d.pop("frames")
        out[name] = dict(d, f=[[f.get(k) for k in ("time_fs", "potential_energy_kcal_mol", "kinetic_energy_kcal_mol", "temperature_k")] for f in fr[::4]], keys=[k for k in fr[0]])
    return out


@entry
def d_mp2():
    e, c = mol("O")
    return json.loads(s.compute_mp2_energy(e, c))


@entry
def d_nmr_all():
    out = {}
    for z in range(1, 119):
        try:
            iso = s.active_nmr_isotopes(z)
        except Exception:
            iso = []
        if iso:
            out[z] = [i["mass_number"] for i in (json.loads(iso) if isinstance(iso, str) else map(pub, iso))]
    return out


@entry
def d_periodic_molecules():
    g = pub(s.space_group_by_number(14))
    g.pop("operations", None)
    m = pub(s.build_periodic_molecule([6, 6], [[0.0, 0.0, 0.0], [1 / 3, 2 / 3, 0.0]], 2.46, 2.46, 10.0, 90.0, 90.0, 120.0))
    return dict(g={k: v for k, v in g.items() if len(json.dumps(v)) < 400}, m=m)


@entry
def d_property_ensemble():
    return pub(s.predict_ensemble("CC(=O)Oc1ccccc1C(=O)O"))


@entry
def d_qmmm():
    sys_ = dict(qm_elements=[8, 1, 1], qm_positions=[[0, 0, 0], [0.9572, 0, 0], [-0.239987, 0.927297, 0]],
                mm_elements=[8, 1, 1], mm_positions=[[2.75, 0.0, 0.0], [3.33, 0.76, 0.0], [3.33, -0.76, 0.0]], mm_charges=[-0.834, 0.417, 0.417])
    return dict(r=json.loads(s.compute_qmmm_energy(json.dumps(sys_), "{}")), sys=sys_)


@entry
def d_raman():
    return json.loads(s.compute_raman_spectrum("O=C=O", [8, 6, 8], [-1.16, 0, 0, 0, 0, 0, 1.16, 0, 0], 0.01))


@entry
def d_vcd_roa():
    e, c = mol("C[C@H](O)F")
    m = [x if i % 3 else -x for i, x in enumerate(c)]
    a = json.loads(s.compute_vcd_spectrum("C[C@H](O)F", e, c))
    b = json.loads(s.compute_vcd_spectrum("C[C@@H](O)F", e, m))
    pick = lambda r: [[x["frequency_cm1"], x["rotational_strength"]] for x in r["modes"]]
    return dict(a=pick(a), b=pick(b), keys=list(a["modes"][0]))


@entry
def d_rdf_descriptors():
    e, c = mol("CCO")
    return dict(r=pub(s.compute_rdf(e, c, None, 100.0, 5.0, 200)), xyz=xyz(c), e=e)


@entry
def d_reaction_networks():
    cfg = dict(initial_species=["CCO"], max_depth=3, max_species=20, rules=[
        dict(name="dehydration", reactants=["CCO"], products=["C=C", "O"], barrier_ev=1.4, prefactor_s_inv=1e13),
        dict(name="oxidation", reactants=["CCO"], products=["CC=O"], barrier_ev=0.9, prefactor_s_inv=1e13),
        dict(name="oxidation 2", reactants=["CC=O"], products=["CC(=O)O"], barrier_ev=0.8, prefactor_s_inv=1e13),
        dict(name="decarbonylation", reactants=["CC=O"], products=["C", "[C-]#[O+]"], barrier_ev=1.6, prefactor_s_inv=1e13)])
    return json.loads(s.discover_template_network(json.dumps(cfg)))


@entry
def d_smirks_adapter():
    return pub(s.apply_smirks("[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]", "CC(=O)O"))


@entry
def d_redox_pka():
    return pub(s.compute_pka("OC=O", "[O-]C=O", "CC(=O)O", "CC(=O)[O-]", 4.76))


@entry
def d_relative_redox():
    # closed-shell two-electron couple: quinone + 2 e- -> dianion, reference methylquinone
    return pub(s.compute_redox_potential("O=C1C=CC(=O)C=C1", "[O-]c1ccc([O-])cc1", 2.0, "O=C1C=CC(=O)C(C)=C1", "[O-]c1ccc([O-])c(C)c1", 0.0))


@entry
def d_rings_stereo():
    m = "C[C@H](N)C(=O)O"
    e, c = mol(m)
    m2 = "C/C=C/C"
    return dict(naph=pub(s.compute_sssr("c1ccc2ccccc2c1")), nor=pub(s.compute_sssr("C1CC2CCC1C2")),
                ala=pub(s.stereo_analysis(m, c)), but=pub(s.stereo_analysis(m2, s.embed(m2, 42).coords)), xyz=xyz(c), e=e)


@entry
def d_surface_area():
    out = {}
    for m in ("CCO", "c1ccccc1"):
        e, c = mol(m)
        out[m] = pub(s.compute_sasa(e, c))
    return out


@entry
def d_transition_state_theory():
    T = [250 + 10 * i for i in range(36)]
    return dict(T=T, k=[[s.compute_htst_rate(g, -0.2, t).forward_rate_s_inv for t in T] for g in (0.4, 0.6, 0.8)],
                one=pub(s.compute_htst_rate(0.6, -0.2, 298.15)))


@entry
def d_tree_models():
    f = lambda x: math.sin(2.2 * x) + 0.4 * x
    rng = random.Random(11)
    xs = [i * 0.1 + 0.02 for i in range(30)]
    ys = [f(x) + rng.gauss(0, 0.12) for x in xs]
    grid = [3 * i / 120 for i in range(121)]
    one = fit_tree(xs, ys, 3)
    trees = []
    for _ in range(50):
        p = [rng.randrange(30) for _ in xs]
        trees.append(fit_tree([xs[i] for i in p], [ys[i] for i in p], 3))
    base, res, stages, fs = sum(ys) / 30, None, {}, []
    pred = [base] * 30
    for n in range(1, 61):
        h = fit_tree(xs, [y - p for y, p in zip(ys, pred)], 2)
        fs.append(h)
        pred = [p + 0.1 * h(x) for p, x in zip(pred, xs)]
        if n in (1, 10, 60):
            stages[n] = [base + 0.1 * sum(h(g) for h in fs) for g in grid]
    return dict(xs=xs, ys=ys, grid=grid, trees=[[t(g) for g in grid] for t in trees[:6]], one=[one(g) for g in grid],
                forest=[sum(t(g) for t in trees) / 50 for g in grid], boost=stages)


@entry
def d_xps():
    e, c = mol("CC(=O)OC(F)(F)F")
    return dict(r=json.loads(s.compute_xps_binding_energies(e, c)))


@entry
def d_conformer_uff_search():
    r = pub(s.search_conformers("CCCC", 12, 42, 0.5))
    for m in r.get("conformers", []):
        m.pop("coords", None)
    return r


@entry
def d_gasteiger_charges():
    return [list(s.compute_charges_configured("CCO", n, 0.5, 1e-10).charges)[:3] for n in range(1, 13)]


@entry
def d_ml_descriptors():
    m = "CC(=O)Nc1ccc(O)cc1"
    return dict(d=pub(s.compute_ml_descriptors(m)), p=pub(s.predict_ml_properties(m)))


@entry
def d_ecfp_tanimoto():
    names = dict(aspirin="CC(=O)Oc1ccccc1C(=O)O", salicylic="O=C(O)c1ccccc1O", caffeine="Cn1cnc2c1c(=O)n(C)c(=O)n2C")
    fps = {k: s.compute_ecfp(v, 2, 1024) for k, v in names.items()}
    small = {k: sorted(b for b in s.compute_ecfp(v, 2, 128).on_bits) for k, v in names.items()}
    return dict(T=[[s.compute_tanimoto(a, b) for b in fps.values()] for a in fps.values()], bits=small)


@entry
def d_eht_gradient():
    from math import sin, cos, radians
    a = radians(104.5 / 2)
    geo = lambda r: ([8, 1, 1], [0.0, 0.0, 0.0, r * sin(a), r * cos(a), 0.0, -r * sin(a), r * cos(a), 0.0])
    R = [0.8 + 0.02 * i for i in range(36)]
    g = [pub(s.compute_eht_gradient(*geo(r))) for r in R]
    keys = [k for k in g[0] if isinstance(g[0][k], float)]
    e, c = geo(1.05)
    return dict(R=R, E=[x[keys[0]] if len(keys) == 1 else {k: x[k] for k in keys} for x in g], grad=g[0], a=a, opt=pub(s.optimize_geometry_eht(e, c)))


@entry
def d_uff_aromatic_heuristic():
    return {m: pub(s.compute_uff_energy_with_aromatic_heuristics(m, s.embed(m, 42).coords)) for m in ("c1ccccc1", "Cc1ccccc1", "c1ccc2ccccc2c1", "C1CCCCC1")}


@entry
def d_nmr_boltzmann_j():
    cs, es = [], []
    for sd in range(42, 62):
        c = list(s.embed("CCO", sd).coords)
        cs.append(c)
        es.append(s.compute_uff_energy("CCO", c))
    each = [[x.j_hz for x in s.compute_ensemble_j_couplings("CCO", [c], [0.0], 298.15)] for c in cs]
    avg = [pub(x) for x in s.compute_ensemble_j_couplings("CCO", cs, es, 298.15)]
    return dict(E=es, each=[list(x) for x in zip(*each)], avg=avg)


@entry
def d_wiberg_mayer():
    out = {}
    for m in ("CC", "C=C", "C#C", "C=O"):
        out[m] = pub(s.compute_bond_orders(*mol(m)))
    return out


@entry
def d_alpha_dft():
    r = pub(s.alpha.alpha_compute_dft(*mol("O"), "pbe"))
    return {k: r[k] for k in ("n_basis", "n_grid_points", "scf_iterations", "total_energy_hartree", "mulliken_charges", "xc_energy", "coulomb_energy")}


@entry
def d_alpha_eem():
    e, c = mol("CC(=O)O")
    return dict(r=pub(s.alpha.alpha_compute_eem_charges(e, c)), e=e, xyz=xyz(c), bonds=bonds("CC(=O)O"))


@entry
def d_eri_boys():
    X = [0.25 * i for i in range(61)]
    A, B = [0.0, 0.0, 0.0], lambda r: [r, 0.0, 0.0]
    R = [0.5 * i for i in range(13)]
    return dict(x=X, f=[[s.alpha.alpha_boys_function(n, x) for x in X] for n in (0, 1, 2)], R=R,
                q=[s.alpha.alpha_schwarz_bound(0.8, A, 0.8, B(r)) for r in R],
                eri=[s.alpha.alpha_eri_ssss(0.8, A, 0.8, B(r), 0.8, A, 0.8, B(r)) for r in R],
                far=[s.alpha.alpha_eri_ssss(0.8, A, 0.8, A, 0.8, B(r), 0.8, B(r)) for r in R])


@entry
def d_sdr_embedding():
    e, c = mol("C1CCCCC1")
    P = xyz(c)[:6]
    d = lambda i, j: math.dist(P[i], P[j])
    pairs = [(i, j, d(i, j)) for i in range(6) for j in range(i + 1, 6)]
    r = pub(s.alpha.alpha_sdr_embed(pairs, 6))
    return dict(r={k: v for k, v in r.items()}, pairs=pairs, P=P)


@entry
def d_riemannian_psd():
    M = [1.0, 0.9, -0.6, 0.9, 1.0, 0.7, -0.6, 0.7, 1.0]
    import numpy as np
    r = s.beta.beta_psd_projection(M, 3)
    eig = lambda a: [float(x) for x in np.linalg.eigvalsh(np.array(a).reshape(3, 3))]
    return dict(M=M, P=conv(r), eig=[eig(M), eig(conv(r))], d=conv(s.beta.beta_psd_distance(M, conv(r) if not isinstance(conv(r), dict) else M, 3)))


@entry
def d_cpm_overview():
    e, c = mol("O")
    mu = list(range(11))
    rs = [pub(s.compute_cpm_charges(e, c, m, 78.5)) for m in mu]
    mol_q = [s.compute_cpm_charges(e, c, m, 78.5, molecular=True).total_charge for m in mu]
    return dict(mu=mu, Qmol=mol_q, q=[r["charges"] for r in rs], Q=[sum(r["charges"]) for r in rs], one=rs[4])


@entry
def d_kpm_density():
    e, c = mol("O")
    return dict(mull=pub(s.beta.beta_compute_kpm_mulliken(e, c)), exact=pub(s.compute_population(e, c)))


@entry
def d_mbh_pipeline():
    m = "Cc1ccccc1"
    e, c = mol(m)
    return pub(s.beta.beta_compute_mbh_frequencies(e, c, m))


@entry
def d_alpha_mlff():
    e, c = mol("O")
    r = pub(s.alpha.alpha_compute_aevs(e, c))
    return dict(r)


def compute(name):
    return rnd(ENTRIES[name]())


def main():
    data = json.loads(OUT.read_text()) if OUT.exists() else {}
    names = sys.argv[1:] or list(ENTRIES)
    failed = 0
    with ProcessPoolExecutor(max_workers=6) as pool:
        jobs = {name: pool.submit(compute, name) for name in names}
        for name, job in jobs.items():
            try:
                data[name] = job.result()
                print(f"{name}: {len(json.dumps(data[name]))} bytes")
            except Exception as err:  # report every entry, then fail
                failed += 1
                print(f"{name}: FAILED {type(err).__name__}: {err}")
    data["_version"] = s.__version__
    OUT.write_text(json.dumps(data, ensure_ascii=False, separators=(",", ":"), sort_keys=True) + "\n", encoding="utf-8")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
