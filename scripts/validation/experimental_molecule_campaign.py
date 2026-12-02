#!/usr/bin/env python3
"""Experimental benchmark campaign for the sci-form simulation stack.

The campaign embeds a curated corpus of gas-phase molecules (SMILES), runs
several electronic-structure methods on the *same* geometry, and compares the
observables that have direct experimental counterparts:

  - PM3 heat of formation (kcal/mol) vs NIST gas-phase DeltaHf(298 K);
  - vertical ionisation potential (eV, Koopmans) from the HOMO of PM3,
    GFN1-xTB, GFN2-xTB, EHT and (optionally) HF-3c vs NIST/CCCBDB;
  - molecular dipole moment (Debye) from EHT and from the Mulliken charges
    of the semi-empirical methods vs NIST/CCCBDB;
  - ETKDGv2 embedding bond lengths vs experimental equilibrium bond lengths
    for a small reference subset.

The corpus is deliberately broad (main-group hydrides, alkanes, alkenes,
aromatics, heteroaromatics, alcohols, ethers, carbonyls, acids, esters,
amines, nitriles, halocarbons and sulfur compounds).  It is a benchmark, not
a claim that Koopmans' theorem is quantitative: the report publishes the MAE,
bias, RMSE and R^2 of every method so the comparison is honest.

Usage
-----
    python scripts/validation/experimental_molecule_campaign.py
    python scripts/validation/experimental_molecule_campaign.py --hf3c
    python scripts/validation/experimental_molecule_campaign.py --limit 5
    python scripts/validation/experimental_molecule_campaign.py \
        --cli /tmp/opencode/sci-form-gpu --tag gpu

Outputs (unless overridden):
    reports/validation/experimental-campaign-<tag>.json
    reports/validation/experimental-campaign-<tag>.md

The script only uses the Python standard library and the sci-form CLI, so it
can be re-run on any build (CPU or GPU) without installing RDKit.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CLI = REPO / "target" / "release" / "sci-form"
DEFAULT_TAG = time.strftime("2026-12-02")

#: CODATA 2018: 1 e * Angstrom expressed in Debye.
E_ANGSTROM_TO_DEBYE = 4.803_204_712_570_263

#: Elements covered by the STO-3G basis used by HF-3c in this repository.
HF3C_ELEMENTS = {1, 6, 7, 8, 9, 15, 16, 17}
HARTREE_TO_EV = 27.211_386_245_988

# ---------------------------------------------------------------------------
# Experimental corpus
# ---------------------------------------------------------------------------
# Each entry: name, SMILES, family, dhf (kcal/mol, gas, 298.15 K),
# ip (eV, vertical), dipole (Debye).  Values from NIST Chemistry WebBook and
# NIST CCCBDB (2026 evaluation).  `None` means "not used for that observable";
# we never invent a number to fill a gap.
MOLECULES = [
    # alkanes / cycloalkanes
    dict(name="methane", smiles="C", family="alkane", dhf=-17.8, ip=12.61, dipole=0.0),
    dict(name="ethane", smiles="CC", family="alkane", dhf=-20.0, ip=11.52, dipole=0.0),
    dict(name="propane", smiles="CCC", family="alkane", dhf=-25.0, ip=10.94, dipole=0.08),
    dict(name="n-butane", smiles="CCCC", family="alkane", dhf=-30.0, ip=10.63, dipole=0.05),
    dict(name="isobutane", smiles="CC(C)C", family="alkane", dhf=-32.1, ip=10.57, dipole=0.13),
    dict(name="cyclopropane", smiles="C1CC1", family="cycloalkane", dhf=12.7, ip=10.06, dipole=0.0),
    dict(name="cyclohexane", smiles="C1CCCCC1", family="cycloalkane", dhf=-29.5, ip=9.88, dipole=0.0),
    # alkenes / alkynes
    dict(name="ethylene", smiles="C=C", family="alkene", dhf=12.5, ip=10.51, dipole=0.0),
    dict(name="propene", smiles="CC=C", family="alkene", dhf=4.9, ip=9.73, dipole=0.37),
    dict(name="1,3-butadiene", smiles="C=CC=C", family="diene", dhf=26.0, ip=9.07, dipole=0.0),
    dict(name="acetylene", smiles="C#C", family="alkyne", dhf=54.2, ip=11.40, dipole=0.0),
    # aromatics
    dict(name="benzene", smiles="c1ccccc1", family="aromatic", dhf=19.8, ip=9.24, dipole=0.0),
    dict(name="toluene", smiles="Cc1ccccc1", family="aromatic", dhf=12.0, ip=8.82, dipole=0.36),
    dict(name="naphthalene", smiles="c1ccc2ccccc2c1", family="aromatic", dhf=36.1, ip=8.12, dipole=0.0),
    dict(name="styrene", smiles="C=Cc1ccccc1", family="aromatic", dhf=35.2, ip=8.47, dipole=0.13),
    dict(name="phenol", smiles="Oc1ccccc1", family="aromatic", dhf=-23.0, ip=8.50, dipole=1.22),
    dict(name="aniline", smiles="Nc1ccccc1", family="aromatic", dhf=20.0, ip=7.72, dipole=1.53),
    dict(name="benzaldehyde", smiles="O=Cc1ccccc1", family="aromatic", dhf=-8.0, ip=9.53, dipole=2.98),
    dict(name="benzoic_acid", smiles="O=C(O)c1ccccc1", family="aromatic", dhf=-70.4, ip=9.73, dipole=1.70),
    dict(name="nitrobenzene", smiles="O=[N+]([O-])c1ccccc1", family="aromatic", dhf=16.1, ip=9.92, dipole=4.22),
    dict(name="benzonitrile", smiles="N#Cc1ccccc1", family="aromatic", dhf=51.5, ip=9.71, dipole=4.18),
    # heteroaromatics
    dict(name="pyridine", smiles="c1ccncc1", family="heteroaromatic", dhf=33.4, ip=9.26, dipole=2.22),
    dict(name="pyrrole", smiles="c1cc[nH]c1", family="heteroaromatic", dhf=25.0, ip=8.21, dipole=1.77),
    dict(name="furan", smiles="c1ccoc1", family="heteroaromatic", dhf=-8.3, ip=8.88, dipole=0.66),
    dict(name="thiophene", smiles="c1ccsc1", family="heteroaromatic", dhf=27.5, ip=8.87, dipole=0.52),
    dict(name="imidazole", smiles="c1c[nH]cn1", family="heteroaromatic", dhf=31.0, ip=8.80, dipole=3.61),
    # alcohols / ethers
    dict(name="water", smiles="O", family="alcohol", dhf=-57.8, ip=12.62, dipole=1.85),
    dict(name="methanol", smiles="CO", family="alcohol", dhf=-48.0, ip=10.84, dipole=1.70),
    dict(name="ethanol", smiles="CCO", family="alcohol", dhf=-56.2, ip=10.48, dipole=1.69),
    dict(name="1-propanol", smiles="CCCO", family="alcohol", dhf=-61.2, ip=10.22, dipole=1.68),
    dict(name="2-propanol", smiles="CC(C)O", family="alcohol", dhf=-65.2, ip=10.16, dipole=1.66),
    dict(name="oxirane", smiles="C1CO1", family="ether", dhf=-12.6, ip=10.56, dipole=1.89),
    dict(name="thf", smiles="C1CCOC1", family="ether", dhf=-44.0, ip=9.40, dipole=1.75),
    dict(name="1,4-dioxane", smiles="C1COCCO1", family="ether", dhf=-75.5, ip=9.13, dipole=0.45),
    # carbonyls / acids / esters
    dict(name="formaldehyde", smiles="C=O", family="carbonyl", dhf=-26.0, ip=10.88, dipole=2.33),
    dict(name="acetaldehyde", smiles="CC=O", family="carbonyl", dhf=-39.7, ip=10.23, dipole=2.75),
    dict(name="acetone", smiles="CC(C)=O", family="carbonyl", dhf=-52.0, ip=9.69, dipole=2.88),
    dict(name="formic_acid", smiles="O=CO", family="acid", dhf=-90.5, ip=11.33, dipole=1.41),
    dict(name="acetic_acid", smiles="CC(=O)O", family="acid", dhf=-103.7, ip=10.65, dipole=1.74),
    dict(name="methyl_formate", smiles="COC=O", family="ester", dhf=-83.7, ip=10.82, dipole=1.77),
    # amines / nitriles / nitro
    dict(name="ammonia", smiles="N", family="amine", dhf=-11.0, ip=10.07, dipole=1.47),
    dict(name="methylamine", smiles="CN", family="amine", dhf=-5.5, ip=8.97, dipole=1.31),
    dict(name="ethylamine", smiles="CCN", family="amine", dhf=-11.3, ip=8.86, dipole=1.22),
    dict(name="dimethylamine", smiles="CNC", family="amine", dhf=-4.4, ip=8.24, dipole=1.03),
    dict(name="trimethylamine", smiles="CN(C)C", family="amine", dhf=-5.7, ip=7.82, dipole=0.61),
    dict(name="acetonitrile", smiles="CC#N", family="nitrile", dhf=20.9, ip=12.20, dipole=3.92),
    dict(name="nitromethane", smiles="C[N+](=O)[O-]", family="nitro", dhf=-17.8, ip=11.08, dipole=3.46),
    # main-group hydrides / small inorganics
    dict(name="carbon_monoxide", smiles="[C-]#[O+]", family="inorganic", dhf=-26.4, ip=14.01, dipole=0.11),
    dict(name="carbon_dioxide", smiles="O=C=O", family="inorganic", dhf=-94.05, ip=13.78, dipole=0.0),
    dict(name="hydrogen_cyanide", smiles="C#N", family="inorganic", dhf=32.3, ip=13.60, dipole=2.98),
    dict(name="hydrogen_fluoride", smiles="[H]F", family="inorganic", dhf=-65.3, ip=16.04, dipole=1.83),
    dict(name="hydrogen_chloride", smiles="[H]Cl", family="inorganic", dhf=-22.1, ip=12.75, dipole=1.11),
    dict(name="phosphine", smiles="P", family="inorganic", dhf=1.3, ip=9.87, dipole=0.58),
    dict(name="silane", smiles="[SiH4]", family="inorganic", dhf=8.2, ip=11.00, dipole=0.0),
    # halocarbons
    dict(name="chloromethane", smiles="CCl", family="halocarbon", dhf=-19.6, ip=11.29, dipole=1.90),
    dict(name="dichloromethane", smiles="C(Cl)Cl", family="halocarbon", dhf=-22.8, ip=11.33, dipole=1.60),
    dict(name="chloroform", smiles="C(Cl)(Cl)Cl", family="halocarbon", dhf=-24.8, ip=11.42, dipole=1.04),
    dict(name="carbon_tetrachloride", smiles="ClC(Cl)(Cl)Cl", family="halocarbon", dhf=-22.9, ip=11.47, dipole=0.0),
    dict(name="fluoromethane", smiles="CF", family="halocarbon", dhf=-56.0, ip=12.55, dipole=1.86),
    dict(name="difluoromethane", smiles="C(F)F", family="halocarbon", dhf=-108.1, ip=12.79, dipole=1.97),
    dict(name="trifluoromethane", smiles="C(F)(F)F", family="halocarbon", dhf=-166.2, ip=13.86, dipole=1.65),
    dict(name="tetrafluoromethane", smiles="FC(F)(F)F", family="halocarbon", dhf=-223.0, ip=16.20, dipole=0.0),
    dict(name="bromomethane", smiles="CBr", family="halocarbon", dhf=-8.4, ip=10.54, dipole=1.82),
    dict(name="iodomethane", smiles="CI", family="halocarbon", dhf=3.3, ip=9.54, dipole=1.62),
    # sulfur
    dict(name="methanethiol", smiles="CS", family="sulfur", dhf=-5.5, ip=9.44, dipole=1.52),
    dict(name="dimethyl_sulfide", smiles="CSC", family="sulfur", dhf=-8.9, ip=8.69, dipole=1.50),
    dict(name="dmso", smiles="CS(=O)C", family="sulfur", dhf=-35.8, ip=9.10, dipole=3.96),
    # Challenging functional groups highlighted by the internal 120-molecule
    # benchmark (tests/regression/test_benchmark_100.rs).  Values copied from
    # tests/fixtures/benchmark_100_molecules.json (NIST/CCCBDB).
    dict(name="diazomethane", smiles="[CH2]=[N+]=[N-]", family="diazo", dhf=48.3, ip=9.00, dipole=1.50),
    dict(name="sulfur_dioxide", smiles="O=S=O", family="sulfur", dhf=-70.93, ip=12.35, dipole=1.633),
    dict(name="allene", smiles="C=C=C", family="diene", dhf=45.55, ip=10.20, dipole=0.0),
    dict(name="indole", smiles="c1ccc2[nH]ccc2c1", family="heteroaromatic", dhf=39.5, ip=7.76, dipole=2.11),
    dict(name="isoxazole", smiles="c1conc1", family="heteroaromatic", dhf=3.0, ip=9.96, dipole=2.95),
    dict(name="nitric_acid", smiles="[O-][N+](=O)O", family="inorganic", dhf=-32.1, ip=11.95, dipole=2.17),
    dict(name="thiazole", smiles="c1cscn1", family="heteroaromatic", dhf=32.2, ip=9.50, dipole=1.61),
    dict(name="cyanamide", smiles="NC#N", family="nitrile", dhf=16.0, ip=10.40, dipole=4.28),
]

#: Experimental equilibrium bond lengths (Angstrom) used to check the
#: ETKDGv2 embedding that feeds every method.  Source: NIST CCCBDB.
#: Each item: (element_a, element_b, bond_order, r_exp).
GEOMETRY_REFERENCES = {
    "water": [(1, 8, "SINGLE", 0.9572)],
    "methane": [(1, 6, "SINGLE", 1.0870)],
    "ethane": [(6, 6, "SINGLE", 1.534)],
    "ethylene": [(6, 6, "DOUBLE", 1.339)],
    "acetylene": [(6, 6, "TRIPLE", 1.203)],
    "benzene": [(6, 6, "AROMATIC", 1.397)],
    "ammonia": [(1, 7, "SINGLE", 1.0124)],
    "methanol": [(6, 8, "SINGLE", 1.427)],
    "formaldehyde": [(6, 8, "DOUBLE", 1.203)],
    "acetaldehyde": [(6, 8, "DOUBLE", 1.216)],
    "acetone": [(6, 8, "DOUBLE", 1.222)],
    "pyridine": [(6, 7, "AROMATIC", 1.340)],
    "chloromethane": [(6, 17, "SINGLE", 1.781)],
    "dichloromethane": [(6, 17, "SINGLE", 1.772)],
    "chloroform": [(6, 17, "SINGLE", 1.758)],
    "acetonitrile": [(6, 7, "TRIPLE", 1.157)],
    "carbon_dioxide": [(6, 8, "DOUBLE", 1.160)],
    "hydrogen_cyanide": [(6, 7, "TRIPLE", 1.156)],
    "hydrogen_fluoride": [(1, 9, "SINGLE", 0.917)],
    "hydrogen_chloride": [(1, 17, "SINGLE", 1.275)],
}


# ---------------------------------------------------------------------------
# CLI plumbing
# ---------------------------------------------------------------------------
def run_cli(cli: Path, args: list[str], timeout: float) -> dict:
    """Run one CLI command and return a structured result with timing."""
    started = time.perf_counter()
    try:
        proc = subprocess.run(
            [str(cli), *args],
            capture_output=True,
            text=True,
            timeout=timeout,
            env={**os.environ, "RAYON_NUM_THREADS": "1"},
        )
    except subprocess.TimeoutExpired:
        return {
            "ok": False,
            "error": f"timeout after {timeout:.0f} s",
            "seconds": time.perf_counter() - started,
        }
    elapsed = time.perf_counter() - started
    if proc.returncode != 0:
        return {
            "ok": False,
            "error": (proc.stderr.strip() or proc.stdout.strip())[-800:],
            "seconds": elapsed,
        }
    try:
        return {"ok": True, "data": json.loads(proc.stdout), "seconds": elapsed}
    except json.JSONDecodeError as exc:
        return {
            "ok": False,
            "error": f"invalid JSON: {exc}; output={proc.stdout[:400]!r}",
            "seconds": elapsed,
        }


def mulliken_dipole(charges: list[float], coords: list[float]) -> float | None:
    """Classical dipole from Mulliken charges (e) and coordinates (A)."""
    if not charges or len(coords) != 3 * len(charges):
        return None
    x = y = z = 0.0
    for i, q in enumerate(charges):
        x += q * coords[3 * i]
        y += q * coords[3 * i + 1]
        z += q * coords[3 * i + 2]
    return E_ANGSTROM_TO_DEBYE * math.sqrt(x * x + y * y + z * z)


def bond_lengths(elements: list[int], coords: list[float], bonds: list[list]) -> dict:
    """Mean bond length per (Z_a, Z_b, order), in Angstrom."""
    grouped: dict[tuple[int, int, str], list[float]] = {}
    for bond in bonds:
        i, j, order = bond[0], bond[1], bond[2]
        za, zb = sorted((elements[i], elements[j]))
        key = (za, zb, str(order))
        dx = coords[3 * i] - coords[3 * j]
        dy = coords[3 * i + 1] - coords[3 * j + 1]
        dz = coords[3 * i + 2] - coords[3 * j + 2]
        grouped.setdefault(key, []).append(math.sqrt(dx * dx + dy * dy + dz * dz))
    return {key: statistics.fmean(values) for key, values in grouped.items()}


def optimize_pm3(cli: Path, elements: list[int], coords: list[float],
                 max_steps: int, gtol: float, timeout: float) -> dict:
    """Minimise the PM3 heat of formation with a clamped steepest-descent walk.

    The CLI exposes the analytic PM3 gradient (`pm3-gradient`), so the
    campaign can relax the ETKDG geometry on the PM3 surface without a Rust
    harness.  A plain steepest-descent step with Armijo backtracking is
    enough here: the molecules are small, the gradient is analytic, and the
    objective is a single scalar (the heat of formation).  The function
    returns the final geometry, the final DeltaHf and the convergence data.
    """
    x = list(coords)
    elements_json = json.dumps(elements)
    started = time.perf_counter()

    def energy_gradient(point: list[float]) -> tuple[float, list[float]] | None:
        energy = run_cli(cli, ["pm3", elements_json, json.dumps(point)], timeout)
        if not energy["ok"]:
            return None
        gradient = run_cli(cli, ["pm3-gradient", elements_json, json.dumps(point)], timeout)
        if not gradient["ok"]:
            return None
        flat = [component for atom in gradient["data"]["gradients"] for component in atom]
        return energy["data"]["heat_of_formation"], flat

    first = energy_gradient(x)
    if first is None:
        return {"ok": False, "error": "PM3 energy/gradient failed", "seconds": time.perf_counter() - started}
    energy, gradient = first
    initial_energy = energy
    iterations = 0
    gnorm = math.sqrt(sum(g * g for g in gradient))
    for iterations in range(1, max_steps + 1):
        if gnorm < gtol:
            break
        step = min(0.15, 0.4 / gnorm)
        accepted = False
        for _ in range(15):
            trial = [xi - step * gi for xi, gi in zip(x, gradient)]
            result = energy_gradient(trial)
            if result is None:
                break
            trial_energy, trial_gradient = result
            if trial_energy < energy - 1e-5 * step * gnorm * gnorm:
                x, energy, gradient = trial, trial_energy, trial_gradient
                gnorm = math.sqrt(sum(g * g for g in gradient))
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
    return {
        "ok": True,
        "coords": x,
        "dhf": energy,
        "initial_dhf": initial_energy,
        "iterations": iterations,
        "gradient_norm": gnorm,
        "converged": gnorm < gtol,
        "seconds": time.perf_counter() - started,
    }



# ---------------------------------------------------------------------------
# One molecule
# ---------------------------------------------------------------------------
def analyze_molecule(cli: Path, mol: dict, methods: list[str], hf3c: bool,
                     hf3c_max_heavy: int, optimize_pm3_geometry: bool,
                     opt_max_steps: int, opt_gtol: float,
                     timeout: float) -> dict:
    entry: dict = {
        "name": mol["name"],
        "smiles": mol["smiles"],
        "family": mol["family"],
        "experiment": {"dhf": mol["dhf"], "ip": mol["ip"], "dipole": mol["dipole"]},
        "methods": {},
        "issues": [],
    }

    embedded = run_cli(cli, ["embed", mol["smiles"], "--seed", "42", "--format", "json"], timeout)
    entry["embed"] = {
        "ok": embedded["ok"],
        "seconds": embedded["seconds"],
        "error": embedded.get("error"),
    }
    if not embedded["ok"]:
        entry["issues"].append({"stage": "embed", "message": embedded["error"]})
        return entry

    data = embedded["data"]
    elements = data["elements"]
    etkdg_coords = data["coords"]
    coords = list(etkdg_coords)
    entry["n_atoms"] = len(elements)
    entry["elements"] = elements
    entry["coords"] = coords
    entry["embed"]["n_atoms"] = len(elements)
    entry["embed"]["bonds"] = len(data.get("bonds", []))

    # Geometry check of the ETKDGv2 embedding itself.
    refs = GEOMETRY_REFERENCES.get(mol["name"])
    if refs:
        lengths = bond_lengths(elements, etkdg_coords, data.get("bonds", []))
        checks = []
        for za, zb, order, r_exp in refs:
            key = tuple(sorted((za, zb))) + (order,)
            r_calc = lengths.get(key)
            checks.append(
                {
                    "bond": f"{za}-{zb} {order.lower()}",
                    "r_exp": r_exp,
                    "r_calc": r_calc,
                    "delta": None if r_calc is None else r_calc - r_exp,
                }
            )
        entry["geometry"] = checks

    # Relax the conformer on the PM3 surface.  PM3's heat of formation is
    # strongly geometry dependent (a strained ETKDG fused ring can look like a
    # 90 kcal/mol error), so the campaign uses the PM3 minimum as the common
    # geometry for every method.  The legacy PM3 path (Z > 17) is known to be
    # unphysical and is skipped here; that failure is reported instead.
    entry["geometry_source"] = "etkdg"
    entry["pm3_optimization"] = None
    pm3_trusted = True
    if optimize_pm3_geometry and all(z <= 17 for z in elements):
        opt = optimize_pm3(cli, elements, coords, opt_max_steps, opt_gtol, timeout)
        entry["pm3_optimization"] = {
            key: opt.get(key)
            for key in ("ok", "initial_dhf", "dhf", "iterations", "gradient_norm",
                        "converged", "seconds", "error")
            if key in opt
        }
        if opt.get("ok"):
            if opt["converged"]:
                coords = opt["coords"]
                entry["coords"] = coords
                entry["geometry_source"] = "pm3-optimized"
            else:
                # The PM3 relaxation did not reach a minimum; using its last
                # point as the common geometry would contaminate every other
                # method.  Keep the ETKDG geometry and mark PM3 untrusted.
                pm3_trusted = False
                entry["geometry_source"] = "etkdg (pm3-opt failed)"
                entry["issues"].append(
                    {"stage": "pm3-opt", "message": f"PM3 optimization stopped at |g|={opt['gradient_norm']:.3f} eV/A"}
                )
        else:
            pm3_trusted = False
            entry["geometry_source"] = "etkdg (pm3-opt failed)"
            entry["issues"].append({"stage": "pm3-opt", "message": opt.get("error", "optimization failed")})
    elif optimize_pm3_geometry:
        pm3_trusted = False
        entry["issues"].append(
            {
                "stage": "pm3",
                "message": (
                    "PM3 legacy path (Z > 17) is unvalidated; the heat of formation "
                    "and gradient are not physically meaningful, so no PM3 "
                    "optimization or PM3 observable is trusted for this molecule."
                ),
            }
        )

    def record(method: str, result: dict, trusted: bool = True) -> dict | None:
        if not result["ok"]:
            entry["methods"][method] = {"ok": False, "seconds": result["seconds"],
                                        "error": result["error"]}
            entry["issues"].append(
                {"stage": method, "message": result["error"]}
            )
            return None
        payload = result["data"]
        record_out = {
            "ok": True,
            "trusted": trusted,
            "seconds": result["seconds"],
            "homo_energy": payload.get("homo_energy"),
            "n_basis": payload.get("n_basis"),
            "converged": payload.get("converged"),
            "notes": payload.get("notes"),
        }
        entry["methods"][method] = record_out
        return payload

    elements_json = json.dumps(elements)
    coords_json = json.dumps(coords)

    if "pm3" in methods:
        payload = record("pm3", run_cli(cli, ["pm3", elements_json, coords_json], timeout),
                         trusted=pm3_trusted)
        if payload:
            entry["methods"]["pm3"]["dhf"] = payload.get("heat_of_formation")
            entry["methods"]["pm3"]["dipole_mulliken"] = mulliken_dipole(
                payload.get("mulliken_charges", []), coords
            )
            entry["methods"]["pm3"]["ip"] = (
                -payload["homo_energy"] if payload.get("homo_energy") is not None else None
            )
    for method in ("gfn1", "gfn2"):
        if method not in methods:
            continue
        payload = record(method, run_cli(cli, [method, elements_json, coords_json], timeout))
        if payload:
            entry["methods"][method]["dipole_mulliken"] = mulliken_dipole(
                payload.get("mulliken_charges", []), coords
            )
            entry["methods"][method]["ip"] = (
                -payload["homo_energy"] if payload.get("homo_energy") is not None else None
            )
    if "eht" in methods:
        payload = record("eht", run_cli(cli, ["eht", elements_json, coords_json], timeout))
        if payload:
            entry["methods"]["eht"]["ip"] = (
                -payload["homo_energy"] if payload.get("homo_energy") is not None else None
            )
            dip = run_cli(cli, ["dipole", elements_json, coords_json], timeout)
            if dip["ok"]:
                entry["methods"]["eht"]["dipole"] = dip["data"].get("magnitude")
                entry["methods"]["eht"]["dipole_seconds"] = dip["seconds"]
            else:
                entry["issues"].append({"stage": "eht-dipole", "message": dip["error"]})

    if hf3c:
        heavy_atoms = sum(1 for z in elements if z != 1)
        if not set(elements).issubset(HF3C_ELEMENTS):
            entry["methods"]["hf3c"] = {
                "ok": False,
                "skipped": True,
                "error": "element outside the HF-3c STO-3G basis",
            }
        elif heavy_atoms > hf3c_max_heavy:
            entry["methods"]["hf3c"] = {
                "ok": False,
                "skipped": True,
                "error": f"{heavy_atoms} heavy atoms > --hf3c-max-heavy {hf3c_max_heavy}",
            }
        else:
            payload = record(
                "hf3c",
                run_cli(
                    cli,
                    ["hf3c", elements_json, coords_json, "--cis-states", "0"],
                    timeout,
                ),
            )
            if payload:
                homo = payload.get("homo_energy")
                entry["methods"]["hf3c"]["ip"] = (
                    -homo * HARTREE_TO_EV if homo is not None else None
                )
                entry["methods"]["hf3c"]["energy_hartree"] = payload.get("energy")
                entry["methods"]["hf3c"]["dipole_mulliken"] = mulliken_dipole(
                    payload.get("mulliken_charges", []), coords
                )

    return entry


# ---------------------------------------------------------------------------
# Statistics and report
# ---------------------------------------------------------------------------
def pearson(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2:
        return None
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return None if den == 0.0 else num / den


def metric(pairs: list[tuple[float, float]]) -> dict | None:
    if not pairs:
        return None
    errors = [pred - exp for pred, exp in pairs]
    abs_errors = [abs(e) for e in errors]
    mae = statistics.fmean(abs_errors)
    rmse = math.sqrt(statistics.fmean(e * e for e in errors))
    bias = statistics.fmean(errors)
    ss_res = sum(e * e for e in errors)
    mean_exp = statistics.fmean(exp for _, exp in pairs)
    ss_tot = sum((exp - mean_exp) ** 2 for _, exp in pairs)
    r2 = None if ss_tot == 0.0 else 1.0 - ss_res / ss_tot
    return {
        "n": len(pairs),
        "mae": mae,
        "median_abs": statistics.median(abs_errors),
        "rmse": rmse,
        "bias": bias,
        "max_abs": max(abs_errors),
        "r2": r2,
        "pearson": pearson([p for p, _ in pairs], [e for _, e in pairs]),
    }


def usable(result: dict) -> bool:
    """A method result contributes to the metrics only when it ran cleanly,
    is marked trusted and did not report a failed SCF/SCC convergence."""
    return bool(
        result.get("ok")
        and result.get("trusted", True)
        and result.get("converged") is not False
    )


def build_summary(results: list[dict], methods: list[str], hf3c: bool) -> dict:
    method_list = list(methods) + (["hf3c"] if hf3c else [])
    summary: dict = {"dhf": {}, "ip": {}, "dipole": {}, "geometry": {}}

    # PM3 heat of formation.
    pairs = []
    for r in results:
        m = r["methods"].get("pm3", {})
        if usable(m) and m.get("dhf") is not None and r["experiment"]["dhf"] is not None:
            pairs.append((m["dhf"], r["experiment"]["dhf"]))
    summary["dhf"]["pm3"] = metric(pairs)

    # Vertical IP per method.
    for method in method_list:
        pairs = []
        for r in results:
            m = r["methods"].get(method, {})
            if usable(m) and m.get("ip") is not None and r["experiment"]["ip"] is not None:
                pairs.append((m["ip"], r["experiment"]["ip"]))
        summary["ip"][method] = metric(pairs)

    # Dipole per method.  EHT has its own orbital dipole; the semi-empirical
    # methods use the Mulliken-charge dipole (same definition for all three,
    # so the comparison between them is apples-to-apples).
    for method in method_list:
        pairs = []
        for r in results:
            m = r["methods"].get(method, {})
            value = m.get("dipole") if method == "eht" else m.get("dipole_mulliken")
            if usable(m) and value is not None and r["experiment"]["dipole"] is not None:
                pairs.append((value, r["experiment"]["dipole"]))
        summary["dipole"][method] = metric(pairs)

    # Geometry errors.
    geom = []
    for r in results:
        for check in r.get("geometry", []):
            if check["delta"] is not None:
                geom.append(check["delta"])
    if geom:
        summary["geometry"] = {
            "n": len(geom),
            "mae": statistics.fmean(abs(d) for d in geom),
            "rmse": math.sqrt(statistics.fmean(d * d for d in geom)),
            "bias": statistics.fmean(geom),
            "max_abs": max(abs(d) for d in geom),
        }
    return summary


def fmt(value, digits=2) -> str:
    return "—" if value is None else f"{value:.{digits}f}"


def write_markdown(path: Path, payload: dict) -> None:
    s = payload["summary"]
    meta = payload["meta"]
    results = payload["results"]
    methods = meta["methods"]
    hf3c = meta["hf3c"]
    method_list = list(methods) + (["hf3c"] if hf3c else [])
    labels = {
        "pm3": "PM3",
        "gfn1": "GFN1-xTB",
        "gfn2": "GFN2-xTB",
        "eht": "EHT",
        "hf3c": "HF-3c",
    }

    lines: list[str] = []
    lines.append("# Campaña experimental de simulación molecular\n")
    lines.append(f"- Fecha: {meta['generated']}")
    lines.append(f"- Binario: `{meta['cli']}`")
    lines.append(f"- Seed de embedding: {meta['seed']}")
    lines.append(f"- Moléculas del corpus: {len(results)}")
    lines.append(f"- Métodos: {', '.join(labels.get(m, m) for m in method_list)}")
    from collections import Counter
    source_counts = Counter(r.get("geometry_source", "etkdg") for r in results)
    geom_summary = ", ".join(f"{count} {source}" for source, count in sorted(source_counts.items()))
    lines.append(f"- Geometría de los métodos: {geom_summary}")
    pm3_used = (s["dhf"].get("pm3") or {}).get("n", 0)
    hf3c_used = (s["ip"].get("hf3c") or {}).get("n", 0)
    hf3c_exec = sum(
        1 for r in results
        if r["methods"].get("hf3c", {}).get("ok")
        and not r["methods"]["hf3c"].get("skipped")
    )
    lines.append(
        f"- Cobertura: PM3 {pm3_used}/{len(results)} usables (Br/I y "
        f"optimizaciones no convergidas excluidas); HF-3c {hf3c_used}/"
        f"{hf3c_exec} usables de {len(results)} (≤7 átomos pesados y base "
        f"STO-3G; ver tabla 1.4 y FIX-19)"
    )
    lines.append("- Embedding inicial: ETKDGv2 (sci-form, cotas derivadas de UFF)")
    lines.append("- Referencias: NIST Chemistry WebBook y NIST CCCBDB (2026)\n")

    lines.append("## 0. Stack de simulación inventariado\n")
    lines.append(
        "El paquete contiene, además de los métodos comparados aquí: "
        "EHT; PM3 y PM3(tm); GFN0/GFN1/GFN2-xTB; HF-3c, UHF/ROHF y CISD; "
        "PBE0/MP2 (alpha); UFF y MMFF94; ReaxFF y MLFF (alpha); dinámica "
        "molecular, GCMC, kMC, NEB, metadinámica/OPES y FEP; IR, NMR, UV-Vis "
        "y Raman/VCD/ROA (alpha); y adaptadores GPU wgpu para ERI/Fock, "
        "grids de orbitales/densidad/ESP, PM3 legacy, gamma xTB legacy y "
        "HF-3c.\n"
    )
    lines.append(
        "Esta campaña compara contra experimento los métodos con un observable "
        "directo y común: PM3 (ΔHf, IP, dipolo), GFN1/GFN2-xTB (IP, dipolo), "
        "EHT (IP, dipolo) y HF-3c (IP, dipolo). ANI no se incluye porque el "
        "binario no trae pesos entrenados; UFF/MMFF94 no tienen un observable "
        "experimental absoluto comparable.\n"
    )

    lines.append("## 1. Resumen de precisión\n")
    lines.append("### 1.1 Calor de formación (PM3, kcal/mol, geometría PM3-optimizada)\n")
    dhf = s["dhf"].get("pm3")
    if dhf:
        lines.append("| n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² |\n|---|---|---|---|---|---|---|")
        lines.append(
            f"| {dhf['n']} | {dhf['mae']:.2f} | {dhf['median_abs']:.2f} | {dhf['rmse']:.2f} | "
            f"{dhf['bias']:+.2f} | {dhf['max_abs']:.2f} | {fmt(dhf['r2'], 3)} |\n"
        )

    lines.append("### 1.2 Potencial de ionización vertical (eV, Koopmans)\n")
    lines.append("| Método | n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² | Pearson |\n|---|---|---|---|---|---|---|---|---|")
    for method in method_list:
        m = s["ip"].get(method)
        if not m:
            continue
        lines.append(
            f"| {labels.get(method, method)} | {m['n']} | {m['mae']:.2f} | {m['median_abs']:.2f} | {m['rmse']:.2f} | "
            f"{m['bias']:+.2f} | {m['max_abs']:.2f} | {fmt(m['r2'], 3)} | {fmt(m['pearson'], 3)} |"
        )
    lines.append("")

    lines.append("### 1.3 Momento dipolar (Debye)\n")
    lines.append("| Método | n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² |\n|---|---|---|---|---|---|---|---|")
    for method in method_list:
        m = s["dipole"].get(method)
        if not m:
            continue
        note = " (cargas Mulliken)" if method != "eht" else " (EHT orbital)"
        lines.append(
            f"| {labels.get(method, method)}{note} | {m['n']} | {m['mae']:.2f} | {m['median_abs']:.2f} | {m['rmse']:.2f} | "
            f"{m['bias']:+.2f} | {m['max_abs']:.2f} | {fmt(m['r2'], 3)} |"
        )
    lines.append("")

    ip_rank = sorted(
        (m["mae"], method) for method, m in s["ip"].items() if m
    )
    dip_rank = sorted(
        (m["mae"], method) for method, m in s["dipole"].items() if m
    )
    if ip_rank and dip_rank:
        lines.append("**Lectura rápida.** Mejor IP: "
                     f"{labels.get(ip_rank[0][1], ip_rank[0][1])} "
                     f"(MAE {ip_rank[0][0]:.2f} eV); mejor dipolo: "
                     f"{labels.get(dip_rank[0][1], dip_rank[0][1])} "
                     f"(MAE {dip_rank[0][0]:.2f} D); ΔHf PM3: "
                     f"{dhf['mae']:.2f} kcal/mol." if dhf else "")
        if len(ip_rank) > 1:
            lines.append(
                f"El peor IP es {labels.get(ip_rank[-1][1], ip_rank[-1][1])} "
                f"(MAE {ip_rank[-1][0]:.2f} eV); el peor dipolo es "
                f"{labels.get(dip_rank[-1][1], dip_rank[-1][1])} "
                f"(MAE {dip_rank[-1][0]:.2f} D).\n"
            )

    lines.append("### 1.4 Cobertura efectiva (resultados usados / ejecutados)\n")
    lines.append("| Método | Ejecutados | Usados | Descartados por convergencia |\n|---|---|---|---|")
    for method in method_list:
        ok = [r for r in results if r["methods"].get(method, {}).get("ok")
              and not r["methods"][method].get("skipped")]
        used = [r for r in ok if usable(r["methods"][method])]
        nonconv = [r for r in ok if r["methods"][method].get("converged") is False]
        lines.append(f"| {labels.get(method, method)} | {len(ok)} | {len(used)} | {len(nonconv)} |")
    lines.append("")

    g = s.get("geometry", {})
    if g:
        lines.append("### 1.5 Geometría del embedding ETKDGv2 vs. longitudes de enlace experimentales (Å)\n")
        lines.append("| n | MAE | RMSE | Sesgo | Máx. abs. |\n|---|---|---|---|---|")
        lines.append(
            f"| {g['n']} | {g['mae']:.4f} | {g['rmse']:.4f} | {g['bias']:+.4f} | {g['max_abs']:.4f} |\n"
        )

    # Per-molecule IP table.
    lines.append("## 2. IP vertical por molécula (eV)\n")
    header = "| Molécula | Exp. | " + " | ".join(labels.get(m, m) for m in method_list) + " |"
    lines.append(header)
    lines.append("|---|---|" + "---|" * len(method_list))
    for r in results:
        ip = r["experiment"]["ip"]
        cells = []
        for method in method_list:
            m = r["methods"].get(method, {})
            if usable(m):
                cells.append(fmt(m.get("ip")))
            elif m.get("skipped"):
                cells.append("—")
            elif m.get("ok"):
                cells.append("no fiable")
            else:
                cells.append("fallo")
        lines.append(f"| {r['name']} | {fmt(ip)} | " + " | ".join(cells) + " |")
    lines.append("")

    # Effect of the PM3 relaxation on the heat of formation (diagnostic).
    lines.append("## 2.1 Efecto de relajar la geometría en PM3 (kcal/mol)\n")
    lines.append("| Molécula | ΔHf ETKDG | ΔHf PM3-opt | Δ | Iteraciones | norma g final |\n|---|---|---|---|---|---|")
    for r in results:
        opt = r.get("pm3_optimization") or {}
        if opt.get("ok"):
            lines.append(
                f"| {r['name']} | {fmt(opt.get('initial_dhf'))} | {fmt(opt.get('dhf'))} | "
                f"{fmt((opt.get('dhf') or 0) - (opt.get('initial_dhf') or 0))} | "
                f"{opt.get('iterations')} | {fmt(opt.get('gradient_norm'), 3)} |"
            )
        elif opt:
            lines.append(f"| {r['name']} | — | fallo | — | — | — |")
    lines.append("")

    # Per-molecule heat of formation.
    lines.append("## 3. Calor de formación PM3 (kcal/mol)\n")
    lines.append("| Molécula | Exp. | PM3 | Error |\n|---|---|---|---|")
    for r in results:
        m = r["methods"].get("pm3", {})
        exp = r["experiment"]["dhf"]
        if usable(m) and m.get("dhf") is not None:
            lines.append(
                f"| {r['name']} | {fmt(exp)} | {m['dhf']:.2f} | {m['dhf'] - exp:+.2f} |"
            )
        elif m.get("ok"):
            lines.append(f"| {r['name']} | {fmt(exp)} | no fiable | — |")
        else:
            lines.append(f"| {r['name']} | {fmt(exp)} | fallo | — |")
    lines.append("")

    # Untrusted PM3 values, shown for transparency but excluded from metrics.
    untrusted = []
    for r in results:
        m = r["methods"].get("pm3", {})
        if m.get("ok") and not usable(m):
            opt = r.get("pm3_optimization") or {}
            untrusted.append((r, m, opt))
    if untrusted:
        lines.append("### 3.1 PM3 no fiable (excluido de las métricas)\n")
        lines.append("| Molécula | Exp. | PM3 ETKDG | PM3 intento opt | Motivo |\n|---|---|---|---|---|")
        for r, m, opt in untrusted:
            reason = "legacy Z>17" if not m.get("trusted", True) and r.get("geometry_source") == "etkdg" and not opt else "optimización no convergida"
            lines.append(
                f"| {r['name']} | {fmt(r['experiment']['dhf'])} | {fmt(m.get('dhf'))} | "
                f"{fmt(opt.get('dhf'))} | {reason} |"
            )
        lines.append("")

    # Per-molecule dipole.
    lines.append("## 4. Momento dipolar por molécula (Debye)\n")
    lines.append("| Molécula | Exp. | EHT | PM3 | GFN1 | GFN2 | HF-3c |\n|---|---|---|---|---|---|---|")
    for r in results:
        exp = r["experiment"]["dipole"]
        row = [r["name"], fmt(exp, 2)]
        for method in ("eht", "pm3", "gfn1", "gfn2", "hf3c"):
            if method not in method_list:
                row.append("—")
                continue
            m = r["methods"].get(method, {})
            value = m.get("dipole") if method == "eht" else m.get("dipole_mulliken")
            if usable(m):
                row.append(fmt(value, 2))
            elif m.get("skipped"):
                row.append("—")
            else:
                row.append("no fiable" if m.get("ok") else "fallo")
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")

    # Geometry checks.
    lines.append("## 5. Longitudes de enlace del embedding (Å)\n")
    lines.append("| Molécula | Enlace | Exp. | Calculado | Δ |\n|---|---|---|---|---|")
    for r in results:
        for check in r.get("geometry", []):
            lines.append(
                f"| {r['name']} | {check['bond']} | {check['r_exp']:.4f} | "
                f"{fmt(check['r_calc'], 4)} | {fmt(check['delta'], 4)} |"
            )
    lines.append("")

    # Timing summary.
    lines.append("## 6. Tiempos de cálculo\n")
    lines.append("| Etapa | n | Mediana (s) | Máx. (s) | Suma (s) |\n|---|---|---|---|---|")
    for method in method_list:
        times = [
            r["methods"][method]["seconds"]
            for r in results
            if r["methods"].get(method, {}).get("ok")
        ]
        if times:
            lines.append(
                f"| {labels.get(method, method)} | {len(times)} | {statistics.median(times):.3f} | "
                f"{max(times):.3f} | {sum(times):.1f} |"
            )
    opt_times = [
        r["pm3_optimization"]["seconds"]
        for r in results
        if r.get("pm3_optimization") and r["pm3_optimization"].get("ok")
    ]
    if opt_times:
        lines.append(
            f"| PM3 optimización | {len(opt_times)} | {statistics.median(opt_times):.3f} | "
            f"{max(opt_times):.3f} | {sum(opt_times):.1f} |"
        )
    lines.append("")

    # Failures and caveats.
    lines.append("## 7. Fallos y observaciones\n")
    failures = [
        (r["name"], issue)
        for r in results
        for issue in r.get("issues", [])
    ]
    if failures:
        lines.append("| Molécula | Etapa | Mensaje |\n|---|---|---|")
        for name, issue in failures:
            msg = issue["message"].replace("|", "\\|").replace("\n", " ")[:300]
            lines.append(f"| {name} | {issue['stage']} | {msg} |")
    else:
        lines.append("Sin fallos de ejecución en este corpus.")
    lines.append("")
    lines.append(
        "Limitaciones metodológicas: (i) los IP son Koopmans (‑HOMO), no ΔSCF; "
        "(ii) los dipolos PM3/GFN1/GFN2 usan cargas Mulliken, no la densidad "
        "completa; (iii) la geometría se relaja en la superficie PM3 y todos "
        "los métodos se evalúan en ese mínimo común, que no es el mínimo de "
        "GFN1/GFN2/HF-3c/EHT; (iv) PM3 no se evalúa para Br/I porque el camino "
        "legacy Z>17 es físicamente inconsistente (ver `FIXES.md`); (v) HF-3c "
        "se ejecuta sin CIS y se limita a ≤7 átomos pesados por coste. Estas "
        "limitaciones se aplican por igual a los métodos comparados y están "
        "documentadas en `FIXES.md`."
    )
    lines.append("")

    path.write_text("\n".join(lines), encoding="utf-8")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, default=DEFAULT_CLI)
    parser.add_argument("--methods", default="pm3,gfn1,gfn2,eht")
    parser.add_argument("--hf3c", action="store_true", help="include HF-3c ground-state single points")
    parser.add_argument("--hf3c-max-heavy", type=int, default=7,
                        help="skip HF-3c above this many heavy atoms (cost control)")
    parser.add_argument("--no-optimize-pm3", action="store_true",
                        help="keep the ETKDG geometry instead of relaxing it on the PM3 surface")
    parser.add_argument("--opt-max-steps", type=int, default=120)
    parser.add_argument("--opt-gtol", type=float, default=0.3,
                        help="PM3 gradient-norm convergence threshold (eV/A)")
    parser.add_argument("--limit", type=int, default=0, help="debug: first N molecules only")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--timeout", type=float, default=900.0)
    parser.add_argument("--tag", default=DEFAULT_TAG)
    parser.add_argument("--json-out", type=Path)
    parser.add_argument("--md-out", type=Path)
    args = parser.parse_args()

    if not args.cli.exists():
        print(f"CLI not found: {args.cli}", file=sys.stderr)
        return 1
    methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    corpus = MOLECULES[: args.limit] if args.limit else MOLECULES
    optimize = not args.no_optimize_pm3

    print(f"Campaign: {len(corpus)} molecules, methods={methods}, hf3c={args.hf3c}, "
          f"pm3-opt={optimize}")
    started = time.perf_counter()
    results: list[dict] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                analyze_molecule,
                args.cli,
                mol,
                methods,
                args.hf3c,
                args.hf3c_max_heavy,
                optimize,
                args.opt_max_steps,
                args.opt_gtol,
                args.timeout,
            ): mol
            for mol in corpus
        }
        done = 0
        for future in concurrent.futures.as_completed(futures):
            mol = futures[future]
            try:
                entry = future.result()
            except Exception as exc:  # keep the campaign alive on a single failure
                entry = {
                    "name": mol["name"],
                    "smiles": mol["smiles"],
                    "family": mol["family"],
                    "experiment": {"dhf": mol["dhf"], "ip": mol["ip"], "dipole": mol["dipole"]},
                    "methods": {},
                    "issues": [{"stage": "harness", "message": repr(exc)}],
                }
            results.append(entry)
            done += 1
            status = "ok" if not entry.get("issues") else f"{len(entry['issues'])} issue(s)"
            print(f"  [{done:3d}/{len(corpus)}] {mol['name']:<22} {status}")

    results.sort(key=lambda r: [m["name"] for m in MOLECULES].index(r["name"]))
    summary = build_summary(results, methods, args.hf3c)
    elapsed = time.perf_counter() - started
    payload = {
        "meta": {
            "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "cli": str(args.cli),
            "seed": 42,
            "methods": methods,
            "hf3c": args.hf3c,
            "n_molecules": len(results),
            "wall_seconds": elapsed,
            "python": sys.version,
        },
        "summary": summary,
        "results": results,
    }

    json_out = args.json_out or REPO / "reports" / "validation" / f"experimental-campaign-{args.tag}.json"
    md_out = args.md_out or REPO / "reports" / "validation" / f"experimental-campaign-{args.tag}.md"
    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    write_markdown(md_out, payload)
    print(f"\nWrote {json_out}")
    print(f"Wrote {md_out}")
    print(f"Wall time: {elapsed:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
