#!/usr/bin/env python3
"""Generate `tests/fixtures/validation/reaxff_lammps.json` from LAMMPS REAXFF.

Runs `pair_style reaxff` with `fix qeq/reaxff` and `ffield.reax.cho`
(Chenoweth, van Duin, Goddard, J. Phys. Chem. A 2008, 112, 1040) on C/H/O
molecules and records, for each one, the 14 energy terms of `compute pair`,
the atomic charges, the forces and the bond orders above 0.3. The Rust gate
(`tests/alpha_reaxff_validation.rs`) compares every term on the same geometry.

The geometries come from `sci_form.embed`; each molecule also has one copy
with random displacements, so that angles and torsions are away from their
equilibrium values. Two series stretch one bond of methane and water.

Usage:
    python scripts/validation/oracle_reaxff_lammps.py --lmp LMP --ffield FILE [--out FILE]
"""

from __future__ import annotations

import argparse
import json
import math
import random
import subprocess
import tempfile
from pathlib import Path

import sci_form

REPO = Path(__file__).resolve().parents[2]
DEFAULT_OUT = REPO / "tests/fixtures/validation/reaxff_lammps.json"

# Order of the values of `compute pair reaxff` (LAMMPS documentation).
TERMS = ["eb", "ea", "elp", "emol", "ev", "epen", "ecoa", "ehb", "et", "eco", "ew", "ep", "efi", "eqeq"]
MASSES = {6: 12.0000, 1: 1.0080, 8: 15.9990}
TYPES = {6: 1, 1: 2, 8: 3}
SMILES = [
    "[H][H]", "O", "C", "CC", "C=C", "C#C", "O=O", "[C-]#[O+]", "O=C=O", "C=O", "CO", "CCO",
    "OO", "C=CC=C", "CC(=O)O", "c1ccccc1", "Oc1ccccc1", "C1CC1", "COC", "CC#C", "OCC(O)CO",
]


def stretch_series() -> list[dict]:
    """Methane C-H and water O-H, one bond pulled along x."""
    a = 1.09
    methane = [
        [0.0, 0.0, 0.0], [a, 0.0, 0.0], [-a / 3, a * 0.9428, 0.0],
        [-a / 3, -a * 0.4714, a * 0.8165], [-a / 3, -a * 0.4714, -a * 0.8165],
    ]
    angle = math.radians(104.5)
    water = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [0.96 * math.cos(angle), 0.96 * math.sin(angle), 0.0]]
    series = []
    for name, elements, base in [("CH4_pull", [6, 1, 1, 1, 1], methane), ("H2O_pull", [8, 1, 1], water)]:
        for r in [0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5, 1.6, 1.8, 2.0, 2.5, 3.0]:
            coords = [list(p) for p in base]
            coords[1][0] = r
            series.append({"name": f"{name}_{r}", "elements": elements, "coords": sum(coords, [])})
    return series


def systems() -> list[dict]:
    rng = random.Random(20261224)
    out = []
    for smiles in SMILES:
        conf = sci_form.embed(smiles, 42)
        if conf.error:
            raise RuntimeError(f"{smiles}: {conf.error}")
        coords = [round(x, 6) for x in conf.coords]
        out.append({"name": smiles, "elements": list(conf.elements), "coords": coords})
        moved = [round(x + rng.uniform(-0.08, 0.08), 6) for x in coords]
        out.append({"name": f"{smiles} displaced", "elements": list(conf.elements), "coords": moved})
    # Water dimer: the only hydrogen bond between two molecules.
    out.append({
        "name": "water dimer",
        "elements": [8, 1, 1, 8, 1, 1],
        "coords": [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.24, 0.9266, 0.0,
                   2.85, 0.1, 0.05, 3.15, 0.75, 0.68, 3.2, -0.78, 0.35],
    })
    return out + stretch_series()


def lammps_block(k: int, system: dict, ffield: Path, work: Path) -> str:
    data = work / f"{k}.data"
    lines = ["ReaxFF", "", f"{len(system['elements'])} atoms", "3 atom types", ""]
    lines += [f"-30.0 30.0 {a}lo {a}hi" for a in "xyz"] + ["", "Masses", ""]
    lines += [f"{t} {MASSES[z]}" for z, t in TYPES.items()] + ["", "Atoms # charge", ""]
    xyz = system["coords"]
    for i, z in enumerate(system["elements"]):
        lines.append(f"{i + 1} {TYPES[z]} 0.0 {xyz[3*i]!r} {xyz[3*i+1]!r} {xyz[3*i+2]!r}")
    data.write_text("\n".join(lines) + "\n")
    values = " ".join(f"c_r[{i + 1}]" for i in range(len(TERMS)))
    return f"""clear
units real
atom_style charge
boundary p p p
atom_modify map yes sort 0 0
pair_style reaxff NULL
read_data {data}
pair_coeff * * {ffield} C H O
fix qeq all qeq/reaxff 1 0.0 10.0 1e-12 reaxff
fix bonds all reaxff/bonds 1 {work}/{k}.bonds
compute r all pair reaxff
thermo_style custom step pe {values}
thermo_modify format float %.12g
dump d all custom 1 {work}/{k}.dump id q fx fy fz
dump_modify d sort id format float %.12g
run 0
"""


def read_bonds(path: Path) -> list[list[float]]:
    bonds = []
    for line in path.read_text().splitlines():
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        i, count = int(p[0]), int(p[2])
        for j, order in zip(p[3:3 + count], p[4 + count:4 + 2 * count]):
            if i < int(j):
                bonds.append([i - 1, int(j) - 1, float(order)])
    return sorted(bonds)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lmp", required=True)
    ap.add_argument("--ffield", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    items = systems()
    with tempfile.TemporaryDirectory(prefix="reaxff_oracle_") as tmp:
        work = Path(tmp)
        script = work / "in.all"
        ffield = args.ffield.resolve()
        script.write_text("".join(lammps_block(k, s, ffield, work) for k, s in enumerate(items)))
        run = subprocess.run([args.lmp, "-in", str(script)], capture_output=True, text=True, cwd=work)
        if run.returncode != 0:
            raise RuntimeError(f"LAMMPS failed:\n{run.stdout[-1500:]}\n{run.stderr[-1500:]}")
        version = run.stdout.split("(", 1)[1].split(")", 1)[0]
        rows = []
        lines = run.stdout.splitlines()
        for n, line in enumerate(lines):
            if line.split()[:2] == ["Step", "PotEng"]:
                rows.append([float(x) for x in lines[n + 1].split()[1:]])
        if len(rows) != len(items):
            raise RuntimeError(f"{len(rows)} results for {len(items)} systems")
        for k, (system, row) in enumerate(zip(items, rows)):
            system["energy"] = row[0]
            system["terms"] = dict(zip(TERMS, row[1:]))
            atoms = [line.split() for line in (work / f"{k}.dump").read_text().splitlines()[9:]]
            system["charges"] = [float(a[1]) for a in atoms]
            system["forces"] = [float(x) for a in atoms for x in a[2:]]
            system["bonds"] = read_bonds(work / f"{k}.bonds")

    payload = {
        "reference": f"LAMMPS {version}, pair_style reaxff + fix qeq/reaxff, ffield.reax.cho; kcal/mol, e, Angstrom",
        "generated": "scripts/validation/oracle_reaxff_lammps.py",
    }
    body = ",\n".join(json.dumps(s) for s in items)
    args.out.write_text(json.dumps(payload, indent=1)[:-2] + ',\n "systems": [\n' + body + "\n]}\n")
    print("wrote", args.out, len(items), "systems", version)


if __name__ == "__main__":
    main()
