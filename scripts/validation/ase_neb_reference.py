#!/usr/bin/env python3
"""Generate the ASE NEB reference fixture for the 3D reaction-dynamics gate.

Requires `ase` (dev-only) and the built `sciforma` Python package. The UFF
energy and analytic gradient come from `sci_form.compute_uff_gradient`, so the
reference uses exactly the same energy surface as the Rust CI-NEB.

The butane endpoints are embedded with the shared seed, rotated to a different
torsion, then minimised independently with ASE BFGS. ASE NEB uses the
improved-tangent method and FIRE; the resulting barrier is stored in the JSON
fixture consumed by `tests/alpha_reaction_dynamics_3d.rs`.

Usage:
    python scripts/validation/ase_neb_reference.py --out tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import sci_form
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.mep import NEB
from ase.optimize import BFGS, FIRE


class UffCalculator(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        energy, gradient = sci_form.compute_uff_gradient(
            "CCCC", atoms.positions.ravel().tolist()
        )
        self.results = {
            "energy": energy,
            "forces": -np.asarray(gradient).reshape(-1, 3),
        }


def minimise(symbols, positions):
    atoms = Atoms(symbols=symbols, positions=positions)
    atoms.calc = UffCalculator()
    BFGS(atoms, logfile=None).run(fmax=0.01, steps=2000)
    return atoms


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        default="tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json",
    )
    args = parser.parse_args()

    embedded = sci_form.embed("CCCC", 42)
    elements = list(embedded.elements)
    symbols = [{6: "C", 1: "H"}[z] for z in elements]
    start = np.asarray(embedded.coords).reshape(-1, 3)
    end = start.copy()
    for index in range(len(elements) // 2, len(elements)):
        x, z = end[index, 0], end[index, 2]
        end[index, 0] = 0.866 * x + 0.5 * z
        end[index, 2] = -0.5 * x + 0.866 * z

    first = minimise(symbols, start)
    last = minimise(symbols, end)
    images = [first.copy()] + [first.copy() for _ in range(5)] + [last.copy()]
    for image in images:
        image.calc = UffCalculator()
    neb = NEB(images, k=0.1, climb=False, method="improvedtangent")
    neb.interpolate(method="idpp")
    optimiser = FIRE(neb, logfile=None, dt=0.1, maxstep=0.05)
    optimiser.run(fmax=0.05, steps=3000)
    energies = [image.get_potential_energy() for image in images]
    barrier = max(energies) - energies[0]
    payload = {
        "smiles": "CCCC",
        "elements": elements,
        "start_coords": first.positions.ravel().tolist(),
        "end_coords": last.positions.ravel().tolist(),
        "ase_barrier_kcal_mol": barrier,
        "ase_energies": energies,
        "ase_method": "improvedtangent+FIRE",
        "n_images": len(images),
        "spring_k": 0.1,
        "step_size": 0.01,
        "max_iter": 1000,
        "force_threshold": 1.0,
        "endpoint_max_forces": [
            float(np.abs(first.get_forces()).max()),
            float(np.abs(last.get_forces()).max()),
        ],
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"wrote {out} (barrier {barrier:.6f} kcal/mol)")


if __name__ == "__main__":
    main()
