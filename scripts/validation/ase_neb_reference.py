#!/usr/bin/env python3
"""Generate ASE NEB reference fixtures for the 3D reaction-dynamics gates.

Requires `ase` (dev-only) and the built `sciforma` Python package. The
calculator calls the same energy/gradient surface as the Rust CI-NEB:

* `uff` uses `sci_form.compute_uff_gradient` (kcal/mol, kcal/mol/Å).
* `pm3` uses `sci_form.compute_pm3_gradient` (eV, eV/Å); PM3 depends only on
  the elements and coordinates, so it can describe connectivity-changing
  reactions.

The default mode is the butane torsion fixture: both endpoints are embedded
with the shared seed, the product is rotated to a different torsion, and both
endpoints are minimised independently with ASE BFGS. ASE NEB uses the
improved-tangent method and FIRE. The resulting barrier is stored in the JSON
fixture consumed by `tests/alpha_reaction_dynamics_3d.rs`.

For a connectivity-changing reaction, pass `--calculator pm3 --reactant ...`
and `--product ...`. When the product SMILES uses a different atom order, pass
`--product-mapping` as the product indices in reactant order (for example
`0,1,2,5,3,4,6`). The default assumes the element sequences already match.

Usage:
    python scripts/validation/ase_neb_reference.py \
        --out tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json

    python scripts/validation/ase_neb_reference.py --calculator pm3 \
        --reactant CC=O --product C=C-O --product-mapping 0,1,2,5,3,4,6 \
        --out tests/fixtures/reaction_dynamics_3d/tautomerization_pm3_ase.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import sci_form
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from ase.data import chemical_symbols
from ase.mep import NEB
from ase.optimize import BFGS, FIRE

EV_TO_KCAL_MOL = 23.060548867


class SciFormCalculator(Calculator):
    """ASE adapter for the exact sci-form UFF or PM3 surface."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, kind: str, smiles: str = ""):
        super().__init__()
        self.kind = kind
        self.smiles = smiles

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        coords = atoms.positions.ravel().tolist()
        if self.kind == "uff":
            energy, gradient = sci_form.compute_uff_gradient(self.smiles, coords)
        else:
            result = sci_form.compute_pm3_gradient(
                [int(number) for number in atoms.numbers], coords
            )
            energy = result.energy
            gradient = np.asarray(result.gradients).ravel().tolist()
        self.results = {
            "energy": energy,
            "forces": -np.asarray(gradient).reshape(-1, 3),
        }


def minimise(symbols, positions, kind, smiles, fmax):
    atoms = Atoms(symbols=symbols, positions=positions)
    atoms.calc = SciFormCalculator(kind, smiles)
    BFGS(atoms, logfile=None).run(fmax=fmax, steps=3000)
    return atoms


def reorder(coords, mapping):
    if mapping is None:
        return coords
    out = []
    for product_index in mapping:
        out.extend(coords[product_index * 3 : product_index * 3 + 3])
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--calculator", choices=("uff", "pm3"), default="uff")
    parser.add_argument("--reactant", default="CCCC")
    parser.add_argument("--product", default=None)
    parser.add_argument(
        "--product-mapping",
        default=None,
        help="comma-separated product atom indices in reactant order",
    )
    parser.add_argument(
        "--out",
        default=None,
    )
    args = parser.parse_args()

    if args.calculator == "pm3" and args.product is None:
        parser.error("--calculator pm3 requires --product")
    out = Path(
        args.out
        or (
            "tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json"
            if args.calculator == "uff" and args.product is None
            else "tests/fixtures/reaction_dynamics_3d/reaction_pm3_ase.json"
        )
    )
    mapping = None
    if args.product_mapping:
        mapping = [int(value) for value in args.product_mapping.split(",")]
        if sorted(mapping) != list(range(len(mapping))):
            parser.error("--product-mapping must be a permutation")

    reactant = sci_form.embed(args.reactant, 42)
    elements = list(reactant.elements)
    if mapping is not None and len(mapping) != len(elements):
        parser.error("--product-mapping length must match the number of atoms")
    symbols = [chemical_symbols[z] for z in elements]
    start = np.asarray(reactant.coords).reshape(-1, 3)

    if args.product is None:
        # Butane torsion: rotate the second half of the molecule.
        end = start.copy()
        for index in range(len(elements) // 2, len(elements)):
            x, z = end[index, 0], end[index, 2]
            end[index, 0] = 0.866 * x + 0.5 * z
            end[index, 2] = -0.5 * x + 0.866 * z
    else:
        product = sci_form.embed(args.product, 42)
        if sorted(product.elements) != sorted(elements):
            parser.error("reactant and product do not contain the same elements")
        product_coords = reorder(list(product.coords), mapping)
        end = np.asarray(product_coords).reshape(-1, 3)
        if mapping is None and list(product.elements) != elements:
            parser.error(
                "product element order differs from the reactant; pass --product-mapping"
            )

    fmax = 0.01 if args.calculator == "uff" else 0.005
    first = minimise(symbols, start, args.calculator, args.reactant, fmax)
    last = minimise(symbols, end, args.calculator, args.reactant, fmax)
    images = [first.copy()] + [first.copy() for _ in range(5)] + [last.copy()]
    for image in images:
        image.calc = SciFormCalculator(args.calculator, args.reactant)
    neb = NEB(images, k=0.1, climb=False, method="improvedtangent")
    neb.interpolate(method="idpp")
    optimiser = FIRE(neb, logfile=None, dt=0.1, maxstep=0.05)
    optimiser.run(fmax=0.05, steps=3000)
    energies = [image.get_potential_energy() for image in images]
    barrier = max(energies) - energies[0]
    scale = 1.0 if args.calculator == "uff" else EV_TO_KCAL_MOL
    payload = {
        "smiles": args.reactant,
        "product_smiles": args.product,
        "calculator": args.calculator,
        "elements": elements,
        "start_coords": first.positions.ravel().tolist(),
        "end_coords": last.positions.ravel().tolist(),
        "ase_barrier": barrier,
        "ase_barrier_kcal_mol": barrier * scale,
        "ase_energies": energies,
        "ase_energy_unit": "kcal/mol" if args.calculator == "uff" else "eV",
        "ase_energies_kcal_mol": [energy * scale for energy in energies],
        "ase_method": "improvedtangent+FIRE",
        "n_images": len(images),
        "spring_k": 0.1,
        "step_size": 0.01,
        "max_iter": 1000,
        "force_threshold": 0.05,
        "endpoint_max_forces": [
            float(np.abs(first.get_forces()).max()),
            float(np.abs(last.get_forces()).max()),
        ],
        "product_mapping": mapping,
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n")
    print(
        f"wrote {out} ({args.calculator} barrier {barrier:.6f} native, "
        f"{barrier * scale:.6f} kcal/mol)"
    )


if __name__ == "__main__":
    main()
