#!/usr/bin/env python3
"""Generate ANI-2x parity fixtures from TorchANI (the oracle).

Needs a throwaway venv with PyTorch (CPU) and torchani==2.16.0; users never
need it. Before writing anything, it checks that TorchANI's ANI2x() holds
exactly the weights, self energies and AEV constants of our converted file,
so a later parity failure can only be an engine bug.

Usage:
    python make_parity_fixtures.py target/ani2x/ani2x-8x.safetensors \\
        tests/fixtures/ani2x_parity.json
"""

import json
import math
import struct
import sys

import torch
import torchani

# Geometries in Å (element Z, x, y, z).
MOLECULES = {
    "water": [(8, 0.0, 0.0, 0.1173), (1, 0.0, 0.7572, -0.4692), (1, 0.0, -0.7572, -0.4692)],
    "ethanol": [
        (6, -0.0010, 0.5520, 0.0000), (6, -1.2290, -0.3290, 0.0000), (8, 1.1680, -0.2580, 0.0000),
        (1, -0.0360, 1.2040, 0.8800), (1, -0.0360, 1.2040, -0.8800), (1, -2.1450, 0.2700, 0.0000),
        (1, -1.2270, -0.9720, 0.8830), (1, -1.2270, -0.9720, -0.8830), (1, 1.9420, 0.3240, 0.0000),
    ],
    "benzene": [
        (6, 0.0000, 1.3970, 0.0), (6, 1.2098, 0.6985, 0.0), (6, 1.2098, -0.6985, 0.0),
        (6, 0.0000, -1.3970, 0.0), (6, -1.2098, -0.6985, 0.0), (6, -1.2098, 0.6985, 0.0),
        (1, 0.0000, 2.4810, 0.0), (1, 2.1486, 1.2405, 0.0), (1, 2.1486, -1.2405, 0.0),
        (1, 0.0000, -2.4810, 0.0), (1, -2.1486, -1.2405, 0.0), (1, -2.1486, 1.2405, 0.0),
    ],
    # 2-chloro-4-fluorothiophene: exercises S, F and Cl.
    "chlorofluorothiophene": [
        (16, 0.0000, 1.1700, 0.0), (6, 1.2400, 0.0300, 0.0), (6, 0.7200, -1.2400, 0.0),
        (6, -0.6900, -1.2100, 0.0), (6, -1.1800, 0.0700, 0.0), (17, 2.9200, 0.4000, 0.0),
        (9, 1.4500, -2.3600, 0.0), (1, -1.3000, -2.1000, 0.0), (1, -2.2200, 0.3500, 0.0),
    ],
    # Ala-Ala-Ala (neutral, capped-free) rough geometry.
    "trialanine": [
        (7, -4.20, 0.50, 0.10), (6, -2.90, 1.10, -0.20), (6, -1.80, 0.10, 0.10), (8, -2.00, -1.10, 0.10),
        (6, -2.80, 2.40, 0.60), (1, -4.30, -0.40, -0.30), (1, -4.95, 1.10, -0.20), (1, -2.80, 1.35, -1.27),
        (1, -3.60, 3.10, 0.35), (1, -1.85, 2.88, 0.38), (1, -2.85, 2.20, 1.68),
        (7, -0.60, 0.60, 0.40), (6, 0.50, -0.30, 0.70), (6, 1.80, 0.40, 0.40), (8, 1.90, 1.60, 0.30),
        (6, 0.50, -0.80, 2.15), (1, -0.45, 1.60, 0.40), (1, 0.40, -1.15, 0.05), (1, 1.35, -1.47, 2.33),
        (1, -0.42, -1.33, 2.38), (1, 0.58, 0.04, 2.84),
        (7, 2.90, -0.40, 0.20), (6, 4.20, 0.20, -0.10), (6, 5.30, -0.80, 0.20), (8, 5.20, -2.00, 0.30),
        (8, 6.45, -0.20, 0.35), (6, 4.30, 0.70, -1.55), (1, 2.85, -1.40, 0.30), (1, 4.30, 1.05, 0.55),
        (1, 5.27, 1.17, -1.73), (1, 3.52, 1.43, -1.76), (1, 4.18, -0.13, -2.25), (1, 7.10, -0.90, 0.55),
    ],
    # Two waters with O–O = 5.0 Å: intermolecular pairs straddle Rcr = 5.1 Å.
    "water_dimer_5A": [
        (8, 0.0, 0.0, 0.1173), (1, 0.0, 0.7572, -0.4692), (1, 0.0, -0.7572, -0.4692),
        (8, 5.0, 0.0, 0.1173), (1, 5.0, 0.7572, -0.4692), (1, 5.0, -0.7572, -0.4692),
    ],
    "isolated_h": [(1, 0.0, 0.0, 0.0)],
}

SYMBOLS = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 16: "S", 17: "Cl"}


def read_safetensors(path):
    data = open(path, "rb").read()
    n = struct.unpack("<Q", data[:8])[0]
    header = json.loads(data[8:8 + n])
    payload = data[8 + n:]
    meta = json.loads(header.pop("__metadata__")["sci_form_ani"])
    tensors = {}
    for name, entry in header.items():
        begin, end = entry["data_offsets"]
        values = struct.unpack(f"<{(end - begin) // 4}f", payload[begin:end])
        tensors[name] = torch.tensor(values, dtype=torch.float64).view(entry["shape"])
    return meta, tensors


def check_same_model(model, meta, tensors):
    state = model.state_dict()
    prefix = "potentials.nnp.neural_networks.members"
    checked = 0
    for member in meta["members"]:
        for symbol, layers in meta["layers"].items():
            n_layers = len(layers)
            for n in range(1, n_layers + 1):
                torch_name = (f"{prefix}.{member}.atomics.{symbol}.final_layer" if n == n_layers
                              else f"{prefix}.{member}.atomics.{symbol}.layers.{n - 1}")
                for kind in ("weight", "bias"):
                    ours = tensors[f"m{member}.{symbol}.l{n}.{kind}"]
                    theirs = state[f"{torch_name}.{kind}"].double()
                    if not torch.equal(ours, theirs):
                        raise SystemExit(f"weights differ: m{member}.{symbol}.l{n}.{kind}")
                    checked += 1
    aev = model.aev_computer
    pairs = {
        "EtaR": aev.radial.eta, "ShfR": aev.radial.shifts, "EtaA": aev.angular.eta,
        "Zeta": aev.angular.zeta, "ShfA": aev.angular.shifts, "ShfZ": aev.angular.sections,
    }
    for key, buffer in pairs.items():
        if meta["aev"][key] != buffer.double().flatten().tolist():
            raise SystemExit(f"AEV constant {key} differs: {meta['aev'][key]} vs {buffer.tolist()}")
    if meta["aev"]["Rcr"] != aev.radial.cutoff or meta["aev"]["Rca"] != aev.angular.cutoff:
        raise SystemExit("AEV cutoffs differ")
    sae = model.energy_shifter.self_energies.tolist()
    if [meta["sae"][s] for s in meta["species"]] != sae:
        raise SystemExit(f"self energies differ: {sae}")
    if list(model.symbols) != meta["species"]:
        raise SystemExit(f"species order differs: {model.symbols}")
    return checked


def main(weights, out):
    torch.set_default_dtype(torch.float64)
    model = torchani.models.ANI2x(periodic_table_index=True).double()
    meta, tensors = read_safetensors(weights)
    checked = check_same_model(model, meta, tensors)
    molecules = []
    for name, atoms in MOLECULES.items():
        z = torch.tensor([[a[0] for a in atoms]])
        xyz = torch.tensor([[a[1:] for a in atoms]], dtype=torch.float64, requires_grad=True)
        energy = model((z, xyz)).energies
        (grad,) = torch.autograd.grad(energy.sum(), xyz)
        members = model((z, xyz.detach()), ensemble_values=True).energies.flatten().tolist()
        if len(members) != 8 or not math.isclose(sum(members) / 8, energy.item(), abs_tol=1e-9):
            raise SystemExit(f"{name}: per-member energies do not average to the ensemble energy")
        molecules.append({
            "name": name,
            "elements": [a[0] for a in atoms],
            "positions": [list(a[1:]) for a in atoms],
            "energy": energy.item(),
            "member_energies": members,
            "forces": (-grad[0]).tolist(),
        })
    doc = {
        "description": "TorchANI ANI2x() float64 reference energies (Hartree) and forces (Hartree/Angstrom)",
        "torchani_version": torchani.__version__,
        "torch_version": torch.__version__,
        "upstream_commit": meta["source"]["commit"],
        "tensors_checked_equal": checked,
        "molecules": molecules,
    }
    with open(out, "w") as fh:
        json.dump(doc, fh, indent=1)
        fh.write("\n")
    print(f"checked {checked} tensors equal; wrote {len(molecules)} molecules to {out}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
