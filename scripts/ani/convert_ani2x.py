#!/usr/bin/env python3
"""Convert TorchANI's ANI-2x NeuroChem files into sci-form's safetensors format.

The trained ANI-2x networks are by Devereux, Smith, Isayev, Roitberg et al.
and distributed by aiqm/ani-model-zoo under the MIT licence. This script only
re-packages them: weights are copied bit-for-bit (float32), nothing is
retrained. It needs the Python standard library only (no PyTorch).

Usage:
    scripts/ani/fetch_upstream.sh <commit> target/ani2x/upstream
    python3 scripts/ani/convert_ani2x.py --upstream target/ani2x/upstream \\
        --out target/ani2x/ani2x-8x.safetensors
    python3 scripts/ani/convert_ani2x.py --upstream target/ani2x/upstream \\
        --members 0 --model-id ani2x-member0 \\
        --out target/ani2x/ani2x-member0.safetensors
"""

from __future__ import annotations

import argparse
import bz2
import json
import re
import struct
import sys
from pathlib import Path

FORMAT_VERSION = 1
SOURCE_REPO = "https://github.com/aiqm/ani-model-zoo"
SOURCE_PATH = "resources/ani-2x_8x"
PARAMS_FILE = "rHCNOSFCl-5.1R_16-3.5A_a8-4.params"
ATOMIC_NUMBERS = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "S": 16, "Cl": 17}
LABELS = {
    "ani2x-8x": "ANI-2x (8-model ensemble)",
    "ani2x-member0": "ANI-2x member 0 — single network, not the ensemble",
}
CITATIONS = [
    "C. Devereux, J. S. Smith, K. K. Huddleston, K. Barros, R. Zubatyuk, "
    "O. Isayev, A. E. Roitberg, \"Extending the Applicability of the ANI Deep "
    "Learning Molecular Potential to Sulfur and Halogens\", J. Chem. Theory "
    "Comput. 2020, 16, 4192-4202. doi:10.1021/acs.jctc.0c00121",
    "J. S. Smith, O. Isayev, A. E. Roitberg, \"ANI-1: an extensible neural "
    "network potential with DFT accuracy at force field computational cost\", "
    "Chem. Sci. 2017, 8, 3192-3203. doi:10.1039/C6SC05720A",
    "X. Gao, F. Ramezanghorbani, O. Isayev, J. S. Smith, A. E. Roitberg, "
    "\"TorchANI: A Free and Open Source PyTorch-Based Deep Learning "
    "Implementation of the ANI Neural Network Potentials\", J. Chem. Inf. "
    "Model. 2020, 60, 3408-3415. doi:10.1021/acs.jcim.0c00451",
]
# NeuroChem activation codes, as mapped by torchani.neurochem._get_activation.
ACTIVATIONS = {9: ("celu", 0.1), 6: ("identity", None)}
AEV_KEYS = ("Rcr", "Rca", "EtaR", "ShfR", "EtaA", "Zeta", "ShfA", "ShfZ")


class ConversionError(ValueError):
    pass


def f32(value: float) -> float:
    """Round to the nearest float32, returned as a Python float."""
    return struct.unpack("<f", struct.pack("<f", value))[0]


def parse_params(text: str) -> tuple[dict, list[str]]:
    """Parse a NeuroChem `.params` file into AEV constants and species order."""
    values: dict[str, str] = {}
    for line in text.splitlines():
        if "=" in line:
            key, value = (part.strip() for part in line.split("=", 1))
            values[key] = value
    aev: dict = {}
    for key in AEV_KEYS:
        if key not in values:
            raise ConversionError(f"params file lacks {key}")
        raw = values[key]
        if raw.startswith("["):
            # NeuroChem and TorchANI evaluate these constants in float32; store
            # the float32-rounded values so f64 inference reproduces them.
            aev[key] = [f32(float(x)) for x in raw.strip("[]").split(",")]
        else:
            aev[key] = float(raw)
    species = [s.strip() for s in values.get("Atyp", "").strip("[]").split(",") if s.strip()]
    if not species:
        raise ConversionError("params file lacks Atyp")
    for symbol in species:
        if symbol not in ATOMIC_NUMBERS:
            raise ConversionError(f"unknown species {symbol!r}")
    return aev, species


def parse_sae(text: str) -> dict[str, float]:
    """Parse `sae_linfit.dat` lines like `H,0=-0.5978...` (Hartree)."""
    out: dict[str, tuple[int, float]] = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        left, value = line.split("=", 1)
        symbol, index = (part.strip() for part in left.split(","))
        out[symbol] = (int(index), float(value))
    return {symbol: value for symbol, (_, value) in sorted(out.items(), key=lambda kv: kv[1][0])}


def decompress_nnf(raw: bytes) -> str:
    """NeuroChem `.nnf`: `<size>=\\n` then a bz2 stream (as TorchANI reads it)."""
    start = raw.index(b"=") + 2
    return bz2.decompress(raw[start:])[:-1].decode("ascii").strip()


_LAYER = re.compile(r"layer\s*\[(.*?)^\s*\]", re.S | re.M)
_ASSIGN = re.compile(r"(\w+)\s*=\s*([^;]+);")
_FILE = re.compile(r"FILE:([\w.\-]+)\[(\d+)\]")


def parse_nnf_layers(text: str) -> list[dict]:
    """Return per-layer dicts: blocksize, nodes, activation, weights/biases (file, size)."""
    layers = []
    for block in _LAYER.findall(text):
        fields = dict(_ASSIGN.findall(block))
        try:
            layer = {
                "blocksize": int(fields["blocksize"]),
                "nodes": int(fields["nodes"]),
                "activation": int(fields["activation"]),
            }
            for key in ("weights", "biases"):
                match = _FILE.fullmatch(fields[key].strip())
                if not match:
                    raise ConversionError(f"bad {key} entry {fields[key]!r}")
                layer[key] = (match.group(1), int(match.group(2)))
        except KeyError as missing:
            raise ConversionError(f"layer lacks {missing}") from None
        layers.append(layer)
    if not layers:
        raise ConversionError("no layers in .nnf")
    return layers


def read_floats(path: Path, count: int) -> bytes:
    data = path.read_bytes()
    if len(data) != 4 * count:
        raise ConversionError(f"{path.name}: {len(data)} bytes, expected {4 * count}")
    struct.unpack(f"<{count}f", data)  # validates length/format
    return data


def load_network(net_dir: Path, symbol: str) -> list[dict]:
    """Load one element's network: layer spec plus raw float32 weight bytes."""
    spec = parse_nnf_layers(decompress_nnf((net_dir / f"ANN-{symbol}.nnf").read_bytes()))
    layers = []
    for index, layer in enumerate(spec):
        n_in, n_out = layer["blocksize"], layer["nodes"]
        (wfile, wsize), (bfile, bsize) = layer["weights"], layer["biases"]
        if n_in * n_out != wsize or n_out != bsize:
            raise ConversionError(f"{symbol} layer {index + 1}: bad parameter shape")
        if index > 0 and n_in != spec[index - 1]["nodes"]:
            raise ConversionError(f"{symbol} layer {index + 1}: input size mismatch")
        if layer["activation"] not in ACTIVATIONS:
            raise ConversionError(f"{symbol} layer {index + 1}: activation {layer['activation']}")
        name, alpha = ACTIVATIONS[layer["activation"]]
        layers.append({
            "in": n_in,
            "out": n_out,
            "activation": name,
            "alpha": alpha,
            "weight": read_floats(net_dir / wfile, wsize),
            "bias": read_floats(net_dir / bfile, bsize),
        })
    if layers[-1]["out"] != 1:
        raise ConversionError(f"{symbol}: last layer must have one output")
    return layers


def write_safetensors(path: Path, tensors: dict[str, tuple[list[int], bytes]], metadata: dict[str, str]) -> None:
    """Write F32 tensors deterministically (sorted names, 8-byte aligned header)."""
    header: dict = {"__metadata__": metadata}
    offset = 0
    payload = bytearray()
    for name in sorted(tensors):
        shape, data = tensors[name]
        header[name] = {"dtype": "F32", "shape": shape, "data_offsets": [offset, offset + len(data)]}
        payload += data
        offset += len(data)
    blob = json.dumps(header, sort_keys=True, separators=(",", ":")).encode("utf-8")
    blob += b" " * (-len(blob) % 8)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(struct.pack("<Q", len(blob)) + blob + bytes(payload))


def convert(upstream: Path, out: Path, members: list[int], model_id: str) -> None:
    zoo = upstream / "ani-2x_8x"
    aev, species = parse_params((zoo / PARAMS_FILE).read_text())
    sae = parse_sae((zoo / "sae_linfit.dat").read_text())
    if list(sae) != species:
        raise ConversionError(f"SAE species {list(sae)} differ from params {species}")
    tensors: dict[str, tuple[list[int], bytes]] = {}
    layer_meta: dict[str, list[dict]] = {}
    for member in members:
        net_dir = zoo / f"train{member}" / "networks"
        if not net_dir.is_dir():
            raise ConversionError(f"missing {net_dir}")
        for symbol in species:
            layers = load_network(net_dir, symbol)
            spec = [{"in": l["in"], "out": l["out"], "activation": l["activation"], "alpha": l["alpha"]} for l in layers]
            if layer_meta.setdefault(symbol, spec) != spec:
                raise ConversionError(f"member {member} {symbol}: architecture differs")
            for n, layer in enumerate(layers, start=1):
                tensors[f"m{member}.{symbol}.l{n}.weight"] = ([layer["out"], layer["in"]], layer["weight"])
                tensors[f"m{member}.{symbol}.l{n}.bias"] = ([layer["out"]], layer["bias"])
    commit = (upstream / "COMMIT").read_text().strip() if (upstream / "COMMIT").exists() else "unknown"
    licenses = {}
    for key, name in (("ani-model-zoo", "LICENSE"), ("torchani", "TORCHANI_LICENSE")):
        file = upstream / name
        if not file.exists():
            raise ConversionError(f"missing licence text {file}")
        licenses[key] = file.read_text()
    meta = {
        "format_version": FORMAT_VERSION,
        "model_id": model_id,
        "label": LABELS.get(model_id, model_id),
        "species": species,
        "atomic_numbers": [ATOMIC_NUMBERS[s] for s in species],
        "aev": aev,
        "sae": sae,
        "members": members,
        "layers": layer_meta,
        "energy_unit": "hartree",
        "source": {"repo": SOURCE_REPO, "commit": commit, "path": SOURCE_PATH},
        "licenses": licenses,
        "citations": CITATIONS,
    }
    write_safetensors(out, tensors, {"sci_form_ani": json.dumps(meta, sort_keys=True, separators=(",", ":"))})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--upstream", type=Path, required=True, help="directory from fetch_upstream.sh")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--members", default="0,1,2,3,4,5,6,7", help="comma-separated member indices")
    parser.add_argument("--model-id", default="ani2x-8x")
    args = parser.parse_args(argv)
    members = [int(m) for m in args.members.split(",")]
    try:
        convert(args.upstream, args.out, members, args.model_id)
    except (ConversionError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
