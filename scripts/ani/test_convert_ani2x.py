"""Unit tests for convert_ani2x.py (stdlib only): python3 -I -m unittest discover -s scripts/ani"""

import bz2
import json
import struct
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import convert_ani2x as conv  # noqa: E402

PARAMS = """TM = 1
Rcr = 5.1000e+00
Rca = 3.5000e+00
EtaR = [1.9700000e+01]
ShfR = [8.0000000e-01,1.0687500e+00,1.3375000e+00,1.6062500e+00,1.8750000e+00,2.1437500e+00,2.4125000e+00,2.6812500e+00,2.9500000e+00,3.2187500e+00,3.4875000e+00,3.7562500e+00,4.0250000e+00,4.2937500e+00,4.5625000e+00,4.8312500e+00]
Zeta = [1.4100000e+01]
ShfZ = [3.9269908e-01,1.1780972e+00,1.9634954e+00,2.7488936e+00]
EtaA = [1.2500000e+01]
ShfA = [8.0000000e-01,1.1375000e+00,1.4750000e+00,1.8125000e+00,2.1500000e+00,2.4875000e+00,2.8250000e+00,3.1625000e+00]
Atyp = [H,C,N,O,S,F,Cl]
"""
SAE = """H,0=-0.5978583943827134
C,1=-38.08933878049795
N,2=-54.711968298621066
O,3=-75.19106774742086
S,4=-398.1577125334925
F,5=-99.80348506781634
Cl,6=-460.1681939421027
"""
LAYER = """layer [
nodes=256;
activation=9;
type=0;
blocksize=1008;
dropset=0.000000;
weights=FILE:ANN-H.nnf-l1.wparam[258048];
biases=FILE:ANN-H.nnf-l1.bparam[256];
]"""


def nnf_bytes(symbol, sizes):
    """Synthetic NeuroChem .nnf for a tiny network with the given layer sizes."""
    layers = []
    for n, (n_in, n_out) in enumerate(zip(sizes, sizes[1:]), start=1):
        act = 6 if n == len(sizes) - 1 else 9
        layers.append(
            f"layer [\nnodes={n_out};\nactivation={act};\nblocksize={n_in};\n"
            f"weights=FILE:ANN-{symbol}.nnf-l{n}.wparam[{n_in * n_out}];\n"
            f"biases=FILE:ANN-{symbol}.nnf-l{n}.bparam[{n_out}];\n]"
        )
    text = f"inputsize={sizes[0]};\natom_net {symbol} $\n" + "\n".join(layers) + "\n $\n"
    comp = bz2.compress((text + "\n").encode())
    return f"{len(comp)}=\n".encode() + comp


def make_zoo(root: Path, sizes=(4, 3, 1)):
    zoo = root / "ani-2x_8x"
    net = zoo / "train0" / "networks"
    net.mkdir(parents=True)
    (zoo / conv.PARAMS_FILE).write_text(PARAMS)
    (zoo / "sae_linfit.dat").write_text(SAE)
    for symbol in ["H", "C", "N", "O", "S", "F", "Cl"]:
        (net / f"ANN-{symbol}.nnf").write_bytes(nnf_bytes(symbol, sizes))
        for n, (n_in, n_out) in enumerate(zip(sizes, sizes[1:]), start=1):
            w = [0.01 * (i + n) for i in range(n_in * n_out)]
            (net / f"ANN-{symbol}.nnf-l{n}.wparam").write_bytes(struct.pack(f"<{len(w)}f", *w))
            (net / f"ANN-{symbol}.nnf-l{n}.bparam").write_bytes(struct.pack(f"<{n_out}f", *([0.5] * n_out)))
    (root / "LICENSE").write_text("MIT License\nCopyright (c) 2020 AIQM\n")
    (root / "TORCHANI_LICENSE").write_text("Copyright 2018- Xiang Gao and other ANI developers\n")
    (root / "COMMIT").write_text("deadbeef\n")


def read_safetensors(path: Path):
    data = path.read_bytes()
    n = struct.unpack("<Q", data[:8])[0]
    return json.loads(data[8:8 + n]), data[8 + n:]


class ConverterTests(unittest.TestCase):
    def test_parse_params(self):
        aev, species = conv.parse_params(PARAMS)
        self.assertEqual(species, ["H", "C", "N", "O", "S", "F", "Cl"])
        self.assertEqual(aev["Rcr"], 5.1)
        self.assertEqual(aev["Rca"], 3.5)
        self.assertEqual(aev["EtaR"], [conv.f32(19.7)])
        self.assertEqual(aev["EtaR"][0], 19.700000762939453)
        self.assertEqual(len(aev["ShfR"]), 16)
        self.assertAlmostEqual(aev["ShfR"][1] - aev["ShfR"][0], 0.26875, places=6)
        self.assertEqual(aev["EtaA"], [12.5])
        self.assertEqual(aev["Zeta"], [14.100000381469727])
        self.assertEqual(len(aev["ShfA"]), 8)
        self.assertEqual(aev["ShfA"][-1], 3.1624999046325684)
        self.assertEqual(aev["ShfZ"][0], 0.39269909262657166)

    def test_parse_sae(self):
        sae = conv.parse_sae(SAE)
        self.assertEqual(len(sae), 7)
        self.assertEqual(sae["H"], -0.5978583943827134)
        self.assertEqual(list(sae), ["H", "C", "N", "O", "S", "F", "Cl"])

    def test_parse_nnf_layer_block(self):
        (layer,) = conv.parse_nnf_layers(LAYER)
        self.assertEqual(layer["blocksize"], 1008)
        self.assertEqual(layer["nodes"], 256)
        self.assertEqual(layer["activation"], 9)
        self.assertEqual(layer["weights"], ("ANN-H.nnf-l1.wparam", 258048))
        self.assertEqual(layer["biases"], ("ANN-H.nnf-l1.bparam", 256))

    def test_output_is_deterministic_and_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_zoo(root)
            a, b = root / "a.safetensors", root / "b.safetensors"
            conv.convert(root, a, [0], "ani2x-member0")
            conv.convert(root, b, [0], "ani2x-member0")
            self.assertEqual(a.read_bytes(), b.read_bytes())
            header, payload = read_safetensors(a)
            meta = json.loads(header["__metadata__"]["sci_form_ani"])
            self.assertEqual(meta["model_id"], "ani2x-member0")
            self.assertIn("not the ensemble", meta["label"])
            self.assertEqual(meta["atomic_numbers"], [1, 6, 7, 8, 16, 9, 17])
            self.assertEqual(meta["layers"]["H"][0], {"in": 4, "out": 3, "activation": "celu", "alpha": 0.1})
            self.assertEqual(meta["layers"]["H"][1]["activation"], "identity")
            self.assertEqual(meta["source"]["commit"], "deadbeef")
            self.assertIn("AIQM", meta["licenses"]["ani-model-zoo"])
            w = header["m0.H.l1.weight"]
            self.assertEqual(w["shape"], [3, 4])
            start, end = w["data_offsets"]
            values = struct.unpack("<12f", payload[start:end])
            self.assertAlmostEqual(values[5], 0.01 * 6, places=6)

    def test_rejects_bad_parameter_shape(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_zoo(root)
            wfile = root / "ani-2x_8x/train0/networks/ANN-C.nnf-l1.wparam"
            wfile.write_bytes(wfile.read_bytes()[:-4])
            with self.assertRaises(conv.ConversionError):
                conv.convert(root, root / "x.safetensors", [0], "ani2x-member0")

    def test_rejects_unknown_activation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_zoo(root)
            nnf = root / "ani-2x_8x/train0/networks/ANN-O.nnf"
            text = conv.decompress_nnf(nnf.read_bytes()).replace("activation=9", "activation=5")
            comp = bz2.compress((text + "\n").encode())
            nnf.write_bytes(f"{len(comp)}=\n".encode() + comp)
            with self.assertRaises(conv.ConversionError):
                conv.convert(root, root / "x.safetensors", [0], "ani2x-member0")


if __name__ == "__main__":
    unittest.main()
