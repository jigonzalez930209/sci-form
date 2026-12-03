"""Tests for RDKit molecule/conformer interoperability (skipped if rdkit is absent)."""

import unittest
import sci_form
from sci_form.interop import rdkit as rdkit_interop

try:
    from rdkit import Chem  # type: ignore
    HAS_RDKIT = True
except ImportError:
    HAS_RDKIT = False


class TestRdkitInterop(unittest.TestCase):
    @unittest.skipUnless(HAS_RDKIT, "rdkit is not installed")
    def test_roundtrip_rdkit_mol(self):
        import numpy as np

        conf = sci_form.embed("CCO", seed=42)
        self.assertIsNone(conf.error)
        expected_coords = np.asarray(conf.coords, dtype=np.float64).reshape(-1, 3)
        mol = rdkit_interop.to_rdkit_mol("CCO", conformer=conf)
        elements, coords = rdkit_interop.from_rdkit_mol(mol)
        self.assertEqual(elements, list(conf.elements))
        self.assertTrue(np.allclose(coords, expected_coords, atol=1e-12))
        e_roundtrip = sci_form.compute_uff_energy("CCO", coords)
        e_direct = sci_form.compute_uff_energy("CCO", conf.coords)
        self.assertAlmostEqual(e_roundtrip, e_direct, places=12)

    def test_missing_rdkit_raises_clear_importerror(self):
        if HAS_RDKIT:
            self.skipTest("rdkit is installed")
        with self.assertRaises(ImportError):
            rdkit_interop.to_rdkit_mol("CCO")


if __name__ == "__main__":
    unittest.main()
