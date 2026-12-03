"""Tests for ASE Atoms & SciFormCalculator interoperability (skipped if ase is absent)."""

import unittest
import sci_form
from sci_form.interop import ase as ase_interop

try:
    from ase import Atoms  # type: ignore
    HAS_ASE = True
except ImportError:
    HAS_ASE = False


class TestAseInterop(unittest.TestCase):
    @unittest.skipUnless(HAS_ASE, "ase is not installed")
    def test_ase_calculator_units_and_forces(self):
        atoms = ase_interop.to_ase_atoms("O", seed=42)
        atoms.calc = ase_interop.SciFormCalculator(method="gfn2")
        e = atoms.get_potential_energy()
        f = atoms.get_forces()
        self.assertEqual(f.shape, (3, 3))
        self.assertTrue(abs(e) > 0.0)

    def test_calculator_without_ase_import_contract(self):
        calc = ase_interop.SciFormCalculator(method="gfn2")
        self.assertEqual(calc.method, "gfn2")
        if not HAS_ASE:
            with self.assertRaises(ImportError):
                ase_interop.to_ase_atoms("O")


if __name__ == "__main__":
    unittest.main()
