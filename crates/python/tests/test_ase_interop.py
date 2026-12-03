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

    def test_calculator_units_and_forces_mock_atoms(self):
        import numpy as np

        class _StubAtoms:
            def __init__(self, numbers, positions):
                self._numbers = np.asarray(list(numbers), dtype=int)
                self._positions = np.asarray(positions, dtype=np.float64)

            def get_atomic_numbers(self):
                return self._numbers

            def get_positions(self):
                return self._positions

        conf = sci_form.embed("O", seed=42)
        self.assertIsNone(conf.error)
        coords = np.asarray(conf.coords, dtype=np.float64).reshape(-1, 3)
        atoms = _StubAtoms(conf.elements, coords)

        # GFN2: energy in eV + forces in eV/A match finite differences
        calc_gfn2 = ase_interop.SciFormCalculator(method="gfn2")
        calc_gfn2.calculate(atoms=atoms)
        gfn2_direct = sci_form.compute_gfn2(conf.elements, coords)
        self.assertAlmostEqual(calc_gfn2.results["energy"], gfn2_direct.total_energy, places=12)
        forces_gfn2 = calc_gfn2.results["forces"]
        self.assertEqual(forces_gfn2.shape, (3, 3))

        h = 1e-4
        fd_gfn2 = np.zeros_like(coords)
        for a in range(3):
            for k in range(3):
                p = coords.copy()
                m = coords.copy()
                p[a, k] += h
                m[a, k] -= h
                ep = sci_form.compute_gfn2(conf.elements, p).total_energy
                em = sci_form.compute_gfn2(conf.elements, m).total_energy
                fd_gfn2[a, k] = -(ep - em) / (2.0 * h)
        self.assertLess(float(np.max(np.abs(forces_gfn2 - fd_gfn2))), 1e-3)

        # PM3: energy in eV
        calc_pm3 = ase_interop.SciFormCalculator(method="pm3")
        calc_pm3.calculate(atoms=atoms)
        pm3_direct = sci_form.compute_pm3(conf.elements, coords)
        self.assertAlmostEqual(calc_pm3.results["energy"], pm3_direct.total_energy, places=12)

        # UFF: energy converted kcal/mol -> eV and forces converted kcal/mol/A -> eV/A
        calc_uff = ase_interop.SciFormCalculator(method="uff", smiles="O")
        calc_uff.calculate(atoms=atoms)
        uff_kcal, uff_grad = sci_form.compute_uff_gradient("O", coords.reshape(-1))
        self.assertAlmostEqual(
            calc_uff.results["energy"], uff_kcal * ase_interop.KCAL_MOL_TO_EV, places=12
        )
        expected_forces = (
            -np.asarray(uff_grad, dtype=np.float64).reshape(3, 3) * ase_interop.KCAL_MOL_TO_EV
        )
        self.assertTrue(np.allclose(calc_uff.results["forces"], expected_forces, atol=1e-12))


if __name__ == "__main__":
    unittest.main()
