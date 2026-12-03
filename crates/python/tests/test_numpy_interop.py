"""Tests for zero-copy NumPy (N, 3) and (3N,) coordinate interoperability."""

import unittest
import numpy as np
import sci_form


class TestNumpyInterop(unittest.TestCase):
    def setUp(self):
        self.conf = sci_form.embed("O", seed=42)
        self.assertIsNone(self.conf.error)
        self.elements = list(self.conf.elements)
        self.flat_list = list(self.conf.coords)
        self.arr_1d = np.array(self.flat_list, dtype=np.float64)
        self.arr_2d = self.arr_1d.reshape(-1, 3)

    def test_numpy_1d_and_2d_match_list_xtb_and_gfn(self):
        r_list = sci_form.compute_xtb(self.elements, self.flat_list)
        r_1d = sci_form.compute_xtb(self.elements, self.arr_1d)
        r_2d = sci_form.compute_xtb(self.elements, self.arr_2d)
        self.assertEqual(r_list.total_energy, r_1d.total_energy)
        self.assertEqual(r_list.total_energy, r_2d.total_energy)

        g1_list = sci_form.compute_gfn1(self.elements, self.flat_list)
        g1_2d = sci_form.compute_gfn1(self.elements, self.arr_2d)
        self.assertEqual(g1_list.total_energy, g1_2d.total_energy)

        g2_list = sci_form.compute_gfn2(self.elements, self.flat_list)
        g2_2d = sci_form.compute_gfn2(self.elements, self.arr_2d)
        self.assertEqual(g2_list.total_energy, g2_2d.total_energy)

    def test_numpy_pm3_hf3c_ff_pop_dipole_esp(self):
        pm3_list = sci_form.compute_pm3(self.elements, self.flat_list)
        pm3_2d = sci_form.compute_pm3(self.elements, self.arr_2d)
        self.assertEqual(pm3_list.total_energy, pm3_2d.total_energy)

        hf_list = sci_form.compute_hf3c(self.elements, self.flat_list, n_cis_states=0)
        hf_2d = sci_form.compute_hf3c(self.elements, self.arr_2d, n_cis_states=0)
        self.assertEqual(hf_list.energy, hf_2d.energy)

        uff_list = sci_form.compute_uff_energy("O", self.flat_list)
        uff_2d = sci_form.compute_uff_energy("O", self.arr_2d)
        self.assertEqual(uff_list, uff_2d)

        mmff_list = sci_form.compute_mmff94_energy("O", self.flat_list)
        mmff_2d = sci_form.compute_mmff94_energy("O", self.arr_2d)
        self.assertEqual(mmff_list, mmff_2d)

        pop_list = sci_form.compute_population(self.elements, self.flat_list)
        pop_2d = sci_form.compute_population(self.elements, self.arr_2d)
        self.assertEqual(pop_list.mulliken_charges, pop_2d.mulliken_charges)

        dip_list = sci_form.compute_dipole(self.elements, self.flat_list)
        dip_2d = sci_form.compute_dipole(self.elements, self.arr_2d)
        self.assertEqual(dip_list.magnitude, dip_2d.magnitude)

        esp_list = sci_form.compute_esp_grid(self.elements, self.flat_list, spacing=1.0, padding=2.0)
        esp_2d = sci_form.compute_esp_grid(self.elements, self.arr_2d, spacing=1.0, padding=2.0)
        self.assertEqual(esp_list.values, esp_2d.values)

    def test_rejects_wrong_dtype_and_non_contiguous_arrays(self):
        f32 = self.arr_2d.astype(np.float32)
        with self.assertRaises(ValueError):
            sci_form.compute_xtb(self.elements, f32)

        fortran_2d = np.asfortranarray(self.arr_2d)
        with self.assertRaises(ValueError):
            sci_form.compute_xtb(self.elements, fortran_2d)

        bad_shape = np.zeros((2, 4), dtype=np.float64)
        with self.assertRaises(ValueError):
            sci_form.compute_xtb(self.elements, bad_shape)

        nan_arr = self.arr_2d.copy()
        nan_arr[0, 0] = np.nan
        with self.assertRaises(ValueError):
            sci_form.compute_xtb(self.elements, nan_arr)


if __name__ == "__main__":
    unittest.main()
