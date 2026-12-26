# Full validation matrix

This appendix is generated from `reports/validation/summary.json`. It is the
raw record behind the curated [scientific validation report](./scientific-validation.md)
and the [automated release error report](./error-report.md).

- Total rows: **172** (169 PASS, 3 GAP, 0 FAIL)
- **Core (`Stable`, F01–F99):** **128/128 PASS** (0 GAP)
- **Experimental (`alpha-v2`, F100+):** **41/44 PASS** (3 GAP)
- Reference tools: RDKit 2026.09.1, PySCF 2.14.0, tblite 0.7.0,
  dftd4 4.3.0, xtb 6.7.1, LAMMPS, ASE 3.29.0, pymatgen 2026.9.24,
  pormake 0.2.3, FreeSASA, NumPy/SciPy, and the independent oracles.

`GAP` means the row documents an explicit experimental method boundary; it is not a
silent failure. All Core (`Stable`) gates pass with zero gaps.

## Core (`Stable`) Validation Gates (F01–F99)

| ID | Observable | Reference | Metric | Measured | Tolerance | Level | Status |
|---|---|---|---|---|---|---|---|
| F01 | <code>parse_<wbr>invariants_<wbr>mismatches</code> | RDKit 2026.09.1 | <code>mismatched_<wbr>cases</code> | 0 | 0 | L2 | PASS |
| F05 | <code>sssr_<wbr>multiset_<wbr>mismatches</code> | RDKit 2026.09.1 | <code>mismatched_<wbr>cases</code> | 0 | 0 | L2 | PASS |
| F13 | <code>kabsch_<wbr>rmsd_<wbr>max_<wbr>abs</code> | NumPy SVD Kabsch | <code>max_<wbr>abs</code> | 2.220e-15 | 1.000e-06 | L2 | PASS |
| F14 | <code>butina_<wbr>partition_<wbr>mismatches</code> | RDKit 2026.09.1 Butina | <code>mismatched_<wbr>cases</code> | 0 | 0 | L2 | PASS |
| F16 | <code>uff_<wbr>energy_<wbr>abs_<wbr>error</code> | RDKit 2026.09.1 UFFGetMoleculeForceField | <code>max_<wbr>abs</code> | 2.274e-13 | 0.01 | L2 | PASS |
| F17 | <code>uff_<wbr>atom_<wbr>type_<wbr>mismatches</code> | RDKit 2026.09.1 UFF AtomTyper | <code>mismatched_<wbr>labels</code> | 0 | 0 | L2 | PASS |
| F21 | <code>gasteiger_<wbr>charges_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 | <code>max_<wbr>abs</code> | 0.00329986 | 0.02 | L2 | PASS |
| F22 | <code>eeqbc_<wbr>charges_<wbr>vs_<wbr>multicharge</code> | — | <code>max_<wbr>abs</code> | 6.902e-12 | 1.000e-10 | L2 | PASS |
| F22 | <code>eeqbc_<wbr>cn_<wbr>vs_<wbr>multicharge</code> | — | <code>max_<wbr>abs</code> | 1.908e-11 | 1.000e-10 | L2 | PASS |
| F23 | <code>mulliken_<wbr>charges_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 1.765e-07 | 0.005 | L2 | PASS |
| F26 | <code>scf_<wbr>mulliken_<wbr>dipole_<wbr>parity_<wbr>debye</code> | — | <code>max_<wbr>abs</code> | 9.456e-07 | 1.000e-06 | L2 | PASS |
| F28 | <code>sasa_<wbr>max_<wbr>rel_<wbr>error</code> | FreeSASA in RDKit 2026.09.3 (Lee-Richards, 100000 slices, same radii) | <code>max_<wbr>rel</code> | 7.335e-07 | 1.000e-05 | L2 | PASS |
| F31 | <code>eht_<wbr>metal_<wbr>params_<wbr>vs_<wbr>yaehmop</code> | — | <code>max_<wbr>abs</code> | 0 | 0.02 | L2 | PASS |
| F36 | <code>scf_<wbr>matrices_<wbr>energy_<wbr>mulliken</code> | PySCF 2.14.0 | <code>max_<wbr>abs_<wbr>e_<wbr>tot</code> | 1.223e-08 | 1.000e-07 | L2 | PASS |
| F37 | <code>two_<wbr>electron_<wbr>integrals_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 2.139e-11 | 1.000e-10 | L2 | PASS |
| F38 | <code>uhf_<wbr>rohf_<wbr>energy_<wbr>s2</code> | PySCF 2.14.0 | <code>max_<wbr>abs_<wbr>e_<wbr>tot</code> | 6.502e-08 | 1.000e-06 | L2 | PASS |
| F39 | <code>ao_<wbr>to_<wbr>mo_<wbr>transform_<wbr>max_<wbr>abs</code> | PySCF 2.14.0 ao2mo.full | <code>max_<wbr>abs</code> | 1.221e-15 | 1.000e-10 | L2 | PASS |
| F41 | <code>ao_<wbr>dipole_<wbr>integrals_<wbr>max_<wbr>abs_<wbr>au</code> | — | <code>max_<wbr>abs</code> | 1.100e-09 | 1.000e-08 | L2 | PASS |
| F41 | <code>cis_<wbr>oscillator_<wbr>strength_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 9.217e-07 | 0.005 | L2 | PASS |
| F41 | <code>cis_<wbr>singlet_<wbr>excitations_<wbr>ev</code> | PySCF 2.14.0 tdscf.TDA (singlets) | <code>mean_<wbr>abs</code> | 4.183e-06 | 0.01 | L2 | PASS |
| F41 | <code>cis_<wbr>singlet_<wbr>excitations_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.059e-05 | 0.01 | L2 | PASS |
| F41 | <code>cisd_<wbr>correlation_<wbr>vs_<wbr>pyscf</code> | — | <code>max_<wbr>abs</code> | 5.095e-08 | 1.000e-06 | L2 | PASS |
| F42 | <code>mopac_<wbr>pm3_<wbr>max_<wbr>abs</code> | MOPAC 23.2.5 PM3 1SCF | <code>max_<wbr>abs</code> | 0.00834273 | 0.02 | L2 | PASS |
| F42 | <code>pm3_<wbr>heat_<wbr>of_<wbr>formation_<wbr>guard</code> | NIST WebBook gas-phase ΔHf°(298 K) | <code>max_<wbr>abs_<wbr>vs_<wbr>experiment</code> | 8.60829 | 12 | L4 | PASS |
| F43 | <code>gfn0_<wbr>single_<wbr>point_<wbr>ev</code> | xtb GFN0-xTB | <code>max_<wbr>abs</code> | 3.560e-05 | 0.01 | L4 | PASS |
| F44 | <code>gfn1_<wbr>single_<wbr>point_<wbr>ev</code> | tblite 0.7.0 | <code>max_<wbr>abs</code> | 3.282e-08 | 0.01 | L2 | PASS |
| F44-UKS | <code>uks_<wbr>gfn1_<wbr>nospin_<wbr>vs_<wbr>tblite_<wbr>uhf_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 1.184e-08 | 0.001 | L2 | PASS |
| F45 | <code>gfn2_<wbr>single_<wbr>point_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.592e-08 | 0.001 | L2 | PASS |
| F45-UKS | <code>uks_<wbr>nospin_<wbr>vs_<wbr>tblite_<wbr>uhf_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 0.0345863 | 0.05 | L2 | PASS |
| F45-UKS | <code>uks_<wbr>vs_<wbr>tblite_<wbr>spin_<wbr>polarized_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 7.344e-10 | 0.001 | L2 | PASS |
| F46 | <code>d3_<wbr>hf3c_<wbr>max_<wbr>abs_<wbr>hartree</code> | dftd4 4.3.0 | <code>max_<wbr>abs</code> | 6.772e-09 | 1.594e-06 | L2 | PASS |
| F46 | <code>d4_<wbr>pbe_<wbr>standalone_<wbr>max_<wbr>abs_<wbr>hartree</code> | dftd4 4.3.0 | <code>max_<wbr>abs</code> | 6.198e-10 | 1.594e-06 | L2 | PASS |
| F47 | <code>eas_<wbr>site_<wbr>ranking</code> | EAS textbook orientation rules (DFT-confirmed) | <code>fraction_<wbr>correct</code> | 0.875 | 0.8 | L4 | PASS |
| F48 | <code>hessian_<wbr>diagonalization_<wbr>vs_<wbr>xtb</code> | xtb GFN2-xTB vibspectrum | <code>max_<wbr>abs</code> | 0.00891019 | 2 | L2 | PASS |
| F49 | <code>ir_<wbr>group_<wbr>recall_<wbr>vs_<wbr>nist</code> | — | <code>recall</code> | 1 | 0.9 | L2 | PASS |
| F54 | <code>hla_<wbr>baseline_<wbr>vs_<wbr>reference</code> | — | <code>max_<wbr>abs</code> | 0.004 | 0.01 | L2 | PASS |
| F54 | <code>hla_<wbr>substituent_<wbr>vs_<wbr>reference</code> | — | <code>max_<wbr>abs</code> | 0.420899 | 0.5 | L2 | PASS |
| F59 | <code>ecfp_<wbr>tanimoto_<wbr>rank_<wbr>correlation</code> | RDKit 2026.09.1 Morgan/ECFP4 | <code>spearman</code> | 1 | 0.999 | L2 | PASS |
| F64 | <code>space_<wbr>groups_<wbr>vs_<wbr>spglib</code> | — | <code>max_<wbr>abs_<wbr>translation</code> | 0 | 1.000e-12 | L2 | PASS |
| F65 | <code>cif_<wbr>roundtrip_<wbr>vs_<wbr>pymatgen</code> | pymatgen 2026.9.24 | <code>max_<wbr>abs_<wbr>lattice_<wbr>param</code> | 0 | 1.000e-06 | L2 | PASS |
| F66 | <code>minimum_<wbr>image_<wbr>distance_<wbr>vs_<wbr>ase</code> | ASE 3.29.0 | <code>max_<wbr>abs</code> | 1.332e-15 | 1.000e-10 | L0/L2 | PASS |
| F67 | <code>mof5_<wbr>assembly_<wbr>vs_<wbr>pormake</code> | pormake Builder (pcu/N16/E14) | <code>max_<wbr>abs</code> | 0 | 0 | L2 | PASS |
| F67 | <code>topology_<wbr>degree_<wbr>mismatches</code> | — | <code>mismatches</code> | 0 | 0 | L2 | PASS |
| F68 | <code>mof5_<wbr>porosity_<wbr>lcd_<wbr>vs_<wbr>pyzeo</code> | — | <code>max_<wbr>abs</code> | 0.00372613 | 0.3 | L2 | PASS |
| F68 | <code>mof5_<wbr>porosity_<wbr>pld_<wbr>vs_<wbr>pyzeo</code> | — | <code>max_<wbr>abs</code> | 0.494962 | 0.5 | L2 | PASS |
| F68 | <code>mof5_<wbr>porosity_<wbr>vf_<wbr>vs_<wbr>pyzeo</code> | — | <code>max_<wbr>abs</code> | 7.769e-04 | 0.01 | L2 | PASS |
| F69 | <code>powder_<wbr>xrd_<wbr>vs_<wbr>pymatgen</code> | pymatgen 2026.9.24 | <code>max_<wbr>abs_<wbr>two_<wbr>theta</code> | 4.263e-14 | 0.01 | L2 | PASS |
| F70 | <code>uff_<wbr>opt_<wbr>energy_<wbr>vs_<wbr>rdkit</code> | RDKit 2025.09 UFFOptimizeMolecule | <code>max_<wbr>abs</code> | 7.803e-10 | 1.000e-06 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>1_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>max_<wbr>abs</code> | 0.0258985 | 0.03 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>2_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>max_<wbr>abs</code> | 0.33652 | 0.35 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>3_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>max_<wbr>abs</code> | 0.373165 | 0.4 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>4_<wbr>divergent_<wbr>pairs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>count</code> | 8 | 8 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>4_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>max_<wbr>abs</code> | 1.776e-15 | 1 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>5_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>max_<wbr>abs</code> | 0.5375 | 0.6 | L2 | PASS |
| F71 | <code>bounds_<wbr>topo_<wbr>6_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 GetMoleculeBoundsMatrix | <code>max_<wbr>abs</code> | 0.95 | 1 | L2 | PASS |
| F72 | <code>embedding_<wbr>bond_<wbr>length_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 AllChem.EmbedMolecule (ETKDGv3) | <code>max_<wbr>abs</code> | 0.262726 | 0.3 | L2 | PASS |
| F72 | <code>embedding_<wbr>heavy_<wbr>rmsd_<wbr>mean</code> | — | <code>mean</code> | 0.0285526 | 0.1 | L2 | PASS |
| F73 | <code>etkdg3d_<wbr>ff_<wbr>energy_<wbr>abs_<wbr>error</code> | RDKit 2026.09.1 ForceField (ETKDG-3D term set) | <code>max_<wbr>abs</code> | 9.095e-13 | 1.000e-09 | L2 | PASS |
| F73 | <code>etkdg3d_<wbr>ff_<wbr>inversion_<wbr>energy_<wbr>abs_<wbr>error</code> | — | <code>max_<wbr>abs</code> | 4.263e-14 | 1.000e-09 | L2 | PASS |
| F74 | <code>bfgs_<wbr>bounds_<wbr>energy_<wbr>after_<wbr>min</code> | — | <code>max_<wbr>abs</code> | 0.00569787 | 0.01 | L2 | PASS |
| F74 | <code>bfgs_<wbr>minimised_<wbr>rmsd</code> | RDKit 2026.09.1 ForceField::minimize | <code>max_<wbr>abs</code> | 0.135508 | 0.25 | L2 | PASS |
| F75 | <code>smarts_<wbr>match_<wbr>agreement</code> | RDKit 2026.09.1 GetSubstructMatches | <code>fraction_<wbr>geq</code> | 1 | 0.999 | L2 | PASS |
| F75 | <code>smarts_<wbr>raw_<wbr>count_<wbr>agreement</code> | — | <code>fraction_<wbr>geq</code> | 0.999403 | 0.999 | L2 | PASS |
| F76 | <code>csd_<wbr>torsion_<wbr>table_<wbr>drift</code> | RDKit Release_2026_09_1 torsionPreferences*.in | <code>differing_<wbr>entries</code> | 0 | 0 | L2 | PASS |
| F77 | <code>cis_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>fullspace_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.633e-06 | 0.001 | L2 | PASS |
| F77 | <code>cis_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>total_<wbr>oscillator_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 9.409e-08 | 1.000e-05 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>impl_<wbr>parity_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.687e-06 | 0.001 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>impl_<wbr>parity_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 9.606e-08 | 1.000e-05 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>term_<wbr>effect_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 18.2198 | 20 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>fullspace_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 9.73173 | 10 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>fullspace_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 1.0161 | 5 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.820e-06 | 0.001 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 1.0161 | 5 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>vs_<wbr>pyscf_<wbr>tdhf_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 9.25628 | 10 | L2 | PASS |
| F77 | <code>stda_<wbr>exchange_<wbr>vs_<wbr>pyscf_<wbr>tdhf_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 0.806881 | 5 | L2 | PASS |
| F77 | <code>stda_<wbr>impl_<wbr>parity_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.885e-06 | 0.001 | L2 | PASS |
| F77 | <code>stda_<wbr>impl_<wbr>parity_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 1.183e-07 | 1.000e-05 | L2 | PASS |
| F77 | <code>stda_<wbr>missing_<wbr>exchange_<wbr>gap_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 18.2198 | 20 | L2 | PASS |
| F77 | <code>stda_<wbr>monopole_<wbr>coulomb_<wbr>gap_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 9.73173 | 20 | L2 | PASS |
| F77 | <code>stda_<wbr>scf_<wbr>orbital_<wbr>energy_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 1.712e-07 | 1.000e-06 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>fullspace_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.5412 | 3 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>fullspace_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 0.927451 | 5 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>max_<wbr>abs_<wbr>ev</code> | PySCF 2.14.0 tdscf.TDA / tdscf.TDHF | <code>max_<wbr>abs</code> | 2.34886 | 3 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 0.927451 | 5 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tda_<wbr>strongest_<wbr>band_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 0.212707 | 0.25 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tdhf_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 2.54533 | 3 | L2 | PASS |
| F77 | <code>stda_<wbr>vs_<wbr>pyscf_<wbr>tdhf_<wbr>max_<wbr>abs_<wbr>oscillator</code> | — | <code>max_<wbr>abs</code> | 0.789967 | 5 | L2 | PASS |
| F78 | <code>esp_<wbr>far_<wbr>field_<wbr>max_<wbr>abs_<wbr>dev</code> | PySCF 2.14.0 RHF/STO-3G density ESP (cubegen scheme) | <code>max_<wbr>abs</code> | 0.00439039 | 0.006 | L2 | PASS |
| F78 | <code>esp_<wbr>far_<wbr>field_<wbr>max_<wbr>rel_<wbr>dev</code> | — | <code>max_<wbr>abs</code> | 0.0320238 | 0.05 | L2 | PASS |
| F78 | <code>esp_<wbr>grid_<wbr>formula_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 2.220e-16 | 1.000e-12 | L2 | PASS |
| F78 | <code>esp_<wbr>monopole_<wbr>residual_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 0.00923947 | 0.02 | L2 | PASS |
| F78 | <code>esp_<wbr>near_<wbr>field_<wbr>max_<wbr>abs_<wbr>dev</code> | — | <code>max_<wbr>abs</code> | 0.0497807 | 1 | L2 | PASS |
| F79b | <code>ir_<wbr>frequencies_<wbr>max_<wbr>abs_<wbr>cm1</code> | — | <code>max_<wbr>abs</code> | 0.284059 | 5 | L2 | PASS |
| F79b | <code>ir_<wbr>intensity_<wbr>vs_<wbr>exact_<wbr>dipole_<wbr>reference_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 37.1477 | 60 | L2 | PASS |
| F79b | <code>ir_<wbr>intensity_<wbr>vs_<wbr>mulliken_<wbr>reference_<wbr>max_<wbr>abs</code> | PySCF 2.14.0 analytic Hessian + SCF dipole derivatives | <code>max_<wbr>abs</code> | 0.575423 | 5 | L2 | PASS |
| F80 | <code>ani_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 1.731e-09 | 1.000e-06 | L2 | PASS |
| F80 | <code>eht_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 4.478e-07 | 1.000e-06 | L2 | PASS |
| F80 | <code>ks_<wbr>dft_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 2.890e-07 | 1.085e-06 | L2 | PASS |
| F80 | <code>mmff94_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 8.432e-08 | 3.698e-05 | L2 | PASS |
| F80 | <code>mmff94_<wbr>term_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 8.328e-08 | 1.000e-04 | L2 | PASS |
| F80 | <code>pm3_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 1.197e-05 | 1.000e-04 | L2 | PASS |
| F80 | <code>scf_<wbr>nuclear_<wbr>repulsion_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 3.885e-10 | 9.485e-07 | L2 | PASS |
| F80 | <code>uff_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 4.008e-08 | 5.414e-05 | L2 | PASS |
| F80 | <code>uks_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 2.502e-07 | 1.000e-06 | L2 | PASS |
| F80 | <code>xtb_<wbr>gradient_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 1.616e-06 | 1.000e-04 | L2 | PASS |
| F81 | <code>cip_<wbr>stereo_<wbr>labels_<wbr>vs_<wbr>rdkit</code> | RDKit 2026.09.1 CIP labeller | <code>mismatched_<wbr>labels</code> | 0 | 0 | L2 | PASS |
| F81 | <code>smiles_<wbr>chiral_<wbr>tag_<wbr>handling</code> | — | <code>mismatched_<wbr>cases</code> | 0 | 0 | L2 | PASS |
| F82 | <code>ertl_<wbr>tpsa_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 Descriptors / rdMolDescriptors | <code>max_<wbr>abs</code> | 5.684e-14 | 0.01 | L2 | PASS |
| F82 | <code>hba_<wbr>definition_<wbr>difference</code> | RDKit 2026.09.1 Descriptors / rdMolDescriptors | <code>max_<wbr>abs</code> | 27 | 27 | L2 | PASS |
| F82 | <code>ml_<wbr>descriptors_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 Descriptors / rdMolDescriptors | <code>max_<wbr>abs</code> | 5.230e-12 | 0.01 | L2 | PASS |
| F83 | <code>canonical_<wbr>smiles_<wbr>identical_<wbr>to_<wbr>rdkit</code> | RDKit 2026.09.1 MolToSmiles(canonical=True) | <code>fraction_<wbr>identical</code> | 0.861111 | 0.861111 | L2 | PASS |
| F83 | <code>canonical_<wbr>smiles_<wbr>roundtrip_<wbr>reordering</code> | RDKit 2026.09.1 MolToSmiles(canonical=True) | <code>mismatched_<wbr>cases</code> | 0 | 0 | L2 | PASS |
| F84 | <code>alpb_<wbr>electrostatic_<wbr>max_<wbr>abs</code> | tblite 0.7.0 GB/ALPB solvation | <code>max_<wbr>abs</code> | 9.762e-04 | 0.002 | L2 | PASS |
| F84 | <code>alpb_<wbr>total_<wbr>vs_<wbr>tblite_<wbr>alpb_<wbr>reported</code> | tblite 0.7.0 GB/ALPB solvation | <code>max_<wbr>abs</code> | 4.7526 | 4.7526 | L2 | PASS |
| F85 | <code>variable_<wbr>cell_<wbr>relaxed_<wbr>lattice_<wbr>max_<wbr>abs</code> | ASE 3.29.0 LennardJones stress + UnitCellFilter | <code>max_<wbr>abs</code> | 3.779e-04 | 0.001 | L2 | PASS |
| F85 | <code>variable_<wbr>cell_<wbr>stress_<wbr>max_<wbr>abs</code> | ASE 3.29.0 LennardJones stress + UnitCellFilter | <code>max_<wbr>abs</code> | 4.291e-07 | 1.000e-05 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>derived_<wbr>vsip_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 4.441e-16 | 1.000e-12 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>derived_<wbr>zeta_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 5.551e-17 | 1.000e-12 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>gap_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 6.889e-12 | 1.000e-06 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>hamiltonian_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 1.739e-11 | 1.000e-10 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>homo_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 9.308e-13 | 1.000e-06 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>lumo_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 6.912e-12 | 1.000e-06 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>orbital_<wbr>energy_<wbr>max_<wbr>abs_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 4.449e-11 | 1.000e-06 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>overlap_<wbr>diagonal_<wbr>convention_<wbr>effect_<wbr>ev</code> | — | <code>max_<wbr>abs</code> | 4.097 | 5 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>overlap_<wbr>diagonal_<wbr>normalisation_<wbr>error</code> | — | <code>max_<wbr>abs</code> | 0.333333 | 0.4 | L2 | PASS |
| F86-EHT | <code>eht_<wbr>overlap_<wbr>max_<wbr>abs</code> | oracle_eht.py (independent numpy EHT) | <code>max_<wbr>abs</code> | 6.425e-13 | 1.000e-10 | L2 | PASS |
| F87-EEQ2019 | <code>eeq2019_<wbr>charge_<wbr>max_<wbr>abs</code> | oracle_eeq2019.py (independent numpy EEQ2019) | <code>max_<wbr>abs</code> | 6.082e-07 | 1.000e-05 | L2 | PASS |
| F87-EEQ2019 | <code>eeq2019_<wbr>total_<wbr>charge_<wbr>max_<wbr>abs</code> | — | <code>max_<wbr>abs</code> | 8.327e-17 | 1.000e-09 | L2 | PASS |

## Experimental (`alpha-v2`) Candidate Gates (F100+)

| ID | Observable | Reference | Metric | Measured | Tolerance | Level | Status |
|---|---|---|---|---|---|---|---|
| F100 | <code>mmff94_<wbr>full_<wbr>energy_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 MMFF94 (MMFFGetMoleculeForceField) | <code>max_<wbr>abs</code> | 2.806e-11 | 1.000e-06 | L2 | PASS |
| F100 | <code>mmff94_<wbr>partial_<wbr>charge_<wbr>max_<wbr>abs</code> | RDKit 2026.09.1 MMFF94 (MMFFGetMoleculeForceField) | <code>max_<wbr>abs</code> | 0 | 1.000e-09 | L2 | PASS |
| F101 | <code>pbe0_<wbr>total_<wbr>energy</code> | PySCF RKS/STO-3G, grids.level 4 | <code>max_<wbr>abs_<wbr>error_<wbr>hartree</code> | 1.458e-05 | 0.001 | L2 | PASS |
| F101 | <code>pbe_<wbr>total_<wbr>energy</code> | PySCF RKS/STO-3G, grids.level 4 | <code>max_<wbr>abs_<wbr>error_<wbr>hartree</code> | 2.050e-05 | 0.001 | L2 | PASS |
| F102 | <code>hf_<wbr>reference_<wbr>energy</code> | PySCF RHF+MP2/STO-3G, all electrons | <code>max_<wbr>abs_<wbr>error_<wbr>hartree</code> | 9.961e-09 | 1.000e-06 | L2 | PASS |
| F102 | <code>mp2_<wbr>correlation_<wbr>energy</code> | PySCF RHF+MP2/STO-3G, all electrons | <code>max_<wbr>abs_<wbr>error_<wbr>hartree</code> | 1.312e-08 | 1.000e-06 | L2 | PASS |
| F103 | <code>electrostatic_<wbr>embedding_<wbr>total_<wbr>energy</code> | PySCF qmmm.mm_charge RHF/STO-3G | <code>abs_<wbr>error_<wbr>kcal_<wbr>mol</code> | 4.380e-06 | 0.1 | L3 | PASS |
| F103 | <code>mechanical_<wbr>total_<wbr>energy</code> | PySCF RHF/STO-3G + Mulliken point charges | <code>abs_<wbr>error_<wbr>kcal_<wbr>mol</code> | 5.285e-06 | 0.01 | L2 | PASS |
| F104 | <code>spin_<wbr>density_<wbr>at_<wbr>nucleus</code> | PySCF UHF/STO-3G spin density at the nucleus | <code>max_<wbr>rel_<wbr>error</code> | 6.192e-06 | 0.001 | L2 | PASS |
| F105 | <code>coupled_<wbr>isotropic_<wbr>polarizability</code> | PySCF finite-field RHF/STO-3G (CPHF) | <code>max_<wbr>rel_<wbr>error</code> | 5.395e-06 | 0.02 | L3 | PASS |
| F105 | <code>uncoupled_<wbr>isotropic_<wbr>polarizability</code> | PySCF RHF/STO-3G sum-over-states (UCHF) | <code>max_<wbr>rel_<wbr>error</code> | 1.656e-07 | 0.001 | L2 | PASS |
| F106 | <code>koopmans_<wbr>core_<wbr>binding_<wbr>energy</code> | PySCF UHF/STO-3G 1s orbital energies | <code>max_<wbr>abs_<wbr>error_<wbr>ev</code> | 1.840e-05 | 0.01 | L2 | PASS |
| F107 | <code>ideal_<wbr>limit_<wbr>kh_<wbr>closure</code> | analytic: chi = 1 gives g = KH(-beta u) | <code>max_<wbr>abs_<wbr>error_<wbr>g</code> | 8.882e-16 | 1.000e-08 | L0 | PASS |
| F108 | <code>calibrated_<wbr>pka_<wbr>carboxylic_<wbr>acids</code> | CRC Handbook | <code>mae_<wbr>pka_<wbr>units</code> | 0.612247 | 1 | L4 | PASS |
| F108 | <code>relative_<wbr>pka_<wbr>carboxylic_<wbr>acids</code> | CRC Handbook; relative to acetic acid 4.76 | <code>mae_<wbr>pka_<wbr>units</code> | 3.66723 | 1 | L4 | GAP |
| F109 | <code>bar_<wbr>vs_<wbr>pymbar</code> | pymbar 4 on identical samples | <code>max_<wbr>abs_<wbr>error_<wbr>kbt</code> | 8.993e-15 | 1.000e-06 | L2 | PASS |
| F109 | <code>fep_<wbr>vs_<wbr>pymbar_<wbr>exp</code> | pymbar 4 on identical samples | <code>max_<wbr>abs_<wbr>error_<wbr>kbt</code> | 8.882e-16 | 1.000e-06 | L2 | PASS |
| F109 | <code>mbar_<wbr>vs_<wbr>exact</code> | analytic: Delta f = ln(K_k/K_0)/2 (500 samples per state) | <code>max_<wbr>abs_<wbr>error_<wbr>kbt</code> | 0.0100586 | 0.05 | L0 | PASS |
| F109 | <code>mbar_<wbr>vs_<wbr>pymbar</code> | pymbar 4 on identical samples | <code>max_<wbr>abs_<wbr>error_<wbr>kbt</code> | 2.487e-14 | 1.000e-06 | L2 | PASS |
| F110 | <code>double_<wbr>well_<wbr>barrier</code> | analytic: F(x) = U(x) for the coordinate CV | <code>abs_<wbr>error_<wbr>kcal_<wbr>mol</code> | 0.0189412 | 1 | L0 | PASS |
| F111 | <code>ideal_<wbr>gas_<wbr>loading</code> | analytic: &lt;N&gt; = PV/kT | <code>rel_<wbr>error</code> | 0.0059562 | 0.05 | L0 | PASS |
| F112 | <code>first_<wbr>order_<wbr>survival_<wbr>at_<wbr>one_<wbr>lifetime</code> | analytic: N_A(t)/N0 = exp(-k t) | <code>rel_<wbr>error</code> | 0.0133755 | 0.05 | L0 | PASS |
| F113 | <code>ev_<wbr>energy_<wbr>converted_<wbr>to_<wbr>kcal_<wbr>mol</code> | analytic harmonic bond declared in eV | <code>abs_<wbr>error_<wbr>kcal_<wbr>mol</code> | 0 | 1.000e-09 | L0 | PASS |
| F113 | <code>forces_<wbr>are_<wbr>minus_<wbr>energy_<wbr>gradient</code> | analytic harmonic bond declared in eV | <code>max_<wbr>abs_<wbr>error_<wbr>kcal_<wbr>mol_<wbr>per_<wbr>angstrom</code> | 6.870e-10 | 1.000e-05 | L0 | PASS |
| F114 | <code>split_<wbr>conformal_<wbr>coverage</code> | exchangeability guarantee: coverage &gt;= 0.90 | <code>abs_<wbr>deviation_<wbr>from_<wbr>0.90</code> | 0.0074 | 0.02 | L0 | PASS |
| F115 | <code>all_<wbr>nuclide_<wbr>driver_<wbr>vs_<wbr>direct_<wbr>giao</code> | sci-form compute_giao_nmr_configured | <code>max_<wbr>abs_<wbr>error_<wbr>ppm</code> | 0 | 1.000e-10 | L1 | PASS |
| F116 | <code>co2_<wbr>cu_<wbr>btc_<wbr>loading</code> | RASPA2 ExampleMOFsForceField, 323 K, 10 bar | <code>relative_<wbr>error</code> | 0.00877845 | 0.1 | L2 | PASS |
| F117 | <code>relative_<wbr>pka_<wbr>pbe0_<wbr>3_<wbr>21g</code> | CRC Handbook, relative to acetic acid 4.76 | <code>mae_<wbr>pka_<wbr>units</code> | 2.325 | 1 | L4 | GAP |
| F118 | <code>enhanced_<wbr>sampling_<wbr>finite_<wbr>traces</code> | sci-form metadynamics and OPES | <code>non_<wbr>finite_<wbr>values</code> | 0 | 0 | L0 | PASS |
| F119 | <code>two_<wbr>dimensional_<wbr>opes_<wbr>finite</code> | sci-form 2D OPES | <code>non_<wbr>finite_<wbr>values</code> | 0 | 0 | L0 | PASS |
| F120 | <code>co2_<wbr>cu_<wbr>btc_<wbr>primitive_<wbr>ewald_<wbr>loading</code> | RASPA2 primitive P1 Cu-BTC, 323 K, 10 bar | <code>relative_<wbr>error</code> | 0.00725392 | 0.1 | L2 | PASS |
| F121 | <code>co2_<wbr>multisite_<wbr>empty_<wbr>box_<wbr>loading_<wbr>lj</code> | ideal gas fV/kT | <code>relative_<wbr>error</code> | 0.0261487 | 0.15 | L0 | PASS |
| F124 | <code>double_<wbr>well_<wbr>pmf_<wbr>rmse</code> | analytic double-well PMF, 300 K | <code>rmse_<wbr>kcal_<wbr>mol</code> | 0.298772 | 0.5 | L3 | PASS |
| F125 | <code>harmonic_<wbr>2d_<wbr>opes_<wbr>pmf_<wbr>rmse</code> | analytic 2D harmonic PMF, 300 K | <code>rmse_<wbr>kcal_<wbr>mol</code> | 0.399831 | 0.5 | L3 | PASS |
| F126 | <code>curated_<wbr>network_<wbr>recovery</code> | GRI-Mech 3.0, NIST, JPL curated mechanisms | <code>missing_<wbr>networks</code> | 0 | 0 | L3 | PASS |
| F127 | <code>curated_<wbr>network_<wbr>kmc_<wbr>vs_<wbr>ode</code> | mean-field ODE with identical HTST rates, 8 seeds | <code>max_<wbr>normalized_<wbr>population_<wbr>error</code> | 0.00110917 | 0.05 | L3 | PASS |
| F128 | <code>network_<wbr>seed_<wbr>determinism</code> | same-seed replay and max_depth/max_species caps | <code>violations</code> | 0 | 0 | L3 | PASS |
| F129 | <code>replica_<wbr>exchange_<wbr>acceptance</code> | roadmap acceptance window 20-40 % | <code>distance_<wbr>outside_<wbr>20_<wbr>40_<wbr>window</code> | 0 | 0 | L3 | PASS |
| F130 | <code>raman_<wbr>positions_<wbr>vs_<wbr>experiment</code> | NIST CCCBDB gas-phase fundamentals | <code>mae_<wbr>cm1</code> | 68.9692 | 10 | L3 | GAP |
| F131 | <code>co2_<wbr>irmof1_<wbr>loading</code> | RASPA2 IRMOF-1 (MOF-5), 298 K, 1 bar | <code>relative_<wbr>error</code> | 0.0390079 | 0.1 | L2 | PASS |
| F132 | <code>n2_<wbr>cu_<wbr>btc_<wbr>primitive_<wbr>loading</code> | RASPA2 N2/Cu-BTC (HKUST-1), 298 K, 10 bar | <code>relative_<wbr>error</code> | 0.0254801 | 0.1 | L2 | PASS |
| F133 | <code>literature_<wbr>barrier_<wbr>mae</code> | experimental gas-phase torsional and inversion barriers | <code>mae_<wbr>kcal_<wbr>mol</code> | 0.57504 | 2 | L3 | PASS |
| F134 | <code>opes_<wbr>flow_<wbr>residual</code> | self-consistent OPES fixed point, harmonic surface | <code>fixed_<wbr>point_<wbr>residual</code> | 4.737e-11 | 1.000e-08 | L3 | PASS |
| F135 | <code>active_<wbr>learning_<wbr>domain_<wbr>coverage</code> | distance acquisition vs 100 random selections | <code>max_<wbr>gap_<wbr>ratio_<wbr>vs_<wbr>random</code> | 0.397953 | 0.8 | L3 | PASS |

## Reproduce

```bash
# Rebuild the machine-readable summary and release error report
python3 scripts/validation/collect.py

# Re-render this appendix
python3 scripts/docs/generate_validation_matrix.py
```
