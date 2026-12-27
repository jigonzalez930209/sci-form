# Changelog

This file captures the project-level highlights from `v0.12.0` onward.
GitHub Releases already exist for each tag, but most release bodies are auto-generated;
the summary below records the substantive work that landed in each release line.
Future releases should append new sections here so this file remains the maintained,
human-written changelog for the repository.

## Unreleased

### Behaviour changes

- `compute_empirical_pka` estimates the N-H acids of sulfonamides (`sulfonamide_nitrogen`) and of lactam
  rings such as uracils and oxopurines (`lactam_nitrogen`, which used to be `pyrrole_like_nitrogen` with
  a pKa of 17.0). The N-H of azoles now depends on its substituents and on the fused ring: purine 14.2 to
  8.9 (measured 8.9), benzimidazole 14.2 to 12.8, theophylline 14.2 to 8.8. The basic nitrogen of
  oxopurines goes down: theophylline 5.5 to 1.7 (measured 1.7). Median errors against the IUPAC dataset:
  sulfonamides 0.07, azoles 0.35, lactams 0.64.
- It also has new acidic sites: `oxime_oxygen`, `hydroxamic_acid_oxygen`, `n_hydroxy_azole_oxygen`,
  `imide_nitrogen` and `imide_oxygen` (imides, hydantoins, barbiturates), `enol_oxygen`, `carbon_acid`,
  `alcohol_oxygen` and `sulfinic_acid_oxygen`, and the basic site `imine_nitrogen`. **A molecule that
  had no acidic site may have one now: ethanol gives 15.9.** Filter by `environment` or by pKa if you count
  sites.
- Basic nitrogens of aromatic rings take fused rings, groups on them and several amino groups into account:
  quinazoline 1.1 to 3.2 (measured 3.5), 7-aminoquinoline, aminoacridines, azaindoles, adenine derivatives,
  haloimidazoles and halopyrazoles. Median error against the IUPAC dataset 0.73 to 0.40.
- More new sites: the basic `enamine_carbon`, `indolizine_carbon`, `pyridone_oxygen`, `phosphine_phosphorus` and
  `arsine_oxide_oxygen`, and the acidic `selenol_selenium`, `thioamide_nitrogen` and `hydrazide_nitrogen`.
  `atom_index` is then that of a carbon, oxygen or phosphorus. The hydroxyls of a riboside are 1.2 more
  acidic (adenosine 13.6 to 12.4, measured 12.35).
- 1-Aryl-5-pyrazolones give 7.0 in their three tautomers (edaravone, measured 7.0). Alkyl hydrazides have the
  acidic site `hydrazide_nitrogen`. An acceptor on the five-membered ring of a pyrrole or indole counts more
  (indole-3-carbaldehyde 14.5 to 12.8, measured 12.4), and an amidine or thioamide group lowers the pKa of
  its neighbours as an amide does.
- An amide drawn as its lactim, `N=C(O)`, is no longer a base. Its environment used to be `amidine_nitrogen`
  or `imine_nitrogen`.
- Corrected pKa values: N-alkylanilines with bulky groups (N,N-diethylaniline 5.1 to 6.6, measured 6.6),
  amidines with groups on the nitrogens or on the carbon (creatinine 8.3 to 4.8, measured 4.8; their median
  error goes from 1.71 to 0.31), acylated piperazines,
  4-hydroxypyranones, hydroxycoumarins and tropolone. The IUPAC molecules without a
  site go from 590 to 73, plus 15 acids now counted apart because their estimate is above 13.

## v3.6.0 - 2026-12-26 - results measured against references

Code written for 3.4 and 3.5 still compiles and runs: no public Rust function, type or field was
removed. The numbers listed below change because the old ones were wrong.

### Behaviour changes

- ¹H and ¹³C shifts come from published substituent additivity tables (Pretsch, Bühlmann,
  Badertscher, 4th ed.). Against the CDCl₃ shifts of Fulmer *et al.* the mean error is
  1.28 ppm for ¹³C and 0.07 ppm for ¹H. Ethanol: CH₂ 36.9 to 55.8 ppm (measured 58.28) and 2.01 to
  3.57 ppm (measured 3.72). Nitriles, imines, esters, carbamates, isocyanates, allenes and other
  groups have their own `environment` label.
- KPM populations at zero temperature are purified, so they agree with diagonalisation when the
  gap is small. The charges of phenol, pyridine and acetamide were off by up to 0.45 e. They are
  also exact without a gap (a degenerate level is filled evenly), with an odd number of electrons
  and at `temperature > 0`. More electrons than the orbitals can hold is now an error.
- ¹⁹F, ³¹P, ¹⁵N, ¹⁷O, ³³S, ¹¹B, ²⁹Si and ⁷⁷Se shifts start from measured parent compounds plus
  substituent increments. They reproduce 275 published signals within 0.7 to 4.4 ppm on average, depending
  on the nucleus (⁷⁷Se has no such check). They used to be one constant for each broad class. The ³³S
  scale is now (NH₄)₂SO₄ = 0, the IUPAC reference; it was CS₂ = 0, which is 332 ppm away.
- NMR rules were checked against nmrshiftdb2 and extended where they failed: cis/trans
  substituents, alkynes, quinones, polyfluorinated groups, phosphorus and boron classes and others.
  On the half of its compounds kept apart until the end the mean error is 0.46 ppm for ¹H and
  4.4 ppm for ¹³C. That is the figure to expect for a new molecule, not the one of the tables.
- Metals, ³⁵Cl and ⁷³Ge take the shift of measured complexes when the coordination shell matches one.
  ¹⁹⁵Pt was 717 ppm off on average and is now 130 to 150.
- The solvent-accessible surface area is exact. It was sampled with 960 points per atom, so it
  changed by about 1 % when the molecule was rotated. `num_points` in the result is 0; the Rust
  function `surface::sasa::compute_sasa` still samples when it is given a number of points. The
  non-polar solvation energies change with it, by about 1 %.
- CISD calculates only the requested states and never stores its matrix. Methanol takes less than a
  second instead of 45, with the same energies. The limit goes from 5000 to 200 000 determinants, so
  formamide, acetone and benzene get CISD (`approximation: "full"`) instead of CIS + MP2.
- Hartree-Fock (HF-3c) and its CIS states are several times faster, with the same results: the Fock
  matrix and the integral transformation use the symmetry of the integrals and every core, and CIS finds
  only the requested states.
- Raman, VCD and ROA use GFN2-xTB normal modes, and evaluate the polarizability and the moments at
  the minimum those modes belong to. They took UFF modes of a relaxed geometry and used them on the
  geometry of the caller. Against measured fundamentals the mean error of the positions goes from 82
  to 69 cm⁻¹. Charged molecules use the charge of the SMILES; they were an error.
- A linear molecule keeps its 3N − 5 vibrations when the geometry is not perfectly straight, as
  `embed` leaves it: HCN had one bend instead of two. The thermochemistry uses the same criterion.
- Vibrational analysis differentiates gradients instead of energies. Hexane with EHT takes 2 seconds
  instead of 36. The frequencies change slightly.
- Electron repulsion integrals, CIS and the DFT exchange-correlation matrix are faster, with the same
  results. For ethanol, HF-3c takes 0.05 seconds instead of 7 and PBE0 1.2 instead of 7.
- `compute_empirical_pka` uses the Hammett and Taft equations of each class instead of the Gasteiger
  charge, which hardly changed: every carboxylic acid was 5.46. The mean error goes from 1.4 to 1.9
  units, depending on the class, to 0.05 to 0.26. Trifluoroacetic acid: 5.45 to 0.34 (measured 0.52).
  Tertiary anilines, amidines, guanidines, phosphorus, boron and sulfonic acids are new sites;
  sulfonamides are no longer bases.
  On about 3000 molecules of the IUPAC dataset the median error is 0.26 to 0.39 for acids, phenols,
  anilines and amines, 0.75 for aromatic nitrogens and 1.7 for amidines.
- The `xtb` method of `compute_pka` and `compute_redox_potential` accepts ions and relaxes every
  conformer with GFN2-xTB. Ions were an error, so it could not complete a pKa cycle.
- GFN2-xTB gradients take a quarter of the time, and the BFGS optimiser scales its first Hessian, so
  it no longer tries steps that are far too long. Relaxing benzoic acid takes 3 seconds instead of 18
  on one core.
- `spectroscopy::compute_stda` (Rust) follows the published sTDA. The electron-hole attraction was missing
  and the charge interaction had one hardness for every element, so the energies were up to 16 eV above the TDA of PySCF.
  The new `compute_stda_with_basis` takes the elements and the basis: 1.15 eV of mean error, 2.5 at
  most. `compute_stda_with_exchange` uses exact integrals and equals the TDA. `StdaConfig::threshold`
  has no effect.
- Unrestricted DFT converges for radicals with a degenerate hole, such as OH, in any orientation: it
  could jump between equivalent densities until the iterations ran out.
- Molecular dynamics at constant temperature samples the canonical ensemble (stochastic velocity
  rescaling). The Berendsen thermostat it replaces suppressed the fluctuations: the temperature of a
  small molecule now varies by about 100 K between frames, as it should. The parameters are the same.
- `constrain_hydrogens` keeps the bonds to hydrogen rigid and allows time steps of 2 fs (Python and
  WASM argument; `compute_md_trajectory_with_options` in Rust).
- A CIF can be read with every atom of its unit cell, generated from the symmetry in the file:
  `parse_cif_expanded` in Rust, `expand_symmetry` in Python and WASM, `--expand-symmetry` in the CLI.
  Without listed operations it takes them from the space-group symbol, in any of the 564 settings.
- The CIF reader accepts elements beyond bismuth, deuterium, tabs and double quotes, and ignores
  other files embedded as text fields.
- An external HOSE database overrides every nucleus, not only ¹H and ¹³C.
- Isotopes of one element get the same shift in ppm. ¹⁴N differed from ¹⁵N by 12 ppm and ²H from
  ¹H by 0.05 ppm.
- Quantum, charge and solvation methods reject two atoms at the same point, unknown atomic
  numbers and coordinates above 10⁶ Å. They used to return a finite energy or NaN.
- `compute_electrostatic_approach` uses EEQ charges of the real fragments. It took Gasteiger
  charges from an invented chain with the same elements.
- Variable-cell optimisation returns the error of the energy model. It used to stop and report the
  last geometry as a result.
- `converged` of the microkinetic steady state in Python and WASM uses the `tol` of the call; it
  used a fixed 1e-10.
- The fuzzy HOSE match counts repeated neighbours.
- Malformed SMILES are errors. Text after an unmatched `)` used to be dropped (`CC)CCO` was
  ethane), and dangling bonds (`C#`), empty branches, ring closures between bonded atoms (`C1C1`)
  and empty fragments (`C..C`) were accepted. So were elements without their brackets: `Sn` was
  read as sulfur and nitrogen. The rules are RDKit's.
- A lowercase atom with no aromatic neighbour gets its full count of hydrogens (`C1CcNC1` lacked
  one), and arynes keep their triple bond instead of becoming diradicals.
- `/` and `\` next to a double bond with two equal substituents on one end are ignored: it has no
  E or Z form.
- ECFP fingerprints have the same bits as RDKit's Morgan fingerprint (`GetMorganGenerator`). Of
  55,455 molecules of nmrshiftdb2 6 differ, where RDKit counts a hydrogen written next to `/` as an
  atom. The rank correlation of the similarities with RDKit's was 0.76 and is 1. Fingerprints stored
  by an earlier version must be computed again, and similarity thresholds reviewed:
  benzene and toluene go from 0.333 to 0.273.
- `atom_in_ring` was true for every bonded atom, which also gave ring tolerances to sulfur and other
  heavy sp² atoms outside of rings in distance geometry.
- `C=P=O` and `N=P=O` with a substituted carbon or nitrogen are written with separated charges, and
  rings of nine or more atoms with oxygen or sulfur are not aromatic, as in RDKit.
- `compute_uv_vis_spectrum` uses oscillator strengths. The old intensities changed when the molecule
  was rotated.
- The WHIM `gamma` has no sign, which depended on the orientation.
- ¹³C, ¹H, ¹⁵N and ¹⁷O shifts no longer depend on the order of the atoms in the SMILES (about 6 % of the
  molecules changed by some tenths of ppm, a few by up to 30).
- `[H]` gets the same hybridization as an implicit hydrogen, and every element up to 118 can be
  written in brackets (Po, At, Rn and those after Am were missing).

### New

- `compute_calibrated_pka` (feature `alpha-redox-pka`; Rust, Python, WASM and `sci-form pka
  --calibrated`): the GFN2-xTB cycle with one line per class of acid fitted to measured values. The
  mean error is 0.61 units on four carboxylic acids outside the fit, against 3.7 for the relative cycle.
- `rings::ecfp::compute_ecfp_with_isotopes`, `Molecule::from_smiles_isotopes`,
  `graph::atoms_in_rings`. `compute_ecfp` of a SMILES distinguishes isotopes.
- `predict_nmr_shifts_with_conditions` (Rust, WASM) and the `solvent`, `ph`, `pka` and `coords`
  arguments of `predict_nmr_shifts` (Python): exchangeable protons by solvent, averaging over
  protonated forms by pH, and ring currents and axial/equatorial positions of a conformer.
- `HoseDatabase::from_assigned_shifts` and `to_csv` build a shift database from your own spectra.
- `compute_kpm_mulliken_sparse`: KPM populations at linear cost, 200 times faster than the dense
  function for 1200 orbitals, with charges within 1e-5 e. In Python and WASM, the `threshold` of
  `beta_compute_kpm_mulliken`, which also takes a `temperature`.
- `KpmConfig::order_for_width`, and `width` in the DOS bindings: choose the broadening in eV.
- WASM `fragment_warning(smiles)`. Functions that return a typed array or a JSON array, which have
  no place for the `warning` field, print it with `console.warn`.
- A SMILES with several fragments, of which only the largest is used, now says so: `UserWarning`
  in Python, a `warning` field in the JSON of WASM, a line on stderr in the CLI, and
  `Molecule::dropped_fragments_warning` in Rust. Batch functions report it for each entry. The
  result is the same as before.
- `n_rotatable_bonds_heavy` and `wiener_index_heavy`, with the usual definitions, next to the old
  fields, which keep their values. In Rust: `ml::rotatable_bonds_heavy` and
  `ml::wiener_index_heavy`. Both match RDKit on the validation set.
- `kinetics::reached_steady_state(trace, tol)` tells whether a microkinetic trace converged.
- `validation::validate_molecular_geometry` and
  `reaction_dynamics::compute_electrostatic_approach_with_charges`.

### Removed

- 21 source files that no crate compiled: old copies of modules that live in `src/` and in the
  other crates.

### Documentation

- The limitations page lists what applies today; most of the bugs it described were already fixed.

## v3.5.0 - 2026-12-25 - ReaxFF, CPM and EHT against references

Code written for 3.4.0 still compiles and runs: no public Rust function, type or field was
removed or changed, and Python, WASM and the CLI take the same arguments. The numbers
listed below change because the old ones were wrong.

### Behaviour changes

- EEM charges (`alpha-reaxff`): the hardness term is ηq² and γ is in Å⁻¹, as in
  ReaxFF. The matrix used η for 2η and γ for 1/γ, so oxygen was positive (water:
  O +0.763 to -0.617 e; CO: C -0.414 to +0.272 e). η and γ must be positive.
- ReaxFF is now the full energy expression, with the published C/H/O parameters. The old
  model was simplified and had a false barrier of about 340 kcal/mol when O-H of water
  was stretched. The 12 energy terms agree with LAMMPS `reaxff` to 7e-7 kcal/mol on 67
  geometries, and the charges to 3e-12 e. All energies change (water: -335.95 to
  -237.06 kcal/mol; methane: -463.16). The GSM `reaxff` backend uses the same energy.
- The GSM `reaxff` backend works in every build. It was behind a feature that no package
  turned on, so it always answered that the build did not enable it.
- ReaxFF has no published nitrogen parameters. In Python and WASM a molecule with
  nitrogen still works, with the simplified model of 3.4.0: the result says so in `model`
  and Python gives a `UserWarning`. The GSM `reaxff` backend covers C/H/O only; a build of
  `sci-form-dynamics` with its `alpha-reaxff` feature used to accept nitrogen too.
- CPM: μ is the absolute electrode potential, with the SHE at +4.44 eV. The
  default was -4.44, the energy of the electron, which gave water a charge of
  -5.4 e. The default is now 4.44 and the default scan 3.5 to 5.5 eV. A negative
  potential is read as the energy of the electron, so -4.44 gives the result of 4.44 and a
  scan from -5.5 to -3.5 that of 3.5 to 5.5. The result has the absolute values.
- CPM: the coupling is between Gaussian charges and the hardness is IP - EA (it was
  half of it; oxygen also had the electronegativity of chlorine). With the
  electrode model of LAMMPS `electrode/conp` the plate charges of a graphene bilayer
  agree to 0.1 % (they were 76 % too large) and the pattern has a similarity of 1.000
  (it was 0.44). Charges change for every system. CPU, GPU and WebGPU share one solver.
- EHT `compute_eht_gradient` and `optimize_geometry_eht`: the energy added the
  bare repulsion of the nuclei to valence-only energies, and molecules flew
  apart. It is now a charge self-consistent surface with fitted parameters and an
  analytic gradient. Against experiment, 12 molecules outside the fit have a mean error of
  1.6 % in bonds and 2.7° in angles. Metals are not validated. `eht_calculate` does
  not change.
- EHT vibrational frequencies and IR spectra use that surface instead of the orbital
  energies alone (water: 942, 1194, 1688 to 1304, 3581, 3624 cm⁻¹; experiment 1595,
  3657, 3756). The mean error over 14 molecules is 16 %.
- `optimize_framework` and `optimize_geometry_eht` stop on the energy only after
  ten flat steps in a row. One flat step used to end the run with large forces:
  20 of 96 perturbed starts of four molecules failed, and now none does.

### Deprecated

- ReaxFF, Rust API: `ReaxffParams`, `ReaxffEnergy`, `compute_reaxff_gradient` and the
  modules `analytic`, `bond_order`, `energy`, `gradients`, `nonbonded` and `params` are the
  simplified model of 3.4.0, with the corrected charges. Use `ReaxffForceField::cho` or
  `from_ffield` with `compute_reaxff_energy` or `compute_reaxff_energy_and_gradient`.

### Added

- CPM `molecular` mode in Rust, Python, WASM and the CLI (`--molecular`): a molecule
  stays neutral between its PM3 HOMO and LUMO, so water has no charge at the SHE.
  `compute_cpm_charges_in_window` takes measured levels, and
  `compute_cpm_charges_with_parameters` takes a hardness for each atom.
- `alpha_compute_reaxff_energy` also returns every energy term (`terms`), the charges and the
  `model`.
- `scripts/validation/fit_eht_surface.py` reproduces the fit of the EHT surface.

### Documentation

- Relative pKa values from UHF/STO-3G have a mean error of about 3 units over
  seven acids. This is a limit of the method and it is now stated.
- The KPM `temperature` is in kelvin, not in eV.

## v3.4.0 - 2026-12-23 - correctness review

Fixes found by auditing the calculation algorithms; each has a regression test,
and each was reproduced as a failure against v3.1.0, before 3.2.0 and 3.3.0. Validation figures and docs
tables were regenerated from the fixed code (`reports/validation/summary.json`).
This is a minor release: no public function or type was removed.

### Behaviour changes

- `Mmff94AtomType` is now one variant per official MMFF94 type (discriminant =
  official number); the typer follows RDKit and covers the whole table. The
  twelve names that no longer exist (`HIM`, `HNR`, `HP`, `HaP`, `NPl`, `NPl3`,
  `NR2`, `NdOx`, `O5`, `ON2`, `SdO`, `Sthi`) remain as deprecated associated
  constants that resolve to the official type each one documented. The numeric
  value of a few old variants changed because it never matched the MMFF94 table.
  `functionals::svwn::svwn_spin` is kept as a deprecated wrapper over the exact
  spin-resolved `functionals::spin::svwn_spin`.
- The MMFF94 out-of-plane term was about 3283 times too small (radians
  multiplied by an extra (π/180)², sin χ not divided by the bond length).
- SMILES sanitization, extending 3.2.0: aromatic bonds are assigned a real Kekulé
  structure, and conjugation and hybridization follow RDKit. Azides, N-oxides
  and halogen oxoacids are charge separated as nitro groups already were. P, S and I
  take the hydrogens of their next allowed valence, bare aromatic `p` and `b` get
  none, ring closure `0` is read, and `%` without two digits is an error.
  Against RDKit on 10,000 ChEMBL SMILES, molecules with a different aromatic
  atom go from 13 to 2 and with a different hybridization from 126 to 102.
- Sulfoxides and sulfonium centres are stereocentres.
- PM3 rejects radicals (odd electron counts); ROHF is self-consistent; `solve_xtb`
  delegates to GFN2.
- EHT: the 2s to 5p STO-3G contractions did not reproduce their Slater orbitals. LUMOs,
  gaps, charges and dipoles change (water: LUMO -8.43 to -0.25 eV, dipole 3.30 to 2.48 D),
  and so does all that is built on them: DOS, ESP, UV-Vis, sTDA, fluorescence, EHT gradients,
  IR and bands. Water no longer has an excitation in the default 8 eV window:
  `compute_stda_uvvis` returns no excitations there and `compute_fluorescence` returns
  an error that asks for a larger `e_max`.
- CISD oscillator strengths come from the CI transition dipoles (they were a proxy, nonzero
  for triplets). The EEQ energy is the functional that its charges minimize (water: -12.47 to
  -3.26 kcal/mol). Absolute pKa values include the gas-phase proton free energy;
  pKa and redox values also move with the new ALPB Born radii.
- HTST rates use the Eyring prefactor k_B T/h instead of the imaginary frequency. ZPVE is no
  longer scaled by 0.9, and the thermochemistry includes translation and rotation.
- ReaxFF: symmetric over-coordination factor and no pi bond orders on hydrogen (water:
  -317.74 to -335.95 kcal/mol). HF-3c: the gCP and SRB terms were corrected (STO-3G water:
  -74.7914 to -74.9697 Ha).
- Real OBC-II Born radii for GB/ALPB (F84 tolerance 4.0 to 5.0 kcal/mol, worst
  case urea 4.23).
- DFT: the "Lebedev" 302-point rule was a Fibonacci spiral. The 50, 302 and 590
  point rules are now genuine Lebedev-Laikov rules and `GridQuality` uses
  50/110/302/590 angular points (was 6/26/110/302); open-shell energies no
  longer depend on the molecular orientation. `solve_ks_dft` retries with damping
  when the SCF oscillates and restarts from the aufbau density when it settles
  on an excited occupation.
- ML: default `SymmetryFunctionParams` no longer repeat each feature 16 and 4
  times; the descriptor is documented as element-blind. The default AEV has 32 values
  instead of 320, so a network trained on the old default needs its `aev_params` spelled out.
- HF-3c: new `solve_hf3c_with_basis` and `Hf3cBasis::{Sto3g, Minix}`. STO-3G stays the
  default of `solve_hf3c`; `Minix` is the basis of the published method ([2s1p] for
  C-F, [3s2p1d] with Cartesian d for P-Cl), validated against PySCF to 2e-7 Ha.
- ALPB/GB: `BornRadiiSet::{Obc2, Cosmo}` and `compute_alpb_solvation_with_radii`; the
  F84 gate against tblite now uses tblite's own (COSMO) radii and charges, at
  2e-3 kcal/mol instead of 5.0. `try_build_uff_force_field` rejects elements without a
  UFF type. `apply_smirks_all_sites` returns one product per match site. The RDF
  descriptor is no longer divided by 4 pi r^2 (it diverged at small r), geminal
  couplings depend on the carbon hybridisation, and `fsp3`, HBA/HBD and positive
  ionisable pharmacophore features were corrected.
- GPU: the native path compiled again (feature wiring); `smooth_bounds_gpu` is
  deprecated.
- Additive API: `Thermochemistry::entropy_trans_rot_cal`, `LiveMolecularSystem::degrees_of_freedom`,
  `ShellType::D` and the new `Mmff94AtomType` variants. Code that builds these structs
  with a literal, or matches the enum exhaustively, needs the new field or arm.

### Internal

- The release workflow and `scripts/release-check.sh` share one version check
  (`scripts/ci/check_versions.sh`); the local gate also runs the validation
  report check and the `sci-form-conformer` size limit.

### Known gaps

- CIP rules 3 to 5 (pseudoasymmetric inositols) are unsupported.
- Tests that depend on an arbitrary H2O2 geometry no longer use it for KS-DFT
  (PySCF does not converge on it either).

## v3.3.0 - 2026-12-13

### Isotopes

- `[13CH4]`, `[2H]O[2H]`, `[235U]` and `C[13C@H](N)O` keep their mass numbers.
  The parser stores them and `to_canonical_smiles` writes them, so two
  isotopologues no longer share a canonical string.
- New `graph::Isotopes` (mass numbers by atom index),
  `Molecule::from_smiles_all_isotopes` and
  `canonical_smiles::to_canonical_smiles_with_isotopes` /
  `to_canonical_smiles_all_with_isotopes`. `sci_form::to_canonical_smiles`
  uses them, so it, the CLI and the bindings keep isotopes.
- `Molecule` and `Atom` are unchanged, so code that builds them by hand still
  compiles. `canonical_smiles::to_canonical_smiles(&Molecule)` and
  `to_canonical_smiles_all` still work but cannot see isotopes: prefer the
  `_with_isotopes` forms. A later major release moves the mass number into
  `Atom`; those two functions will then read it and the `_with_isotopes` forms
  will be deprecated.
- Not covered yet: molecular weight, SMIRKS products and the force fields use
  natural-abundance masses and drop the labels.

### Known gaps against RDKit

Measured on 10,000 flat and 2,000 stereo SMILES and 62 hard cases; details in
`docs/validation/rdkit-parity.md`. sci-form does not claim full RDKit parity:
only the surface listed there is compared.

- TPSA differs from RDKit on about 7 % of flat and 11 % of stereo molecules
  (sulfur and phosphorus, three-membered-ring nitrogen, charged atoms).
- ECFP bits are not those of RDKit's Morgan fingerprint.
- Embedded geometries have the wrong stereochemistry in about 4.5 % of the
  stereo corpus (nitrogen centres in small or bridged rings) and fail to embed
  in 0.2–0.6 %.
- Dative bonds (`->`), `$` and non-tetrahedral chirality (`@SP1`) are rejected;
  `c1cccc[cH-]1` is accepted where RDKit rejects it.
- SMARTS chirality ignores the neighbour order of the pattern.

## v3.2.0 - 2026-12-12

### Stereochemistry read from SMILES

- Conformers of `@`/`@@` centres could come out mirrored: the tags were applied
  to the graph's neighbour order, not the order the SMILES names the neighbours.
  Implicit hydrogens, ring closures and branches are now accounted for.
- `/` and `\\` were stored on single bonds and did not fix cis or trans. The
  parser now works out E or Z (by CIP priority) for each double bond with marks
  on both ends, including marks on ring closures and marks written before the
  first atom's branch.
- Behaviour changes: `Atom::chiral_tag` refers to the neighbours in the order
  their bonds were added, so it can differ from the `@`/`@@` in the string.
  `Bond::stereo` is set on the double bond and is `None` on single bonds.
  `analyze_stereo` on embedded coordinates reports corrected R/S descriptors.
- Not covered: SMARTS chirality still compares tags without regard to the
  pattern's neighbour order, so some `@`/`@@` matches can differ from 3.1.0.

### SMILES reading and writing aligned with RDKit

Measured against RDKit on 10,000 flat and 2,000 stereo SMILES.

- The parser now perceives aromaticity like RDKit sanitization: fused ring
  systems are tried together (azulene), `c(=O)` positions give no electron,
  rings written in lowercase that are not aromatic (alloxan) become Kekulé,
  and the bond between two aromatic rings stays single. Aromatic-atom
  disagreements with RDKit went from 279 to 0.
- Nitro groups written `N(=O)=O` become `[N+](=O)[O-]`; `se`, `as` and `te`
  are accepted in brackets; `/` and `\\` no longer count as stating a bond.
- `to_canonical_smiles` has a new writer. It keeps `@`/`@@` and `/`/`\\`
  (the old one dropped them on 1,985 of 2,000 stereo molecules and changed the
  molecule in 162 of 10,000), reuses ring digits and does not depend on the
  order of the input atoms. Output strings change: they start at a terminal
  atom, so `OCC` is now `CCO` and `CC(=O)[O-]` is written `CC([O-])=O`.
- Not covered: isotopes are not stored, so the canonical string drops them;
  dative bonds, `$` and square-planar chirality are not read.

## v3.1.0 - 2026-12-06

### ANI-2x with trained weights

- ANI now evaluates TorchANI's trained **ANI-2x** network (C. Devereux,
  J. S. Smith, K. K. Huddleston, K. Barros, R. Zubatyuk, O. Isayev,
  A. E. Roitberg, *J. Chem. Theory Comput.* 2020, 16, 4192–4202,
  doi:10.1021/acs.jctc.0c00121). The weights come from `aiqm/ani-model-zoo`
  (MIT licence, © 2020 AIQM) and are converted unmodified by
  `scripts/ani/convert_ani2x.py`. They are published on the
  `ani2x-weights-1` release (`ani2x-8x.safetensors`, 8-network ensemble;
  `ani2x-member0.safetensors`, one network) with SHA-256 pinned in
  `ani::official`, and are not bundled in any package. Licence texts are in
  `THIRD_PARTY_NOTICES.md`.
- The engine follows TorchANI exactly: 5.1/3.5 Å cutoffs, the 0.25 radial
  factor, `acos(0.95·cos θ)`, the H C N O S F Cl species order, CELU(α=0.1),
  self-atomic energies and the ensemble mean. It matches TorchANI 2.16
  `ANI2x()` to 3.4e-13 Ha in energy and 1.5e-9 Ha/Å in force on seven
  molecules (`tests/ani2x_parity.rs`, blocking in `release-check`).
- Results add `member_energies`, `energy_std` (ensemble spread), `model`
  (label and attribution) and `verified`.
- Python: `sci_form.ani.load_ani2x()` downloads the official file once,
  verifies its checksum and caches it; `AniModel.from_path/from_bytes`.
  WASM: `AniModel.fromBytes(bytes).compute(...)`. CLI: `ani --weights`.
- ANI-2x moves from Experimental to Beta in the stability matrix (the feature
  is still `experimental-ani`). ANI-TM keeps its descriptors only.

### Breaking changes (ANI only)

- `compute_ani(elements, positions)` → `compute_ani(elements, positions, &model)`
  in Rust; Python's `compute_ani` takes a model; WASM's `compute_ani` function
  is replaced by the `AniModel` class.
- Removed: `compute_ani_with_models`, `ani::api`, `ani::weights`
  (`load_weights`, `save_weights`, `make_test_model`), `ani::aev`,
  `ani::gradients`, `aev_params::{default_ani2x_params, species_index,
  ANI_ELEMENTS}`, `ani_tm::make_tm_test_models` and `AniTmResult`.
  `AniConfig` loses `cutoff`. `Activation::Celu` carries `alpha`, so
  `Activation` no longer derives `Eq` (only `PartialEq`).
- See the [3.0 → 3.1 migration notes](docs/guide/migration-3.0.md#ani-3-1).

### Internal

- The safetensors reader moved to `sci_form_core::safetensors` (shared by
  `mlip-safetensors` and ANI); core gains a `sha256` feature.

## v3.0.1 - 2026-12-06

### Fixes

- `sci-form-qm` and `sci-form-dynamics` now gate the `ani` module behind
  their own `experimental-ani` feature, as the facade already did in 3.0.0;
  `sci-form/experimental-ani` forwards to both. Direct users of
  `sci_form_qm::ani` or `sci_form_dynamics::ani` must enable the feature.
- `compute_xtb_gradient_charged` validates the geometry and atomic numbers
  like `compute_xtb_gradient` (mismatched lengths, non-finite coordinates,
  `Z = 0` or `Z > 118` now return typed errors).

### Packaging

- The lightweight conformer + UFF WASM build is published to npm as
  `sci-form-conformer` (the `@sci-form` scope does not exist on npm).
- The `sciforma` transition shim is published at 3.0.1: it depends on
  `sci-form-rs` and emits a `DeprecationWarning`.
- Install instructions, the PyPI badge and the release notes use
  `pip install sci-form-rs`.
- Added the [3.0 migration guide](docs/guide/migration-3.0.md).

## v3.0.0 - 2026-12-06

Upgrading from 2.x: read the [3.0 migration guide](docs/guide/migration-3.0.md).

### Breaking changes

- The Rust `ani` module and `compute_ani*` now require the
  `experimental-ani` feature (they use internal test weights, not trained
  ANI-2x parameters). The published Python wheel and npm package keep them.
- The PyPI distribution is now `sci-form-rs`; `import sci_form` is unchanged.
  `sciforma` becomes a deprecated shim that depends on `sci-form-rs`.
- `compute_xtb`, `compute_pm3`, `compute_uff_energy`, `compute_mmff94_energy`
  and `compute_population` take `impl IntoCoordsRef` (triples or flat
  slices/`Vec`s/arrays). Existing slice and `Vec` calls compile unchanged.
- GFN1/GFN2 gradients are analytic; values differ from 2.x by `< 1e-6 eV/Å`,
  so stored gradients and xTB NEB/MD trajectories must be regenerated.

### Consolidation (Stage 3)

- Three-tier stability matrix (`Stable`/`Beta`/`Experimental`) in
  `docs/guide/stability-matrix.md`.
- Cross-library gates: core (`Stable`) **124/124 PASS**; total 164/167 with
  the three remaining GAPs in `alpha-v2`. The release error report with
  MAE/RMSE/max metric per scope and level is generated into
  `docs/validation/error-report.md`.
- New `sci_form::{Energy, EnergyUnit, Length, Gradient}` (eV internal, with
  `as_hartree()`, `as_kcal_mol()`, `as_kj_mol()`) and
  `CoordsRef`/`Geometry`; `energy()` accessors on PM3, xTB and HF-3c results.
- Python: RDKit (`from_rdkit_mol`/`to_rdkit_mol`) and ASE
  (`from_ase_atoms`/`to_ase_atoms`, `SciFormCalculator`) bridges in
  `sci_form.interop`; multi-arch wheels.

### Architecture

- Split the single crate into `sci-form-core`, `sci-form-conformer`,
  `sci-form-ff`, `sci-form-qm`, `sci-form-spectroscopy`, `sci-form-dynamics`
  and the `sci-form` facade. Facade paths remain type-identical; the
  fresh-target compile gate measures a **42.9 %** reduction for
  `sci-form-conformer` (gate `≥ 40 %`).
- Added the dependency-free `PeriodicBackend` trait and a `UnitCell` adapter as
  the `xtalforge` boundary; the optional adapter consumes
  `xtalforge-core 1.14.2`.

### Physics

- Replaced the `6N`-SCC xTB gradient with one-SCC analytic engines. GFN1 uses
  the closed-form Hellmann–Feynman contraction plus Mulliken/third-order/D3
  terms; GFN2 contracts `dS`, `dH0`, `dγ`, charge, multipole, AES and D4
  two-body/ATM derivatives. STO-nG overlap and multipole kernels use
  forward-mode AD, and the AES damping matrices chain `dCN/dR`.
- Five-point parity with our own GFN1/GFN2 energies is `≤ 1e-8 eV/Å`; net
  force and torque are `< 1e-10`. The eight `tblite 0.8.0` energy-derivative
  fixtures agree to **`1.44e-7 eV/Å` worst** (gate `< 1e-6`). The native
  `tblite` gradient API remains provenance only: it differs from its own
  energy derivative by `~9e-4 eV/Å`.
- The 50-atom speed gate measures **`10.6–10.8×`** versus displaced-SCC
  finite differences (`max |Δg| = 3.5e-7 eV/Å`). NEB, MD and reaction
  dynamics now consume the analytic GFN1/GFN2 gradients; HF-3c remains the
  only numerical NEB backend.

### IO and MLIP

- Added `sci-form-core::io` with SDF/MOL V2000+V3000, PDB, mmCIF, extended XYZ
  and QCSchema AtomicInput/AtomicResult, including official v1 schema
  validation and zero-panic malformed-input tests.
- Added SHA-256-verified external-weight `.safetensors` MLIP loading
  (`mlip-safetensors`); no weights are embedded in the library.

### WASM

- Added typed-array entry points for embedding, UFF/MMFF94, EHT, xTB and MD.
- Added the lightweight conformer + UFF WASM build (139 KB Brotli) with a
  500 KB CI gate; published to npm as `sci-form-conformer` from 3.0.1.
- Added optional `wasm-bindgen-rayon` initialization with COOP/COEP detection
  and single-thread fallback.

### Release gates

- Full Rust workspace with every experimental feature: **2475 tests passed,
  0 failed, 83 ignored** across 72 suites.
- Python wheel with the published feature set: **254 passed, 1 skipped**.
- CLI guide with every command compiled in: **83 passed**.
- `cargo fmt`, full-feature `clippy -D warnings`, doctests, feature parity,
  documentation build, WASM/node build and CLI packaging are green.

### Boundaries

- `tblite`'s native gradient API is not used as the parity oracle for the
  reason above.
- The V2 scientific gaps recorded in the 2.3 checklist remain explicitly
  alpha; Stage 4 does not promote them.
- The workspace DAG intentionally differs from the literal blueprint mapping
  where the blueprint would create cycles; see `docs/workspace-dag.md`.

See [docs/stage-4-implementation.md](docs/stage-4-implementation.md), the
[v3.0 release checklist](docs/release-checklist-3.0.md) and the
[3.0 migration guide](docs/guide/migration-3.0.md).

## v2.3.0 - 2026-11-29

### Release scope

- **Alpha-inclusive release of the complete v2 portfolio.** Waves A, B and C
  ship together with `alpha-v2` enabled in the published Rust, Python, WASM
  and CLI artefacts. Existing core promotions remain V2-10/V2-14 (2.2) and
  V2-11/V2-12 (2.1).
- The six scientific gaps listed in the
  [2.3 release checklist](docs/release-checklist-2.3.md) remain open; those
  candidates stay experimental and are not advertised as stable methods.
- Full audit report: [docs/audit/report.md](docs/audit/report.md).

### Included V2 surfaces

- V2-01 PBE0 hybrid DFT, V2-02 MP2, V2-03 QM/MM, V2-04 EPR, V2-05
  Raman/VCD/ROA, V2-06 XPS, V2-07 3D-RISM, V2-08 pKa/redox, V2-09
  FEP/BAR/MBAR, V2-10 enhanced sampling, V2-11 GCMC, V2-12 reaction
  networks/kMC, V2-13 universal MLIP, V2-14 active learning, V2-15
  all-nuclide NMR.
- `alpha-v2` is enabled in CI, Python and WASM release builds; feature parity
  is checked by `scripts/check_feature_parity.py`.

### Validation

- `v2_validation`: 15 passed, including F101-F115.
- `v21_validation`: 17 passed, 1 ignored, including F116-F135.
- Recorded gaps: F103 electrostatic embedding, F105 coupled polarizability,
  F108/F117 pKa, F121 multisite empty-box loading, F130 Raman positions.
- Audit gates: 120 CLI, 182 library rows, 123 content pages, PASS
  revalidation 14 + 24 with 0 failures.
- 3D reaction dynamics: butane UFF and connectivity-changing PM3 ASE NEB
  gates; approach/departure geometric contracts.

### Known limitations

- V2-01/02/06/07/15 are L2 prototypes; unrestricted/range-separated DFT,
  RI/local MP2, ΔSCF/XANES, real-solvent RISM and SCF-reuse NMR remain
  pending.
- V2-03 is mechanical embedding by default; electrostatic embedding is not
  implemented.
- V2-05 uses uncoupled polarizability and UFF frequencies.
- V2-08 remains a screening protocol; V2-11 multisite empty-box loading is
  20.75 % above the ideal limit.
- OPES supports at most two collective variables in this release.

## v2.2.0 - 2026-11-25

### Promoted to core

- **Enhanced sampling (V2-10).** Well-tempered metadynamics, 1D/2D OPES with a
  validated fixed-point importance-weight flow, histogram reweighting and
  temperature replica exchange. The OPES flow now reports `flow_residual` and
  `flow_converged`; `alpha-enhanced-sampling` is an empty compatibility alias.
- **Active learning (V2-14).** Split-conformal intervals plus the
  uncertainty/distance acquisition loop, exposed on CLI, Python and WASM.
  `alpha-active-learning` is an empty compatibility alias.

### Validation

- F134: OPES flow fixed-point residual 4.7e-11 on a harmonic surface, 1D PMF
  RMSE 0.245 kcal/mol.
- F135: distance acquisition covers a 1D domain with a 0.398 max-gap ratio
  against 100 random selections.
- Existing gates remain green: F114 conformal coverage, F124/F125 PMF,
  F129 replica-exchange acceptance 28.7 %.

### Still alpha (2.2; promotion candidates for 2.3)

- V2-05 Raman/VCD and coupled response.
- V2-08 pKa/redox.
- V2-09 alchemical free-energy MD/soft-core driver.
- OPES with more than two collective variables.
- V2-03 QM/MM, V2-04 EPR, V2-13 universal MLIP.

## v2.1.0 - 2026-11-25

### Promoted to core

- **GCMC adsorption (V2-11).** Rigid periodic frameworks, multi-site guests,
  Peng-Robinson fugacity, Ewald electrostatics with a precomputed host
  structure factor, RASPA-style shifted or switched Lennard-Jones cutoffs,
  LJ tail correction and block statistics. CLI, Python and WASM entry points
  are always available; `alpha-gcmc` is kept as an empty compatibility alias.
- **Reaction networks and kMC (V2-12).** Template/SMIRKS discovery, canonical
  species that preserve radicals and bond orders, Gillespie kMC and an
  adaptive RK4 mean-field solver. CLI, Python and WASM entry points are
  always available; `alpha-reaction-network` is kept as an empty alias.

### Validation

- CO2/Cu-BTC 323 K, 10 bar: 114.98 +/- 1.87 vs 116 molecules/uc over four
  independent 160k runs (0.9 %, F116) and 26.31 vs 26.12 in the primitive
  cell (0.7 %, F120).
- CO2/IRMOF-1 (MOF-5) 298 K, 1 bar: 5.78 vs 6.02 molecules/uc (3.9 %, F131).
- N2/HKUST-1 298 K, 10 bar: 5.59 vs 5.45 molecules/cell (2.5 %, F132).
- Five curated gas-phase networks recovered 5/5 (F126), kMC vs ODE 0.11 %
  (F127), deterministic seeds and caps (F128), barrier MAE 0.575 kcal/mol
  against experimental torsional/inversion barriers (F133).
- WTMetaD/OPES PMF gates (F124/F125) and replica-exchange acceptance 28.7 %
  (F129) pass.

### Still alpha

- V2-05 Raman/VCD: coupled response and magnetic-dipole derivatives pending;
  Raman positions are 82 cm-1 MAE against experiment (F130).
- V2-08 pKa/redox: MAE 2.33, above the gate.
- V2-10 exact OPES flow and more than two collective variables.

## v2.0.0 - 2026-11-09

### Breaking changes

- The root Rust API now returns `Result<_, SciFormError>` instead of
  `Result<_, String>`. The enum implements `Display`, `Error`, `Deref<str>`,
  `AsRef<str>` and `From<String>`; callers that pattern-match `Err(String)`
  must switch to the variants or compare `error.to_string()`.

### Validation

- Re-ran the whole external campaign against pinned references (RDKit
  2026.09.1, PySCF 2.14.0, tblite 0.7.0, dftd4 4.3.0, xtb 6.7.1,
  multicharge 0.6.0, MOPAC 23.2.5, LAMMPS 29Aug2024_update2, ASE 3.29.0,
  pormake 0.2.3): 36/36 oracle scripts and 117/117 Rust validation tests
  pass; `reports/validation/summary.json` holds 129 rows, 122 PASS and 7
  provenance/method-gap rows, 0 FAIL. Python 3.14.4 is the oracle runtime.
  The PySCF AO->MO fixture now canonicalises degenerate MO subspaces.

### Dependencies and GPU

- nalgebra 0.35 (simba 0.10) removes the unmaintained `paste` crate;
  RUSTSEC-2024-0436 is closed and `deny.toml` has no advisory ignores.
  Workspace MSRV is 1.89.
- Native `src/gpu/` and the WASM runtime now share wgpu 29. The duplicated
  naga/ash/wgpu-core trees are gone. `tests/gpu_parity.rs` adds eleven real
  GPU-vs-CPU gates (ERI, Fock, gamma, orbital/density grids, ESP, EEQ, CPM, HTST, Bloch, EDL)
  and skips cleanly without an adapter (`SCIFORM_REQUIRE_GPU=1` makes that a
  failure). The ERI kernel now rejects p/d/f bases instead of returning
  silently wrong (ss|ss)-only integrals.

### Performance and docs

- Criterion infrastructure (`benches/core.rs`, `[[bench]] core`).
- Runnable doctests rise from 15 to 28 (+1 ignored).
- MMFF94 now implements the **complete** energy expression (stretch-bend,
  out-of-plane and buffered Coulomb electrostatics with PBCI/BCI charges) and
  matches RDKit to <3e-11 kcal/mol on the validation corpus.

### 2026-11-08 — 1.1 follow-up

- **MMFF94 complete**: stretch-bend, out-of-plane and buffered Coulomb
  electrostatics with MMFF partial charges. Seven-molecule RDKit parity:
  max energy deviation 2.8e-11 kcal/mol, partial charges exact. F100 added.
- **ReaxFF analytical gradients**: bond-order scaling, bond/angle,
  over/under-coordination, vdW, Coulomb and EEM charge response
  (`dq = -A^-1 dA q`); gate against central differences on H2, water,
  methane and CH3O.
- **RandNLA N>500**: `solve_eht_randnla_lowrank` (Nyström + reorthogonalized
  Lanczos). N=600, k=160: four lowest states at 9.6e-4 relative error,
  ~80 ms vs ~143 ms exact.
- **ERI Cholesky**: `hf::integrals::CholeskyEris` reconstructs the packed ERI
  tensor from a thresholded pivoted Cholesky factor; benzene STO-3G rank
  237/666, ratio 0.714, max error 9.9e-7 Ha.
- **Typed errors**: `SciFormError` (Parse, Validation, Geometry, Numerical,
  Unsupported, Other) with `Display`/`Error`/`Deref<str>`/`From<String>`;
  the 65 root-level functions in `src/lib.rs` now return it.
- **NMR HOSE**: `HoseDatabase` reads JSON/CSV/TSV exports from
  NMRShiftDB2/SDBS and overrides 1H/13C shifts on a longest-prefix match.
  No database data is bundled (CC-BY-SA review remains external).
- **PM3/xTB gradient cost**: PM3 uses the stationary-density (Pulay-free)
  form (no SCF per displacement); xTB warm-starts each displaced SCC from
  the reference charges/multipoles. Symbolic NDDO/GFN2 derivatives remain
  research work.
- **KPM promoted to core** (`src/kpm`, `beta-kpm` compatibility alias).
- **Promotion sweep**: GSM, kinetics/HTST, periodic-linear adapters, live MD
  and RandNLA moved to core (`src/gsm`, `src/kinetics`, `src/periodic_linear`,
  `src/dynamics_live`, `src/rand_nla`). Render-bridge domain builders moved to
  `src/render_bridge/builders.rs`. Historical `alpha-*`/`beta-*` features and
  paths remain as compatibility aliases.
- **ReaxFF ffield parser**: all standard sections (general, atoms, bonds,
  off-diagonal, angles, torsions, hydrogen bonds).
- Gate: `scripts/release-check.sh` green.

### Experimental tracks

- RandNLA gains re-orthonormalised subspace iterations; the F93 rank-N/4
  top-k error drops from ~0.13 to 3.8e-4 (<1e-3) at 384 iterations.
- GSM now refines the saddle with 200 steps at `step_size`; five curved
  double wells match the analytic barrier and a discrete NEB within 0.8 %.
- SDR vs Butina is measured with the Adjusted Rand Index (1.0 on 30
  conformers from three shapes).
- Python and WASM integration tests cover the periodic KPM/RandNLA
  adapters. ReaxFF's full ffield parser/analytic gradients and the NMR
  HOSE/3J experimental set remain open.

## v1.0.0 - 2026-11-03

The first stable release. v1.0.0 closes **three exhaustive audits** (100 findings
in `reports/auditoria-total.md`, 88 findings in `reports/v1.0-blockers.md`) and
raises the floor on everything that matters for a chemistry library: the crate
no longer panics on user input, its results are reproducible bit-for-bit
regardless of the machine's core count, every public item is documented, and
the published artefact is 13 MB smaller.

**Upgrade guide:** [`docs/guide/migration-1.0.md`](docs/guide/migration-1.0.md)
lists every breaking change. The short version: the functions that can fail
now return a `Result` instead of panicking, and the canonical name of every
capability is the Rust root name in all four surfaces.

### Security and robustness

- **The library no longer panics on user input.** 164 panicking sites in the
  library code were classified; the 39 reachable from a malformed molecule, a
  degenerate geometry or an unsupported element were eliminated.
  - A new shared validator (`src/validation.rs`) rejects a length mismatch
    between the elements and the coordinates, a non-finite coordinate and an
    empty system with one actionable message, and it guards every public
    entry point that takes a geometry.
  - The same validator family now also checks the parameters that reach a
    kernel: a partial-charge vector of the wrong length, a non-finite charge,
    a dielectric constant outside `ε >= 1.0` and a negative probe radius.
  - All 30 `partial_cmp(...).unwrap()` sites became `unwrap_or(Ordering::Equal)`.
    A single NaN coordinate used to panic the whole library.
  - `Molecule::from_smiles("[")` returns an error instead of panicking, and
    the SMILES parse errors now carry the position and the offending fragment
    instead of a bare `Expected ')'`.
  - `compute_uhf` validates the charge and the multiplicity against the real
    electron count instead of casting a negative `i32` to `usize`.
  - The GFN0 public helpers, `solve_gfn0`, the PM3 faithful solver, the DOS,
    the orbital mesh and the ESP grid validate their parameters. A zero
    spacing or a zero point count used to return an EMPTY result in release
    builds — a debug-only panic let CI stay green while the published crate
    returned garbage.
  - `GasteigerConfig` rejects `max_iter = 0` and a non-positive damping; those
    used to yield all-zero charges while reporting `converged = true`.
  - `embed_batch` clamps the thread count (`1 << 20` used to hang forever) and
    propagates the pool-creation error.
  - The SMARTS parser returns parse errors instead of `panic!`.
- **The WASM error encoder produced invalid JSON.** serde_json embeds the
  offending value in quotes, so `{"error":"invalid type: string "abc"…"}` did
  not parse and `JSON.parse()` threw instead of showing the error. Every WASM
  error path was affected. It now builds the payload with serde_json, and a
  test parses the output back.
- **A panic inside a PyO3 function is a `PanicException`**, which inherits from
  `BaseException` and is therefore NOT caught by `except Exception:`. With the
  panics removed from the core, the Python surface now raises ordinary
  exceptions.

### Fixed

These are the fixes that landed after the 2026-10-22 audit freeze; they are
part of the tagged 1.0.0 build.

- **`pm3-gradient` / `xtb-gradient` (and the NEB/MD `pm3` / `xtb` backends) returned
  wrong forces.** The hand-written Hellmann-Feynman/Pulay expressions
  differentiated a legacy simplified model, not the energy the API reports: they
  deviated from the numerical gradient by up to 18 eV/Å (PM3, H₂O₂) and
  209–263 eV/Å (xTB). The gradients are now central differences (5e-4 Å) of the
  energy the matching `pm3` / `xtb` call returns — the MOPAC-parity PM3 energy
  and the GFN2-xTB energy — so they agree with it to ≤ 1e-4 eV/Å (gates F80).
  `xtb-gradient` now differentiates GFN2, matching `xtb`. Cost is `6·N` SCF
  evaluations per gradient; an analytic NDDO/GFN2 gradient remains future work.
  `compute_semianalytical_hessian` is therefore a double finite difference; prefer
  `compute_numerical_hessian`.
- **PM3 SCF (MOPAC-parity solver) converges with Pulay DIIS** (27 iterations
  instead of the full 200 on H₂O₂). The energy moves by ≲ 1e-5 eV (1e-7 on H₂O₂, 4e-6 on ethanol), but
  the scatter between finite-difference steps drops from ~2e-3 to ~6e-6 eV/Å.
  The damped iteration remains as the fallback, now with a density-residual
  criterion.
- **The KS-DFT gradient was correct.** Its F80 gate compared it with a derivative
  taken per Å (ratio exactly 0.5292 = Å/Bohr). The reference is now converted,
  the gate is enforced (3e-7 Ha/Bohr on H₂O₂) and the module no longer claims a
  missing XC response term.
- **The UKS (open-shell) KS-DFT gradient was wrong; it is fixed.** It reused the restricted
  density, occupation and orbital energies and was off by 1.4e-2 Ha/Bohr (5 %) on the OH
  radical. It now uses the spin densities and a spin-resolved Pulay term (1e-6 Ha/Bohr with
  `energy_threshold = 1e-13`), and a new F80 gate covers it. `DftResult` gains
  `orbital_energies_beta` and `coefficients_beta` (empty when restricted).
- **CI/CD: no tests on GitHub.** `ci.yml` only builds (with the cargo cache). The whole test
  suite runs locally through `scripts/release-check.sh`; `scripts/release.sh` tags only a commit
  that passed it. `release.yml` builds and publishes (crates.io, PyPI, npm) and attaches the CLI
  to the GitHub Release as `.tar.gz` (Linux, macOS), `.zip` (Windows), `.deb` and `.rpm`, with
  `SHA256SUMS`. The documentation is deployed afterwards.
- **A guided CLI.** `sci-form` with no arguments prints a guide; new `commands`, `examples
  [--run]` and `completions` commands; every command's `--help` ends with a ready-to-run example.
  The catalogue is tested (every command listed, every example executed).
- **Live examples in the documentation.** One runnable example for each of the 155 public WASM
  functions, executed in the visitor's browser with the compiled package
  (`/guide/live-examples`), plus examples embedded in the algorithm pages.
- **The 3D reaction path (`alpha-reaction-dynamics`) is Rust-core only.** It is too
  expensive for the bindings (`6·N` SCF per gradient) and is not a validated reaction path,
  so `sci_form.alpha.compute_reaction_dynamics_3d`, the `sci-form-wasm/alpha`
  `compute_reaction_dynamics_3d` / `compute_approach_dynamics` and the CLI command
  `reaction-dynamics3d` are removed, together with the feature in the three binding
  crates. The module, its tests and the feature in the core crate stay.
- **`"xtb"` means GFN2 in NEB, MD and reaction dynamics too.** It used to select a
  simplified model (`xtb::solve_xtb`) with unrelated absolute energies. `NebBackend::Xtb`
  is gone (`from_method("xtb")` → `Gfn2`); `MdBackend::Xtb` evaluates GFN2; `"gfn0"` is a legacy alias.
- Reaction-dynamics sites that only need an energy no longer compute a gradient
  (`neb_energy_kcal`). `tests/reaction_dynamics_study.rs` (17 categories) is now
  `#[ignore]`: with `xtb` = GFN2 it needs more than 10 minutes; run it with
  `cargo test --test reaction_dynamics_study -- --ignored`.
- **`xtb` is GFN2.** `compute_xtb`, `sci-form xtb` and the bindings run GFN2-xTB
  (identical to `gfn2`); the documentation, the CLI `--help` and the README
  called it GFN0. The crate-level unit table said PM3/xTB energies are in
  Hartree; they are in eV (heat of formation in kcal/mol).
- `neb-energy` and the final image energies of the simplified NEB no longer
  compute (and discard) a gradient, which would have cost `6·N` extra SCF runs
  for `pm3`/`xtb`.
- `tests/integration/test_cross_language.py` was updated to the 1.0 API
  (`embed` raises, `parse` returns a `ParseResult`, Node tests run against the
  WASM `pkg-node`); `crates/python/tests/test_bindings.py` and the WASM
  integration suite now run in CI.
- The `topology_data.rs` clippy `approx_constant` error and the stale
  `full_pipeline_ethanol_rearrangement` frame count (a single product has a
  single departure frame).

- **A misspelled method name silently changed the result.** The method names
  were parsed by every binding with its own `match`, and the copies had
  drifted apart: the orbital mesh accepted nine aliases but its error
  message listed four, the DOS multimethod had the same `match` three
  times, and the IR broadening fell back to the **Lorentzian** shape for
  anything that was not `"gaussian"` — so the typo `gauassian` changed the
  line shape without a word. The parsing now lives in the core, next to the
  enum it produces, and every surface reports the same error:
  `Invalid method 'gauassian'. Supported: 'gaussian', 'lorentzian'.`
  `compute_ir_spectrum_broadened` now returns a `Result` instead of
  silently choosing a shape.
- **The published wheel and npm package shipped fewer capabilities than CI
  tested.** The release workflow carried its own copy of the feature lists
  and that copy had fallen behind: the published Python wheel and npm
  package were missing the `alpha-edl`, `alpha-periodic-linear`,
  `alpha-kinetics`, `alpha-render-bridge` and `alpha-reaction-dynamics`
  modules, while CI built and tested all of them. Both workflows now use
  the same lists, and `scripts/check_feature_parity.py` fails the build if
  they ever drift apart again.
- **The TypeScript declarations of the alpha/beta subpaths promised functions
  the binary did not contain.** They were a hand-written file listing every
  research function, independent of the feature set the package was compiled
  with: with the release feature set, 18 of the 36 declared functions were
  missing from the binary. They are now generated from the build itself, so
  they cannot drift. `alpha_modules_info()` likewise reports the modules the
  binary actually contains.
- **The npm package could not be used from Node.js.** Only the browser ESM
  build was ever published: `require('sci-form-wasm')` — the path the
  TypeScript guide documents — failed with `self is not defined`, and the
  CommonJS build was compiled and smoke-tested in CI but never uploaded.
  The published package is now **dual**: the `require` condition of the
  `exports` map resolves to the CommonJS half (`pkg/cjs/`), the `import`
  condition to the ESM half, and both expose the same API. CI and the
  release pipeline now pack the tarball, install it and require it *by
  name*, so the artefact that is published is the artefact that is tested.
- **The Generalized Born solvation returned `NaN` for a zero dielectric
  constant and aborted the process on a short charge vector.**
  `compute_gb_solvation` divided by `ε` without checking it, so
  `solvent_dielectric = 0` produced a `NaN` energy that looked like a
  number; a charge vector shorter than the atom list indexed past its end
  and killed the process (in Python, a `PanicException`, which inherits from
  `BaseException` and is therefore *not* caught by `except Exception:`).
  The same hole was in the ALPB sibling and in the Born-radius helpers.
  The solvation family now validates the geometry, the charge vector, the
  dielectric constants and the probe radius, and returns an error instead:
  `ValueError` in Python, `{"error": "..."}` in WASM, a non-zero exit in the
  CLI. `ε = 1.0` (the vacuum limit) and a zero probe radius (the plain van
  der Waals surface) remain valid.
- **The force-field energy and gradient are now bit-identical regardless of
  the rayon thread count.** The tree reduction made every UFF/MD/NEB result
  depend on the machine's core count — three different bit patterns were
  measured for the same molecule. This broke the crate's "same seed =
  reproducible output" promise on every path that matters. The same fix was
  applied to the GB electrostatic sum.
- **The UFF/MMFF94 energy accumulated in `f32`** while the rest of the library
  is `f64`. This is the routine the conformer minimiser uses.
- **Python registered `cpm_charges` twice**, so the beta copy silently won and
  computed at μ = 0.0 eV instead of the standard −4.44 eV.
- The swallowed errors are now reported: the faithful PM3 solver's real
  failure reason, the GPU→CPU fallbacks (`notes` on the result).
- The EHT vibrational analysis now reports `n_imaginary_modes` and a loud
  note. The EHT model is one-electron, so it has no repulsive wall and its
  Hessian curvature is negative: the numbers are unchanged but the failure is
  no longer silent.
- **The reaction-dynamics path repeated the same departure frame.** With a
  single product there is no second fragment to separate, so the departure
  phase returned the *same* geometry `n_departure_frames` times. It now
  contributes one frame and says so in the result notes.
- **The reaction-dynamics path could diverge into `NaN`.** The product-guided
  alignment of acetaldehyde + water put a water oxygen 0.14 Å away from the
  carbonyl carbon; the 1/r repulsion terms diverged, the analytic GFN0-xTB
  gradients overflowed and every remaining frame of the path was `NaN`. The
  fix adds a minimum inter-fragment separation (1.5 Å), a displacement cap
  and a descent-direction check in the constrained relaxation, and a refusal
  to run the CI-NEB on a singular geometry. The test that caught it,
  `tests/reaction_dynamics_study.rs`, had never run in CI — the packaging
  audit found 9 test targets that CI skipped.
- `align_coordinates` can no longer return NaN.
- The `unsafe` block in `stda_gpu.rs` had a factually wrong SAFETY comment and
  a silent empty-slice fallback; it now returns a `Result`.
- The GPU context and the compute pipeline are cached instead of being
  re-acquired and recompiled on every dispatch (27 ms → 6 ns).
- The Python integration test that passed a 3-atom geometry for a 9-atom
  molecule now passes the right one.

### Changed

- **The k-path and Fermi-surface chart builders now live in the core.** The
  Python `compute_kpoint_path_chart` / `compute_fermi_surface_chart`, the CLI
  `kpoint-path-chart` / `fermi-surface-chart` commands and the new WASM
  exports all call `kmesh::kpath_standard` / `kmesh::fermi_surface_from_bands`;
  the duplicated interpolation and contour-tracing code in every binding was
  removed.
- **The capabilities that were Rust-only are now available in Python, WASM
  and the CLI**: the open-shell SCF (`compute_uhf`, `compute_rohf`), the
  analytical PM3 and xTB gradients, the UFF and MMFF94 energy breakdowns, the
  topological polar surface area, the ensemble property prediction and the
  CIF import/export. The Python `__all__` grows from 247 to 265 names in the
  default build (327 in the release wheel, which now enables every alpha and
  beta module) and the CLI from 90 to 100 subcommands.
- `compute_esp` is now a deprecated alias of `compute_esp_grid`, the name of
  the Rust root function that returns the full grid.
- **Every public enum is now `#[non_exhaustive]`** (57 of 60; three
  deliberately closed sets are documented as such). Adding a variant is no
  longer a breaking change for downstream users. Downstream `match`
  expressions need a wildcard arm.
- **The canonical name of every capability is the Rust root name** in all four
  surfaces (Rust, Python, WASM, CLI). 93 deprecated Python aliases keep the
  old names working with a `DeprecationWarning`; WASM gained the missing
  names plus `*_seed64` variants so a 64-bit seed is no longer truncated.
- The non-idiomatic `get_` prefix is gone: `eht_support`,
  `system_capabilities`, `system_method_plan` (the old names remain as
  deprecated aliases).
- `compute_gfn1` and `compute_gfn2` now exist at the crate root.
- The Python classes no longer carry the `Py` suffix, the module exposes
  `__all__` (grouped by capability) and `__version__`, `parse` returns a
  `ParseResult` object instead of a plain dict, and the error taxonomy is
  explicit: `ValueError` (malformed input), `RuntimeError` (engine failure),
  `NotConvergedError` (non-convergence).
- The CLI uses one sentinel convention: an optional argument is simply
  absent.
- One error-message style across the three surfaces:
  `<What failed> '<actual value>'. Supported: 'a', 'b', 'c'.`
- The published crate carries an allow-list: 612 → 340 files, 20.6 → 8.0 MiB.
  The 27 developer binaries (`benchmark`, `test_eigen`, `check_grad`, …) are
  no longer installed on every user's `$PATH`.

### Added

- **Multi-linker framework assembly.** `Topology::from_net` converts an RCSR
  `NetData` entry into the symmetry-expanded graph used by assembly,
  `Topology::from_name` now accepts the data-driven nets (`acs`, `afw`, `sod`,
  `pts`, `xah`, `tfy`), and `Topology::edge_types` records one linker type per
  edge. `assemble_framework_with_linkers` places a different linker on each
  inequivalent edge; the single-linker `assemble_framework` remains as a
  wrapper. The expanded node/edge data is generated from the pormake `.cgd`
  files and the F67 gate checks it against pormake.
- **Core k-path and Fermi-surface helpers.** `kmesh::kpath_standard` samples
  the default Γ→X→M→Γ path with cumulative distances and vertex indices, and
  `kmesh::fermi_surface_from_bands` traces the `kz = 0` contour from real-space
  operator blocks. The WASM surface exposes
  `alpha_periodic_kpath_standard` and
  `alpha_periodic_fermi_surface_from_bands`.
- **Quantitative benchmarks for the remaining beta/alpha methods** in
  `tests/beta_benchmarks.rs`: CPM charges vs the closed-form two-site solution
  (1.3e-15), Riemannian optimization vs the exact Gram matrix of a tetrahedron
  (6.0e-9), SDR vs classical MDS (6.7e-16) and GSM barriers vs five analytic
  double wells (relative error 0), alongside the existing KPM, Nyström and
  MBH gates.
- Two zero-copy Python entry points (`embed_coords_into`,
  `compute_esp_grid_into`) that write into a caller-owned buffer.
- `try_*` variants and `Result` returns for every entry point that can fail,
  plus `MolecularSystem::{try_from_angstrom, try_from_flat_angstrom, validate}`,
  `scf::scf_loop::try_run_scf`, `spectroscopy::hessian::try_compute_hessian`,
  `spectroscopy::ir_intensities::try_compute_ir_intensities`,
  `spectroscopy::stda_uvvis::try_compute_stda`, `ani::neighbor::CellList::try_new`
  and `charges::gasteiger::GasteigerConfig::validate`.
- `forcefield::calculate_total_energy_f64` and the `f64` siblings of the
  energy functions.
- `gpu::context::GpuContext::shared()` — a process-wide cached context.
- An options-mapping form for the eight worst-over-argumented Python
  functions.

### Documentation

- **The entire public API is documented.** `cargo clippy -- -W missing_docs`
  reported 1038 undocumented items out of 2121 (49 % of the public API had no
  rustdoc at all); there are now 0. `cargo doc` is warning-free.
- Every numeric field now states its unit. This was the most valuable class
  of documentation to add: the library returns energies in Hartree in some
  result structs and eV in others, and a caller comparing `total_energy`
  across methods was off by 27×. The crate header now carries a per-method
  unit table.
- Doc comments that contradicted the code were corrected rather than papered
  over. The most consequential: `Hf3cResult.orbital_energies`, `homo_energy`,
  `lumo_energy` and `gap` were documented as eV, but the values are the raw
  Hartree-based SCF output with no conversion (water's 1a1 is −20.24 Ha, not
  −20.24 eV).
- The crate header states what the library is AND IS NOT, the coordinate
  convention, the element convention, the sign convention for gradients, a
  "how do I compute a property?" lookup table and the feature-flag table.
- The API pages (Rust, Python, TypeScript, CLI) were regenerated against the
  current code, with a units table on each.
- The materials-assembly page now documents the symmetry-expanded RCSR nets,
  the `edge_types`-based multi-linker assembly, and the real Rust/Python/CLI
  signatures. The complete supported-reference and TypeScript feature tables
  list the new multi-linker and periodic k-path/Fermi-surface entries.

### Packaging and CI

- The 27 developer binaries are out of the published crate.
- 13 MB of fixtures and the internal directories are out of the published
  crate.
- `rand` 0.8.5 → 0.8.8 and `crossbeam-epoch` 0.9.18 → 0.9.21 clear two live
  advisories; a `deny.toml` and a `cargo deny` CI job were added.
- The release workflow now verifies that the git tag matches the version of
  all four packages before publishing.
- The documented WASM build path now produces a working npm package (the
  `alpha` / `beta` subpaths and the `snippets` directory that
  wasm-bindgen-rayon needs are present in both the ESM and the CommonJS
  builds).
- All 9 integration test targets that CI never ran now run in CI (77 tests).
- The 20 hard-coded absolute paths in the scripts became an environment
  variable and a repo-relative default.
- The 52 heavy benchmark tests (10 k molecules, ChemBL 10 k, 1 k molecules ×
  14 capabilities) are `#[ignore]`d, so `cargo test --workspace --all-targets`
  no longer takes tens of minutes. Run them explicitly with
  `cargo test --release --test benchmarks -- --ignored`.
- 6 of the 9 parameter generators gained a `--check` mode so they cannot
  drift silently; CI checks all of them.
- `rust-version` (MSRV 1.87) is declared in all four manifests.

### Known limitations

- The 1.0 API returns a `Result` from the functions that can fail, but the
  error type is still `String`. A typed error enum is planned for 2.0
  because changing the public `Result` signatures is a breaking change.
- The ERI tensor is stored as a full M⁴ `Vec<f64>` (12.8 GB at M = 200).
  There is no packed, Cholesky or density-fitting path yet.
- The conformer minimiser rebuilds the force field on every MD step.
- The ETKDG retry loop is 10 × N attempts of an O(N²) search.
- The open items of the first audit (12 of 100) are listed in
  `reports/auditoria-resolucion.md`.

---

This section covers the audit-remediation work of 2026-10-21 (commits `c96ffa3`,
`6d3d954`, `28323f4`, `161c2e1`), driven by `reports/auditoria-total.md`.

### Detailed audit remediation (2026-10-21)

#### Added
- **Twenty-two Rust-only capabilities are now exposed on all three surfaces**
  (Rust, Python via PyO3, WASM/TypeScript, plus CLI subcommands):
  `embed_diverse`, `to_canonical_smiles`, `compute_ecfp_batch`,
  `compute_charges_configured`, `compute_ensemble_j_couplings`,
  `compute_ir_spectrum_broadened`, `compute_cisd`, `compute_dos_multimethod`,
  `compute_eht_gradient`, `optimize_geometry_eht`, `compute_aevs_tm`,
  `compute_whim`, `compute_rdf`, `compute_getaway`, `train_random_forest`,
  `train_gradient_boosting`, `assign_peaks`, `space_group_by_number` /
  `space_group_by_symbol`, `all_space_groups`, `build_periodic_molecule`,
  `detect_hapticity`, `optimize_framework` and `filter_diverse`.
  The CLI grew from 56 to 100 subcommands (34 of them feature-gated); see the
  regenerated `docs/api/cli.md`.
- **New validation gates.** Two batches, each with a committed fixture and a
  deterministic oracle script, so CI stays hermetic (no RDKit / PySCF / ASE /
  tblite needed at test time):
  - *F64–F76* — space groups vs spglib, CIF vs pymatgen, minimum-image
    distances vs ASE, powder XRD vs pymatgen, bounds matrix vs RDKit, ETKDG
    embedding vs RDKit ETKDGv3, the ETKDG-3D force field vs RDKit, BFGS vs
    RDKit `ForceField::minimize`, SMARTS matching vs `GetSubstructMatches`,
    and a SHA-256-pinned copy of the upstream CSD torsion table.
  - *F77–F85* — sTDA UV-Vis vs PySCF TD-SCF, ESP grid vs the PySCF density
    ESP, IR intensities vs PySCF, analytic gradients vs central finite
    differences for every method that exposes one, CIP R/S and E/Z labels vs
    RDKit, ML descriptors vs RDKit, canonical-SMILES round-trip and
    reordering invariance, ALPB electrostatics vs tblite GB solvation, and
    variable-cell stress / relaxed lattice vs ASE.
  - New test targets: `tests/validation_gates.rs`, `tests/rdkit_parity.rs`,
    `tests/rdkit_chem_parity.rs`, `tests/pyscf_parity.rs`,
    `tests/gradient_parity.rs`, `tests/mmff94_validation.rs`, all wired into
    the `validation` CI job.
- `tests/experimental_gates.rs` now aggregates the whole `tests/experimental/`
  suite (149 tests) with the **current** `alpha-*` / `beta-*` feature names.
  Previously these files were gated on the legacy `experimental-*` flags, which
  compiled them to empty modules and silently skipped every test inside them.
- `tests/integration/test_python_integration.py` is now a real pytest suite
  (77 tests) covering the whole public surface, and it runs in CI.
- The four WGSL shaders that existed but were missing from the registry
  (HCT Born radii, ANI radial AEV, MMFF94 non-bonded, sTDA matmul) are now
  registered, so the tier and budget checks cover them.

#### Changed
- **MMFF94 now uses the published MMFF94 parameter set** instead of placeholders.
  - New generated table module `src/forcefield/mmff94_params.rs` (atom-type
    equivalence levels, atom-type properties, bond / angle / torsion / van der
    Waals parameters, default bond rule, Badger's-rule parameters), produced by
    `scripts/validation/gen_mmff94_params.py` from the parameter tables embedded
    in RDKit's `Code/ForceField/MMFF/Params.cpp` (BSD-3-Clause; parameter data
    © Merck and Co., Inc., 1994–1996).
  - Parameter resolution follows the published rules: the MMFF.I atom-type
    equivalence hierarchy for angles, the five-stage MMFF.IV hierarchy for
    torsions, and the MMFF.V empirical default rules for bonds, angles and
    torsions when a typed parameter is absent.
  - New builder entry point `Mmff94Builder::build_typed(mol, variant)`; the
    existing `build` / `build_variant` entry points are unchanged and now
    derive their atom types from the same MMFF94 typer.
  - Fixed the cubic bend constant (was `-0.014 deg⁻¹`, now the MMFF94/RDKit
    value `-0.4 rad⁻¹ = -0.006981317 deg⁻¹`), switched the angle force-constant
    factor to the exact `143.9325 * (pi/180)^2`, added MMFF94's linear-centre
    cosine angle form, and replaced the placeholder 1-4-only van der Waals
    terms with the full MMFF94 pair set (all pairs separated by three or more
    bonds) and the MMFF94 combination rules for `R*_ij` / `eps_ij`.
  - Verified against an independent reference implementation
    (`scripts/validation/oracle_mmff94.py`), the fixture
    `tests/fixtures/validation/mmff94_rdkit.json` and the parity test
    `tests/mmff94_validation.rs` (agreement with the Rust implementation at
    the 1e-11 kcal/mol level for methane, ethanol, acetic acid, dimethyl ether,
    benzene, water and methylamine).
- **ANI forces are now the exact negative gradient of the energy.** The angular
  species-pair index aliased 6 of the 28 blocks and the gradient back-propagated
  only the radial block, so the reported forces were not `-dE/dR`. The index is
  now bijective (with a unit test) and the analytic gradient covers the full
  AEV; it is checked against central finite differences for water and methane
  (`src/ani/gradients.rs`).
- **AEV layout corrected.** The generalized Behler-Parrinello descriptor module
  filled the radial block with a zip of the shift and eta lists, so only 16 of
  the 256 `(eta, shift)` symmetry functions were ever computed and the remaining
  240 stayed zero. Both the implementation (`src/ml/symmetry_functions.rs`) and
  the F79 oracle now use the full grid, and the F79 gate compares the whole
  radial block instead of asserting that the tail is zero.
- **PyO3 upgraded 0.22 → 0.26** in `crates/python`. PyO3 0.22 reads CPython's
  tuple layout directly, which is incompatible with Python 3.14: tuple
  arguments segfaulted and tuple fields came back with a NULL element
  (`sci_form.esp(...).origin` returned `(-3.757, -3.469, <NULL>)`). The
  `abi3-py38` feature keeps a single cp38-abi3 wheel working on 3.8–3.14.
- `sci_form.alpha` and `sci_form.beta` are now reachable as attributes of the
  top-level module (they were registered under their dotted `__name__`).
- The TypeScript declarations for the alpha/beta subpaths were regenerated from
  the Rust signatures (optional-vs-required config arguments, `apply_thermostat`
  / `apply_steering_force` / `set_temperature`, `num_atoms`) and 29 undeclared
  functions were added.
- `GpuContext::try_create` now wraps adapter/device acquisition in
  `catch_unwind`; wgpu-hal's GLES/EGL backend panics with `BadDisplay` on
  headless hosts, which broke the documented CPU-fallback contract.
- The MMFF94 WGSL kernel no longer accumulates float energies with `atomicAdd`
  on `bitcast<u32>` (integer addition of float bit patterns); it reduces in
  workgroup memory and performs signed fixed-point atomic adds, with a test
  that reproduces the kernel arithmetic on the host.
- `atomic_mass_amu` now carries the IUPAC table for Z = 1..118 instead of
  returning 12.0 amu for ~100 elements.

#### Removed
- **~63 Python / WASM / CLI binding functions that returned hard-coded data
  have been removed or wired to the real core implementations.** The removed
  stubs included `total_dos: vec![1.0; 100]`, a hard-coded
  `homo_energy_ev: -5.0`, a constant `"Generated: 2026-03-28"` timestamp, an
  empty V2000 molfile and always-true validators.
- The absolute symlinks `pkg` and `pkg-node` (which pointed into another user's
  home directory) are gone; the WASM output now lives under
  `crates/wasm/pkg{,node}`.

#### Fixed
The eight defects the new gates proved, all fixed in the same cycle:

1. **Stereo** — the R/S assignment was inverted. `assign_rs` mapped a positive
   signed volume to "R", but the CIP rule is clockwise-1-2-3-with-4-away = R
   for a *negative* signed volume. All 11 stereocentres in the corpus had the
   wrong label (E/Z was already correct).
2. **SCF gradients** — `nuclear_repulsion_gradient` returned the force
   (`-dV/dR`) although it is named and documented as the gradient.
3. **Spectroscopy / Hessian** — the frequency conversion carried a spurious
   extra `2π`, so the frequencies were 6.283× too small.
4. **Spectroscopy / IR intensities** — the conversion factor was applied to a
   derivative in e·a₀/Bohr instead of Debye/(Å·√amu), so the intensities were
   23.07× too small.
5. **Solvation / ALPB Born radii** — the descreening integral was garbled and
   produced negative ψ, hence unphysical Born radii (0.67 Å for H) and ALPB
   electrostatics off by up to 20 kcal/mol. Replaced with the OBC/ACE
   formulation; radii are now 1.6–2.7 Å.
6. **ML descriptors** — the atomic-weight fallback was `z * 1.5` (27.96 Da error
   on metal-containing molecules) and `balaban_j` was the placeholder
   `|ln μ| + 1` (6.66 off). Both are now exact against RDKit.
7. **ML ensemble** — the Ertl TPSA was a rough approximation (280 Å² off) and
   is now the real RDKit-compatible fragment table (5.7e-14 Å²).
8. **Canonical SMILES** — ring digits were emitted in `HashMap` order, so the
   output was non-deterministic; the numbering was not idempotent; formal
   charges and explicit H on bracket atoms were dropped; aromatic-aromatic
   single bonds were not written out. Rewritten with
   individualisation-refinement.

The RDKit-parity batch (F71–F76) proved three more:

- **Distance geometry / bounds** — the "squish" slack was applied when *either*
  end of a bond was flagged, but RDKit's `set12Bounds` requires *both* ends.
  Every bond touching a squished heteroatom was therefore looser than RDKit's
  (thiophene C–C: ±0.21 Å instead of ±0.01 Å).
- **SMARTS torsion table** — twelve macrocycle patterns carried `r{9-}` where
  upstream has a bare `r`, changing the semantics from "in any ring" to "in a
  ring of size ≥ 9".
- **SMARTS torsion table** — the eight sci-form-specific patterns were mixed
  into the upstream table, so it was not a faithful transcription. They now
  live in `TORSION_PREFS_EXTENSIONS`; the matching order is unchanged.

And the F64–F69 batch proved two more:

- The X-ray scattering-factor table was read one element off, so every element
  used its neighbour's coefficients (NaCl intensities were off by up to 14 %).
- The minimum-image search was only valid for orthogonal cells.

#### Known limitations
- The F80 gradient gate documents three analytic gradients that are still wrong
  and are marked `#[ignore]` with their measured numbers: PM3 (18.4 eV/Å),
  GFN0-xTB (209–263 eV/Å) and KS-DFT (0.202 Ha/Bohr, missing the adiabatic
  XC response term).
- The official ANI-2x `.netFormat` weight files still cannot be loaded — the
  loader in `src/ani/weights.rs` only reads sci-form's own binary container.
- The browser WebGPU harness (`crates/wasm/examples/vite-webgpu-hybrid/`) is
  not in the repository, so `npm run webgpu:test` cannot produce a report; the
  WebGPU path is covered by the Rust-side GPU-vs-CPU gates instead. See
  `docs/algorithm/webgpu-validation.md`.

#### Documentation
- `docs/api/cli.md` regenerated from the real `Commands` enum (90 subcommands,
  grouped by area, feature-gated ones marked); `docs/guide/cli.md` rewritten as
  a task-oriented tour.
- `docs/api/python.md`, `docs/api/typescript.md`, `docs/guide/python.md`,
  `docs/guide/rust.md`, `docs/guide/typescript.md`, `docs/guide/cli.md` and
  `docs/index.md` corrected (removed non-existent functions, fixed every code
  block, synchronised the version string to 0.15.2).
- `docs/algorithm/machine-learning-potentials.md` corrected: the non-existent
  `load_ani2x_weights` is replaced by the real `ani::weights::load_weights`, the
  two distinct AEV layouts are documented separately, and the inability to load
  the official ANI-2x weights is stated explicitly.
- `docs/algorithm/webgpu-validation.md` rewritten to state that the browser
  harness does not exist and what is actually runnable.
- `docs/guide/reaction-viewer.md` corrected: the example uses hard-coded
  analytic 1-D potentials and never imports `sci-form-wasm`; the live
  sci-form backends are not yet wired in.
- `docs/benchmarks.md` restructured into three explicit evidence tiers and the
  stale figures (embed success, GDB-20 corpus size and seed count) corrected
  against the current test output.
- `docs/experimental/*.md` test commands fixed: the suite lives in the
  `experimental_gates` target, not `regression` (where the filters matched no
  test and passed vacuously).
- The 12 orphan documentation pages are now reachable from the VitePress
  sidebar.

## v0.15.0 - 2026-04-06

### Added
- New `alpha-reaction-dynamics` pipeline for full 3D reaction-path work.
- Climbing-image NEB, IDPP path initialization, IRC tracing, constrained optimization,
  electrostatic steering, orbital-guided approach, per-frame properties, and angular sampling.
- Dedicated alpha reaction-dynamics regression tests, including checks for:
  - no hardcoded X-axis forcing,
  - SMIRKS-driven reactive-site identification,
  - reactive atom-pair extraction from bond changes,
  - end-to-end SMIRKS integration with the reaction pipeline.

### Documentation
- Added `ROADMAP_REACTION_DYNAMICS_3D.md` to track the 3D reaction-dynamics plan and gaps.

## v0.14.x - 2026-04-04 to 2026-04-05

### Added in v0.14.0
- SMIRKS parsing and reaction-transform support in Rust.
- Python bindings for SMIRKS (`crates/python/src/smirks.rs`).
- WASM reaction bindings (`crates/wasm/src/reaction.rs`).
- Reaction documentation and validation assets:
  - `SMIRKS_EXAMPLES.md`
  - `SMIRKS_REVIEW.md`
  - `SMIRKS_TESTING.md`
  - `docs/guide/reaction-backends.md`
  - `tests/test_smirks_reactions.rs`
  - `tests/integration/test_smirks_reactions.py`
  - `scripts/compare_smirks_reactions.py`
  - `scripts/compare_reaction_layers.py`
- CIF import/export support for crystallographic workflows.
- AO→MO integral transform and open-shell HF (`UHF`) infrastructure.
- xTB upgrades including Broyden SCC support, D4 dispersion data, and expanded GFN1/GFN2 internals.
- Additional spectroscopy and GPU groundwork, including Hessian and sTDA support modules.

### Follow-up work in v0.14.1-v0.14.4
- Stabilization and polish across SMIRKS, reaction tests, documentation, and CLI/WASM/Python surfaces.
- Maintenance updates in xTB, PM3, CIF, NMR, population analysis, UHF, and reaction benchmark coverage.

## v0.13.0 - 2026-03-28

### Added
- Architecture and export-matrix documentation for alpha/beta surfaces.
- New alpha modules for electrochemical double layers, kinetics, periodic linear algebra,
  and render-bridge/GPU integration.
- Expanded CLI, Python, and WASM experimental exports for those alpha modules.

### Updated
- GPU plumbing for MMFF94, PM3, and xTB-related experimental paths.
- Experimental documentation and regression tests for alpha modules.

## v0.12.x - 2026-03-28

### Added and improved across v0.12.0-v0.12.4
- Broader alpha/beta binding coverage in Python and WASM.
- Continued work on:
  - CGA conformer and motor utilities,
  - GSM string/saddle routines,
  - SDR embedding/projection paths,
  - CPM, MBH, RandNLA, and Riemannian beta modules,
  - DOS and PM3 numerical improvements.

### Release-line focus
- Consolidation and stabilization of experimental alpha/beta APIs before the larger
  documentation and reaction-system expansion that followed in `v0.13.0+`.
