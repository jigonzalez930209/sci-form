# Known Limitations & Deep Source/Algorithm Audit

This document records all physical, mathematical, GPU, and test-coverage limitations identified across `sci-form` during the Round 1 (Core & Market-Reference Parity) and Round 2 (Alpha/Beta, v2/v2.1, Spectroscopy/Reactions, and Source-First `src/`) audits.

---

## 1. Core & Tracked Validation Limitations (Round 1)

| Area / Ficha | Reference Oracle | Measured Discrepancy | Root Cause |
|---|---|---|---|
| **ALPB Solvation (`F84`)** | `tblite` ALPB | `3.14 kcal/mol` electrostatic, `11.66 kcal/mol` total (urea) | Missing electrostatic size `A` & `α·β/A` monopole term, `+0.14 Å` inflated Bondi radii, missing HCT descreening scales `S_j`, missing `ΔG_HB` / `ΔG_shift`, uniform SASA tension `0.005`, no SCF polarization (`src/solvation_alpb/`). |
| **sTDA UV-Vis (`F77`)** | PySCF TDA/TDHF | `9–18 eV` vs PySCF TDA/TDHF (`1e-3 eV` vs sTDA spec) | Monopole sTDA approximation vs full 4-center ERI TDA/TDHF. |
| **IR & ESP (`F79b` / `F78`)** | PySCF exact density | `37.15 km/mol` exact-dipole IR; far-field `>4 Å` ESP only | Mulliken point-charge dipole/ESP model rather than analytic density dipole/ESP. |
| **PM3 & xTB Gradients (`F80`)** | Central finite difference | `<= 1e-4 eV/Å` | `compute_pm3_gradient` and `compute_xtb_gradient` are themselves central finite differences (`h = 1e-3 Å`) of SCF energies, not analytic CPHF/CPKS gradients. |
| **75-Molecule NIST/CCCBDB** | NIST CCCBDB | EHT dipole `Max Abs = 62.17 D`; EHT IP `MAE = 2.78 eV`; GFN1 IP `MAE = 1.97 eV` | Non-SCF EHT charges & Koopmans IP approximations; HF-3c runs on `65/75` molecules. |
| **6 Tracked Experimental GAPs (`F100+`)** | PySCF / CRC / Ideal Gas / NIST | `F103` `4.20 kcal/mol`; `F105` `21.4%`; `F108` `6.64 pKa`; `F117` `2.33 pKa`; `F121` `20.8%`; `F130` `82.3 cm⁻¹` | Mechanical-only QM/MM (`F103`), uncoupled polarizability (`F105`), unoptimized geometries without ZPE/entropy (`F108`/`F117`), GCMC CO₂ discrepancy (`F121`), UFF Raman (`F130`). See [`error-report.md`](./error-report.md). |

---

## 2. Critical Mathematical & Physical Bugs in `src/` (P0 / P1)

1. **Broken Off-Diagonal Hessian & Zero GPU Code (`src/gpu/hessian_gpu.rs:69-88`)**
   - Contains **no GPU/WGSL/wgpu code** at all (100% CPU).
   - `assemble_hessian_from_energies` computes off-diagonal `H_ij = ((e_pi + e_pj) - (e_mi + e_mj))/(4h²) - 0.5(H_ii + H_jj) + e_ref/h²` from 1D displacements `(±i)` and `(±j)`, which mathematically cannot evaluate `∂²E/∂x_i∂x_j` and injects `e_ref / h²` into every off-diagonal entry.

2. **Broken IRC TS Mode Finder (`src/alpha/reaction_dynamics/irc.rs:181-200`)**
   - `compute_ts_mode` runs unshifted power iteration on `-H`. Unshifted power iteration converges to the eigenvector of **largest `|λ|`** (the highest-frequency *positive* bond-stretch mode), not the negative imaginary TS mode.
   - Forward differences `(g(x+h) - g(x))/h` are mislabeled as central differences (`irc.rs:127-128`).

3. **3D-RISM Wrong OZ Equation & Missing FFT Scaling (`src/rism.rs:243-256, 378-442`)**
   - Uses bulk-fluid `h(k) = c(k) / (1 - χ·Re[c(k)])` instead of 3D-RISM `h(k) = c(k)·χ(k)`, discards `Im[c(k)]` in the denominator, and omits voxel volume `ΔV = L³/N` in `fft3d`.
   - Masked in `F107` (`tests/v2_validation.rs:489`) because the test passes `chi = vec![0.0; ...]`.

4. **Raman Placzek Anisotropy & Mass-Weighting Bug (`src/raman.rs:203-226`)**
   - Computes `(∂γ/∂Q)²` instead of the Placzek anisotropy `γ'²` of the polarizability derivative tensor `∂α/∂Q` (giving zero activity for degenerate Raman modes in symmetric molecules like CH₄/SF₆) and normalizes displacements in Cartesian rather than mass-weighted coordinates.
   - Masked in `F130` (`tests/v21_validation.rs:910-960`) because only frequencies are checked, never intensities.

5. **Heuristic GIAO NMR Stub (`src/spectroscopy/giao_nmr.rs:52-63, 129-189`)**
   - Cites Wolinski–Hinton–Pulay (1990) while implementing empirical formulas (`neighbor_correction += Z_a / r² * 0.1`, overlap-weighted `* 100.0` paramagnetic sum) with zero magnetic-field integrals, zero London phase factors, and zero CPHF; tensor is hardcoded diagonal isotropic (`anisotropy: 0.0`).
   - Masked in `F115` (`tests/v2_validation.rs:951-989`) via pure self-consistency.

6. **Porosity Periodic Percolation False Positive (`src/materials/cell.rs:806-849`)**
   - `void_percolates` wraps periodically across `ix = 0` and `ix = nx - 1` yet declares percolation whenever both boundaries are visited (`x0 && x1`). Any tiny isolated pocket straddling the `x = 0` boundary is falsely marked as percolating, corrupting `pore_limiting_diameter`.

7. **GCMC Non-Haar Rotations & Ewald Intramolecular Bug (`src/gcmc.rs:1343-1437, 1462-1474`)**
   - `random_rotation` samples uniform Euler angles `[0, 2π)` rather than SO(3) Haar measure, violating rotational detailed balance for anisotropic guests.
   - Fallback `ewald_energy` omits the `- guests.len() * intramolecular_coulomb` subtraction present in `ewald_energy_fast`.

8. **Periodic Bloch Hamiltonian Drops `sin_phase` (`src/kmesh.rs:472-486`)**
   - `build_bloch_hamiltonian` discards `_sin_phase` (`let (cos_phase, _sin_phase) = ...`), keeping only the real cosine sum. Invalid for non-centrosymmetric crystals or general multi-atom unit cells requiring complex Hermitian `H(k)`.

9. **(Resolved in 3.1.0 for ANI-2x: trained TorchANI weights, TorchANI AEV layout, parity gate; ANI-TM is descriptors only.)** **ANI-2x Parameter Bloat & Broken TM-ANI (`src/ani/aev_params.rs:107-120`, `src/ani/ani_tm.rs:147-241`)**
   - `compute_ani()` ships only synthetic `sin`/`cos` test weights (`src/ani/weights.rs:142-156`) and `default_ani2x_params()` duplicates `radial_eta`/`angular_eta` to bloat AEV length to **4,032** instead of true ANI-2x's **1,008**, preventing real ANI-2x weights from loading.
   - `ani_tm.rs` has no energy/force evaluation function, accumulates unordered `(i < j)` pairs only into `aevs[pair.i]` (leaving the last atom with an all-zero AEV), omits the `2^(1-ζ)` factor, and allocates 176,256 floats/atom.

10. **NMR HOSE Deduplication, Dead Nitro Branch & Unwired HLA (`src/nmr/hose.rs:139-167`, `shifts.rs:777-782`, `coupling.rs:145`)**
    - `BTreeSet` deduplicates identical neighbors (`C/H,H,H,C` becomes `C/C,H`), breaking exact matches against its own table.
    - `"nitro_N"` branch in `shifts.rs` is unreachable behind `else if has_double`.
    - `hla_coupling` is implemented and externally validated but never wired into `predict_j_couplings`.

11. **MLFF Untrained Weights & Docstring Mismatch (`src/ml/mlff.rs:4, 27, 104-135`, `src/ml/symmetry_functions.rs:164-200`)**
    - Docstrings and `tests/alpha_mlff_validation.rs:8` claim analytical backprop forces, yet `compute_mlff_forces` ignores `_aevs` and runs 6N central finite differences (`step = 1e-4 Å`).
    - AEVs are species-agnostic (ignore `elements`), and no trained weights exist.

12. **Simplified ReaxFF Missing Terms & Discontinuity (`src/forcefield/reaxff/`)**
    - `torsion_energy` is always `0.0` (`energy.rs:16, 120`); `e_bond` ignores `bo.pi` and `bo.pipi` (`energy.rs:55`); `E_lp`, `E_coa`, `E_conj`, `E_hb`, and `E_pen` are absent.
    - `nonbonded.rs:39-44, 93-109` discards Morse vdW in favor of LJ and skips vdW when `bo_sigma > 0.3`, creating a hard energy discontinuity.
    - The switch leaves a false barrier: with O–H at 1.6 Å water is at +56 kcal/mol, against −150 in LAMMPS.
    - Fixed after 3.4.0: the EEM hardness and shielding, which inverted polarities.

---

## 3. The 9 Untested GPU Modules (`src/gpu/` — Zero Coverage in `tests/gpu_parity.rs`)

| Module | Critical Findings |
|---|---|
| `src/gpu/hessian_gpu.rs` | 100% CPU (zero `wgpu`/WGSL); broken off-diagonal Hessian formula (`L69-88`). |
| `src/gpu/alpb_born_gpu.rs` | Simplified descreening integral missing `ln(L/U)`, enclosed-sphere `C`, and `-0.009 Å` offset; diverges up to `O(10 Å)` on benzene (`L18-29`). |
| `src/gpu/ani_aev_gpu.rs` | Radial-only (no angular AEVs); `eta`/`rs` truncated to 16 while passing un-clamped lengths to WGSL (OOB read, `L52-66`). |
| `src/gpu/d4_dispersion_gpu.rs` | Omits EEQ2019 charge weighting (`~1.5e-2 Ha` off on benzene) and recomputes full D4 on CPU when `three_body` is enabled (`L145-149`). |
| `src/gpu/hct_born_gpu.rs` | Broken WGSL HCT integral (`log(rij/scaled_rj)` and `1/max(|rij-scaled_rj|, 1e-10)` blowup up to `5e9`, `L178-191`). |
| `src/gpu/mmff94_gpu.rs` | Wrong vdW combination rules (`r_i+r_j`, `sqrt(eps_i*eps_j)`), drops 1–4 pairs completely instead of `0.75` electrostatic / `1.0` vdW, `i32` fixed-point overflows at `±32,768 kcal/mol` (`L206-215, 398, 474-509`). |
| `src/gpu/one_electron_gpu.rs` | Rejects `l > 0` (falls back to CPU on all organic molecules) and silently truncates `>3` primitives per shell (`L19, 73-75, 105-121`). |
| `src/gpu/isosurface.rs` & `marching_cubes.rs` | `generate_orbital_isosurface` hardcodes CPU (`L97, 101`); `smooth_mesh_normals` is `O(N_verts²)` (`L154-210`); GPU buffer pre-allocates `360 B/voxel` (hits 128 MB limit at `~71³` voxels). |
| `src/gpu/stda_gpu.rs` | Untiled `O(N³)` global-memory WGSL matmul; silent CPU fallback for `n_singles < 100` (`L45-47`) with no length validation before dispatch. |

---

## 4. Subsystem Approximations & Remaining Test-Coverage Gaps

- **Obara–Saika (`src/scf/obara_saika.rs:213-222`):** Only `l=0` `(ss|ss)` primitives exist; no `p/d/f` VRR/HRR or shell contraction despite docstrings.
- **GSM (`src/gsm/string.rs:283-357`, `tests/alpha_gsm_validation.rs:113-114`):** `f82_ts_matches_ase_neb` is `#[ignore]`d (picks wrong Müller-Brown saddle); `grow_string` exits when `nodes.len() >= max_nodes` without climbing-image/eigenvector-following refinement.
- **Beta Modules (`beta_mbh`, `beta_randnla`, `beta_riemannian`):**
  - `beta_mbh_validation.rs` only validates diatomics (`blocks = []`); benzene rigid-block test (`L107-166`) only checks `is_finite()`.
  - `beta_randnla_validation.rs` requires `384` power iterations to pass `<1e-3` (`L116`), relies on exact fallback for production (`L188`), and runs `f93_eht_randnla_backend_matches_exact` with `sketch_size = n - 1` (`L255`).
  - `beta_riemannian_validation.rs` (`src/riemannian/manifold.rs:128-158`) implements Euclidean Frobenius projection & symmetrization rather than affine-invariant SPD geodesic/parallel transport.
- **Frozen JSON & Smoke-Only Tests:**
  - `tests/v21_validation.rs`: `F116, F117, F120, F121, F131, F132` read static JSON fixtures without invoking `sci_form`; `F118/F119` only count `!is_finite()`; `F108` (`v2_validation.rs:552-556`) auto-downgrades failures to `gap`.
  - `tests/test_smirks_reactions.rs`: Never checks `result.products`; half the tests only call `parse_smirks`.
  - `tests/reaction_battery.rs`: Silently ignores NEB errors (`L653`), masks `NaN`s in PM3/xTB (`L537-538`), and tests toy 1D/2D polynomials.
  - `tests/alpha_dynamics_conservation.rs`: Checks temperature bounds and non-zero displacement only (no NVE energy conservation or Langevin equilibration).
- **Subsystems with Heuristic / Simplified Models:**
  - **ML (`src/ml/`):** `descriptors.rs:350-364` counts ring bonds as rotatable; `fsp3` fails on implicit H; `models.rs`/`ensemble.rs` LogP/pKa/BBB are hand-crafted count heuristics; TPSA ignores formal charges.
  - **Materials (`src/materials/`):** `cif.rs` rejects oxidation-state symbols (`Fe2+`) and skips symmetry loops; `cell.rs` XRD hardcodes Cu-Kα & `2θ >= 1.0°`; `variable_cell.rs:231-240` swallows `optimize_framework` errors.
  - **Conformer / DistGeom (`src/conformer.rs`, `src/distgeom/`):** `find_sssr` caps rings at 8 atoms (macrocycles invisible); `chirality.rs` supports 4-coord tetrahedral only; `conformer.rs:132` ignores `triangle_smooth_tol` failure and silently relaxes energy tolerance 2.5× (`L214-218`).
  - **Free Energy & Kinetics:** `src/free_energy.rs:170, 188, 257-258` runs `solve_mbar` 3× per call; `src/kinetics/mod.rs:602-604` ignores steady-state non-convergence; `src/alpha/reaction_dynamics/electrostatics.rs:29-30` builds dummy SMILES for Gasteiger charges.
