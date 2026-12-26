# Known limitations

What the current code does not do, and what became of the findings of the 2026 source audits.
Measured deviations are in [Scientific validation](./scientific-validation.md) and the
[release error report](./error-report.md), which is generated from the test results; this page
does not repeat their numbers. Paths are relative to the repository root.

## Limitations that apply today

| Area | What to know | Source |
|---|---|---|
| Disconnected SMILES | Functions that take one SMILES keep the largest fragment only (`CCO.O` is ethanol). Python raises a `UserWarning`, WASM adds a `warning` field, the CLI writes to stderr (batches too, one per entry) and Rust offers `Molecule::dropped_fragments_warning`. | `crates/core/src/graph.rs` |
| Rotatable bonds, Wiener index | `n_rotatable_bonds` and `wiener_index` count hydrogens as neighbours. `n_rotatable_bonds_heavy` and `wiener_index_heavy` follow the usual definitions and match RDKit. | `crates/dynamics/src/ml/descriptors.rs` |
| NMR shifts | Mean error on 65 265 ¹H and 240 081 ¹³C signals of compounds kept apart while the rules were written: 0.46 and 4.4 ppm (median 0.22 and 2.7). ¹⁹F 10, ³¹P 20, ¹⁷O 21, ¹⁹⁵Pt 152 ppm. Other metals and ⁷⁷Se have no independent check. Solvent, pH and a conformer are optional inputs; no temperature or concentration ([details](/algorithm/nmr-spectroscopy#error-on-unseen-compounds)) | `crates/spectroscopy/src/nmr/` |
| GIAO route | An empirical estimator that uses an SCF density. It has no magnetic-field integrals and no coupled response. | `crates/spectroscopy/src/spectroscopy/giao_nmr.rs` |
| sTDA UV-Vis | Integrals from atomic charges: 1.15 eV of mean error against the TDA with exact integrals. Use it for trends, not for absolute wavelengths. | `crates/spectroscopy/src/` |
| ALPB solvation | The surface terms are a simpler model than that of `tblite`, with no per-solvent fit. | `crates/ff/src/solvation_alpb/` |
| QM/MM | Mechanical embedding: the MM charges do not polarise the QM density. | F103 in the validation page |
| Polarizability, Raman | Uncoupled response. | F105 and F130 |
| Relative pKa | The uncalibrated cycle is wrong by several units: small basis sets and a continuum solvent. `compute_calibrated_pka` corrects it for five classes of acid. | F108 and F117 |
| ReaxFF | Parameters for C, H and O only. | `crates/ff/src/forcefield/reaxff/` |
| MLFF | No trained weights are shipped, and forces are central differences. ANI-2x does ship trained weights. | `crates/dynamics/src/ml/mlff.rs` |
| LogP, pKa, BBB and solubility | Hand-made additive models, not trained predictors. | `crates/dynamics/src/ml/` |
| Obara–Saika module | Only `(ss\|ss)` primitives. | `crates/qm/src/scf/obara_saika.rs` |
| Powder XRD | Cu-Kα radiation only. | `crates/qm/src/materials/cell.rs` |
| D4 on the GPU | No charge weighting; the three-body term is computed on the CPU. Use the CPU route for reference values. | `crates/qm/src/gpu/d4_dispersion_gpu.rs` |
| One-electron GPU kernel | s functions only; other bases use the CPU. | `crates/qm/src/gpu/one_electron_gpu.rs` |
| Riemannian PSD distance | A Frobenius proxy, not the affine-invariant geodesic. | `crates/qm/src/riemannian/manifold.rs` |

## Audit findings that are fixed

Earlier versions of this page listed these as open.

| Finding | State |
|---|---|
| Off-diagonal Hessian terms from one-dimensional displacements | Fixed |
| IRC transition mode found by unshifted power iteration | Fixed |
| 3D-RISM closure and FFT volume factor | Fixed |
| Raman anisotropy and mass weighting | Fixed |
| Pore percolation across a periodic face | Fixed |
| GCMC rotations not uniform in SO(3); Ewald intramolecular term | Fixed |
| Bloch Hamiltonian without the imaginary part | `build_bloch_hamiltonian_complex` keeps it |
| ANI-2x with synthetic weights | Trained weights since 3.1.0 |
| Unreachable nitro nitrogen, HLA coupling not used | Fixed |
| HOSE codes that merged repeated neighbours in the fuzzy match | Fixed after 3.5.0 |
| Simplified ReaxFF energy | Full expression since 3.5.0, checked term by term against LAMMPS |
| GPU kernels without tests (Born radii, ANI AEV, MMFF94, one-electron, sTDA) | Corrected, with CPU/GPU comparisons in `tests/gpu_parity.rs` |
| CIF oxidation states rejected; ring bonds counted as rotatable; MBAR solved three times | Fixed |
| Variable-cell relaxation hid the errors of the energy model | Fixed after 3.5.0: the error is returned |
| Microkinetic steady state returned without saying that it had not converged | Fixed after 3.5.0: `reached_steady_state` tells |
| Reactive-site charges from a made-up SMILES | Fixed after 3.5.0: EEQ, or Gasteiger from the real molecule |
| KPM populations far from diagonalisation | Fixed after 3.5.0: exact with or without a gap, with an odd electron count and at finite temperature; `compute_kpm_mulliken_sparse` does it at linear cost |
| Isotopes of one element with different shifts in ppm (¹⁴N and ¹⁵N differed by 12 ppm) | Fixed after 3.5.0: they share the shift |
| Coincident atoms gave a finite energy | Fixed after 3.5.0: they are an error |
