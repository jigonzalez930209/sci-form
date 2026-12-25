# Stability Matrix

`sci-form` organizes its subsystems into three explicit stability tiers so callers know which APIs are production-ready, which are validated experimental (Beta), and which are opt-in research/untrained prototypes.

## 3-Tier Summary

| Tier | Module / Domain | Feature Flag | Expected Accuracy / Validation Oracle | Valid Use Cases |
| :--- | :--- | :--- | :--- | :--- |
| **Stable** | Conformer generation (ETKDGv2) | *(default)* | RDKit GDB-20 avg RMSD `0.024 Å`; bond MAE `0.0131 Å` | Production 3D conformer generation |
| **Stable** | Force fields (UFF, MMFF94) | *(default)* | RDKit energy & analytical gradient parity (`< 1e-6`) | Geometry ranking, minimization, MD |
| **Stable** | EHT, Population, Dipole, ESP, DOS | *(default)* | Qualitative MO / Mulliken / Löwdin | Screening, orbital grids, descriptors |
| **Stable** | PM3 (40 main-group elements incl. Br, I) | *(default)* | MOPAC 23.2.5 parity (`< 0.02` kcal/mol); ΔHf MAE `4.43` kcal/mol | Thermochemistry (at PM3 minimum), screening |
| **Stable** | GFN0 / GFN1 / GFN2-xTB | *(default)* | `tblite` parity; dipole MAE `0.38 D` | Fast electronic structure, charges, dipoles |
| **Stable** | HF-3c, UHF/ROHF, CISD | *(default)* | PySCF STO-3G parity (`< 1e-6` Ha) | Small-molecule *ab initio* reference, CIS/CISD |
| **Stable** | EEQ, D3/D4, SASA, ALPB, CPM, EDL | *(default)* | `dftd4`, `multicharge`, LAMMPS `electrode/conp` | Dispersion, solvation, electrochemistry |
| **Stable** | Spectroscopy (IR, GIAO NMR, sTDA) | *(default)* | NIST / literature trends | Spectral assignment and qualitative trends |
| **Stable** | SMIRKS, CIF, Materials, Stereochemistry | *(default)* | RDKit / ITC 230 space groups | Cheminformatics, reactions, crystal assembly |
| **Beta** | KPM, RandNLA, Riemannian PSD | *(core / `beta-*`)* | NumPy / SciPy (`1e-14` – `3.8e-4`) | Large-scale DOS, Nyström EHT, PSD optimization |
| **Beta** | Mobile Block Hessian (MBH) | `beta-mbh` | Analytic Hessian (`<= 2.6%`) | Reduced-DOF vibrational analysis |
| **Beta** | CGA, SDR, GSM, HTST Kinetics, Live MD | *(core / `alpha-*`)* | `clifford`, CVXPY, ASE, SciPy, RDKit | Reaction paths, steering, interactive MD |
| **Beta** | ANI-2x (trained TorchANI weights) | `experimental-ani` | TorchANI 2.16 `ANI2x()` (`3.4e-13` Ha, `1.5e-9` Ha/Å) | Organic H/C/N/O/S/F/Cl energies and forces — see [ANI-2x](./ani2x) |
| **Experimental** | ANI-TM descriptors | `experimental-ani` | No trained weights (descriptors only) | Transition-metal AEV research |
| **Experimental** | WebGPU / Vulkan compute kernels | `experimental-gpu` | CPU parity (`1e-7` – `1e-6` f32) | 3D orbital/ESP grids, large HF-3c, WASM hybrid |
| **Experimental** | v2 research (DFT, MP2, QMMM, ReaxFF, MLIP, Raman, EPR, XPS, 3D-RISM) | `alpha-*` / `alpha-v2` | Proof-of-concept / partial gates | Research prototypes; APIs may change |

## Using Opt-In Experimental Features

```bash
# Rust
cargo add sci-form --features experimental-ani

# CLI
cargo build --release -p sci-form-cli --features experimental-ani,experimental-gpu
```

For the full per-module promotion criteria and cross-library *ficha* references, see `crates/core/src/experimental_status.rs` and [Experimental Overview](/experimental/overview).
