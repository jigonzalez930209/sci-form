# sci-form

**High-performance 3D molecular conformer generation and quantum-chemistry-inspired property computation**, written in pure Rust.

Generates chemically valid 3D coordinates from SMILES strings with RDKit-quality accuracy (ETKDGv2), and provides a full suite of computational chemistry tools: Extended Hückel Theory, semi-empirical quantum chemistry (PM3, PM3(tm), GFN0/GFN1/GFN2-xTB), ab-initio methods (HF-3c, UHF/ROHF, CISD), neural network potentials (ANI-2x, ANI-TM), electrostatic potentials, density of states, population analysis, molecular alignment, force field energy evaluation (UFF + MMFF94), partial charges, SASA, stereochemistry, NMR/IR/UV-Vis spectroscopy, CIF crystallography, and materials framework assembly.

Native bindings for **Rust**, **Python**, **TypeScript/JavaScript (WASM)**, and a **cross-platform CLI**.

[![crates.io](https://img.shields.io/crates/v/sci-form)](https://crates.io/crates/sci-form)
[![PyPI](https://img.shields.io/pypi/v/sci-form-rs)](https://pypi.org/project/sci-form-rs)
[![npm](https://img.shields.io/npm/v/sci-form-wasm)](https://www.npmjs.com/package/sci-form-wasm)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](https://github.com/jigonzalez930209/sci-form/blob/main/LICENSE)

See also: [CHANGELOG.md](https://github.com/jigonzalez930209/sci-form/blob/main/CHANGELOG.md) · [**Migrating to 2.0**](https://jigonzalez930209.github.io/sci-form/guide/migration-2.0) · [Migrating to 1.0 (historical)](https://jigonzalez930209.github.io/sci-form/guide/migration-1.0) · [Release checklist](https://jigonzalez930209.github.io/sci-form/release-checklist-3.6) · [TESTING.md](https://github.com/jigonzalez930209/sci-form/blob/main/TESTING.md) · [Roadmap: v2.x feature roadmap](https://jigonzalez930209.github.io/sci-form/v2-roadmap) · [Dynamics & reactivity](https://jigonzalez930209.github.io/sci-form/dynamics_reactivity_roadmap) · [Maturity roadmap](https://github.com/jigonzalez930209/sci-form/blob/main/docs/maturity-roadmap.md)

> **Status: 3.6.0 — NMR shifts, pKa, sTDA, Raman, surface areas and fingerprints were checked against references and corrected, and Hartree-Fock, CISD and vibrations are several times faster. Code written for 3.4 and 3.5 still works, but these numerical results change: see the [3.6 release checklist](https://jigonzalez930209.github.io/sci-form/release-checklist-3.6).** 3.5 aligned ReaxFF and constant-potential charges with LAMMPS; 3.4 was a correctness review of the calculation algorithms; 3.2 and 3.3 aligned SMILES with RDKit and added isotopes; 3.1 added ANI-2x with TorchANI's trained weights (Beta).
> The 2.0 baseline removed panics on malformed input and made force-field
> results reproducible. 2.1 promoted GCMC, reaction networks and kMC to core;
> 2.2 promoted enhanced sampling and active learning. 2.3 ships all three v2
> waves together — PBE0/MP2, EPR/XPS, Raman/VCD/ROA, QM/MM, pKa/redox,
> FEP/BAR/MBAR, metadynamics/OPES, 3D-RISM, all-nuclide NMR, periodic
> KPM/RandNLA adapters and conformal active learning. The candidates that have
> not passed their L3/L4 promotion gate remain clearly labelled experimental;
> see the [2.3 release checklist](https://jigonzalez930209.github.io/sci-form/release-checklist-2.3). Read the [2.0 migration guide](https://jigonzalez930209.github.io/sci-form/guide/migration-2.0) before
> upgrading from 1.x; the [1.0 guide](https://jigonzalez930209.github.io/sci-form/guide/migration-1.0) remains for
> the 0.15 → 1.0 step.

## Stage 4 workspace (v3.0, `dev`)

The Stage 4 architecture is in place: the library is now a Cargo workspace with
`sci-form-core`, `sci-form-conformer`, `sci-form-ff`, `sci-form-qm`,
`sci-form-spectroscopy`, `sci-form-dynamics` and the `sci-form` facade. The
facade preserves every previous `sci_form::*` path, while lightweight tools can
depend on a single sub-crate. Stage 4 also adds SDF/PDB/mmCIF/extended-XYZ/
QCSchema IO, SHA-256-verified external-weight MLIP loading, the one-SCC xTB
gradient engine, typed-array WASM hot paths and the 139 KB
`sci-form-conformer` npm bundle.

See [docs/stage-4-implementation.md](docs/stage-4-implementation.md) for the
subtask-by-subtask report and reproducible commands.

## Stability Matrix

| Tier | Feature Flag | Subsystems | Guarantee |
| :--- | :--- | :--- | :--- |
| **Stable** | *(default)* | ETKDG, UFF/MMFF94, EHT, PM3, GFN0/1/2-xTB, HF-3c, UHF/ROHF, CISD, EEQ, D3/D4, SASA, ALPB, CPM, EDL, IR/NMR/sTDA, SMIRKS, CIF/Materials | Production APIs cross-validated against RDKit / PySCF / MOPAC / tblite |
| **Beta** | *(core / `beta-*`)* | KPM, RandNLA, Riemannian PSD, MBH (`beta-mbh`), CGA, SDR, GSM, Kinetics, Live MD | Validated against external oracles; API stable within minor versions |
| **Experimental** | `experimental-ani`, `experimental-gpu`, `alpha-*` | ANI-2x with trained TorchANI weights (`experimental-ani`, Beta, [guide](https://jigonzalez930209.github.io/sci-form/guide/ani2x)), ANI-TM descriptors, wgpu GPU (`experimental-gpu`), v2 research (`alpha-*`) | Opt-in only; not included in default build |

See the full [Stability Matrix](docs/guide/stability-matrix.md) for per-module accuracy and valid use cases.

## Features

### Conformer Generation
- **ETKDGv2 Distance Geometry** — CSD torsion preferences (846 SMARTS patterns), matches RDKit accuracy
- **High Accuracy** — 0.00% heavy-atom RMSD > 0.5 Å vs RDKit on GDB-20 (2000 molecules, ensemble comparison)
- **Fast** — 60+ molecules/second in Rust, parallel batch processing via rayon
- **Full chemical coverage** — organics, stereocenters, macrocycles, fused rings, metals, halogens (He→Bi)

### Quantum Chemistry (EHT)
- **Extended Hückel Theory** — Wolfsberg-Helmholtz Hamiltonian, Löwdin orthogonalization, HOMO/LUMO gaps
- **Mulliken & Löwdin population analysis** — atomic orbital contributions per atom (parallel, Z=1–86 including lanthanides)
- **Molecular dipole moment** — bond dipoles + lone-pair contributions in Debye
- **Volumetric orbital grids** — STO-3G basis, chunked evaluation for large molecules, marching cubes isosurfaces
- **Density of States** — total DOS + per-atom PDOS with Gaussian smearing, JSON export, MSE metric

### Semi-Empirical & Tight-Binding Methods
- **PM3 / PM3(tm)** — NDDO semi-empirical SCF with Gaussian core-core corrections, heat of formation, HOMO/LUMO; transition metal support (Ti–Au)
- **GFN0/GFN1/GFN2-xTB** — Tight-binding DFT family with Broyden SCC mixing, shell-resolved charges, D3/D4 dispersion, halogen bonding
- **EEQ Charges** — Extended Electronegativity Equalization with improved Gaussian damping

### Ab-Initio Methods
- **HF-3c** — Minimal-basis Hartree-Fock with D3-BJ dispersion, gCP, and SRB corrections
- **UHF / ROHF** — Unrestricted and restricted open-shell Hartree-Fock SCF with configurable level shift and damping
- **CISD** — Configuration Interaction Singles+Doubles for excited states
- **AO→MO Integral Transform** — 4-index integral transform with 4-fold symmetry for post-HF methods

### Spectroscopy
- **UV-Vis** — sTDA vertical excitations on EHT orbitals, Gaussian/Lorentzian broadening
- **Fluorescence** — Kasha emission from those singlets, spontaneous-emission lineshape, Einstein A lifetime
- **IR** — Numerical Hessian vibrational analysis, dipole intensities, thermochemistry (RRHO), peak assignment; atomic masses through Z = 103
- **NMR** — Chemical shifts by substituent additivity (¹H, ¹³C) and empirical estimates for other NMR-active nuclei including metals (Ce omitted, I = 0), J-coupling (Karplus 2J–5J including long-range), ensemble averaging

### Machine Learning
- **ANI-2x** — TorchANI's trained ANI-2x network (Devereux et al., JCTC 2020; weights from `aiqm/ani-model-zoo`, MIT), matched to TorchANI to 3.4e-13 Ha, with analytic forces; H, C, N, O, S, F, Cl. Weights are downloaded separately ([guide](https://jigonzalez930209.github.io/sci-form/guide/ani2x), [notices](THIRD_PARTY_NOTICES.md)). ANI-TM: experimental descriptors only (24 elements)
- **ML Properties** — LogP, molar refractivity, solubility, Lipinski Ro5, druglikeness
- **3D Descriptors** — WHIM, RDF, GETAWAY molecular descriptors
- **ML Models** — Decision Trees, Random Forest, Gradient Boosting with cross-validation

### Experimental RHF Engine
- **Isolated `experimental_2` namespace** — next-generation Roothaan-Hall RHF engine without affecting stable APIs
- **Analytical Gaussian integrals** — overlap, kinetic, nuclear attraction, core Hamiltonian, and two-electron ERIs
- **SCF with DIIS + parallel ERI** — deterministic RHF/STO-3G workflow with rayon acceleration for the expensive $O(N^4)$ step
- **Spectroscopy stack** — sTDA UV-Vis, GIAO-like NMR shielding and semi-numerical IR/Hessian workflows, gated against external references
- **GPU architecture** — real WGSL kernels for ERI, Fock, gamma, orbital/density grids, ESP, EEQ, CPM, HTST, periodic Bloch and EDL, with 11 GPU↔CPU parity gates

### Electrostatics & Surface
- **Electrostatic Potential (ESP)** — Coulomb grid from Mulliken charges, color mapping (red/white/blue), `.cube` export
- **Parallel ESP** — rayon-accelerated grid computation (`parallel` feature)
- **Solvent-Accessible Surface Area (SASA)** — exact area independent of the orientation, Bondi radii, parallelized per-atom evaluation
- **Gasteiger-Marsili partial charges** — 6-iteration electronegativity equalization

### Parallel Computation
- **Automatic rayon thread pool** — all compute functions (DOS, ESP SASA, population, dipole, etc.) parallelized with work-stealing queue
- **Zero-configuration** — no API changes needed; parallelization enabled by default via `parallel` feature
- **Intra-library parallelism** — grid point loops, per-atom evaluation, force field term accumulation all use `par_iter()`
- **CPU-aware workload balancing** — handles small molecules (sequential) and large molecules (parallel) automatically

### Force Fields
- **UFF** — Universal Force Field for 50+ element types (including transition metals Ti–Zn, Pd, Pt, Au)
- **MMFF94** — Merck force field, complete energy: stretch, bend, stretch-bend, out-of-plane, torsion, buffered 14-7 van der Waals and buffered Coulomb electrostatics with PBCI/BCI partial charges
- **BFGS / L-BFGS minimizers** — dense BFGS for small molecules, L-BFGS for large systems

### Molecular Alignment
- **Kabsch alignment** — SVD-based optimal rotation, minimizes RMSD
- **Quaternion alignment** — Coutsias 2004 4×4 eigenproblem (faster for large molecules)
- **RMSD computation** — after optimal superposition

### Materials
- **Periodic unit cells** — lattice parameters (a, b, c, α, β, γ) to Cartesian tensor
- **Secondary Building Units (SBUs)** — node/linker topology with coordination sites
- **Framework assembly** — MOF-type crystal structure generation from SBUs + topology
- **230 space groups** — full ITC space group library with equivalent position generation
- **CIF import/export** — parse and write CIF 1.1 crystallographic files with uncertainty notation support

### v2.3 research & electrochemistry
- **Electrochemistry** — explicit-pair pKa/redox cycles, EDL profiles and capacitance scans
- **Free energy & sampling** — FEP/BAR/MBAR, well-tempered metadynamics, OPES, GCMC and Gillespie kMC
- **Quantum extensions** — PBE0/3-21G, conventional MP2, mechanical-embedding QM/MM, EPR hyperfine, XPS and 3D-RISM
- **Spectroscopy** — Raman, VCD, ROA, all-nuclide GIAO NMR
- **Networks & ML** — SMIRKS/template reaction networks, GSM barrier refinement, conformal calibration and active learning
- **Periodic adapters** — k-meshes, Bloch sums, KPM DOS and randomized eigensolves

### Platform
- **Multi-platform** — Rust lib, Python (PyO3), TypeScript/JS (WASM), CLI (Linux/macOS/Windows)
- **Zero runtime dependencies** — pure Rust, no C++ toolchain needed
- **SMILES, SMARTS, SMIRKS** — full parser, substructure matcher, and reaction transforms (multi-component); 60+ bracket elements

---

## Quick Start

### Rust

```toml
[dependencies]
sci-form = "3.6"
# For parallel batch + ESP:
sci-form = { version = "3.6", features = ["parallel"] }
```

```rust
use sci_form::{embed, compute_charges, compute_esp, compute_dos, compute_population};

// 3D conformer
let result = sci_form::embed("CCO", 42);
println!("Atoms: {}, Time: {:.1}ms", result.num_atoms, result.time_ms);

// Gasteiger–Marsili charges
let charges = sci_form::compute_charges("CCO").unwrap();
println!("Charges: {:?}", charges.charges);

// EHT → population analysis
let mol = sci_form::parse("CCO").unwrap();
let elements: Vec<u8> = /* ... */ vec![8, 6, 6, 1, 1, 1, 1, 1, 1];
let positions: Vec<[f64; 3]> = /* ... from result.coords */ vec![];
let pop = sci_form::compute_population(&elements, &positions).unwrap();
println!("HOMO: {:.3} eV", pop.homo_energy);

// ESP grid
let esp = sci_form::compute_esp(&elements, &positions, 0.5, 3.0).unwrap();

// DOS / PDOS
let dos = sci_form::compute_dos(&elements, &positions, 0.2, -20.0, 5.0, 200).unwrap();
println!("HOMO–LUMO gap: {:.3} eV", dos.homo_lumo_gap.unwrap_or(0.0));
```

→ [Full Rust API reference](https://jigonzalez930209.github.io/sci-form/api/rust) · [Guide](https://jigonzalez930209.github.io/sci-form/guide/rust)

---

### Python

```bash
pip install sci-form-rs
```

```python
import sci_form

# 3D conformer
result = sci_form.embed("CCO")
print(f"Atoms: {result.num_atoms}, Time: {result.time_ms:.1f}ms")

# Batch
results = sci_form.embed_batch(["CCO", "c1ccccc1", "CC(=O)O"])

# Gasteiger charges
charges = sci_form.compute_charges("CCO")
print(charges["charges"])  # per-atom charges

# EHT + population analysis
elements = [8, 6, 6, 1, 1, 1, 1, 1, 1]
positions = [[0.0, 0.0, 0.0], ...]   # from result.coords
pop = sci_form.compute_population(elements, positions)
print(f"HOMO: {pop['homo_energy']:.3f} eV")

# DOS / PDOS
dos = sci_form.compute_dos(elements, positions, sigma=0.2, e_min=-20.0, e_max=5.0, n_points=200)
print(f"Gap: {dos['homo_lumo_gap']:.3f} eV")
```

#### Zero-copy arrays

`embed_coords_into` and `compute_esp_grid_into` write their result straight
into a caller-owned `float64` buffer, so a full volumetric grid or a long MD
trajectory never crosses the Python boundary twice:

```python
import array
import sci_form

n_atoms = sci_form.parse("CCO").num_atoms
buf = array.array("d", [0.0] * (3 * n_atoms))
sci_form.embed_coords_into("CCO", buf, seed=42)   # buf now holds the coords
```

Both functions raise `ValueError` when the buffer has the wrong length, and
they refuse a read-only or non-`float64` buffer.

→ [Full Python API reference](https://jigonzalez930209.github.io/sci-form/api/python) · [Guide](https://jigonzalez930209.github.io/sci-form/guide/python)

---

### TypeScript / JavaScript (WASM)

```bash
npm install sci-form-wasm
```

```typescript
import init, {
  embed, embed_coords_typed,
  compute_esp_grid_typed, compute_esp_grid_info,
  eht_calculate, eht_orbital_mesh, eht_orbital_grid_typed,
  compute_charges, compute_dos
} from 'sci-form-wasm';

await init();

// Conformer as JSON
const result = JSON.parse(embed('CCO', 42));
console.log(result.num_atoms);

// Typed-array conformer (faster, no JSON overhead)
const coords: Float64Array = embed_coords_typed('CCO', 42);

// EHT calculation
const eht = JSON.parse(eht_calculate('[6,8,6,1,1,1,1,1,1]', coords.toString(), 1.75));
console.log(`HOMO: ${eht.homo_energy} eV, LUMO: ${eht.lumo_energy} eV`);

// Orbital isosurface mesh
const mesh = JSON.parse(eht_orbital_mesh('[6,8,6,1,1,1,1,1,1]', coords.toString(), 1.75, 0, 0.02));
// mesh.vertices, mesh.normals, mesh.indices

// ESP grid (typed array)
const espData: Float64Array = compute_esp_grid_typed('CCO', 42, 0.5, 3.0);
const espInfo = JSON.parse(compute_esp_grid_info('CCO', 42, 0.5, 3.0));
console.log(`Grid: ${espInfo.nx}×${espInfo.ny}×${espInfo.nz}`);

// DOS
const dos = JSON.parse(compute_dos('[6,8,6,1,1,1,1,1,1]', coords.toString(), 0.2, -20.0, 5.0, 200));
```

→ [Full TypeScript API reference](https://jigonzalez930209.github.io/sci-form/api/typescript) · [Guide](https://jigonzalez930209.github.io/sci-form/guide/typescript)

---

### Live examples

One runnable example for every function of the JavaScript API, computed in your browser with the compiled WebAssembly package: **[sci-form docs → live examples](https://jigonzalez930209.github.io/sci-form/guide/live-examples)**.

### CLI

Download the package for your system from the [latest release](https://github.com/jigonzalez930209/sci-form/releases/latest):

| System | Package | Install |
|---|---|---|
| Debian / Ubuntu | `sci-form_<version>_amd64.deb` / `arm64` | `sudo apt install ./sci-form_*.deb` |
| Fedora / RHEL | `sci-form-<version>.x86_64.rpm` / `aarch64` | `sudo dnf install ./sci-form-*.rpm` |
| Linux (any) | `sci-form-<version>-x86_64-unknown-linux-gnu.tar.gz` / `aarch64` | unpack, put `sci-form` on your `PATH` |
| macOS | `…-aarch64-apple-darwin.tar.gz` (Apple Silicon) / `…-x86_64-apple-darwin.tar.gz` | unpack, put `sci-form` on your `PATH` |
| Windows | `…-x86_64-pc-windows-msvc.zip` | unpack, add the folder to `PATH` |

or from source: `cargo install sci-form-cli`. Each release carries a `SHA256SUMS` file.

```bash
sci-form                       # a short guide with examples
sci-form commands              # every command, grouped by topic
sci-form examples pm3 --run    # a ready-to-run example, with its output
sci-form help pm3              # every option of one command
sci-form completions bash      # shell completion (bash, zsh, fish, powershell)
```

```bash
# Single molecule
sci-form embed "CCO" --format xyz

# Batch processing
sci-form batch -i molecules.smi -o output.sdf --format sdf --threads 8

# Parse only (no 3D)
sci-form parse "c1ccccc1"

# Gasteiger charges
sci-form charges "CCO"

# UFF energy
sci-form energy "CCO" --coords coords.json

# Version / features
sci-form info
```

Prebuilt binaries available at [GitHub Releases](https://github.com/jigonzalez930209/sci-form/releases):

| Platform | File |
|----------|------|
| Linux x86_64 | `sci-form-linux-x86_64` |
| Linux aarch64 | `sci-form-linux-aarch64` |
| macOS x86_64 | `sci-form-macos-x86_64` |
| macOS Apple Silicon | `sci-form-macos-aarch64` |
| Windows x86_64 | `sci-form-windows-x86_64.exe` |

→ [Full CLI reference](https://jigonzalez930209.github.io/sci-form/api/cli) · [Guide](https://jigonzalez930209.github.io/sci-form/guide/cli)

---

## Experimental Engine

The repository now includes an isolated experimental quantum-chemistry stack under `sci_form::experimental_2`.

### Phase Status

| Phase | Status | Scope |
|------|--------|-------|
| Phase 1 | Complete | GPU infrastructure, aligned types, CPU fallback, real WGSL compute kernels |
| Phase 2 | Complete | Gaussian basis, overlap/kinetic/nuclear/core matrices, ERIs, validation helpers |
| Phase 3 | Complete | RHF SCF loop, Löwdin orthogonalization, DIIS, Mulliken analysis, gradients, optimizer, parallel ERI |
| Phase 4 | Complete (gated) | sTDA UV-Vis, GIAO-style NMR shielding, Hessian/IR workflows |
| Phase 5 | Complete | Orbital grid evaluation, marching cubes, isosurface generation, GPU mesh path |

### Current Practical Status

- Stable production APIs remain unchanged; the experimental work is isolated behind `experimental_*` feature flags
- Real acceleration today is CPU parallelism via rayon in the ERI build path
- GPU execution is available through the `experimental-gpu` feature (wgpu/Vulkan with a CPU fallback); the numerical paths stay gated against the CPU reference
- The cross-library validation campaign gates the quantum-chemistry stack against external references (RDKit, PySCF, tblite, xtb, dftd4/s-dftd3, multicharge, pormake, YAeHMOP, MOPAC, LAMMPS, scipy, ASE, clifford, CVXPY, jsonschema): 168 recorded validation rows (165 pass, 3 method/provenance gaps, 0 fail; the Rust suite is green: 2244 tests across libraries and integration binaries, 2026-12-23). Completed 2026-10-13: PM3 exact on 24/24 MOPAC molecules, unrestricted GFN1/GFN2 (UKS) vs tblite `uhf`, torsional/inversion barriers vs literature, CPM vs LAMMPS `electrode/conp`, ReaxFF energy terms, charges and forces vs LAMMPS `reaxff`. Completed 2026-10-14 (second campaign, 44 gates in `tests/{alpha,beta}_*_validation.rs`): KS-DFT vs PySCF, BP symmetry functions, Boys/ERI vs libcint, CGA motors vs clifford, GSM string vs ASE CI-NEB, SDR vs CVXPY, live-dynamics UFF forces vs RDKit, IMD steering, EDL analytics, HTST/microkinetics, periodic meshes/Bloch, chart schemas, KPM/Mulliken, MBH harmonics, randomized Nyström, PSD Riemannian optimizer. The 2.0 follow-up adds dedicated gates for complete MMFF94 vs RDKit (F100, 2.8e-11 kcal/mol), ReaxFF analytical gradients, ERI Cholesky, typed root-API errors and the RandNLA N>500 low-rank path. The full per-method report is at [Scientific validation](https://jigonzalez930209.github.io/sci-form/validation/scientific-validation).
- Known documented limitations: PM3 convergence on long alkanes, CISD excited states are not size-consistent, transition-metal EHT parameters are validated against the literature table but not against experiment, HLA J-couplings cover C/S/N/Cl substituents in the general form, ReaxFF has parameters for C, H and O only
- Promoted to the library core (2026-10-13 → 2026-11-08): `cpm` (F95), `forcefield::reaxff` (F78), `scf::{obara_saika,screening}` (F80), `cga` (F81), `sdr` (F83), `imd` (F85), `edl` (F86), `kmesh` (F88 base), `render_bridge` (F90 base), `riemannian` (F94), `kpm` (F91), `gsm` (F82), `kinetics` (F87), `periodic_linear` (F88 adapters), `dynamics_live` (F84) and `rand_nla` (F93 + N>500). The render-bridge domain builders moved to `src/render_bridge/builders.rs`. The `alpha::`/`beta::` paths and feature flags remain as compatible aliases.

### Validation Snapshot

The experimental stack is covered by dedicated regression suites:

```bash
# Build all library + test targets
cargo check --tests

# Base experimental regression suite
cargo test --test regression test_experimental_comparison -- --nocapture

# Extended complex-molecule battery (fast active tests)
cargo test --test regression test_extended_molecules -- --nocapture

# Heavy experimental benchmarks and long-running tests
cargo test --release --test regression test_extended_molecules -- --include-ignored
```

Current verified results on this repository state:

| Command | Result |
|--------|--------|
| `cargo check --tests` | passes |
| `cargo test --test regression test_experimental_comparison` | **54 passed, 0 failed** |
| `cargo test --test regression test_extended_molecules` | **14 passed, 0 failed, 7 ignored** |

More detailed coverage notes live in [TESTING.md](https://github.com/jigonzalez930209/sci-form/blob/main/TESTING.md), and the broader project plan lives in the [documentation site](https://jigonzalez930209.github.io/sci-form/).

---

## Benchmark Results

### Conformer Generation — Diverse Molecules (131 molecules, all functional groups)

| Metric | Value |
|--------|-------|
| Parse success | 100% |
| Embed success | 97.7% |
| Geometry quality | 97.7% |
| Throughput | 60 mol/s |

### RDKit Comparison — Heavy-atom pairwise-distance RMSD

| Metric | Value |
|--------|-------|
| Average RMSD | 0.064 Å |
| Median RMSD | 0.011 Å |
| < 0.5 Å | 98.4% |
| < 0.3 Å | 94.4% |

### GDB-20 Ensemble (2000 molecules × 10 seeds vs 21 RDKit seeds)

| Metric | All-atom | Heavy-atom |
|--------|----------|------------|
| Avg RMSD | 0.035 Å | 0.018 Å |
| > 0.5 Å | 0.95% | **0.00%** |

---

## Module Overview

| Module | Description |
|--------|-------------|
| `sci_form::embed` | ETKDGv2 3D conformer generation from SMILES |
| `sci_form::embed_batch` | Parallel batch conformer generation (rayon) |
| `sci_form::parse` | SMILES → molecular graph |
| `sci_form::compute_charges` | Gasteiger-Marsili partial charges |
| `sci_form::compute_sasa` | Solvent-accessible surface area (SASA) |
| `sci_form::compute_population` | Mulliken & Löwdin population analysis (EHT) |
| `sci_form::compute_dipole` | Molecular dipole moment in Debye (EHT) |
| `sci_form::compute_esp` | Electrostatic potential grid (Mulliken charges) |
| `sci_form::compute_dos` | Density of states + PDOS (EHT orbital energies) |
| `sci_form::compute_rmsd` | RMSD after Kabsch alignment |
| `sci_form::compute_pm3` | PM3/PM3(tm) semi-empirical SCF |
| `sci_form::compute_xtb` | xTB tight binding — runs GFN2-xTB (same numbers as `compute_gfn2`) |
| `sci_form::compute_pm3_gradient` / `compute_xtb_gradient` | Energy gradients (eV/Å): PM3 stationary-density (Pulay-free, no SCF per displacement), GFN2 analytic fixed-density gradient |
| `sci_form::compute_uhf` | Unrestricted Hartree-Fock SCF |
| `sci_form::compute_rohf` | Restricted open-shell Hartree-Fock SCF |
| `sci_form::compute_uff_energy` | UFF force field energy evaluation |
| `sci_form::compute_mmff94_energy` | MMFF94 force field energy evaluation |
| `sci_form::parse_cif` | CIF crystallographic file import |
| `sci_form::write_cif` | CIF crystallographic file export |
| `sci_form::create_unit_cell` | Periodic unit cell from lattice parameters |
| `sci_form::assemble_framework` | MOF-type framework assembly from SBUs |

### Sub-modules

| Module Path | Key API |
|-------------|---------|
| `sci_form::eht` | `solve_eht()`, `EhtResult`, `evaluate_orbital_on_grid_chunked()`, `marching_cubes()` |
| `sci_form::pm3` | `compute_pm3()`, PM3/PM3(tm) SCF, Gaussian core-core corrections |
| `sci_form::xtb` | `compute_xtb()` (GFN2), `xtb::gfn0` (faithful GFN0), `xtb::gfn1`, `xtb::gfn2`, `compute_xtb_gradient()` |
| `sci_form::scf::uhf` | `run_uhf()`, `run_rohf()`, open-shell SCF with spin contamination analysis |
| `sci_form::hf` | `solve_hf3c()`, CISD, `mo_transform::ao_to_mo_transform()` |
| `sci_form::esp` | `compute_esp_grid_parallel()`, `esp_color_map()`, `esp_grid_to_colors()`, `export_cube()`, `read_cube()` |
| `sci_form::dos` | `compute_dos()`, `compute_pdos()`, `dos_mse()`, `export_dos_json()` |
| `sci_form::alignment` | `align_coordinates()`, `align_quaternion()`, `compute_rmsd()` |
| `sci_form::forcefield` | `build_uff_force_field()`, `Mmff94Builder::build()` |
| `sci_form::charges::gasteiger` | `gasteiger_marsili_charges()` |
| `sci_form::charges_eeq` | `compute_eeq_charges()` — improved Gaussian damping |
| `sci_form::surface::sasa` | `compute_sasa()` |
| `sci_form::materials` | `UnitCell`, `Sbu`, `Topology`, `assemble_framework()` |
| `sci_form::materials::cif` | `parse_cif()`, `write_cif()`, `CifStructure`, `CifAtomSite` |
| `sci_form::nmr` | `predict_nmr_shifts()`, `predict_j_couplings()` (2J–5J) |
| `sci_form::smirks` | `apply_smirks()`, `apply_smirks_multi()`, `parse_smirks()` |
| `sci_form::stereo` | `analyze_stereo()` — R/S, E/Z, helical, atropisomeric |
| `sci_form::population` | `compute_population()`, `compute_bond_orders()`, parallel variants |
| `sci_form::transport` | `pack_batch_arrow()`, `ChunkedIterator`, `WorkerTask` |

---

## The Conformer Pipeline

sci-form implements ETKDGv2 (Experimental Torsion Knowledge Distance Geometry):

1. **SMILES Parsing** → Molecular graph with atoms, bonds, hybridization  
2. **Bounds Matrix** → 1-2, 1-3, 1-4, and VdW distance bounds from topology  
3. **Triangle Smoothing** → Floyd-Warshall triangle inequality enforcement  
4. **Distance Picking** → Random distances from smoothed bounds (MinstdRand)  
5. **Metric Matrix Embedding** → Eigendecomposition → 4D coordinates  
6. **Bounds Force Field** → BFGS minimization in 4D to satisfy distance constraints  
7. **Projection to 3D** → Drop lowest-variance dimension  
8. **ETKDG 3D Refinement** → Force field with CSD torsion preferences (846 patterns)  
9. **Validation** → Tetrahedral centers, planarity, double-bond geometry

See the [algorithm documentation](https://jigonzalez930209.github.io/sci-form/algorithm/overview) for mathematical derivations and diagrams.

---

## Building from Source

```bash
# Library + CLI
cargo build --release

# Python bindings
cd crates/python && pip install maturin && maturin develop --release

# WASM bindings
cd crates/wasm && ./build.sh --web-only --web-features "parallel experimental-gpu"

# With parallel feature
cargo build --release --features parallel
```

---

## Testing

```bash
# All unit tests
cargo test --lib

# Smoke battery (CI gate)
cargo test --release --test ci -- --nocapture

# Full integration suites
cargo test --release --test regression -- --nocapture
cargo test --release --test analysis -- --nocapture
cargo test --release --test debug -- --nocapture
cargo test --release --test benchmarks -- --nocapture

# Lint & format
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
```

---

## Releasing a New Version

Use the provided bump script. It updates all version strings, commits, tags, and pushes:

```bash
# Auto-increment patch (2.3.0 → 2.3.1)
./scripts/bump_version.sh

# Set a specific version
./scripts/bump_version.sh 2.0.1
```

This updates versions in:
- `Cargo.toml` (root lib)
- `crates/cli/Cargo.toml`
- `crates/python/Cargo.toml`
- `crates/wasm/Cargo.toml`
- `crates/python/pyproject.toml`
- `crates/wasm/pkg/package.json`
- `pkg/package.json` & `pkg-node/package.json`

Then creates a `vX.Y.Z` git tag, which triggers the [release workflow](https://github.com/jigonzalez930209/sci-form/blob/main/.github/workflows/release.yml) to publish to **crates.io**, **PyPI**, and **npm** automatically.

The workflow refuses to publish a tag that does not match the manifest
versions, so a mismatch fails fast instead of shipping mislabelled artefacts.
Before tagging, walk through the [release checklist](https://jigonzalez930209.github.io/sci-form/release-checklist-2.3).
The local gate builds the test binaries once and runs them in a bounded pool
(`SCI_FORM_TEST_JOBS`, default 8, x `SCI_FORM_TEST_THREADS`, default 3); set it to 1 to reproduce the historical
serial execution.

**Required repository secrets:**

| Secret | Used for |
|--------|----------|
| `CARGO_REGISTRY_TOKEN` | Publishing to crates.io |
| `PYPI_API_TOKEN` | Publishing to PyPI (`sci-form-rs`) |
| `NPM_TOKEN` | Publishing to npm (`sci-form-wasm`) — must be a **Granular Automation token** |

---

## License

MIT
