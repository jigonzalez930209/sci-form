# Stage 3 → 4 Architectural Blueprint: Modular Workspace & Competitive Physics (`v3.0`)

> **Status:** Implemented on branch `dev`. Workstream B is closed: D4
> two-body/ATM wiring, five-point parity and tblite energy-surface parity at
> `1.44e-7 eV/Å` worst. The measured evidence is recorded in
> [`docs/stage-4-implementation.md`](./stage-4-implementation.md#workstream-b-closure).
> **Parent roadmap:** [`docs/maturity-roadmap.md`](./maturity-roadmap.md)

## Overview

Stage 3 → 4 (`v3.0`) transforms `sci-form` from a single large crate into a modular Cargo workspace with analytical tight-binding gradients, industry-standard chemical IO, production external-weight ML potentials, and JSON-free modular WASM bundles.

---

## Workstream A — Cargo Workspace Decomposition & `xtalforge` Boundary

### Target Crate Dependency DAG

```
                 ┌──────────────────────────┐
                 │      sci-form-core       │
                 │ (graph, SMILES/SMARTS,   │
                 │  geometry, units, IO)    │
                 └────────────┬─────────────┘
                              │
       ┌──────────────┬───────┴───────┬───────────────┐
       ▼              ▼               ▼               ▼
sci-form-conformer  sci-form-ff   sci-form-qm   (optional: xtalforge-core)
 (ETKDG, distgeom,  (UFF, MMFF94,  (EHT, PM3,
  alignment, RMSD)   EEQ, L-BFGS)   xTB, HF, DFT)
       │              │               │
       └──────────────┴───────┬───────┘
                              ▼
             ┌────────────────┴────────────────┐
             ▼                                 ▼
   sci-form-spectroscopy               sci-form-dynamics
   (IR, NMR, UV-Vis,                   (MD, NEB, GSM,
    Raman, EPR, XPS)                    metadynamics, OPES)
             │                                 │
             └────────────────┬────────────────┘
                              ▼
                     sci-form (facade)
          (re-exports + feature flags + bindings)
```

### Module-to-Crate Mapping

| Target Sub-crate | Existing `src/*` Modules | Notes |
| :--- | :--- | :--- |
| `sci-form-core` | `geometry` *(Stage 3)*, `units` *(Stage 3)*, `error`, `graph`, `smiles`, `canonical_smiles`, `smarts`, `smirks`, `rings`, `stereo`, `topology`, `io` *(new)* | Zero QM/FF dependencies; ultra-fast compile time |
| `sci-form-conformer` | `conformer`, `distgeom`, `etkdg`, `alignment`, `clustering`, `sdr` | Stable cheminformatics core |
| `sci-form-ff` | `forcefield` (UFF, MMFF94, ReaxFF), `charges`, `charges_eeq`, `dispersion`, `solvation`, `solvation_alpb`, `surface`, `optimization` | Compact WASM target without quantum code |
| `sci-form-qm` | `eht`, `pm3`, `xtb`, `scf`, `hf`, `dft`, `mp2`, `dos`, `esp`, `population`, `dipole`, `kpm`, `rand_nla`, `cpm`, `edl`, `qmmm` | Isolated numerical auditing and feature gates |
| `sci-form-spectroscopy` | `ir`, `nmr`, `nmr_all`, `spectroscopy`, `raman`, `vcd_roa`, `epr`, `xps` | Independent property pipelines |
| `sci-form-dynamics` | `dynamics`, `dynamics_live`, `imd`, `gsm`, `kinetics`, `kmc`, `enhanced_sampling`, `enhanced_sampling_multi`, `free_energy`, `networks`, `reactivity` | Decouples samplers from energy engines via trait |
| `sci-form` *(facade)* | Re-exports all enabled sub-crates, preserving existing `sci_form::*` paths | Top-level bindings (`crates/{cli,python,wasm}`) depend on facade or specific sub-crates |

### `xtalforge` Boundary (`src/materials/`)
- `src/materials/` currently embeds 532 KB including `space_group_table.rs` (288 KB), `cell.rs`, `cif.rs`, `assembly.rs`, `variable_cell.rs`, plus `kmesh.rs` and `periodic_linear/`.
- **Plan:** Extract/delegate crystallographic space groups, unit-cell operations, and framework assembly behind a `periodic` feature flag backed by `xtalforge-core` (or a thin adapter trait), eliminating duplicate maintenance between `sci-form` and `xtalforge`.

### Test Design (Workstream A)
- Per-crate `cargo check -p <subcrate>` and `cargo test -p <subcrate> --lib` CI matrix.
- Compile-time benchmark comparing `sci-form-conformer` vs full `sci-form` (target: `> 40%` compile-time reduction).
- Facade re-export parity test ensuring public paths in `sci-form` remain intact.

---

## Workstream B — Analytical Gradients for xTB (GFN1 / GFN2)

### Current State
- `src/xtb/gradients.rs` computes gradients via warm-started central finite differences ($O(6N)$ SCC evaluations per gradient), making geometry optimization and MD $O(N)$-times slower than `tblite`/`xtb`.

### Planned Implementation
1. **`src/xtb/sto_overlap.rs`:** Add analytical nuclear derivatives of STO-nG overlap integrals $\partial S_{\mu\nu} / \partial R_A$ (and multipole integrals $\partial \langle \mu | r_\alpha | \nu \rangle / \partial R_A$, $\partial \langle \mu | r_\alpha r_\beta | \nu \rangle / \partial R_A$ for GFN2).
2. **`src/xtb/gfn1.rs` & `src/xtb/gfn2.rs`:** Compute the converged energy-weighted density matrix $W_{\mu\nu} = \sum_i n_i \epsilon_i C_{\mu i} C_{\nu i}$ and evaluate:
   - Extended Hückel / Wolfsberg–Helmholtz Hamiltonian derivative + Pulay force term $-2 \sum_{\mu\nu} W_{\mu\nu} \frac{\partial S_{\mu\nu}}{\partial R_A}$.
   - Shell-resolved isotropic electrostatic derivative (GFN1/GFN2) and anisotropic dipole/quadrupole CAMM derivatives (GFN2).
   - Repulsion energy derivative and halogen-bond correction derivative.
   - Coordination-number ($\text{CN}$) chain rule contribution $\sum_B \frac{\partial E}{\partial \text{CN}_B} \frac{\partial \text{CN}_B}{\partial R_A}$.
3. **`src/xtb/d4.rs`:** Analytical nuclear gradients of the DFT-D4 dispersion energy (including $\partial \text{CN} / \partial R_A$ and charge-dependent $C_6$ derivatives).
4. **`src/xtb/gradients.rs`:** Replace finite differences in `compute_xtb_gradient` with the $O(1)$ analytical engine for GFN1 and GFN2 (retaining finite differences only as a test oracle).

### Test Design (Workstream B)
- `tests/xtb_analytical_gradients.rs`:
  1. **Finite-difference parity:** `max |g_analytical - g_fd| < 1e-6 eV/Å` across neutral, charged, polar, aromatic, and transition-metal molecules.
  2. **`tblite` oracle parity:** compare analytical GFN1/GFN2 gradients against `tblite` reference fixtures.
  3. **Invariance laws:** net force $\sum_i F_i \approx 0$ (`< 1e-10`) and net torque $\sum_i r_i \times F_i \approx 0$ (`< 1e-10`).
  4. **Speedup benchmark:** verify $\ge 10\times$ wall-clock speedup vs finite differences on $N \ge 30$ atoms.

---

## Workstream C — Standard Chemical IO & Production MLIP

### 1. Standard Chemical IO (`src/io/` → `sci-form-core`)
- **Files:** `src/io/{mod.rs, sdf.rs, pdb.rs, mmcif.rs, xyz.rs, qcschema.rs}`.
- **Capabilities:**
  - Tolerant readers and writers for **SDF/MOL** (V2000 & V3000, preserving bond orders, charges, and SD properties), **PDB** (ATOM/HETATM/CONECT/MODEL), **mmCIF**, and **extended XYZ** (lattice + per-atom forces/charges).
  - **QCSchema JSON** (`AtomicInput` / `AtomicResult`) serialization for interoperability with QCElemental / QCEngine.

### 2. Production MLIP (`src/mlip.rs`, `src/mlip_onnx.rs`)
- Remove all toy/test weights from the main repository and default builds.
- Support loading external trained models from `.safetensors` or ONNX (`tract-onnx` / optional `ort`), with a JSON manifest specifying element mapping, cutoff, and expected SHA-256 checksum.

### Test Design (Workstream C)
- Round-trip IO tests (parse → write → parse) for SDF V2000/V3000, PDB, mmCIF, extended XYZ, and QCSchema JSON.
- Malformed-input tests ensuring `SciFormError` (zero panics) on truncated or corrupted files.
- QCSchema schema validation test against the official JSON Schema.
- External-weight MLIP inference test using a small test fixture loaded from disk (never embedded in the library crate).

---

## Workstream D — Professional Modular WASM

### Current State
- `crates/wasm/src/` exposes ~270 `pub fn`s, the majority serializing inputs/outputs as JSON strings, and ships a single monolithic WASM binary.

### Planned Changes
1. **Zero-JSON hot paths (`crates/wasm/src/{embed,forcefield,eht,electronic,dynamics}.rs`):**
   - Standardize typed-array entry points (`Float64Array`, `Uint8Array`, `Uint32Array`) and direct linear-memory buffer views for coordinates, elements, energies, gradients, ESP grids, and MD trajectories.
2. **Modular npm/WASM packages (`crates/wasm/`):**
   - `@sci-form/conformer` (built on `sci-form-conformer` + `sci-form-ff`, target `< 500 KB` Brotli-compressed).
   - `sci-form-wasm` (full suite including QM & spectroscopy).
3. **Browser parallelism (`crates/wasm/src/lib.rs`, `crates/wasm/js/`):**
   - Optional `wasm-bindgen-rayon` initialization when `crossOriginIsolated === true` (COOP/COEP headers present), with automatic graceful fallback to single-threaded execution when unavailable.

### Test Design (Workstream D)
- CI bundle-size gate asserting `@sci-form/conformer` `.wasm` is `< 500 KB` Brotli-compressed.
- Node.js + Playwright browser tests verifying bit-identical outputs between typed-array APIs and legacy JSON APIs, and verifying automatic single-thread fallback when `SharedArrayBuffer` is disabled.
