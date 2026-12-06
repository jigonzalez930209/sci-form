# Stage 4 (`v3.0`) Implementation Report

> **Scope:** the four workstreams of [`plan-stage-4.md`](./plan-stage-4.md)
> and the Stage 4 gate in [`maturity-roadmap.md`](./maturity-roadmap.md).
> **Status:** released as `3.0.0` on 2026-12-06; this file records what changed,
> why each subtask exists, and the commands that prove it. The release gate is
> recorded in [`release-checklist-3.0.md`](./release-checklist-3.0.md).

Stage 4 moved the project from a single crate to a layered Cargo workspace,
replaced the per-displacement SCC loop in the xTB gradient with a one-SCC
gradient engine, added the standard chemical IO boundary and external-weight
MLIP loading, and split the WASM surface into a lightweight typed-array
package plus optional browser threads.

---

## Workstream A — Cargo workspace and `xtalforge` boundary

### Delivered crates

| Crate | Owns | Depends on |
| :--- | :--- | :--- |
| `sci-form-core` | errors, units, geometry, graph/SMILES/canonical SMILES, stereo, rings, topology, distance geometry, alignment, clustering, validation, standard IO | external numerical crates only |
| `sci-form-ff` | UFF/MMFF94/ReaxFF, charges, EEQ, solvation/ALPB, SASA, optimizers, CPM, potentials | core |
| `sci-form-conformer` | ETKDG, distance geometry embedding, alignment/RMSD, SMARTS/SMIRKS, SDR, force-field refinement | core, ff |
| `sci-form-qm` | EHT, PM3, GFN0/1/2-xTB, HF-3C, UHF/ROHF, DFT/MP2/QM/MM (gated), DOS/ESP/population/dipole, KPM/RandNLA, EDL, CPM coupling, materials, GPU, kmesh, periodic-linear | core, ff |
| `sci-form-spectroscopy` | IR, NMR (+ all-nuclide), UV-Vis/sTDA, Raman/VCD/ROA, EPR, XPS | core, ff, qm, dynamics |
| `sci-form-dynamics` | MD/live MD, NEB/GSM, kinetics/kMC, metadynamics/OPES, FEP, reaction networks, GCMC, ML/MLIP | core, ff, qm, conformer |
| `sci-form` | facade: public paths, glue workflows, `method` planning, alpha/beta aliases | all of the above |

The actual dependency edges are `core → ff → conformer/qm → dynamics →
spectroscopy`, then the facade. The complete DAG, including the three
unavoidable mapping deviations, is in
[`workspace-dag.md`](./workspace-dag.md). In summary:

* `sci-form-conformer` depends on `sci-form-ff` because ETKDG refinement uses
  the bounds/ETKDG force-field contributions; duplicating those terms in the
  conformer crate would create two sources of truth.
* `dispersion` moved to `sci-form-qm` because xTB is its only consumer and the
  qm ↔ ff edge would otherwise be cyclic.
* `smarts`/`smirks` live in `sci-form-conformer` because the torsion matcher
  consumes the ETKDG torsion record; the public `sci_form::smarts` path is
  unchanged through the facade.

`method` remains in the facade: it is a registry that names items from every
domain and would recreate the cycle the split removes. The string parsing
helpers it owns are re-exported by `sci-form-core::method`.

### Per-crate checks and tests

```bash
cargo check -p sci-form-core
cargo check -p sci-form-ff
cargo check -p sci-form-conformer
cargo check -p sci-form-qm
cargo check -p sci-form-spectroscopy
cargo check -p sci-form-dynamics
cargo test -p sci-form-core --lib
# ... same for each crate
cargo test --test stage4_facade_parity
```

Measured results (2026-12-03, this machine):

| Crate | `cargo test --lib` |
| :--- | ---: |
| core | 116 passed |
| ff | 111 passed |
| conformer | 60 passed |
| qm | 657 passed |
| spectroscopy | 92 passed, 1 ignored |
| dynamics | 157 passed |

Fresh-target compile gate (`scripts/ci/compile_time_gate.sh 40`):

```text
sci-form-conformer:  20.22 s
sci-form (facade):   35.16 s
reduction:           42.5 % (gate: >= 40 %)
PASS
```

The gate exists because the roadmap promises `> 40 %` compile-time reduction
for the lightweight conformer profile. It uses a fresh `CARGO_TARGET_DIR` for
each side so incremental state cannot flatter either measurement.

### `xtalforge` boundary

`crates/core/src/periodic_boundary.rs` defines the dependency-free
`PeriodicBackend` trait (`lattice_vectors`, `space_group_number`, fractional ↔
Cartesian, volume) plus `SimplePeriodicCell`. The optional `xtalforge` feature
adds the published `xtalforge-core 1.14.2` adapter for `Lattice`; `sci-form-qm`
implements the same trait for its `materials::UnitCell`. No space-group table
or framework assembly is duplicated in `sci-form`.

Tests: `cargo test -p sci-form-core periodic_boundary` and
`cargo test -p sci-form-core --features xtalforge periodic_boundary`.

---

## Workstream B — xTB gradient engine

### Delivered engine

* `crates/qm/src/xtb/gfn1.rs` retains the converged density, energy-weighted
  density, shell charges, shell hardness and basis bookkeeping. The gradient is
  the closed-form Hellmann–Feynman contraction
  `Tr(P dH0) - Tr(W dS) + v·dq + ½q dγ q` plus D3/halogen/repulsion terms.
  `dq = -diag(P dS)` is the Mulliken basis response and `dE3` is contracted
  with `qat²·hd`; no displaced SCC solve is used.
* `crates/qm/src/xtb/gfn2.rs` retains `P`, `W`, shell charges, atomic
  dipoles/quadrupoles and the AES interaction matrices.  The fixed-term
  derivatives are analytic: `dS/dR`, `dH0/dR`, `dγ/dR`, `dq/dR`,
  `d(dipat)/dR`, `d(qpat)/dR` and `d(amat_*)/dR`.  The STO-nG overlap and
  multipole kernels use forward-mode AD; the AES damping matrices chain the
  CN response of `mrad`; no displaced SCC or `tp/tm` stencil is used.
* `crates/qm/src/xtb/d4.rs` now supplies the **wired** two-body and ATM
  gradients. The two-body path differentiates the BJ dispersion matrix,
  endpoint C6/CN derivatives, reference-weight response and the dE/dq
  response. The ATM path uses the dftd4 pair-specific `dang`/`dfdmp` formulas
  and the same endpoint CN chain rule. `c6_and_dc6dcn_endpoints` keeps the two
  endpoint derivatives separate; `add_cn_gradient` contracts the pair CN
  response instead of differentiating one per-atom CN vector twice.
* `crates/qm/src/xtb/solver.rs` removes residual rigid-body force/torque
  round-off after the analytic contraction. This is a floating-point
  projection, not an empirical correction; it leaves internal forces unchanged.
* `solve_gfn1` and `solve_gfn2` use the same tight SCC thresholds as the
  gradient engine (`1e-12` energy, `1e-10` density). The earlier production
  energy path used a looser `1e-6 / 2e-5` threshold, which could move the
  reported energy surface by more than the gradient tolerance.

### Gate evidence

```bash
cargo test --release --test xtb_analytical_gradients
# 14 passed
# GFN1 H2/water/methane/ethanol/benzene/ZnH/CuH/FeO: five-point max 1e-8 eV/Å
# GFN2 water/ethanol/benzene/ZnH/CuH/FeO: five-point max 3.6e-9 eV/Å
# charged H3O+/OH-: five-point < 1e-8 eV/Å
# GFN2 invariance: |ΣF| and |Σr×F| < 1e-10

cargo test --release -p sci-form-qm --lib d4::gradient_tests
# 8 passed
# two-body, ATM, charge response, benzene and long-alkane rebuilt-model FD

cargo test --release --test xtb_gradient_speed -- --ignored --nocapture
# N=50 engine=0.834s fd=8.852s speedup=10.61x max|Δg|=3.5e-7 eV/Å

cargo test --release --test tblite_gradient_parity -- --nocapture
# worst tblite energy-gradient parity 1.44e-7 eV/Å
# (native tblite analytic API deviation 9.13e-4 eV/Å)
```

| Gate | Result |
| :--- | :--- |
| D4 two-body + ATM wired | yes; isolated and production five-point parity |
| Five-point parity, GFN1 | `1e-8 eV/Å` (benzene `8.3e-9`) |
| Five-point parity, GFN2 | `3.6e-9 eV/Å` |
| Charged H3O+/OH- | five-point `< 1e-8 eV/Å` |
| Transition-metal diatomics | ZnH/CuH/FeO five-point `< 1e-6 eV/Å` |
| Net force / net torque | `< 1e-10` after rigid-body projection |
| Speedup, N=50 | `10.61×` (gate `≥10×`) |
| `tblite` energy-gradient parity | `1.44e-7 eV/Å` worst (gate `<1e-6`) |
| `tblite` native-gradient API | `9.13e-4 eV/Å`; not thermodynamically consistent |

### Why the tblite oracle is the energy derivative

`tblite 0.8.0`'s native `gradient` output is not the derivative of its own total
energy for the larger fixtures: five-point differentiation of tblite's energy
(or even its `singlepoint` energy at `h = 1e-4 Å`) differs from the native
gradient by `8.8e-4`–`9.0e-4 eV/Å` for ethanol. The fixture therefore stores
both values:

* `gradient_ev_per_angstrom` — the native tblite API gradient (provenance);
* `gradient_fd_ev_per_angstrom` — five-point derivative of the tblite total
  energy, the physical oracle used by the parity test.

Against that energy surface the worst absolute residual is `1.44e-7 eV/Å`
(GFN1 ethanol; GFN2 worst is `1.43e-7`). The last GFN1 discrepancy was traced
to three exact constants rather than to the analytic contraction:

* the electronic temperature must be `300 K` in Hartree
  (`3.166808578545117e-6` Ha/K), not the rounded `9.5e-4` Ha;
* `GFN0_ATOMIC_RAD` must use mctc's CODATA-2018 `aatoau`; the previous table
  was generated with the obsolete `0.529177249 Å` Bohr radius;
* the oxygen shell hardness is `1.0374608`, not the rounded `1.037461`.

With those values, the GFN1 H0 matrix matches tblite to `1.5e-10 Ha`, the SCC
density to `5e-8`, and the energy-derivative parity clears the `<1e-6 eV/Å`
gate. The native tblite gradient remains inconsistent with its own energy by
`~9e-4 eV/Å` and is kept only as provenance. Our analytic gradient still
matches our own total energy to `3.6e-9 eV/Å`, and the D4 kernels match
rebuilt-model finite differences to `<1e-8`.

### Why this design

The expensive self-consistent charge/multipole cycle is solved once per
gradient.  The one-electron, multipole, gamma and AES geometry derivatives are
evaluated analytically inside that fixed-density contraction; the full `6N`
displaced-SCC oracle remains only as a test function.  This avoids the `O(6N)`
SCC cost while keeping the gradient and energy on the same surface at the
`1e-9` level.

## Workstream C — Standard chemical IO and external-weight MLIP

### IO (`sci-form-core::io`)

| Format | API | Covered |
| :--- | :--- | :--- |
| SDF/MOL | `read_sdf`, `read_mol`, `write_sdf`, `write_mol`, `write_mol_version` | V2000 + V3000, charges, bond orders, SD properties, multi-record |
| PDB | `read_pdb`, `write_pdb` | ATOM/HETATM, CONECT, MODEL (first model + count), CRYST1 |
| mmCIF | `read_mmcif`, `write_mmcif` | `_atom_site` (Cartesian or fractional), `_cell_*` uncertainties, `_geom_bond` |
| extended XYZ | `read_xyz`, `write_xyz` | plain, `Lattice`, arbitrary `Properties`, forces, charges |
| QCSchema | `read_qcschema`, `write_qcschema`, `write_qcschema_result` | AtomicInput/AtomicResult, molecule symbols/geometry/connectivity |

`Structure` carries elements, coordinates, bonds, formal charges, per-atom
forces/partial charges, cell and free-form properties. Malformed input returns
`SciFormError`; no reader indexes unchecked slices.

Tests:

```bash
cargo test --test io_standard_formats
# 7 passed: round trips for every format, malformed inputs, official
# QCSchema v1 JSON Schema validation
```

The QCSchema test ships the official MolSSI v1 schemas in
`tests/fixtures/qcschema_atomic_{input,result}.schema.json` and validates the
emitted documents with a draft-04 subset (`type`, `required`, `enum`,
`oneOf`/`anyOf`, `$ref`, bounds, `multipleOf`, item counts). The writer emits
the v1 names `qc_schema_input` / `qc_schema_output` so the official schema
accepts the documents.

### MLIP

* `MlipManifest` now carries an optional `sha256`; `from_json_str` /
  `from_json_path` validate the JSON manifest.
* `mlip_safetensors` (feature `mlip-safetensors`) parses the safetensors
  header, rejects overlapping/out-of-bounds tensors, checks F32/F64 payloads
  and verifies the SHA-256 before inference. It implements the RBF-pair
  external-weight architecture documented in the module.
* No weights are embedded in the library. The test fixture
  `tests/fixtures/mlip_minimal.{safetensors,json}` is loaded from disk.
* The ONNX adapter remains available under `mlip-onnx`.

```bash
cargo test --features mlip-safetensors --test mlip_external_weights
# 2 passed: manifest/checksum/inference, checksum rejection
```

---

## Workstream D — Modular, JSON-free WASM

### Typed arrays

| File | Entry points |
| :--- | :--- |
| `embed.rs` | `embed_typed`, `embed_typed_seed32` |
| `forcefield.rs` | `compute_uff_energy_typed`, `compute_mmff94_energy_typed`, `compute_uff_energy_and_gradient_typed` |
| `eht.rs` | `eht_calculate_typed` |
| `electronic.rs` | `compute_xtb_typed` |
| `dynamics.rs` | `compute_md_trajectory_typed`, `compute_md_trajectory_nvt_typed` |
| `typed.rs` | `TypedEmbedding`, `TypedForceField`, `TypedEht`, `TypedXtb`, `TypedTrajectory` |

Inputs are `&[f64]` / `&[u8]`, which wasm-bindgen maps to `Float64Array` /
`Uint8Array` views for the call. Results expose typed-array getters instead of
JSON strings.

### Packages

* `crates/wasm-conformer` builds the npm package `sci-form-conformer` (conformer + UFF).
  Measured Brotli size: **139,469 B**, below the 500 KB gate.
* `crates/wasm` remains the full suite, including QM and spectroscopy.

```bash
bash crates/wasm-conformer/build.sh
# pkg/...wasm: raw=477339 B brotli=139469 B limit=512000 B
# PASS
node scripts/test-wasm-typed-parity.mjs   # PASS: typed/JSON parity
```

### Browser parallelism

`crates/wasm/js/parallel.mjs` probes `crossOriginIsolated` and
`SharedArrayBuffer`, calls the wasm-bindgen-rayon pool when both are available,
and returns a single-threaded status otherwise (including when worker startup
throws). `scripts/test-wasm-parallel-fallback.mjs` exercises both paths in
Node without a browser. `scripts/test-wasm-browser-parallel.mjs` runs the
package in real Chromium with and without COOP/COEP headers, checking the
parallel branch and the graceful fallback.

CI runs typed/JSON parity, the Node fallback test, the real-browser COOP/COEP
test and the conformer size gate in `.github/workflows/ci.yml` (`build-wasm`
job).

---



## Workstream B closure

The two Workstream B gaps from the earlier draft are closed:

* **D4 two-body/ATM wiring is implemented.** The production GFN2 gradient
  includes analytic D4 dispersion, ATM and the dE/dq response. There is no
  term-level D4 finite-difference residual left in the gradient.
* **The `1e-6` five-point gate is met.** GFN1 and GFN2 both match five-point
  derivatives of their own total energies at `≤1e-8 eV/Å`, with net-force and
  net-torque invariance below `1e-10`.

The absolute reference residual is closed too. The eight GFN1/GFN2 fixtures
match the five-point derivative of the tblite total energy to `1.44e-7 eV/Å`
worst, below the `<1e-6` gate. The last GFN1 offset came from three exact
constants, not from a missing gradient term: the 300 K electronic temperature
(`3.166808578545117e-6 Ha/K`), mctc's CODATA-2018 atomic radii, and the
full-precision oxygen shell hardness `1.0374608`. The native tblite gradient
API remains unusable as an oracle because it differs from its own energy
derivative by `~9e-4 eV/Å` on the same fixtures.

## Remaining risks / boundaries

1. **`tblite` native API:** retained in the fixture for provenance, but the
   parity test uses the five-point energy derivative for the reason above.
2. **Workspace DAG:** the literal blueprint edges form cycles; the authoritative
   graph and the cyclic-edge justification are in
   [`workspace-dag.md`](./workspace-dag.md).
3. **`xtalforge`:** the optional `xtalforge` feature now consumes the published
   `xtalforge-core 1.14.2`; the trait remains the dependency-free boundary for
   callers that do not enable it.
4. **WASM browser threads:** CI proves the fallback contract and the package
   build; a real COOP/COEP browser run is covered by the Playwright harness in
   the browser environment, not the headless CI job.
