# Beta Modules

The beta tier now contains one gated research line, the Mobile Block Hessian,
plus compatibility aliases for methods that have moved to core. The old
`beta::*` paths still compile; the implementations live at the top-level
modules.

## Module map

| Module | State | What it does |
|---|---|---|
| Kernel Polynomial Method | core (`beta-kpm` alias) | Chebyshev density of states and stochastic Mulliken charges |
| Mobile Block Hessian | gated (`beta-mbh`) | Reduced vibrational analysis with rigid blocks |
| Randomized eigensolver | core (`beta-randnla` alias) | Nyström sketch plus low-rank path for large EHT problems |
| Riemannian geometry | core | Positive-semidefinite projection and manifold optimization |
| Constant Potential Method | core (`beta-cpm` alias) | Charge equilibration at a fixed electrode potential |

## Validation at a glance

The full report, including the confidence region of every method, is in
[Scientific validation](/validation/scientific-validation).

| Module | Compared with | Measured separation | Confidence region | Main limitation |
|---|---|---|---|---|
| Mobile Block Hessian | analytic diatomic stretches plus the full Hessian | stretch 1.3e-5 SI; zero modes ≤5 cm⁻¹; benzene 24/36 degrees of freedom | diatomic and benzene-sized systems | experimental reference is ±2 cm⁻¹ (Ghysels); global-minimum integration is not covered |
| Kernel Polynomial Method | NumPy `eigh` on GOE and gapped spectra | moments 3.5e-15; DOS L2 1.7e-14; Mulliken 3.8e-5 gapped / 2.6e-2 finite-T | gapped spectra, sparse matrices up to 5000 sites | T=0 gapless spectra show Gibbs ringing; stochastic noise |
| Randomized eigensolver | exact symmetric eigensolver | rank-N/4 3.8e-4 with power iterations; N=600 low-rank 9.6e-4 | near-identity/gapped EHT, k ≥ N/4, lowest 4 states | full-spectrum path uses the exact fallback; clustered spectra degrade |
| Riemannian geometry | NumPy + SciPy L-BFGS-B | projection 8.2e-12; Frobenius distance 2.2e-16 | small positive-semidefinite matrices | `psd_distance` is a Frobenius proxy, not the affine-invariant geodesic; first-order retraction |
| Constant Potential Method | LAMMPS `fix electrode/conp` | plate charge ratio 0.999; per-atom cosine 1.000 | graphene bilayer, 3×3 cells, V = ±0.5/1/2 V | free-atom parameters, not fitted to electrodes |

---

## Kernel Polynomial Method (core, `beta-kpm` alias)

> Promoted to core on 2026-11-07. Use `sci_form::kpm`; the old
> `sci_form::beta::kpm` path remains as an alias.

**Module:** `sci_form::kpm` (core since 2026-11-07; F91 validated: moments 3.5e-15, DOS 1.7e-14, Mulliken; sparse CSR 5000 sites)

Computes the density of states (DOS) and Mulliken charges using a **Chebyshev polynomial expansion** of the Hamiltonian. Avoids diagonalization entirely, achieving $O(N)$ cost for sparse systems; the default configuration uses the exact trace.

### Theory

$$\rho(E) \approx \frac{2}{\pi a} \sum_{k=0}^{M} g_k^{(M)} \mu_k \frac{T_k\!\left(\frac{E-b}{a}\right)}{\sqrt{1 - \left(\frac{E-b}{a}\right)^2}}$$

where $\mu_k = \frac{1}{n_v}\sum_v r_v^T T_k(\tilde{H}) r_v$ are stochastic moments and $g_k^{(M)}$ is the Jackson damping kernel.

### Rust

```rust
use sci_form::eht::{
    atom_valence_electrons, build_basis, build_hamiltonian, build_overlap_matrix, solve_eht,
};
use sci_form::kpm::{compute_kpm_dos, compute_kpm_mulliken_atoms, KpmConfig};

let config = KpmConfig::default(); // order 100, exact trace (n_vectors = 0)

let basis = build_basis(&elements, &positions);
let overlap = build_overlap_matrix(&basis);
let hamiltonian = build_hamiltonian(&basis, &overlap, None);

// DOS needs an explicit energy grid.
let dos = compute_kpm_dos(&hamiltonian, &config, -30.0, 5.0, 500);
// dos.energies, dos.total_dos, dos.e_min, dos.e_max, dos.order

// Atom-resolved Mulliken charges: Z is the EHT valence count (O = 6),
// not the atomic number, and every basis function must map to its atom.
let eht = solve_eht(&elements, &positions, None)?;
let nuclear_charges: Vec<f64> = elements
    .iter()
    .map(|&z| atom_valence_electrons(z) as f64)
    .collect();
let orbital_atom: Vec<usize> = basis.iter().map(|orbital| orbital.atom_index).collect();
let mulliken = compute_kpm_mulliken_atoms(
    &hamiltonian,
    &overlap,
    eht.n_electrons,
    &nuclear_charges,
    &orbital_atom,
    &config,
)?;
// mulliken.charges (per atom), mulliken.orbital_populations (per basis function),
// mulliken.n_electrons_kpm, mulliken.fermi_level
```

The populations equal those from diagonalisation for any `config.order`. At
`temperature: 0` the expansion is purified to the projector on the occupied
states; electrons that do not fill a degenerate level are spread evenly over it.
At `temperature > 0` the expansion is made at a high temperature, where it
converges, and cooled with the exact identity
$f(2x) = f^2 / (f^2 + (1-f)^2)$ of the Fermi function. The populations use dense
matrices, so their cost grows as $O(N^3)$. The DOS keeps the resolution of the
expansion.

`compute_kpm_mulliken(h, s, n_electrons, nuclear_charges, config)` remains for
models with one basis function per atom (for example a Hückel chain). It is
not the EHT path: an atom with several basis functions would be counted once
per orbital.

### WASM / TypeScript

```typescript
import { beta_compute_kpm_dos, beta_compute_kpm_mulliken } from 'sci-form-wasm/beta';

const dosResult = JSON.parse(beta_compute_kpm_dos(elements_json, coords_json, config_json));
// { energies, total_dos, e_min, e_max, order }

const mullikenResult = JSON.parse(beta_compute_kpm_mulliken(elements_json, coords_json));
// { mulliken_charges, orbital_populations, n_electrons_kpm,
//   n_electrons_target, fermi_level }
```

### Python

```python
from sci_form.beta import beta_compute_kpm_dos, beta_compute_kpm_mulliken

dos = beta_compute_kpm_dos(elements, coords)
print(f"DOS grid: {dos.e_min:.2f}..{dos.e_max:.2f} eV, {len(dos.total_dos)} points")

mulliken = beta_compute_kpm_mulliken(elements, coords)
print(f"charges per atom: {mulliken.mulliken_charges}")
print(f"KPM electrons: {mulliken.n_electrons_kpm:.4f} / {mulliken.n_electrons_target}")
```

For water at the default order 100 the binding returns O = −1.1709 e and
H = +0.5856/+0.5855 e (sum 0.0001 e). The exact EHT population differs by at
most 0.0012 e; the KPM electron count is 7.9999 instead of 8.

**Checks.** Both bindings validate the coordinate length (exactly `3N`), use
the EHT valence electron count, and return an error for an unsupported
element, an empty basis, `n_electrons = 0`, a Chebyshev order below 1, a
negative/non-finite temperature, or non-finite Hamiltonian/overlap values.
The density is a closed-shell (spin-degenerate) Fermi-Dirac projector, so an
odd electron count uses a fractional occupation.

### Parallelization

The stochastic trace estimation (`ChebyshevExpansion::from_matrix`) generates all probe vectors upfront for determinism, then processes each vector independently via `rayon::par_iter` under `features = ["parallel"]`. Speedup is linear with core count up to `n_vectors`.

---

## Mobile Block Hessian (`beta-mbh`, gated)

**Module:** `sci_form::beta::mbh` (gated; F92 validated 2026-10-14)

The dedicated [Mobile Block Hessian](/experimental/mbh) page documents the
rigid-block detection, projection, finite-difference Hessian, validation and
measured examples. In short:

- Rust: `compute_mbh_frequencies_checked(elements, positions, rings, energy_fn, config)`.
- Python: `beta_compute_mbh_frequencies(elements, coords, smiles, fd_step=0.005)`.
- WASM: `beta_compute_mbh_frequencies(elements_json, coords_json, smiles)`.

All three use UFF energies and return `{ frequencies, n_blocks, n_flexible,
n_dof_reduced, n_dof_full, speedup }` (Python exposes the same fields as
attributes). The elements must match the SMILES atom order; malformed SMILES,
non-finite energies, unsupported elements and `fd_step <= 0` are errors.

## Randomized eigensolver (core, `beta-randnla` alias)

**Module:** `sci_form::rand_nla` (core since 2026-11-08; F93 validated; low-rank N>500 path added 2026-11-08)

Uses a **randomized Nyström approximation of the overlap matrix** to build
$S^{-1/2}$ without an $N \times N$ overlap eigendecomposition:

$$S \approx (SΩ)(Ω^T SΩ)^{-1}(SΩ)^T.$$

The full-spectrum `solve_eht_randnla` then still diagonalizes the transformed
$N \times N$ Hamiltonian exactly, so its cost is **not** $O(N k^2)$; it saves
one cubic step but remains cubic overall. The scalable path is
`solve_eht_randnla_lowrank`, which uses a reorthogonalized Lanczos iteration
and avoids the full diagonalization. The Python/WASM
`beta_solve_eht_randnla` wrapper uses the full-spectrum path and returns all
$N$ orbital energies.

### Rust

```rust
use sci_form::rand_nla::{
    solve_eht_randnla, solve_eht_randnla_lowrank, RandNlaConfig,
};

let config = RandNlaConfig {
    sketch_size: Some(50), // k; None = 50 + ceil(log2 N)
    seed: 42,
    max_error: 1e-3,
    fallback_enabled: true,
    power_iterations: 2,
};

// Full spectrum (N × N generalized eigensolver).
let (energies, c, info) = solve_eht_randnla(&h, &s, &config);
// info.k, info.residual_error, info.used_fallback

// N > 500: lowest states only, no N × N diagonalization.
let low = solve_eht_randnla_lowrank(&h, &s, &config, 4);
// low.eigenvalues, low.eigenvectors, low.info
```

The convenience wrapper `eht::solve_eht_randnla(elements, positions, k, &config)`
assembles the EHT matrices, validates geometry/elements through the high-level
EHT path, and returns `(EhtResult, RandNlaInfo)`. `solve_eht_randnla_checked`
adds matrix/config validation at the low-level API: square finite matrices,
`sketch_size >= 1`, and finite `max_error >= 0`. A sketch size above $N$ is
clamped to $N$ (exact path).

### WASM / TypeScript

```typescript
import { beta_solve_eht_randnla } from 'sci-form-wasm/beta';

const result = JSON.parse(beta_solve_eht_randnla(elements_json, coords_json, config_json));
// { orbital_energies, homo_index, homo_energy, lumo_energy, gap, k, residual_error, used_fallback }
```

### Python

```python
from sci_form.beta import beta_solve_eht_randnla

result = beta_solve_eht_randnla(elements, coords, sketch_size=50, max_error=1e-3)
print(f"RandNLA gap: {result.gap:.3f} eV  (k={result.k})")
```

Python rejects a non-3N coordinate array, `sketch_size=0`, and NaN/negative
`max_error`; unsupported elements and empty geometries surface the EHT error.
WASM additionally accepts partial config JSON (missing fields use the Rust
defaults) and rejects malformed JSON. Both return `used_fallback=true` when the
randomized residual exceeds `max_error` and the exact solver is used.

---

## Riemannian positive-semidefinite geometry (core)

**Module:** `sci_form::riemannian` (core since 2026-10-14, F94: projection
8.2e-12, optimizer like SciPy)

Operations on positive-semidefinite (PSD) matrices used by SDR embedding and
the Riemannian L-BFGS optimizer.

<SvgDiagram src="/svg/riemannian-psd.svg" alt="Projection onto the PSD cone" />

### Key operations

| Function | Description |
|---|---|
| `psd_projection(M)` | Clamp negative eigenvalues of a symmetric matrix |
| `psd_distance(A, B)` | **Frobenius proxy** `‖A−B‖_F`; historical name, not the affine-invariant geodesic |
| `riemannian_gradient(G, X)` | Map a Euclidean gradient to the Riemannian gradient |

### Rust

```rust
use sci_form::riemannian::{
    psd_distance_checked, psd_projection_checked,
};
use nalgebra::DMatrix;

let a = DMatrix::identity(2, 2);
let b = DMatrix::from_row_slice(2, 2, &[2.0, 0.0, 0.0, 3.0]);
let distance = psd_distance_checked(&a, &b)?; // sqrt(5)

let indefinite = DMatrix::from_row_slice(2, 2, &[1.0, 2.0, 2.0, -1.0]);
let projected = psd_projection_checked(&indefinite)?;
// [[φ, 1], [1, φ−1]], φ = (1+√5)/2
```

Checked functions require non-empty square finite matrices; projection also
requires symmetry. The unchecked `psd_distance`/`psd_projection` remain for
internal callers.

### WASM / TypeScript

```typescript
import { beta_psd_distance, beta_psd_projection } from 'sci-form-wasm/beta';

const dist = JSON.parse(
  beta_psd_distance(matrix_a_row_major_json, matrix_b_row_major_json, dim),
);
// { distance }

const proj = JSON.parse(beta_psd_projection(matrix_row_major_json, dim));
// { matrix: [...row-major...], was_psd }
```

The bindings reject `dim=0`, non-finite entries, length mismatches,
non-square matrices and (for projection) asymmetric matrices. There is no
Python binding for these two functions; the Python Riemannian surface exposes
the optimizer/retraction API instead.

### Measured values

```text
distance(I₂, diag(2,3)) = 2.23606797749979  (√5)
projection([[1,2],[2,-1]]) =
  [[1.618033988749895, 1.0],
   [1.0, 0.6180339887498949]]
was_psd = false
projection(diag(2,3)) unchanged, was_psd = true
```

---

## Constant Potential Method (core, `beta-cpm` alias)

**Module:** `sci_form::cpm` (core since 2026-10-13, F95 vs LAMMPS electrode/conp)

Electrochemical charge equilibration at a **fixed electrode potential**
$\mu$. Charges fluctuate to minimize the grand potential; the total charge is
**not constrained to zero**. This is the constant-potential method, not a
fixed-total-charge calculation.

$$\Omega(\{q_i\}, \mu) = E_\text{elec}(\{q_i\}) - \mu \sum_i q_i$$

### Rust

```rust
use sci_form::cpm::{compute_cpm_charges_checked, CpmConfig};

let config = CpmConfig {
    mu_ev: 4.44,       // SHE, absolute electrode potential
    dielectric: 78.5,  // water
    ..Default::default()
};
let result = compute_cpm_charges_checked(&elements, &positions, &config)?;
// result.charges, total_charge, grand_potential,
// electrostatic_energy, mu_ev, iterations, converged
```

The unchecked `compute_cpm_charges` keeps the historical tolerant behavior;
external surfaces use the checked path.

### WASM / TypeScript

```typescript
import { beta_compute_cpm_charges } from 'sci-form-wasm/beta';

const result = JSON.parse(beta_compute_cpm_charges(elements_json, coords_json, 4.44));
// { charges, total_charge, energy, grand_potential,
//   electrostatic_energy, mu_ev, iterations, converged }
```

`energy` is a legacy alias of `grand_potential`.

### Python

```python
from sci_form.beta import beta_compute_cpm_charges

result = beta_compute_cpm_charges(elements, coords, potential=4.44)
print(result.charges, result.total_charge)
print(result.grand_potential, result.electrostatic_energy)
print(result.converged, result.iterations)
```

The canonical dielectric-aware entry point is
`sci_form.compute_cpm_charges(elements, coords, mu_ev=4.44, dielectric=78.5, molecular=False)`.
The beta wrapper uses the water dielectric (78.5) and the same checked solver,
without the molecular mode.

Both beta bindings reject non-3N coordinates, non-finite potentials,
unsupported elements, empty geometries and malformed configs. See the
[Constant Potential Method](/experimental/cpm) page for theory, validation and
the LAMMPS comparison.

## Enabling beta features

### Rust

```toml
[dependencies]
# The only still-gated beta module:
sci-form = { version = "3.5", features = ["beta-mbh"] }

# Beta + parallelization:
sci-form = { version = "3.5", features = ["beta-mbh", "parallel"] }
```

KPM, CPM, RandNLA and Riemannian are core and need no flag. The historical
`beta-kpm`, `beta-cpm`, `beta-randnla` and `beta-riemannian` names are no-op
aliases.

### WASM / npm

```bash
npm install sci-form-wasm
```

```typescript
// Subpath import — beta functions only
import { beta_compute_kpm_dos, beta_solve_eht_randnla } from 'sci-form-wasm/beta';

// Mixed stable + beta
import init, * as sf from 'sci-form-wasm';
await init();
sf.beta_compute_kpm_dos(elements_json, coords_json, config_json);
```

### Python

```python
# Beta submodule
from sci_form.beta import beta_compute_kpm_dos, beta_solve_eht_randnla, beta_compute_cpm_charges

# Or import the whole beta namespace
import sci_form.beta as beta
result = beta.beta_compute_kpm_dos(elements, coords)
```

### Build with all beta features (WASM)

```bash
pnpm wasm:build:all-beta
# Equivalent to:
bash crates/wasm/build.sh --web-only --web-features "beta-mbh"
```

> Always build through `crates/wasm/build.sh` (directly or through the
> `pnpm wasm:build*` scripts).  Calling `wasm-pack` by hand regenerates
> `pkg/package.json` from scratch and drops the `snippets` entry that
> `wasm-bindgen-rayon` needs at runtime, as well as the `./alpha` and
> `./beta` subpath exports.

---

## Stability Contract

- Beta modules have **stable API shapes** — breaking changes require a minor-version bump.
- Beta modules are covered by **regression tests** and compared against reference implementations.
- Each beta module documents its **known limitations** (e.g., element coverage, system-size constraints).
- Graduating to **stable** requires: 2+ validated real-world cases, benchmarks, no known edge-case failures, and a deprecation cycle for any API changes.

---

## Comparison: research tiers vs stable

| Property | Gated research | Validated alias | Stable |
|----------|-------|------|--------|
| API stability | May break | Historical alias only | Fully stable |
| Test coverage | Basic integration tests | Regression + reference validation | Comprehensive + benchmarks |
| Documentation | Module-level | Full API docs | Full API + guides |
| Real-world validation | None required | Recommended | Required |
| Element coverage | Limited | Broad | Complete within scope |
| Performance | Not yet optimized | Benchmarked | Optimized |
