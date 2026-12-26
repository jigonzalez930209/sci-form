# Kernel Polynomial Method

**Module:** `sci_form::kpm` (core since 2026-11-07; F91 validated; `sci_form::beta::kpm` is an alias)
**Feature flag:** none — promoted to core on 2026-11-07. `beta-kpm` and
`experimental-kpm` are retained as compatibility aliases, and
`sci_form::beta::kpm` re-exports `sci_form::kpm`.

---

## Validation and limits

| Question | Answer |
|---|---|
| Compared with | NumPy `eigh` on GOE and gapped spectra |
| Measured separation | moments 3.5e-15; DOS L2 1.7e-14; Mulliken 3.8e-5 gapped, 2.6e-2 finite-T |
| Confidence region | populations: any spectrum with the dense function; with a gap or a temperature with the sparse one. DOS: sparse matrices up to 5000 sites |
| Main limitation | the DOS has the width set by its order; stochastic trace noise |

The raw rows and the exact tolerances are in the
[full validation matrix](/validation/full-matrix).

---

## Overview

Computes the density of states (DOS), density matrix, and Mulliken populations via **Chebyshev polynomial expansion** of the Hamiltonian, avoiding diagonalization entirely. Achieves $O(N)$ scaling for sparse Hamiltonians, enabling electronic structure calculations on systems of thousands of atoms.

<SvgDiagram src="/svg/experimental-kpm.svg" alt="KPM on a 200-site ring: Chebyshev polynomials and the DOS from 20 and 100 moments with the Jackson kernel versus the exact histogram." />

---

## Theory

### Chebyshev Expansion

Any function of a Hermitian matrix can be expanded in Chebyshev polynomials:

$$f(H) \approx \sum_{k=0}^{M} c_k T_k(\tilde{H})$$

where $\tilde{H} = (H - bI)/a$ is rescaled to $[-1, 1]$.

### Recursion

The Chebyshev polynomials are computed iteratively:

$$T_0 = I, \quad T_1 = \tilde{H}, \quad T_{k+1} = 2\tilde{H}T_k - T_{k-1}$$

Each step costs $O(\text{nnz})$ (one sparse matrix-vector product).

### Jackson Kernel

Gibbs oscillations are suppressed by the Jackson damping kernel:

$$g_k^{(M)} = \frac{(M-k+1)\cos\frac{\pi k}{M+1} + \sin\frac{\pi k}{M+1}\cot\frac{\pi}{M+1}}{M+1}$$

### Stochastic Trace

The trace is estimated stochastically:

$$\text{Tr}[A] \approx \frac{1}{n_v} \sum_{i=1}^{n_v} r_i^T A\, r_i$$

using $n_v$ random probe vectors $r_i$ with entries $\pm 1$.

---

## API

```rust
use sci_form::eht::atom_valence_electrons;
use sci_form::kpm::*;

// Spectral bounds
let (e_min, e_max) = estimate_spectral_bounds(&hamiltonian);

// Rescale matrix to [-1, 1]
let h_scaled = rescale_matrix(&hamiltonian, e_min, e_max);

// Chebyshev expansion (exact trace for small systems)
let expansion = ChebyshevExpansion::from_matrix_exact(&h_scaled, 100);

// Jackson kernel damping
let kernel = jackson_kernel(100);

// DOS at a specific energy
let dos = expansion.dos_at_energy(0.0, &kernel);

// Full KPM DOS computation (exact trace)
let config = KpmConfig { order: 100, n_vectors: 0, ..Default::default() };
let dos_result = compute_kpm_dos(&hamiltonian, &config, -30.0, 5.0, 500);
// dos_result.energies and dos_result.total_dos (eV, states/eV)
// dos_result.e_min/e_max/order

// Checked path for external surfaces: validates the grid and order.
let checked = compute_kpm_dos_checked(&hamiltonian, &config, -30.0, 5.0, 500)?;

// KPM Mulliken charges, atom-resolved. `nuclear_charges` are EHT
// valence counts (O = 6, not 8) and `orbital_atom` maps every basis
// function to its atom.
let nuclear_charges: Vec<f64> = elements
    .iter()
    .map(|&z| atom_valence_electrons(z) as f64)
    .collect();
let orbital_atom: Vec<usize> = basis.iter().map(|orbital| orbital.atom_index).collect();
let mulliken = compute_kpm_mulliken_atoms(
    &hamiltonian,
    &overlap,
    n_electrons,
    &nuclear_charges,
    &orbital_atom,
    &config,
)?;
// mulliken.charges, mulliken.orbital_populations, mulliken.fermi_level

// The same charges from sparse matrices, for large systems.
let sparse = compute_kpm_mulliken_sparse(
    &SparseMatrix::from_dense(&hamiltonian), // or from_triplets, with no dense matrix
    &SparseMatrix::from_dense(&overlap),
    n_electrons,
    &nuclear_charges,
    &orbital_atom,
    &config,
    1e-6, // drop smaller elements
)?;

// Order that broadens each DOS level by 0.1 eV (standard deviation).
let order = KpmConfig::order_for_width(0.1, e_min, e_max)?;

// One-orbital-per-atom models (e.g. Hückel chains) can use:
let simple = compute_kpm_mulliken(&hamiltonian, &overlap, n_electrons, &z_per_site, &config);
```

<SvgDiagram src="/svg/kpm-density.svg" alt="KPM density matrix and charges" />

---

## Configuration

| Parameter | Default | Description |
|-----------|---------|-------------|
| `order` | 100 | Number of Chebyshev moments |
| `n_vectors` | 0 | Random vectors for stochastic trace (0 = exact) |
| `temperature` | 0.0 | Fermi-Dirac smearing in kelvin for KPM Mulliken; 0 = zero temperature |

---

### DOS validation

`compute_kpm_dos_checked` (used by the `beta` Python/WASM bindings) requires a
non-empty square finite Hamiltonian, `order >= 1`, `n_points >= 2`, a finite
window with `e_max > e_min`, and a finite non-negative temperature. Without
those checks `order = 0` panicked inside the Chebyshev recursion. Note that
`beta_compute_kpm_dos` returns the exact-trace DOS; its `temperature` field is
retained for the shared config but does not change the DOS itself.

### Mulliken validation

`compute_kpm_mulliken_atoms` is the checked, atom-aware entry point used by
the Python and WASM `beta_compute_kpm_mulliken` bindings. It requires a
non-empty square finite Hamiltonian, a matching overlap matrix, a non-empty
basis-to-atom map, finite positive valence charges, `n_electrons > 0`,
`order >= 1`, and a finite non-negative temperature. The bindings take a
`temperature` and a `threshold`; the second one selects the sparse function.

Measured for water before the density matrix was purified (order 100, 6 basis
functions, 8 valence electrons); the charges now agree to rounding:

| Quantity | KPM | Exact EHT |
|---|---|---|
| O charge | −0.8799 e | −0.8804 e |
| H charges | +0.4400 / +0.4399 e | +0.4402 / +0.4401 e |
| Electron count | 7.9999 | 8 |
| Max charge difference | 0.0005 e | — |

The earlier binding used the atomic number (O = 8) instead of the EHT valence
count (O = 6) and summed one charge per **basis function** as if it were one
per atom, producing O = +24.83 e in this test. Both defects are covered by
regression tests.

## Scaling

The dense functions multiply full matrices, so their time grows with the cube of the size.
`compute_kpm_mulliken_sparse` drops elements below a threshold after every product. The density
matrix of a system with a gap, or at a finite electronic temperature, decays exponentially with
distance, so the time grows linearly. All-anti alkanes with the EHT Hamiltonian at 0 K and a
threshold of 1e-6 (8 threads, `cargo run --profile numeric --example kpm_scaling`):

| Carbons | Orbitals | Sparse (s) | Dense (s) | Largest charge error (e) |
|---|---|---|---|---|
| 25 | 152 | 0.02 | 0.10 | 9e-6 |
| 50 | 302 | 0.05 | 0.59 | 9e-6 |
| 100 | 602 | 0.09 | 4.4 | 9e-6 |
| 200 | 1202 | 0.16 | 33 | 9e-6 |
| 400 | 2402 | 0.28 | – | – |

At 3000 K C₁₀₀H₂₀₂ takes 4.1 s against 24 s. A system without a gap at 0 K has no sparse density
matrix: the function says so in its error, and either a temperature or the dense function solves it.

The width of a DOS level is a setting, not an error: `KpmConfig::order_for_width`, or `width` in the
Python and WASM bindings, gives the order for the width you want. A tenth of the width costs ten
times the order.

---

## Validation (F91, 2026-10-14)

External gate `tests/beta_kpm_validation.rs` vs
`scripts/validation/oracle_kpm.py` (numpy eigh, GOE + gapped spectra):
exact moments 3.5e-15, Jackson DOS L2 1.7e-14 (σ=πa/M with Gershgorin `a`;
Gaussian shape 0.054 irreducible), Mulliken gapped 3.8e-5 / finite-T
2.6e-2. Fixes: spurious 2× on k≥1 FD terms, missing spin-2 in Mulliken.
Gap: T=0 on gapless spectra (Gibbs); pybinding uninstallable.

## Tests

```bash
cargo test --test experimental_gates -- test_kpm
```

9 integration tests (`tests/experimental/test_kpm.rs`) covering: spectral bounds estimation, Chebyshev recursion stability, Jackson kernel positivity, DOS peak detection, band gap identification, and Mulliken charge conservation.

These tests live in the `experimental_gates` target — see [Overview](./overview.md#run-the-tests) for the full command matrix.
