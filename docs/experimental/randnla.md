# Randomized numerical linear algebra

**Module:** `sci_form::rand_nla` (core since 2026-11-08; F93 validated)
**Feature flag:** none — `beta-randnla` and `experimental-randnla` are compatibility aliases; `sci_form::beta::rand_nla` re-exports the core module.

---

## Validation and limits

| Question | Answer |
|---|---|
| Compared with | exact symmetric eigensolver (NumPy/SciPy) |
| Measured separation | rank-N/4 3.8e-4 with power iterations; N=600, k=160, 9.6e-4, ~80 ms vs ~143 ms |
| Confidence region | near-identity or gapped EHT, k ≥ N/4, lowest four states |
| Main limitation | the full-spectrum path still relies on the exact fallback; clustered spectra degrade |

The raw rows and the exact tolerances are in the
[full validation matrix](/validation/full-matrix).

---

## Overview

Approximates $S^{-1/2}$ with the **Randomized Nyström Approximation**. The
full-spectrum `solve_eht_randnla` path still diagonalizes the transformed
$N \times N$ Hamiltonian, so it remains cubic overall; its advantage is
avoiding the overlap eigendecomposition and providing a controllable
residual/fallback. `solve_eht_randnla_lowrank` is the path that avoids the
full diagonalization and targets large systems.

<SvgDiagram src="/svg/experimental-randnla.svg" alt="Randomized Nyström drawn to scale (N = 600, k = 160) and a synthetic check of recovered eigenvalues with and without power iterations." />

---

## Theory

### Nyström Approximation

Given a symmetric matrix $S \in \mathbb{R}^{N \times N}$:

1. **Sketch:** Generate $\Omega \in \mathbb{R}^{N \times k}$ with Gaussian entries.
2. **Project:** Compute $Y = S\Omega$ via sparse-dense multiplication
3. **Reconstruct:** $B = Q^T S Q$ and $S \approx Q B Q^T$, with $Y = QR$.

The rank parameter $k = \min(N, 50 + \lceil\log N\rceil)$ controls accuracy vs. speed.

### Randomized $S^{-1/2}$

Via randomized SVD: $S \approx U \Sigma V^T$, then $S^{-1/2} \approx U \Sigma^{-1/2} U^T$ with truncated singular values.

### Full-spectrum versus low-rank path

The transformed Hamiltonian $\tilde{H} = S^{-1/2} H S^{-1/2}$ is diagonalized
**exactly** by `solve_eht_randnla`; only $S^{-1/2}$ is randomized. This path
returns all $N$ eigenpairs but remains $O(N^3)$ because of the final
diagonalization. For `N > 500`, `solve_eht_randnla_lowrank` replaces that
diagonalization with a reorthogonalized Lanczos iteration on a randomized
start and returns only the requested lowest states.

---

## API

The low-level interface works on the Hamiltonian and overlap matrices:

```rust
use nalgebra::DMatrix;
use sci_form::rand_nla::{
    solve_eht_randnla, solve_eht_randnla_lowrank, RandNlaConfig,
};

let h: DMatrix<f64> = /* EHT Hamiltonian, eV */;
let s: DMatrix<f64> = /* overlap matrix */;
let config = RandNlaConfig {
    sketch_size: Some(50), // k; None = 50 + ceil(log2 N)
    seed: 42,
    max_error: 1e-3,
    fallback_enabled: true,
    power_iterations: 2,
};

// Full randomized generalized eigensolver (all N eigenpairs).
let (energies, c, info) = solve_eht_randnla(&h, &s, &config);

// N > 500 path: only the lowest `n_eigen` states, no N×N diagonalization.
let low = solve_eht_randnla_lowrank(&h, &s, &config, 4);
// low.eigenvalues, low.eigenvectors, low.info
```

The convenience wrapper that assembles the EHT matrices is
`eht::solve_eht_randnla(elements, positions, k, config)`, which returns
`(EhtResult, RandNlaInfo)` — the usual EHT result plus rank/residual/fallback
metadata. `k` is the optional Wolfsberg–Helmholtz constant (`None` = default).

The Nyström building block is public as
`NystromApprox::from_matrix_with_power_iterations(&s, &sketch, q)` with
`GaussianSketch::new(&mut rng, n, k)`.

---

## Error Control

The module includes automatic error estimation:

$$\text{error} = \frac{\|HC - SCE\|_F}{\|SCE\|_F}$$

If the residual exceeds `max_error` (default `1e-3`, i.e. 0.1%) and
`fallback_enabled` is true, the module falls back to exact diagonalization.
The result metadata exposes `residual_error` and `used_fallback`; there is no
`rand_nla_error` field.

---

## Validation (F93, 2026-10-14)

External gate `tests/beta_randnla_validation.rs` vs
`scripts/validation/oracle_randnla.py` (numpy/scipy, overlap spectra):
single-shot rank-N/4 ~0.13, near-identity regime 3.9e-3 with fallback OFF,
default config exact incl. exercised fallback at N=96.

**Subspace iterations (2026-11-07):** `NystromApprox::from_matrix_with_power_iterations`
and `RandNlaConfig::power_iterations` add re-orthonormalised power iterations.
With 384 iterations the same rank-N/4 sketches reach 3.8e-4 (F93a-bis), so
the <1e-3 accuracy criterion is met for the fixture.

**EHT backend (2026-11-07):** `eht::solve_eht_randnla` assembles the EHT
Hamiltonian/overlap exactly as `solve_eht` and routes the generalized
eigenproblem through the randomized solver, returning the usual `EhtResult`
plus the rank/residual/fallback metadata.

**N>500 path (2026-11-08):** `solve_eht_randnla_lowrank` uses Nyström for
`S^{-1/2}` and a reorthogonalized Lanczos iteration on a randomized start, so
it never forms or diagonalizes the full `N × N` transformed Hamiltonian.
Measured on `N = 600`, `k = 160`: the four lowest states have `9.6e-4`
relative error and the call takes ~80 ms versus ~143 ms for the exact
symmetric diagonalization. The module is core; the full-spectrum path still
uses the exact fallback, and that limitation is recorded in the validation
report.

## EHT bindings

`beta_solve_eht_randnla` (Python/WASM) uses the full-spectrum EHT backend and
returns the usual EHT orbital data plus `k`, `residual_error` and
`used_fallback`:

```python
from sci_form.beta import beta_solve_eht_randnla

result = beta_solve_eht_randnla(elements, coords, sketch_size=4, max_error=1e-3)
print(result.orbital_energies, result.gap, result.used_fallback)
```

```typescript
import { beta_solve_eht_randnla } from 'sci-form-wasm/beta';
const result = JSON.parse(
  beta_solve_eht_randnla(elements_json, coords_json, '{"sketch_size":4}'),
);
// { orbital_energies, homo_index, homo_energy, lumo_energy, gap,
//   k, residual_error, used_fallback }
```

Validation and limits:

- the geometry must contain exactly `3N` finite coordinates;
- EHT-supported elements are required; empty or unsupported geometries error;
- `sketch_size` must be at least 1; values above `N` clamp to the exact path;
- `max_error` must be finite and non-negative;
- Python exposes `sketch_size` and `max_error` arguments directly; WASM takes
  a partial JSON config and fills missing fields with the Rust defaults;
- `used_fallback=true` means the returned spectrum is exact, and
  `residual_error` records the randomized residual that triggered it.

Measured for water (6 EHT orbitals, 8 valence electrons) with the default
config: `k=6` (exact because $k=N$), `homo_energy=-14.8 eV`,
`lumo_energy=-0.249474 eV`, `gap=14.550526 eV`, `used_fallback=false`. With
`sketch_size=4`, the residual is 0.0926 and the exact fallback returns the same
HOMO/LUMO/gap with `used_fallback=true`.

## Tests

```bash
cargo test --test experimental_gates -- test_randnla
```

8 integration tests (`tests/experimental/test_randnla.rs`) covering: sketch matrix statistics, Nyström reconstruction error, randomized SVD accuracy, and EHT eigenvalue comparison against exact diagonalization for benzene and naphthalene.

These tests live in the `experimental_gates` target — see [Overview](./overview.md#run-the-tests) for the full command matrix.
