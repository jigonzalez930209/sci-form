# Mobile Block Hessian

**Module:** `sci_form::beta::mbh` (gated; F92 validated; promotion criteria not yet met)
**Feature flag:** `beta-mbh` (`experimental-mbh` alias)

---

## Validation and limits

| Question | Answer |
|---|---|
| Compared with | analytic diatomic stretches, the full flexible Hessian, and benzene block structure |
| Measured separation | stretch 1.3e-5 relative to SI; fixture zero modes ≤5 cm⁻¹; benzene 24/36 DOF; naphthalene 30/54 DOF |
| Confidence region | diatomics and aromatic rings up to 8 atoms, with a UFF energy evaluator |
| Main limitation | the experimental ±2 cm⁻¹ (Ghysels) target is not met; finite differences require a stationary geometry; fused rings merge into one block and rings >8 atoms stay flexible |
| Not reported | zero-point energy, IR intensities and thermochemistry |

The raw rows and exact tolerances are in the
[full validation matrix](/validation/full-matrix).

---

## Overview

The Mobile Block Hessian treats chemically rigid groups—aromatic or saturated
rings up to 8 atoms—as rigid bodies with 6 collective degrees of freedom
(3 translations + 3 rotations). Every other atom keeps its 3 Cartesian DOF.
Projecting the potential energy onto that reduced basis avoids a full
$3N \times 3N$ finite-difference Hessian.

A full central-difference Hessian needs $O((3N)^2)$ energy evaluations. MBH
needs $O(n_\mathrm{red}^2)$ with

$$n_\mathrm{red} = 6\,n_\mathrm{blocks} + 3\,n_\mathrm{flex}.$$

The reported `speedup` is the DOF ratio $3N / n_\mathrm{red}$, not a measured
wall-clock speedup.

<SvgDiagram src="/svg/experimental-mbh.svg" alt="Mobile Block Hessian on benzene: the ring is one rigid block, reducing 36 Cartesian DOF to 24 through the projection L." />

---

## Pipeline

```mermaid
flowchart LR
    A[SMILES + elements + coords] --> B[Validate 3N, elements, fd_step]
    B --> C[SSSR rings]
    C --> D[Rings ≤ 8 atoms<br/>overlaps merged]
    D --> E[Rigid blocks + flexible atoms]
    E --> F[Projection L<br/>translations, rotations, Cartesian]
    F --> G[Reduced Hessian<br/>central differences with UFF]
    G --> H[M_red = Lᵀ M L]
    H --> I[Generalized eigenproblem]
    I --> J[Frequencies in cm⁻¹]
```

---

## Theory

### Rigid block detection

Rings come from the SSSR. The current rules are:

- A ring with **≤ 8 atoms** is retained as a rigid block.
- Rings that share at least one atom are **merged into one block** by a
  union-find pass. Naphthalene therefore becomes one 10-atom block, not two
  overlapping 6-atom blocks.
- Aromaticity is recorded (`is_aromatic` is true if any merged ring is
  aromatic) but does not change which rings are retained.
- Rings larger than 8 atoms are ignored; their atoms become flexible.
- Atoms outside every retained ring are flexible.

### Reduced coordinates

Each rigid block contributes 6 columns to the projection matrix $L$:

- **Translation:** uniform displacement of every block atom along $x$, $y$
  or $z$, normalized.
- **Rotation:** infinitesimal rotation about the block centre of mass,
  $\mathbf{e}_a \times \mathbf{r}$, normalized.
- **Flexible atoms:** one Cartesian unit vector per atom and axis.

$L$ is geometric; atomic masses enter through the reduced mass matrix

$$M_\mathrm{red} = L^T M L.$$

### Reduced Hessian and frequencies

The reduced Hessian is built with central differences in the reduced
coordinates $q$:

$$H_{\mathrm{red},ij} = \frac{E(q_i+h,q_j+h)-E(q_i+h,q_j-h)-E(q_i-h,q_j+h)+E(q_i-h,q_j-h)}{4h^2}.$$

Solve

$$H_\mathrm{red}\mathbf{c} = \lambda M_\mathrm{red}\mathbf{c},$$

then convert eigenvalues (kcal mol⁻¹ amu⁻¹ Å⁻²) to cm⁻¹ using SI constants:

$$\tilde\nu_i = \frac{1}{2\pi c}\sqrt{\lambda_i
  \frac{4184/N_A}{1.66053906660\times10^{-27}\,\mathrm{kg}\cdot10^{-20}\,\mathrm{m}^2}}.$$

Negative eigenvalues are returned as negative (imaginary) frequencies.

---

## API

### Rust

```rust
use sci_form::beta::mbh::{compute_mbh_frequencies_checked, MbhConfig};
use sci_form::compute_uff_energy;

let rings: Vec<(Vec<usize>, bool)> = vec![/* from compute_sssr(...) */];
let energy_fn = |coords: &[f64]| -> Result<f64, String> {
    compute_uff_energy("CCO", coords).map_err(|error| error.to_string())
};
let result = compute_mbh_frequencies_checked(
    &elements,
    &positions,
    &rings,
    &energy_fn,
    &MbhConfig::default(), // fd_step = 0.005 Å
)?;
// result.frequencies (cm⁻¹), n_blocks, n_flexible,
// n_dof_reduced, n_dof_full, speedup
```

`compute_mbh_frequencies` is the legacy non-fallible variant. It returns an
empty result when validation fails; external surfaces use the checked entry
point.

`detect_rigid_blocks(n_atoms, &elements, &positions, &rings)` and
`build_projection_matrix(&decomposition, &positions, &elements)` expose the
two intermediate steps.

### WASM / TypeScript

```typescript
import { beta_compute_mbh_frequencies } from 'sci-form-wasm/beta';

const result = JSON.parse(
  beta_compute_mbh_frequencies(elements_json, coords_json, smiles),
);
// { frequencies, n_blocks, n_flexible,
//   n_dof_reduced, n_dof_full, speedup }
```

The WASM wrapper uses the default `fd_step = 0.005 Å`; there is no separate
configuration argument.

### Python

```python
from sci_form.beta import beta_compute_mbh_frequencies

result = beta_compute_mbh_frequencies(elements, coords, "CCO")
# optional: fd_step=0.005
print(result.frequencies)       # cm⁻¹
print(result.n_blocks, result.n_flexible)
print(result.n_dof_reduced, result.n_dof_full, result.speedup)
```

The deprecated alias is `mbh_frequencies`.

---

## Input validation and error paths

The checked Rust path and both bindings reject:

- an empty molecule or `positions.len() != elements.len()`;
- coordinates that are not exactly `3N` or contain NaN/Inf;
- elements without an MBH mass (supported: H, B, C, N, O, F, Si, P, S, Cl,
  Br, I);
- `fd_step` that is NaN, infinite, zero or negative;
- a ring with an out-of-range index, a repeated atom or no atoms;
- an energy function that returns an error or a non-finite value;
- non-finite output frequencies.

Python and WASM additionally require the `elements` array to match the SMILES
atom order, parse the SMILES (a malformed SMILES is an error), and surface UFF
failures instead of substituting `E = 0`.

---

## Measured example

UFF-optimized ethanol (`CCO`, 9 atoms, UFF energy 1.5368 kcal/mol) with the
default `fd_step = 0.005 Å`:

```text
27 frequencies (all 3N reduced modes)
lowest six:  -2.54, 3.83, 3.99, 4.83, 5.67, 6.64 cm⁻¹
highest four: 2945.84, 2947.29, 2955.21, 3741.52 cm⁻¹
n_blocks = 0, n_flexible = 9, n_dof_reduced = n_dof_full = 27
```

The six near-zero modes are translations/rotations of a non-rigid molecule at
a UFF stationary point. At a fully converged minimum their magnitudes shrink
with the residual gradient; the fixture tolerance for the analytic diatomic
case is ≤5 cm⁻¹.

Measured DOF reduction on embedded geometries:

| Molecule | Atoms | Full DOF | MBH DOF | `speedup` | Blocks |
|---|---:|---:|---:|---:|---:|
| Benzene | 12 | 36 | 24 | 1.50 | 1 (6 C) |
| Naphthalene | 18 | 54 | 30 | 1.80 | 1 (10 C) |
| Aspirin | 21 | 63 | 51 | 1.24 | 1 (6 C) |

Naphthalene confirms the fused-ring merge: the 10 ring carbons form one block
and the 8 hydrogens remain flexible. Aspirin has one benzene ring; the ester
and carboxylic groups are flexible.

---

## Validation (F92, 2026-10-14)

External gate `tests/beta_mbh_validation.rs --features beta-mbh` against
`scripts/validation/oracle_mbh.py` and
`tests/fixtures/validation/mbh_analytic.json`:

- diatomic stretches from SI constants: maximum relative deviation 1.3e-5;
- fixture zero modes ≤5 cm⁻¹;
- benzene: one block, 24/36 DOF, speedup 1.5;
- checked-path tests reject bad `fd_step`, geometry, elements, rings and
  failing/non-finite energy evaluators;
- fused-ring merge: two six-membered rings sharing two atoms → one 10-atom
  block.

Gap: experimental ±2 cm⁻¹ (Ghysels).

## Tests

```bash
cargo test --features "beta-cpm beta-mbh" --test experimental_gates -- test_mbh
cargo test --features beta-mbh --test beta_mbh_validation
```

Nine integration tests in `tests/experimental/test_mbh.rs` cover rigid-block
detection, fused-ring merging, the block centre of mass, projection matrix
shape and normalization, DOF reduction, frequency finiteness/ordering and the
full-versus-reduced DOF comparison. The three F92 validation tests add the
analytic diatomic stretch, benzene structure and checked-input coverage.

These tests live in the `experimental_gates` target — see
[Overview](./overview.md#run-the-tests) for the full command matrix.
