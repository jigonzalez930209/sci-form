# Electronegativity equalization charges

**Module:** `sci_form::charges_eeq` (core; promoted from the experimental tier)
**Rust module:** always compiled
**Python/WASM binding:** feature `experimental-eeq`

---

## Validation and limits

| Variant | Compared with | Measured separation | Confidence region |
|---|---|---|---|
| EEQ (this page, base model) | internal invariants only — no external gate in-tree | charge neutrality and water/ethanol sanity; gradients vs finite differences | fitted parameter set |
| EEQ-BC | multicharge 0.6.0 (`--model eeqbc`) | charges 6.9e-12 e; coordination numbers 1.9e-11 | 23 molecules |
| EEQ2019 | independent NumPy oracle | charge 6.1e-7 e; total charge 8.3e-17 e | 14 cases |

Main limitations: numerical gradients, no periodic boundary conditions, and
parameter coverage is not universal. Elements without element-specific fitted
parameters fall back to generic values, so use EEQ-BC or EEQ2019 for
quantitative work on those elements.

The raw rows and the exact tolerances are in the
[full validation matrix](/validation/full-matrix).

---

## Overview

Implements **geometry-dependent Electronegativity Equalization (EEQ)** charges, capturing polarization effects that static charge models like Gasteiger-Marsili miss. Charges depend on the 3D molecular geometry through fractional coordination numbers, making them suitable for conformer-dependent property prediction and as input to dispersion and solvation models.

<SvgDiagram src="/svg/experimental-eeq.svg" alt="EEQ for water: Fermi coordination number, the bordered linear system and sci-form charges O −0.547, H +0.276 / +0.271." />

---

## Theory

### Electronegativity Equalization

At equilibrium, all atoms share a common electrochemical potential $\mu$:

$$\mu = \chi_i + \eta_i q_i + \sum_{j \neq i} \gamma(r_{ij}) q_j$$

This yields an $(N+1) \times (N+1)$ linear system (including charge neutrality constraint $\sum q_i = Q_{total}$).

### Fractional Coordination Number

Geometry dependence enters through the coordination number:

$$CN_i = \sum_{j \neq i} \frac{1}{1 + \exp\left(-16\left(\frac{r_{cov,ij}}{r_{ij}} - 1\right)\right)}$$

The Fermi-function damping provides smooth, differentiable CN values.

### Damped Coulomb Interaction

The pairwise interaction kernel uses improved Gaussian damping with a $\frac{1}{3}$-power blending:

$$\gamma(r_{ij}) = \frac{\text{erf}\left(\sqrt{2} \cdot r_{ij} / \sigma_{ij}\right)}{r_{ij}}$$

where $\sigma_{ij}$ is derived from atomic charge radii. The damping exponent was improved from a naive linear kernel to $\frac{1}{3}$-power Gaussian blending, which yields better charge neutrality conservation across a wider range of molecular sizes and more physical short-range behavior for closely-spaced atoms.

---

## API

```rust
use sci_form::charges_eeq::*;

let config = EeqConfig {
    total_charge: 0.0,
    regularization: 1e-10,
};

// Compute EEQ charges
let result = compute_eeq_charges(&elements, &positions, &config);
// result.charges: Vec<f64>
// result.coordination_numbers: Vec<f64>

// Checked entry point used by the CLI, Python and WASM surfaces
let checked = compute_eeq_charges_checked(&elements, &positions, &config)?;

// Fractional coordination numbers
let cn = fractional_coordination(&elements, &positions);

// EEQ electrostatic energy
let energy_result = compute_eeq_energy(&elements, &positions, &config);
// energy_result.electrostatic_energy: f64 (kcal/mol)
// energy_result.charges: Vec<f64>

// Numerical gradient (central differences, internal step 1e-4 Å)
let gradient = compute_eeq_gradient(&elements, &positions, &config);
```

### Python and WASM

```python
import sci_form

water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
charges = sci_form.compute_eeq_charges([8, 1, 1], water, 0.0)
energy = sci_form.compute_eeq_energy([8, 1, 1], water, 0.0)
print(charges.charges, energy.electrostatic_energy)
```

```typescript
import { compute_eeq_charges, compute_eeq_energy } from 'sci-form-wasm';

const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
const charges = JSON.parse(compute_eeq_charges('[8,1,1]', water, 0));
const energy = JSON.parse(compute_eeq_energy('[8,1,1]', water, 0));
```

For that water geometry:

```text
charges          = [-0.5460852203904293, 0.2730426101952145, 0.2730426101952145]
total_charge     = -3.3e-16 e
coordination     = [1.6471164240972276, 0.8236554505895528, 0.8236554505895528]
electrostatic    = -12.467194851527106 kcal/mol
```

The energy conversion uses `EV_TO_KCAL_MOL = 23.060548867`, not the truncated
`23.06`. The checked surfaces also reject a non-finite `total_charge` and a
negative/non-finite regularization before solving the linear system.

---

## Supported Elements

Z=1–86 (H through Rn) are accepted, including all 3d/4d/5d transition metals
(Ti–Au), lanthanides (La–Lu) and period-6 main-group elements. This is the
accepted range, not a claim that every element has a dedicated fitted
parameter set; see the limitation above. The CLI, Python and WASM surfaces
reject Z=0 and Z>86 instead of silently using generic parameters.

---

## Comparison with Gasteiger

| Property | Gasteiger | EEQ |
|----------|-----------|-----|
| Geometry-dependent | No | Yes |
| Coordination effects | No | Yes (CN) |
| Charge neutrality | Iterative | Exact (constraint) |
| Transition metals | No | Yes |
| Gradients | No | Yes (numerical) |

---

## Tests

```bash
cargo test --features beta-cpm --test experimental_gates -- test_eeq
```

8 integration tests (`tests/experimental/test_eeq.rs`) covering: charge neutrality, coordination numbers, energy computation, gradient accuracy, element coverage, and comparison with Gasteiger charges.

These tests live in the `experimental_gates` target — see [Overview](./overview.md#run-the-tests) for the full command matrix.
