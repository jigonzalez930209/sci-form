# Constant Potential Method

**Module:** `sci_form::cpm` (core since 2026-10-13; `beta::cpm` re-export)
**Feature flag:** none (core); `beta-cpm`/`experimental-cpm` kept as no-op aliases

---

## Validation and limits

| Question | Answer |
|---|---|
| Compared with | LAMMPS `fix electrode/conp` |
| Measured separation | plate charge 0.999 of LAMMPS; per-atom cosine similarity 1.000, with the electrode model of LAMMPS |
| Confidence region | graphene bilayer, 3×3 cells, V = ±0.5/1/2 V, η = 1.979 |
| Main limitation | the comparison validates the equations and the solver; the atomic parameters are free-atom values, not fitted to electrodes |

The raw rows and the exact tolerances are in the
[full validation matrix](/validation/full-matrix).

---

## Overview

Extends charge and electronic property calculations by coupling the molecule to a "virtual electrode" at electrode potential $\mu$. Charges fluctuate to equilibrate with the electrode, enabling simulation of **quantum capacitance**, charge response to potential, and electrochemical energy surfaces.

<SvgDiagram src="/svg/experimental-cpm.svg" alt="Constant-potential toy cell: plate charges from one linear solve, linear Q(V), and why the damped fixed point diverges." />

<SvgDiagram src="/svg/cpm-overview.svg" alt="Constant-potential charges" />

::: tip Sign of the potential
$\mu$ is the absolute **electrode potential** in eV: it rises with the voltage,
a higher value removes electrons, and the SHE is at $+4.44$. It is not the
energy of the electron, which has the opposite sign. Up to 3.4.0 the default and
these pages used $-4.44$. A negative $\mu$ is still accepted
and read as that energy: $-4.44$ gives the result of $4.44$, and the result carries
the value on the absolute scale.
:::

---

## Theory

### Grand Potential

The grand potential functional couples electronic energy with the electrode potential:

$$\Omega(\{q_i\}, \mu) = E_\text{elec}(\{q_i\}) - \mu \sum_i q_i$$

Minimizing with respect to charges $\{q_i\}$ yields the equilibrium charge distribution at potential $\mu$.

### Charge Equilibration at Fixed $\mu$

The CPM equations are linear:

$$q_i = \frac{\mu_i - \chi_i - \sum_{j \neq i} J_{ij} q_j}{\eta_i}
\iff \sum_j M_{ij} q_j = \mu_i - \chi_i,
\quad M_{ii} = \eta_i,\; M_{ij} = J_{ij}$$

with the interaction of two Gaussian charges

$$
J_{ij} = \frac{14.3996}{\varepsilon \, r_{ij}}
\,\mathrm{erf}\!\left(\frac{r_{ij}}{\sqrt{2(w_i^2 + w_j^2)}}\right)
\quad \text{(eV per e²)}, \qquad w_i = \frac{14.3996}{\sqrt{\pi}\,\eta_i},
$$

where $r_{ij}$ is in Å and 14.3996 is $e^2/(4\pi\varepsilon_0)$ in eV·Å. The
width $w_i$ makes the self-energy of the Gaussian equal to the hardness, so
$J_{ij}$ tends to $\eta$ at short distance and $M$ is positive definite. Point
charges with a finite hardness do not have that property and over-polarize dense
conductors.

$\chi = (IP + EA)/2$ and $\eta = IP - EA$ come from the experimental levels of
the free atoms. $\eta$ is the full second derivative of the energy; Pearson's
tables list half of it. For other parameters use
`compute_cpm_charges_with_parameters`.

The solver inverts $M$ directly (LU). The damped fixed-point iteration
($q \leftarrow (q + q_\text{new})/2$) was removed in 2026-10-13: it diverges
for electrode-sized conducting systems (charges blow up to 1e157 on a
graphene bilayer — spectral radius of $J/\eta$ exceeds 1). LAMMPS
`electrode/conp` likewise inverts the elastance matrix (`mat_inv`).

### Molecules: the neutral window

The equations above describe a metal: any $\mu$ other than the neutral one moves
charge. A molecule has a gap. Removing an electron costs $IP$, adding one returns
$EA$, and between them the molecule stays neutral:

$$Q(\mu) = \begin{cases} C(\mu - EA) & \mu < EA \\ 0 & EA \le \mu \le IP \\ C(\mu - IP) & \mu > IP \end{cases}$$

$C$ is the slope of the metallic model. Set `molecular` in Python, WASM and the
CLI (`compute_cpm_charges_molecular` in Rust) to take $IP = -\varepsilon_{HOMO}$
and $EA = -\varepsilon_{LUMO}$ from PM3. These are gas-phase levels: solvation of
the ion narrows the real window. With measured levels call
`compute_cpm_charges_in_window`.

The window sets the total charge. How it is shared between atoms still comes from
$\chi$ and $\eta$, which underestimate bond polarity: for the charges of a neutral
molecule use EEQ or a population analysis.

### Multi-Electrode Setups

`CpmConfig::mu_per_atom` (optional, `None` = uniform `mu_ev`) assigns one
applied potential per atom — e.g. plate A at $+V/2$, plate B at $-V/2$, as in
LAMMPS `fix electrode/conp ... couple`. The grand potential generalizes to
$\Omega = E_\text{elec} - \sum_i \mu_i q_i$.

### Electrochemical Energy Surface

Scanning $\mu$ produces the charge response curve $Q(\mu)$ and capacitance:

$$C(\mu) = \frac{\partial Q}{\partial \mu}$$

computed via finite differences over the $\mu$ scan.

---

## API

```rust
use sci_form::cpm::*;

// CPM charges at a given potential
let config = CpmConfig {
    mu_ev: 4.44,            // SHE (eV)
    dielectric: 78.5,       // water
    max_iter: 100,
    charge_tol: 1e-6,
    mu_per_atom: None,      // Some(vec) for multi-electrode setups
};
let result = compute_cpm_charges_checked(&elements, &positions, &config)?;
// result.charges: Vec<f64>
// result.total_charge: f64
// result.grand_potential: f64
// result.electrostatic_energy: f64
// result.mu_ev: f64
// result.converged: bool
// result.iterations: usize

// Electrochemical surface scan; the checked variant rejects a degenerate
// window, n_points < 2, dielectric < 1 and unsupported elements.
let surface = compute_cpm_surface_checked(
    &elements, &positions, mu_min, mu_max, n_points, dielectric,
)?;
// surface.mu_values: Vec<f64>
// surface.total_charge: Vec<f64>
// surface.free_energy: Vec<f64>
// surface.capacitance: Vec<f64>
```

---

## Supported elements and validation

CPM has electronegativity/hardness parameters for H, C, N, O, F, P, S, Cl, Fe,
Cu, Zn, Br and I. The CLI, Python and WASM checked entry point rejects other
elements, empty geometries, coordinate mismatches and a dielectric < 1.
`compute_cpm_surface_checked` additionally requires finite `mu_min < mu_max`
and `n_points >= 2`; the bare `compute_cpm_surface` remains infallible for
internal callers. The
unchecked Rust helper keeps its historical behaviour for internal callers.


### Python and WASM bindings

```python
from sci_form.beta import beta_compute_cpm_charges

result = beta_compute_cpm_charges(elements, coords, potential=4.44)
# result.charges, total_charge, grand_potential, electrostatic_energy,
# mu_ev, iterations, converged
```

```typescript
import { beta_compute_cpm_charges } from 'sci-form-wasm/beta';
const result = JSON.parse(
  beta_compute_cpm_charges(elements_json, coords_json, 4.44),
);
// { charges, total_charge, energy, grand_potential,
//   electrostatic_energy, mu_ev, iterations, converged }
```

`energy` is a legacy alias of `grand_potential`. The beta wrapper uses the
water dielectric (78.5); the canonical Python/WASM surface
`compute_cpm_charges(..., mu_ev, dielectric, molecular)` also exposes the
dielectric and the molecular mode.
Both wrappers use the checked solver and reject non-3N coordinates,
non-finite potentials, unsupported elements and empty geometries.

## Potential Scale

| Electrode potential | $\mu$ (eV) |
|-----------|-----------|
| SHE (Standard Hydrogen Electrode) | $4.44$ |
| +1 V vs SHE | $5.44$ |
| -1 V vs SHE | $3.44$ |
| Typical scan range | $[3.5, 5.5]$ |

A metal is neutral near its work function: copper ($\chi = 4.48$ eV) carries
$-0.006\,e$ at the SHE potential. Water is neutral there with `molecular`; without
it, it carries $-0.67\,e$, because the default model has no gap.

---

## Applications

- **Quantum capacitance** of molecular electrodes
- **Redox potential** estimation: $E^0 = -\Delta\Omega / nF$
- **Conformer ranking** under electrochemical bias
- **Charge response** analysis for molecular electronics

---

## Tests

```bash
cargo test --features beta-cpm --test experimental_gates -- test_cpm
```

9 integration tests (`tests/experimental/test_cpm.rs`) covering: charge equilibration convergence, total charge response to potential, monotonic charge-potential relationship, grand potential computation, capacitance positivity, electrochemical surface scanning, solvent dielectric effects, multi-element systems, and the LAMMPS bilayer comparison.

These tests live in the `experimental_gates` target — see [Overview](./overview.md#run-the-tests) for the full command matrix.

## Validation vs LAMMPS (F95, 2026-10-13)

Oracle `scripts/validation/oracle_cpm_lammps.py` + fixture
`tests/fixtures/validation/cpm_lammps.json` + gate
`test_cpm_bilayer_matches_lammps`: graphene bilayer capacitor (two 3×3-cell
flakes, AB @ 3.35 Å) at V = ±0.5/1/2 V vs LAMMPS `fix electrode/conp`
($\eta = 1.979$). Compared on voltage-induced charges
($\Delta Q = Q(V) - Q(0)$, where $\chi$ cancels exactly): both exactly linear
and antisymmetric; plate charge ratio 0.999 and per-atom cosine similarity 1.000
(tolerances 0.5 % and 0.999).

The gate uses the electrode model of LAMMPS, a hardness of
$14.3996\,\eta\sqrt{2/\pi} = 22.7$ eV on every atom. With the free-atom hardness of
carbon (10.0 eV) the plates hold more charge. Up to 3.4.0 the coupling was
between point charges and the hardness was half its value: the ratio was 1.76 and
the similarity 0.44.

LAMMPS recipe notes: `atom_modify map yes`, `kspace_modify gewald` for
uncharged starts, `pair_coeff` after `read_data`, two plates with `couple`
(a lone electrode group stays neutral), charges solve while stepping
(`run 1`), dump per-atom `q`.
