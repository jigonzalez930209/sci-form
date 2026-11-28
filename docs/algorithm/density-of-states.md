# Density of States (DOS) and Projected DOS

The density of states (DOS) describes how many electronic states exist at each
energy. sci-form computes the total DOS by Gaussian-smearing the orbital
energies of an electronic-structure method, and the atom-projected DOS (PDOS)
by weighting each orbital with its Mulliken populations.

> The reference, measured deviation, confidence region and limitations for this
> method are recorded in [Scientific validation](/validation/scientific-validation).

## Total DOS

<SvgDiagram src="/svg/dos-smearing.svg" alt="Water DOS from its six EHT eigenvalues broadened with σ = 0.1, 0.3 and 0.5 eV." />

Given orbital energies $\{\varepsilon_i\}$, the total DOS at energy $E$ is

$$
D(E) = \sum_{i=1}^{N_{\text{orb}}} G(E - \varepsilon_i, \sigma),
$$

with the Gaussian kernel

$$
G(x, \sigma) = \frac{1}{\sigma \sqrt{2\pi}} \exp\left(-\frac{x^2}{2\sigma^2}\right).
$$

The integral over the full window is approximately the number of orbitals
included, and $D(E) \geq 0$ everywhere.

### Parameters

| Parameter | Meaning | Default (CLI/Python) |
|-----------|---------|----------------------|
| $\sigma$ | Gaussian smearing width (eV), must be > 0 | 0.3 eV |
| $N_{\text{grid}}$ | number of energy points, must be ≥ 2 | 500 |
| $E_{\min}$ | lower edge of the energy window (eV) | -30 eV |
| $E_{\max}$ | upper edge, must be > $E_{\min}$ | 5 eV |

The energy window is **explicit**; it is not derived from the eigenvalues. The
implementation validates that both bounds are finite and that
$E_{\max} > E_{\min}$ (equal bounds are rejected because they produce a
degenerate grid).

## Energy grid

The grid is evenly spaced:

$$
E_k = E_{\min} + k \cdot \frac{E_{\max} - E_{\min}}{N_{\text{grid}} - 1},
\qquad k = 0, \ldots, N_{\text{grid}}-1.
$$

## Projected DOS

For atom $A$, the projected DOS is

$$
D_A(E) = \sum_{i=1}^{N_{\text{orb}}} w_{Ai} \, G(E - \varepsilon_i, \sigma),
$$

where the Mulliken weight of atom $A$ in orbital $i$ is

$$
w_{Ai} = \sum_{\mu \in A} \sum_\nu c_{\mu i} S_{\mu\nu} c_{\nu i}.
$$

The weights are normalized so that $\sum_A w_{Ai} = 1$ for each orbital, hence

$$
\sum_A D_A(E) = D(E) \quad \forall E.
$$

The expansion coefficients are the EHT MO coefficients and $S$ is the overlap
matrix; this is not the simpler $\sum_{\mu\in A}|c_{\mu i}|^2$ weight because
the EHT basis is non-orthogonal.

## API

### Rust

The root helper returns the total DOS:

```rust
use sci_form::compute_dos;

let result = compute_dos(&elements, &positions, 0.3, -30.0, 5.0, 500)?;
// result.energies: Vec<f64>   (eV)
// result.total_dos: Vec<f64>  (states/eV)
// result.pdos: Vec<Vec<f64>>  (one row per atom)
// result.sigma: f64           (eV)
```

Per-atom PDOS is computed by `sci_form::dos::compute_pdos`, which takes the
EHT orbital energies and coefficients:

```rust
use sci_form::dos::{compute_pdos, dos_mse, export_dos_json};

let result = compute_pdos(
    &elements, &flat_positions, &orbital_energies, &coefficients,
    n_electrons, 0.3, -30.0, 5.0, 500,
)?;
// result.pdos[atom][grid_point]
```

`export_dos_json` serializes a `DosResult` with a `pdos` object keyed by atom
index when PDOS is present; `dos_mse` compares two equal-length curves.

### CLI

```bash
sci-form dos "[8,1,1]" "$WATER" --e-min=-20 --e-max=-5 -n 6
```

The CLI reports the total DOS as `{"sigma": ..., "data": [[energy, dos], ...]}`.
It does not emit PDOS arrays.

### Python

```python
import sci_form
result = sci_form.compute_dos(
    elements, coords, sigma=0.3, e_min=-30.0, e_max=5.0, n_points=500
)
print(result.energies, result.total_dos, result.sigma)
```

The Python `DosResult` contains `energies`, `total_dos` and `sigma`; PDOS is a
Rust-side API.

### WASM

```typescript
const result = JSON.parse(
  compute_dos(elementsJson, coordsJson, 0.3, -30, 5, 500)
);
// result.energies, result.total_dos, result.sigma, result.n_atoms_pdos
```

The WASM serializer now emits the full `f64` energy/DOS arrays. It previously
rounded energies to four decimals and DOS values to six, so the same call
disagreed with Python and could turn small but physical DOS values into `0`.

### Measured example

Water (`[8,1,1]`, σ=0.3 eV, −30…5 eV, 500 points):

```text
energies[0] = -30.0 eV
energies[1] = -29.929859719438877 eV
total_dos[0] = 8.019326492574992e-19 states/eV
max(total_dos) = 1.9053227261243049 states/eV
n_atoms_pdos = 3
```

The root validates the window before running EHT, so `sigma <= 0/NaN`,
`n_points < 2` (and a negative, fractional or non-finite `n_points` in the
bindings), non-finite bounds and `e_max <= e_min` fail without a wasted SCF
solve. Empty/non-finite geometries and atomic numbers outside `1..=118` are
rejected; valid elements without EHT parameters (`Z=104`) return an
unsupported-element error. Python/WASM map these to `ValueError`/`{"error"}`.

### Other electronic-structure methods

`compute_dos_multimethod` / `dos-multimethod` build the same total DOS from the
orbital energies of `eht`, `pm3`, `xtb` (GFN2), `gfn1`, `gfn2` or `hf3c`, and
also report the method string in lowercase, `homo_energy`, `lumo_energy`,
`gap` and the underlying `orbital_energies`.

Water at the measured defaults (σ=0.3 eV, 64 points, −30…5 eV):

| Method | Orbitals | HOMO (eV) | LUMO (eV) | Gap (eV) |
|---|---:|---:|---:|---:|
| `eht` | 6 | −14.800000 | −8.431381 | 6.368619 |
| `pm3` | 6 | −12.333422 | 4.078556 | 16.411978 |
| `xtb` | 6 | −12.176981 | 2.462260 | 14.639242 |
| `gfn1` | 8 | −13.620965 | −4.292050 | 9.328915 |
| `gfn2` | 6 | −12.176981 | 2.462260 | 14.639242 |
| `hf3c` | 7 | −10.645928 | 16.472897 | 27.118825 |

Empty/non-finite geometries are `ValueError`/`{error}`; method parsing and
`sigma/e_min/e_max/n_points` validation happen before the solve.

## Validation

- **Grid match**: `len(energies) == len(total_dos) == n_points`.
- **Non-negative**: all DOS values are ≥ 0.
- **PDOS sum**: for `compute_pdos`, the per-atom curves sum to the total at
  every grid point.
- **σ effect**: narrower σ produces sharper, taller peaks.
- **Window**: `n_points < 2`, `sigma <= 0`, non-finite bounds and
  `e_max <= e_min` are rejected.
- **MSE**: `dos_mse` requires equal-length curves and returns the mean squared
  difference.
