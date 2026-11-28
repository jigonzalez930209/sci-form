# Population Analysis (Mulliken & Löwdin)

Population analysis extracts **per-atom partial charges** from the molecular orbital coefficients produced by the EHT solver. sci-form implements both Mulliken and Löwdin partitioning schemes.

## Overview

Given the density matrix $P$ and overlap matrix $S$ from the EHT solution, population analysis answers: *how many electrons does each atom "own"?*

## Mulliken Population Analysis

<SvgDiagram src="/svg/population-mulliken.svg" alt="Mulliken analysis of water: PS diagonal summed per atom gives populations 7.172 / 0.414 and charges −1.172 / +0.586." />

### Density Matrix

The density matrix is constructed from occupied molecular orbital coefficients:

$$
P_{\mu\nu} = \sum_{i}^{\text{occ}} n_i \, C_{\mu i} \, C_{\nu i}
$$

where $n_i$ is the occupation number (2 for closed-shell doubly occupied orbitals) and $C_{\mu i}$ is the coefficient of atomic orbital $\mu$ in molecular orbital $i$.

### Mulliken Charge Formula

The Mulliken charge on atom $A$ is:

$$
q_A = Z_A - \sum_{\mu \in A} (PS)_{\mu\mu}
$$

where:
- $Z_A$ is the nuclear charge (number of valence electrons)
- $(PS)_{\mu\mu} = \sum_\nu P_{\mu\nu} S_{\mu\nu}$ is the **gross orbital population** for orbital $\mu$
- The sum runs over all atomic orbitals $\mu$ centered on atom $A$

### Charge Conservation

The total Mulliken charges always sum to the net molecular charge:

$$
\sum_A q_A = Q_{\text{total}}
$$

This follows from $\text{Tr}(PS) = N_{\text{electrons}}$.

## Löwdin Population Analysis

<SvgDiagram src="/svg/population-lowdin.svg" alt="Löwdin analysis: S^1/2 P S^1/2 diagonal gives water charges O −1.093 and H +0.546." />

### Symmetric Orthogonalization

Löwdin analysis first orthogonalizes the basis by diagonalizing the overlap matrix:

$$
S = U \Lambda U^T \quad \Rightarrow \quad S^{1/2} = U \Lambda^{1/2} U^T
$$

### Löwdin Charge Formula

The Löwdin density matrix in the orthogonalized basis is:

$$
\tilde{P} = S^{1/2} P \, S^{1/2}
$$

The Löwdin charge on atom $A$:

$$
q_A = Z_A - \sum_{\mu \in A} \tilde{P}_{\mu\mu}
$$

### Advantages Over Mulliken

| Property | Mulliken | Löwdin |
|----------|----------|--------|
| Basis-set dependence | Strong — charges shift with basis size | Weaker — more stable |
| Orbital populations | Can be negative | Always $0 \leq \tilde{P}_{\mu\mu} \leq 2$ |
| Overlap handling | Splits 50/50 between atoms | Orthogonalizes first |
| Rotational invariance | No | Yes |

## Measured example

For the water geometry
`[0,0,0.1173, 0,0.7572,-0.4692, 0,-0.7572,-0.4692]`:

```text
Mulliken charges = [-1.172140982427667, 0.5860704912138248, 0.5860704912138263]
Löwdin charges   = [-1.0926415761622188, 0.5463207880810946, 0.5463207880810956]
Mulliken AO pops = [1.866270587878781, 2.0000000000000027, 1.546976159313931,
                    1.758894235234952, 0.4139295087861751, 0.41392950878617374]
charge error     = 1.6e-14
HOMO / LUMO      = -14.800000000000024 / -8.43736333327947 eV
gap              = 6.3626366667205545 eV
```

For odd-electron references, the SOMO is counted once in the density and the
frontier indices use `ceil(N/2)`, matching the EHT solver. A boron atom, for
example, reports the three degenerate p orbitals as HOMO/LUMO with zero gap
instead of mislabelling the 2s orbital as the HOMO.

## API

### Rust

```rust
use sci_form::compute_population;

let result = compute_population(&elements, &positions)?;
// result.mulliken_charges: Vec<f64>     (per atom)
// result.lowdin_charges: Vec<f64>       (per atom)
// result.mulliken_populations: Vec<f64> (per AO)
// result.warnings: Vec<String>
```

### CLI

```bash
sci-form population "[8,1,1]" "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]"
# JSON with mulliken_charges, lowdin_charges, mulliken_populations, ...
```

### Python

```python
import sci_form
result = sci_form.compute_population([8, 1, 1], coords)
print(result.mulliken_charges)      # per atom
print(result.mulliken_populations)  # per AO
```

### WASM

```typescript
import { compute_population } from 'sci-form';
const result = JSON.parse(compute_population("[8,1,1]", coordsJson));
// result.mulliken_charges, result.lowdin_charges
```

All three surfaces reject empty geometries and coordinate-length mismatches.
Elements without EHT parameters make the calculation fail; `warnings` only
reports coverage gaps that do not prevent it (for example an element without a
valence-electron model).

## Validation

- **Charge conservation**: $\sum_i q_i = Q_{\text{total}}$ tested for all molecules
- **Electronegativity ordering**: O charges < C charges < H charges (expected from EN)
- **Equivalence**: Symmetry-equivalent atoms get equal charges (e.g., H atoms in CH₄)
- **Boundedness**: Löwdin populations always in $[0, 2]$


## Wiberg and Mayer bond orders

`compute_bond_orders` builds the EHT density matrix and reports one entry for
every atom pair (not only bonded pairs). For Löwdin-orthogonalized density
$P^{\mathrm{L}} = S^{1/2} P S^{1/2}$ and the $PS$ matrix,

$$
W_{AB} = \sum_{\mu\in A}\sum_{\nu\in B} \left(P^{\mathrm{L}}_{\mu\nu}\right)^2,
\qquad
M_{AB} = \sum_{\mu\in A}\sum_{\nu\in B} (PS)_{\mu\nu}(PS)_{\nu\mu}.
$$

The reported `wiberg_valence` and `mayer_valence` are the sums of the
corresponding indices over all partners of each atom. Distances are in Å;
single-pair entries are not a bond perception list, so nonbonded pairs also
appear with small indices.

```mermaid
flowchart LR
    A[elements + positions] --> B[EHT: basis, S, occupied coefficients]
    B --> C[Density matrix P]
    C --> D[PS and Löwdin P]
    D --> E[Pairwise Wiberg/Mayer sums]
    E --> F[BondOrderResult + per-atom valences]
```

```rust
let h2 = sci_form::compute_bond_orders(&[1, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]])?;
assert_eq!(h2.bonds.len(), 1);
assert!((h2.bonds[0].distance - 0.74).abs() < 1e-12);
assert!((h2.bonds[0].wiberg - 1.0).abs() < 1e-6);
assert!((h2.bonds[0].mayer - 1.0).abs() < 1e-6);
```

| Surface | Entry point |
|---|---|
| Rust | `compute_bond_orders(elements, positions)` |
| Python | `compute_bond_orders(elements, coords)` (alias `bond_orders`) |
| WASM | `compute_bond_orders(elements_json, coords_json)` |
| CLI | not exposed |

A single atom returns no pairs and zero valences. Mismatched coordinate
lengths, empty geometries, non-finite coordinates and atomic numbers outside
`1..=118` are rejected; valid elements without EHT parameters (for example Z=104) return an unsupported-element error. Python maps these caller errors
to `ValueError`, WASM returns `{"error": ...}`. The indices are EHT/STO-3G
screening values, not a transition-density or correlated bond-order analysis.
