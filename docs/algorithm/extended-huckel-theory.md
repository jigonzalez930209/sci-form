# Extended Hückel Theory (EHT)

sci-form implements a full **Extended Hückel Theory** (EHT) pipeline for semiempirical electronic-structure calculations. EHT calculates molecular orbital (MO) energies, coefficients, and volumetric orbital densities from a 3D geometry without self-consistent field iteration.

> The reference, measured deviation, confidence region and limitations for this
> method are recorded in [Scientific validation](/validation/scientific-validation).

## Overview

<SvgDiagram src="/svg/eht-pipeline.svg" alt="Extended Hückel pipeline B1–B5 for water: STO-3G basis, S and H matrices, HC = SCE with HOMO/LUMO, orbital grid and Marching Cubes isosurface." />

EHT was introduced by Hoffmann (1963) as an extension of Hückel theory to all valence electrons (not just π electrons). It requires only:

1. The molecular geometry (Cartesian coordinates)
2. A set of Valence State Ionization Potentials (VSIP) per element
3. Slater-type orbital exponents per element

The pipeline has five phases:

| Phase | Description |
|-------|-------------|
| B1 | Build atomic orbital basis from element parameters |
| B2 | Compute overlap matrix S and Hamiltonian H |
| B3 | Solve generalized eigenproblem HC = SCE |
| B4 | Evaluate MO densities on 3D volumetric grid |
| B5 | Extract isosurfaces via Marching Cubes |

---

## Phase B1: Atomic Basis Set

Each atom contributes one or two valence orbitals (s and p) described as **Slater-type orbitals (STOs)** expanded in a minimal STO-3G Gaussian basis.

### Slater-Type Orbitals

A Slater orbital of principal quantum number $n$ and exponent $\zeta$ (bohr⁻¹):

$$
\chi_{nlm}(r,\theta,\phi) = N \cdot r^{n-1} e^{-\zeta r} \cdot Y_l^m(\theta,\phi)
$$

where $N$ is a normalization constant and $Y_l^m$ are spherical harmonics.

### STO-3G Expansion

Each Slater orbital is approximated by 3 Gaussian primitives fitted to reproduce the STO shape:

$$
\chi(\mathbf{r}) = \sum_{k=1}^{3} d_k \cdot G_k(\alpha_k, \mathbf{r} - \mathbf{R}_A)
$$

where $G_k(\alpha_k, \mathbf{r}) = N_k \exp(-\alpha_k |\mathbf{r}|^2)$ is a normalized Gaussian primitive.

### VSIP Parameter Table

The following Hoffmann parameters are used as diagonal Hamiltonian elements:

| Element | Orbital | VSIP (eV) | Slater $\zeta$ (bohr⁻¹) |
|---------|---------|-----------|--------------------------|
| H  | 1s | −13.6  | 1.300 |
| C  | 2s | −21.4  | 1.625 |
| C  | 2p | −11.4  | 1.625 |
| N  | 2s | −26.0  | 1.950 |
| N  | 2p | −13.4  | 1.950 |
| O  | 2s | −32.3  | 2.275 |
| O  | 2p | −14.8  | 2.275 |
| F  | 2s | −40.0  | 2.425 |
| F  | 2p | −18.1  | 2.425 |
| Cl | 3s | −26.3  | 2.183 |
| Cl | 3p | −14.2  | 1.733 |
| Br | 4s | −22.07 | 2.588 |
| Br | 4p | −13.1  | 2.131 |
| I  | 5s | −18.0  | 2.679 |
| I  | 5p | −12.7  | 2.322 |

---

## Phase B2: Overlap Matrix and Hamiltonian

### Overlap Matrix $S$

$$
S_{ij} = \int \chi_i(\mathbf{r})\, \chi_j(\mathbf{r})\, d\mathbf{r}
$$

Computed analytically using the **Gaussian product theorem**: the product of two Gaussians centered at $\mathbf{A}$ and $\mathbf{B}$ is a single Gaussian centered at the weighted midpoint $\mathbf{P}$:

$$
G_a(\alpha, \mathbf{r} - \mathbf{A}) \cdot G_b(\beta, \mathbf{r} - \mathbf{B}) = K_{AB} \cdot G_{a+b}(\gamma, \mathbf{r} - \mathbf{P})
$$

where $\gamma = \alpha + \beta$, $\mathbf{P} = \frac{\alpha \mathbf{A} + \beta \mathbf{B}}{\gamma}$, and $K_{AB} = \exp\!\left(-\frac{\alpha\beta}{\gamma}|\mathbf{A}-\mathbf{B}|^2\right)$.

This allows exact analytical evaluation of all $\langle s|s \rangle$, $\langle s|p \rangle$, and $\langle p|p \rangle$ integrals without numerical quadrature.

### Hamiltonian Matrix $H$

The explicit constant must be finite and strictly positive; `None` (or `0.0`
in the WASM ABI) selects the default 1.75. A non-positive or non-finite
constant used to propagate into every off-diagonal element (or be silently
replaced on one surface), so it is now rejected.

**Diagonal elements** (Hückel approximation):

$$
H_{ii} = \text{VSIP}_i
$$

**Off-diagonal elements** (Wolfsberg-Helmholtz approximation):

$$
H_{ij} = \frac{1}{2} K \cdot S_{ij} \cdot (H_{ii} + H_{jj})
$$

where $K = 1.75$ is the **Wolfsberg-Helmholtz constant**. This is the key approximation of EHT: the resonance integral between two orbitals is proportional to their overlap and the average of their ionization potentials.

---

## Phase B3: Generalized Eigenproblem

The EHT secular equation is the generalized eigenproblem:

$$
\mathbf{H}\mathbf{C} = \mathbf{S}\mathbf{C}\mathbf{E}
$$

where $\mathbf{E}$ is a diagonal matrix of orbital energies and the columns of $\mathbf{C}$ are MO coefficient vectors. sci-form solves this using **Löwdin symmetric orthogonalization**:

### Step 1: Diagonalize S

$$
\mathbf{S} = \mathbf{U}\,\mathbf{\Lambda}\,\mathbf{U}^T
$$

### Step 2: Compute $S^{-1/2}$

$$
\mathbf{S}^{-1/2} = \mathbf{U}\,\text{diag}\!\left(\lambda_i^{-1/2}\right)\,\mathbf{U}^T
$$

Eigenvalues smaller than $10^{-10}$ are discarded to avoid numerical instability.

### Step 3: Transform to Standard Form

$$
\mathbf{H}' = \mathbf{S}^{-1/2}\,\mathbf{H}\,\mathbf{S}^{-1/2}
$$

### Step 4: Diagonalize $H'$

$$
\mathbf{H}'\mathbf{C}' = \mathbf{C}'\mathbf{E}
$$

### Step 5: Back-Transform Coefficients

$$
\mathbf{C} = \mathbf{S}^{-1/2}\,\mathbf{C}'
$$

Eigenvalues are sorted in ascending order. The HOMO and LUMO indices are identified from the number of valence electrons (filled two electrons per orbital).

### Output: EhtResult

```rust
pub struct EhtResult {
    pub energies: Vec<f64>,      // MO energies (eV), ascending
    pub coefficients: Vec<Vec<f64>>, // C matrix: coefficients[ao][mo]
    pub n_electrons: usize,       // total valence electrons
    pub homo_index: usize,        // HOMO (0-based)
    pub lumo_index: usize,        // LUMO (0-based)
    pub homo_energy: f64,         // eV
    pub lumo_energy: f64,         // eV
    pub gap: f64,                 // HOMO-LUMO gap (eV)
}
```

---

## Phase B4: Orbital Grid Evaluation

Once the MO coefficients are known, any orbital $\psi_m$ can be evaluated on a 3D volumetric grid:

$$
\psi_m(\mathbf{r}) = \sum_{\mu=1}^{N_\text{AO}} C_{\mu m}\, \chi_\mu(\mathbf{r})
$$

The **orbital density** (for visualization) is:

$$
\rho_m(\mathbf{r}) = |\psi_m(\mathbf{r})|^2
$$

The grid is parallelized over chunks using Rayon, evaluating all AO basis functions at each grid point.

### Grid Parameters

```rust
pub struct VolumetricGrid {
    pub origin: [f64; 3],    // lower-left corner (Å)
    pub spacing: f64,         // grid spacing (Å), default 0.15
    pub dims: [usize; 3],    // (Nx, Ny, Nz)
    pub values: Vec<f32>,    // scalar field (f32 for compact transfer)
}
```

---

## Phase B5: Marching Cubes Isosurface

Isosurfaces of MO density are extracted using the **Marching Cubes** algorithm (Lorensen & Cline 1987):

1. For each voxel cube in the grid, determine which vertices are inside/outside the isovalue threshold
2. Use the 256-case lookup table to identify the edge intersections
3. Interpolate vertex positions on crossed edges
4. Return a triangle mesh

The isosurface mesh is returned as:

```rust
pub struct IsosurfaceMesh {
    pub vertices: Vec<[f32; 3]>,    // xyz positions
    pub normals: Vec<[f32; 3]>,     // per-vertex normals
    pub indices: Vec<u32>,           // triangle indices
}
```

---

## Gradients and geometry optimization

The sum of the occupied orbital energies has no repulsion between atoms, so
alone it is not a geometry surface. The optimizer uses a separate one:

$$E(R) = \sum_{\mu\nu} P_{\mu\nu} H^0_{\mu\nu} + \tfrac12\sum_{AB}\gamma_{AB}\,q_A q_B - TS + \sum_{A<B} E^{rep}_{AB}(R_{AB})$$

- $H^0$ uses the weighted Wolfsberg–Helmholz formula,
  $K = 1 + \kappa + \Delta^2 - \Delta^4\kappa$ with
  $\Delta = (H_{ii} - H_{jj})/(H_{ii} + H_{jj})$ and $\kappa = 0.658$.
- $q$ are the Mulliken charges, solved to self-consistency. $\gamma$ is the
  Klopman–Ohno function of the GFN1-xTB hardnesses. This term makes it cost
  energy to pull C⁺ and F⁻ apart; without it polar bonds break.
- $E^{rep}$ is the electrostatic repulsion between neutral atoms of Anderson
  ([1975](https://doi.org/10.1063/1.430562)): valence cores and spherical valence
  densities, averaged over the two atoms.
- $T$ is 300 K, which only matters for systems with no gap.

The orbital parameters of this surface are **fitted** for H, B, C, N, O, F, Si, P,
S, Cl, Br and I, to the experimental geometries and force constants of 40 small
molecules (`scripts/validation/fit_eht_surface.py`). Hoffmann's parameters make
water linear. Orbital energies, gaps and populations reported by `eht_calculate`
keep the standard parameters and $K = 1.75$. Metals use their standard parameters
on this surface too, and are not validated.

The gradient is analytic:

<SvgDiagram src="/svg/eht-gradient.svg" alt="Analytic EHT gradient on the charge self-consistent surface" />

- Cost: one self-consistent solve per geometry.
- `gradients` is one `[dE/dx, dE/dy, dE/dz]` triple per atom in eV/Å.
- `rms_gradient` and `max_gradient` summarise the gradient norm.
- The net gradient over all atoms is zero within numerical noise
  (translational invariance).

For the PySCF water geometry
`[0,0,0.1173, 0,0.7572,-0.4692, 0,-0.7572,-0.4692]`:

```text
energy       = -174.53896064216153 eV
rms_gradient = 0.3131940435949464 eV/Å
max_gradient = 0.6634382205837168 eV/Å
```

The gradient is the derivative of the surface, not a force; the BFGS optimizer receives its negative.

`optimize_geometry_eht` feeds the same gradient to the shared BFGS engine and
returns the optimized positions, the energy at each step and the convergence
flags. `step_size` is the maximum BFGS step (default 0.2 Å, shared by Rust,
Python and the CLI); `max_steps` must be a finite non-negative integer and
`grad_threshold`/`energy_threshold` must be finite and positive. Elements must
be in `1..=118`, coordinates exactly `3N` finite values, and non-finite
gradients/energies abort the run. The command reports `converged` explicitly
and still exits 0 for a completed non-converged run.

Optimized geometries against experiment (`crates/qm/tests/eht_geometry.rs`):

| Molecules | Bond error, mean (max) | Angle error, mean (max) |
|---|---:|---:|
| 12 not used in the fit | 1.6 % (5.0) | 2.7° (6.0) |
| 40 used in the fit | 1.3 % (10.2) | 2.3° (7.0) |

| Bond | Error | Angle | Error |
|---|---:|---|---:|
| C–F (fluoromethane) | +0.5 % | H–C–F | −1.3° |
| C–Cl (chloromethane) | −0.7 % | H–C–Cl | +1.4° |
| C–C (ethane) | +0.9 % | C–C–H | −2.3° |
| C–C (benzene) | −0.6 % | C–O–H (methanol) | +3.8° |
| O–H (water) | +0.8 % | H–O–H | +7.0° |
| C–C (acetonitrile, not fitted) | +4.7 % | C–O–H (formic acid, not fitted) | +6.0° |

The 12 molecules also served to choose between two strengths of the fit penalty,
so they are not a fully blind test. The worst cases are the bonds of PH₃ and SiF₄.
Use PM3, GFN2 or UFF for production structures.

Versions up to 3.4.0 added the bare $Z_iZ_j/R$ of the full nuclei to the
valence energies, and every molecule flew apart.

---

## API

### Rust

```rust
use sci_form::eht::solve_eht;

let elements = [8u8, 1, 1];
let positions = [
    [0.0, 0.0, 0.1173],
    [0.0, 0.7572, -0.4692],
    [0.0, -0.7572, -0.4692],
];

let result = solve_eht(&elements, &positions, None)?;
println!("HOMO: {:.2} eV", result.homo_energy);
println!("LUMO: {:.2} eV", result.lumo_energy);
println!("Gap:  {:.2} eV", result.gap);

let gradient = sci_form::eht::gradients::compute_eht_gradient(&elements, &positions)?;
println!("RMS gradient: {:.3} eV/Å", gradient.rms_gradient);

let mesh = sci_form::compute_orbital_mesh(
    &elements, &positions, "eht", result.homo_index, 0.2, 3.0, 0.02,
)?;
```

### Python

```python
import sci_form

elements = [8, 1, 1]
coords = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]

result = sci_form.solve_eht(elements, coords)   # `eht_calculate` is a deprecated alias
print(f"HOMO = {result.homo_energy:.2f} eV")
print(f"LUMO = {result.lumo_energy:.2f} eV")
print(f"Gap  = {result.gap:.2f} eV")
print(f"Coefficients shape: {len(result.coefficients)} x {len(result.coefficients[0])}")

gradient = sci_form.compute_eht_gradient(elements, coords)
print(gradient.rms_gradient, gradient.max_gradient)
```

### TypeScript / WASM

```typescript
import init, { eht_calculate, compute_eht_gradient, eht_orbital_grid_typed } from 'sci-form-wasm';

await init();

const elements = JSON.stringify([8, 1, 1]);
const coords = JSON.stringify([
  0.0, 0.0, 0.1173,
  0.0, 0.7572, -0.4692,
  0.0, -0.7572, -0.4692,
]);

const result = JSON.parse(eht_calculate(elements, coords, 1.75));
console.log(`HOMO = ${result.homo_energy.toFixed(2)} eV`);
console.log(`Gap  = ${result.gap.toFixed(2)} eV`);

// Orbital volume as a flat Float32Array (Nx × Ny × Nz)
const orbital = eht_orbital_grid_typed(elements, coords, result.homo_index, 0.2);
// orbital: Float32Array — ready for Three.js Data3DTexture

const gradient = JSON.parse(compute_eht_gradient(elements, coords));
console.log(`E = ${gradient.energy.toFixed(3)} eV, ` +
  `RMS gradient = ${gradient.rms_gradient.toFixed(3)} eV/Å`);
```

### Orbital mesh validation

`compute_orbital_mesh` accepts `eht`, `pm3`, `xtb` or `hf3c`, a valid
`mo_index`, finite `spacing > 0`, finite `padding >= 0`, and a finite
`isovalue` (zero is allowed for a nodal surface). The water HOMO with
`spacing=0.2 Å`, `padding=3 Å`, `isovalue=0.02` produces a finite grid and
surface:

```text
EHT HOMO mesh: 544 triangles, grid [31, 39, 34], gap 6.358 eV
```

| Gate | Invalid input | Result |
|---|---|---|
| Grid spacing | 0, negative, NaN, Inf | rejected |
| Padding | negative, NaN, Inf | rejected |
| Isovalue | NaN, ±Inf | rejected |
| MO index | outside `0..n_basis` | rejected with the valid range |
| Geometry | empty, mismatched, non-finite | rejected |

The mesh is a marching-cubes isosurface, not a quantitative orbital density;
`grid.values` carries the raw orbital amplitudes in the same method's units.

---

## EHT/UFF fallback

`compute_eht_or_uff_fallback` chooses the electronic workflow from the EHT
support level:

| Support | `allow_experimental_eht` | Mode |
|---|---|---|
| supported | any | `eht` |
| experimental | true | `eht` |
| experimental | false | `uff_fallback` |
| unsupported | any | `uff_fallback` |

The fallback mode reports a UFF energy in kcal/mol and the support metadata.
The EHT mode reports orbital energies, HOMO/LUMO/gap and the same support
metadata. Python returns a flat dictionary; WASM keeps the core `result` object
but also exposes the flattened fields.

Invalid geometry is a global error (`ValueError`/`{error}`), not a fallback
decision. A UFF SMILES/element mismatch is an error because the fallback cannot
evaluate that geometry.

## Support metadata

`eht_support(elements)` reports the parameter coverage without running an SCF:

| Level | Meaning |
|---|---|
| `supported` | Every element has validated EHT parameters |
| `experimental` | At least one element uses provisional d-block or hydrogenic derived parameters |
| `unsupported` | At least one element has no EHT parameter set |

`has_transition_metals` is true only for d-block elements
(`Z = 21–30, 39–48, 72–80`); lanthanides and actinides may produce
`experimental` parameters but do not set this flag. The per-element arrays are
sorted and deduplicated: `supported_elements`, `provisional_elements` and
`unsupported_elements`. Python exposes them as `list[int]`; WASM uses JSON
number arrays. `get_eht_support` is the legacy alias on Rust/WASM. Empty
element lists return empty arrays; atomic numbers outside `1..=118` appear as
unsupported.

## Capabilities and Limitations

| Property | Value |
|----------|-------|
| Supported elements | H, C, N, O, F, Si, P, S, Cl, Br, I |
| Basis set | STO-3G (minimal, 1–2 orbitals per atom) |
| Correlation | None (single-determinant) |
| Relativistic effects | No |
| Self-consistency | No (one-shot diagonalization) |
| Cost | $O(N^3)$ diagonalization + $O(N^2)$ overlap |

EHT is appropriate for qualitative visualization of frontier orbitals (HOMO/LUMO), rough HOMO-LUMO gap estimates, and as a fast electronic descriptor. For quantitative accuracy, DFT or post-Hartree-Fock methods are required.

---

## References

1. Hoffmann, R. *An Extended Hückel Theory. I. Hydrocarbons.* J. Chem. Phys. **1963**, 39, 1397–1412.
2. Wolfsberg, M.; Helmholtz, L. *The Spectra and Electronic Structure of the Tetrahedral Ions MnO₄⁻, CrO₄²⁻, and ClO₄⁻.* J. Chem. Phys. **1952**, 20, 837–843.
3. Löwdin, P.-O. *On the Non-Orthogonality Problem Connected with the Use of Atomic Wave Functions in the Theory of Molecules and Crystals.* J. Chem. Phys. **1950**, 18, 365–375.
4. Lorensen, W. E.; Cline, H. E. *Marching Cubes: A High Resolution 3D Surface Construction Algorithm.* SIGGRAPH **1987**, 21, 163–169.
