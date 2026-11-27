# Force Fields

sci-form uses two force fields in sequence: a **Bounds Violation Force Field** for the initial embedding stage, and an **ETKDG 3D Force Field** for the refinement stage. Both are minimized using the BFGS quasi-Newton optimizer.

## 1. Bounds Violation Force Field

This force field operates in 4D (or 3D) space and penalizes violations of the distance bounds. Its goal is to move atoms from the approximate eigendecomposition coordinates to positions that satisfy all pairwise distance constraints.

### Energy Function

$$E_{\text{total}} = E_{\text{dist}} + w_{\text{chiral}} \cdot E_{\text{chiral}} + w_{4D} \cdot E_{4D}$$

#### Distance Violation Term

For each pair $(i, j)$ with bounds $[l_{ij}, u_{ij}]$ and current distance $d_{ij}$, only considering pairs where $u_{ij} - l_{ij} \leq 5.0$ (the "basin" filter):

$$E_{\text{dist}} = \sum_{i<j} \begin{cases}
\left(\frac{d_{ij}^2}{u_{ij}^2} - 1\right)^2 & \text{if } d_{ij} > u_{ij} \\[8pt]
\left(\frac{2\,l_{ij}^2}{l_{ij}^2 + d_{ij}^2} - 1\right)^2 & \text{if } d_{ij} < l_{ij} \\[8pt]
0 & \text{otherwise}
\end{cases}$$

<SvgDiagram src="/svg/force-fields-overview.svg" alt="Bounds-violation force field: flat-bottom distance penalty, signed chiral volume and 4D penalty." />

The **basin filter** ($u - l \leq 5.0$) skips widely constrained pairs (typically distant non-bonded atoms) to focus optimization on well-determined distances.

#### Chiral Volume Term

For each chiral center with neighbors $(a, b, c, d)$:

$$E_{\text{chiral}} = \sum \begin{cases}
(V - V_{\text{upper}})^2 & \text{if } V > V_{\text{upper}} \\
(V - V_{\text{lower}})^2 & \text{if } V < V_{\text{lower}} \\
0 & \text{otherwise}
\end{cases}$$

where $V = \vec{v}_1 \cdot (\vec{v}_2 \times \vec{v}_3)$ is the signed volume of the tetrahedron formed by the four neighbor atoms, with $\vec{v}_k = \mathbf{x}_{n_k} - \mathbf{x}_{n_0}$.

#### 4D Penalty Term

$$E_{4D} = \sum_{i=1}^{N} x_{i4}^2$$

This penalizes the 4th dimension, driving coordinates toward a 3D embedding.

### Two-Phase Minimization

| Phase | $w_{\text{chiral}}$ | $w_{4D}$ | Purpose |
|-------|---------------------|----------|---------|
| 1 | 1.0 | 0.1 | Establish correct chirality |
| 2 | 0.2 | 1.0 | Collapse 4th dimension |

Phase 2 only runs when 4D embedding is used (molecule has chiral centers).

### BFGS Optimizer (Bounds FF)

The bounds force field uses a **full BFGS** optimizer with an $N_{dim} \times N_{dim}$ inverse Hessian approximation:

- **$N_{dim}$** = $N \times d$ (number of atoms × number of dimensions)
- **Maximum iterations**: 400 per pass
- **Force tolerance**: $10^{-3}$
- **Line search**: Cubic/quadratic interpolation backtracking (matching RDKit)
- **Gradient scaling**: $\times 0.1$, capped at 10.0 per component
- **Restarts**: up to 50 passes of 400 iterations each

The optimizer converges when the maximum gradient component falls below the force tolerance.

## 2. ETKDG 3D Force Field

After projecting to 3D, this force field refines the geometry using experimentally-derived torsion preferences.

### Energy Function

$$E_{\text{3D}} = E_{\text{torsion}} + E_{\text{inversion}} + E_{\text{dist12}} + E_{\text{angle}} + E_{\text{dist13}} + E_{\text{longrange}}$$

Terms are added in this exact order, matching RDKit's `construct3DForceField`.

#### M6 Torsion Terms

For each rotatable bond with matched CSD pattern:

$$E_{\text{torsion}} = \sum_{k=1}^{6} V_k\left(1 + s_k \cos(k\phi)\right)$$

where $V_k$ and $s_k$ are the Fourier coefficients from the CSD pattern. The cosines are computed using **Chebyshev polynomial recurrence** (no trigonometric functions beyond the initial $\cos\phi$):

$$
\begin{aligned}
\cos(2\phi) &= 2\cos^2\phi - 1 \\
\cos(3\phi) &= 4\cos^3\phi - 3\cos\phi \\
\cos(4\phi) &= 8\cos^4\phi - 8\cos^2\phi + 1 \\
\cos(5\phi) &= 16\cos^5\phi - 20\cos^3\phi + 5\cos\phi \\
\cos(6\phi) &= 32\cos^6\phi - 48\cos^4\phi + 18\cos^2\phi - 1
\end{aligned}
$$

<SvgDiagram src="/svg/force-fields-torsion.svg" alt="A real CSD torsion pattern decomposed into its Fourier components, with the Chebyshev recurrences." />

#### UFF Inversion Terms

For SP2 atoms (C, N, O) with 3 neighbors, out-of-plane bending is penalized:

$$E_{\text{inv}} = \frac{K_{\text{base}} \cdot 10}{3} \sum_{\text{perm}} (1 - \sin Y)$$

where $Y$ is the Wilson out-of-plane angle, and:
- $K_{\text{base}} = 50.0$ for C bonded to SP2 oxygen
- $K_{\text{base}} = 6.0$ for all other cases

Three permutations are evaluated for each improper center (cycling through the neighbor triples).

#### Distance Constraints

| Type | Force Constant $k$ | Application |
|------|-------------------|-------------|
| 1-2 (bond lengths) | 100.0 | All bonded pairs, flat-bottom ±0.01 Å |
| 1-3 (angle distances) | 100.0 | Pairs involving improper centers |
| Long-range | 10.0 | All remaining pairs from bounds matrix |

**Flat-bottom form:**
$$E = \frac{k}{2}(d - d_{\text{bound}})^2 \quad \text{when } d \text{ outside } [d_0 - \epsilon, d_0 + \epsilon]$$

#### Angle Constraints

For SP/linear atoms, constrain the angle to 180°:

$$E_{\text{angle}} = k(\theta - 180°)^2$$

### BFGS Optimizer (ETKDG 3D)

The 3D force field uses a similar BFGS optimizer:

- **Maximum iterations**: 300 (single pass)
- **Early termination**: skip if initial energy < $10^{-5}$
- **No restarts** — single optimization pass

## Gradient Computation

Both force fields use **analytical gradients** for efficient optimization. Key gradient formulas:

### Distance Term Gradient

For the distance between atoms $i$ and $j$:

$$\frac{\partial d_{ij}}{\partial \mathbf{x}_i} = \frac{\mathbf{x}_i - \mathbf{x}_j}{d_{ij}}$$

### Torsion Angle Gradient

The torsion angle $\phi$ defined by atoms $(a, b, c, d)$:

$$\frac{\partial \phi}{\partial \mathbf{x}_a} = \frac{|\mathbf{b}_1|}{|\mathbf{n}_1|^2} \mathbf{n}_1$$

$$\frac{\partial \phi}{\partial \mathbf{x}_d} = -\frac{|\mathbf{b}_2|}{|\mathbf{n}_2|^2} \mathbf{n}_2$$

where $\mathbf{b}_1 = \mathbf{x}_b - \mathbf{x}_a$, $\mathbf{b}_2 = \mathbf{x}_c - \mathbf{x}_d$, $\mathbf{n}_1 = \mathbf{b}_1 \times \mathbf{b}_{\text{mid}}$, $\mathbf{n}_2 = \mathbf{b}_2 \times \mathbf{b}_{\text{mid}}$.

### Chiral Volume Gradient

For the chiral volume $V = \vec{v}_1 \cdot (\vec{v}_2 \times \vec{v}_3)$:

$$\frac{\partial V}{\partial \mathbf{x}_{n_1}} = \vec{v}_2 \times \vec{v}_3$$

$$\frac{\partial V}{\partial \mathbf{x}_{n_2}} = \vec{v}_3 \times \vec{v}_1$$

$$\frac{\partial V}{\partial \mathbf{x}_{n_3}} = \vec{v}_1 \times \vec{v}_2$$

$$\frac{\partial V}{\partial \mathbf{x}_{center}} = -\left(\frac{\partial V}{\partial \mathbf{x}_{n_1}} + \frac{\partial V}{\partial \mathbf{x}_{n_2}} + \frac{\partial V}{\partial \mathbf{x}_{n_3}}\right)$$

## BFGS Algorithm

Both force fields use the **Broyden-Fletcher-Goldfarb-Shanno** quasi-Newton method:

$$\mathbf{H}_{k+1}^{-1} = \left(I - \frac{\mathbf{s}_k \mathbf{y}_k^T}{\mathbf{y}_k^T \mathbf{s}_k}\right) \mathbf{H}_k^{-1} \left(I - \frac{\mathbf{y}_k \mathbf{s}_k^T}{\mathbf{y}_k^T \mathbf{s}_k}\right) + \frac{\mathbf{s}_k \mathbf{s}_k^T}{\mathbf{y}_k^T \mathbf{s}_k}$$

where:
- $\mathbf{s}_k = \mathbf{x}_{k+1} - \mathbf{x}_k$ (step)
- $\mathbf{y}_k = \nabla f_{k+1} - \nabla f_k$ (gradient change)
- $\mathbf{H}_k^{-1}$ is the inverse Hessian approximation

### Line Search

The line search uses the following strategy:
1. **Initial step**: from the BFGS direction
2. **Backtracking**: cubic/quadratic interpolation
3. **Sufficient decrease**: Armijo condition with $c = 10^{-4}$
4. **Maximum step**: scaled to not exceed 100.0

---

## UFF energy and the aromatic heuristic

`compute_uff_energy` evaluates the Universal Force Field energy for a parsed
SMILES and a flat `3N` coordinate array. It returns the raw energy in
kcal/mol. `compute_uff_energy_breakdown` returns the same energy split by term
(`bond`, `angle`, `torsion`, `inversion`, `vdw`).

`compute_uff_energy_with_aromatic_heuristics` is a small post-UFF screening
helper. It counts aromatic bonds in the parsed graph and applies a fixed
stabilization:

```mermaid
flowchart LR
    A[SMILES] --> B[Parse graph]
    B --> C[Raw UFF energy]
    B --> D[Count aromatic bonds]
    D --> E[E_aromatic = -0.08 * N_aromatic]
    C --> F[Corrected energy = raw + E_aromatic]
    E --> F
    F --> G[UffHeuristicEnergy]
```

The correction is **not** part of UFF and is not a calibrated aromaticity
model. It is a ranking heuristic: the result exposes `raw_energy_kcal_mol`,
`aromatic_stabilization_kcal_mol`, `corrected_energy_kcal_mol` and
`aromatic_bond_count`, so callers can ignore the correction.

For benzene at the embedded geometry:

```text
raw_energy_kcal_mol          = 13.816634907943163
aromatic_stabilization      = -0.48
corrected_energy_kcal_mol   = 13.336634907943163
aromatic_bond_count         = 6
```

All three UFF roots share the same geometry contract: the coordinate array must
contain exactly `3N` finite values and the molecule must be non-empty. A
non-finite coordinate or a non-finite raw energy is an error, not a `NaN`
result. Python raises `ValueError`; WASM returns `{"error": ...}`.

## 3. MMFF94 Force Field

The **Merck Molecular Force Field 94 (MMFF94)** is used for post-embedding energy refinement and geometry optimization of organic drug-like molecules. sci-form implements the **complete** MMFF94 energy expression with analytical gradients: quartic bond stretching, cubic angle bending, stretch-bend coupling, out-of-plane bending, three-term Fourier torsion, Halgren buffered 14-7 van der Waals and buffered Coulomb electrostatics with MMFF94 partial charges. `compute_mmff94_energy` reproduces RDKit's `MMFFGetMoleculeForceField().CalcEnergy()` to **2.8e-11 kcal/mol** on the seven-molecule F100 corpus; the partial charges match exactly and the atom types agree case by case. The published parameter tables, the atom typing and the partial-charge tables are all real (validated against RDKit's `Params.cpp`).

At the embedded ethanol geometry (seed 42):

```text
total MMFF94 energy = 2.3253890756250906 kcal/mol

bond          1.3913486280932996
angle         3.1273972497932854
stretch_bend -0.7329293668360718
torsion      -2.21633624454027
vdw           0.7559088091148465
```

`compute_mmff94_energy` and `compute_mmff94_energy_breakdown` share the same
geometry contract as the UFF roots: exactly `3N` finite coordinates and a
non-empty molecule. Non-finite coordinates or a non-finite total/term energy
are errors, not `NaN` values. Python raises `ValueError`; WASM returns
`{"error": ...}`.

### Atom Types

MMFF94 assigns each heavy atom a chemical context type used to look up force constants:

| Type | Description |
|------|-------------|
| `HC`   | Hydrogen bonded to carbon |
| `CR`   | Alkyl (sp³) carbon |
| `CSp2` | Vinyl / generic sp² carbon |
| `CSp`  | Acetylenic (sp) carbon |
| `CO`   | Carbonyl carbon |
| `CB`   | Aromatic carbon |
| `NR`   | Amine (sp³) nitrogen |
| `N2`   | Imine (sp²) nitrogen |
| `NC`   | Cyano / isocyano nitrogen |
| `NAm`  | Amide nitrogen |
| `NR2`  | Aromatic (pyridine-like) nitrogen |
| `OR`   | Alcohol / ether oxygen |
| `O2`   | Carbonyl oxygen |
| `OH2`  | Water oxygen |
| `HOH`  | Water hydrogen |
| `F`    | Fluorine |
| `P`    | Phosphorus |
| `S`    | Sulfur |
| `Cl`   | Chlorine |
| `Br`   | Bromine |
| `I`    | Iodine |

### Energy Function

<SvgDiagram src="/svg/mmff94-energy-terms.svg" alt="MMFF94 terms drawn from their formulas next to harmonic, Lennard-Jones and bare Coulomb counterparts." />

$$E_{\text{MMFF94}} = E_s + E_\theta + E_{sb} + E_{oop} + E_\phi + E_\text{vdW} + E_{qq}$$

#### 1. Bond Stretching (Quartic Form)

MMFF94 uses a quartic Taylor expansion around the equilibrium bond length $r_0$:

$$E_s = 143.9325 \cdot \frac{1}{2} \cdot k_b \cdot \Delta r^2 \left[1 + c_s \Delta r + \frac{7}{12} c_s^2 \Delta r^2\right]$$

where:
- $\Delta r = r - r_0$ is the bond length deviation (Å)
- $k_b$ is the bond force constant (md/Å)
- $c_s = -2.0\ \text{Å}^{-1}$ is the **cubic stretch constant**
- The factor 143.9325 converts md/Å to kcal/mol

The quartic form captures asymmetric bond behaviour: bonds are harder to compress than to stretch.

**Analytical gradient** (used in sci-form):

$$\frac{\partial E_s}{\partial r} = 143.9325 \cdot k_b \cdot \Delta r \left[1 + \frac{3}{2} c_s \Delta r + \frac{7}{6} c_s^2 \Delta r^2\right]$$

#### 2. Angle Bending (Cubic Form)

$$E_\theta = 0.043844 \cdot \frac{1}{2} \cdot k_a \cdot \Delta\theta^2 \left[1 + c_b \Delta\theta\right]$$

where:
- $\Delta\theta = \theta - \theta_0$ in **degrees**
- $k_a$ is the angle force constant (md·Å/rad²)
- $c_b = -0.006981317\ \text{deg}^{-1}$ is the **cubic bend constant** ($-0.4$ rad⁻¹, RDKit value)
- The factor 0.043844 converts to kcal/mol

The cubic term models the asymmetry of valence angle deformation near linearity.

**Analytical gradient:**

$$\frac{\partial E_\theta}{\partial \theta} = 0.043844 \cdot k_a \cdot \Delta\theta \left[1 + \frac{3}{2} c_b \Delta\theta\right] \cdot \frac{180}{\pi}$$

#### 3. Torsion (3-Term Fourier)

$$E_\phi = \frac{1}{2}\left[V_1(1 + \cos\phi) + V_2(1 - \cos 2\phi) + V_3(1 + \cos 3\phi)\right]$$

where $V_1$, $V_2$, $V_3$ are barrier heights (kcal/mol) specific to each atom-type quadruplet $(i\text{-}j\text{-}k\text{-}l)$ and $\phi$ is the dihedral angle in radians.

The three Fourier terms model:
- $V_1$: one-fold periodicity (conformational asymmetry)
- $V_2$: two-fold periodicity (conjugation effects)
- $V_3$: three-fold periodicity (staggered/eclipsed preference)

The dihedral gradient uses **numerical central differences** ($\varepsilon = 10^{-5}$):

$$\frac{\partial E_\phi}{\partial x_i} \approx \frac{E_\phi(x_i + \varepsilon) - E_\phi(x_i - \varepsilon)}{2\varepsilon}$$

#### 4. Buffered 14-7 van der Waals (Halgren 1996)

MMFF94 replaces the Lennard-Jones 12-6 potential with Halgren's **Buffered 14-7** form, which provides a softer repulsive wall and better treatment of close contacts:

$$E_\text{vdW} = \varepsilon_{ij} \left(\frac{1.07\,R^*_{ij}}{R_{ij} + 0.07\,R^*_{ij}}\right)^7 \left(\frac{1.12\,(R^*_{ij})^7}{R_{ij}^7 + 0.12\,(R^*_{ij})^7} - 2\right)$$

where:
- $R_{ij}$ is the interatomic distance
- $R^*_{ij}$ is the empirical combined van der Waals radius
- $\varepsilon_{ij}$ is the well depth

The **1.07** and **0.07** buffer factors soften the repulsive wall relative to Lennard-Jones 12-6, and the **1.12** / **0.12** attractive factors give a smoother well minimum.

**Analytical gradient** (Cartesian components):

$$\frac{\partial E_\text{vdW}}{\partial \mathbf{x}_i} = \varepsilon_{ij} \left[\frac{\partial (\text{rep})}{\partial R} \cdot \text{att} + \text{rep} \cdot \frac{\partial (\text{att})}{\partial R}\right] \frac{\mathbf{x}_i - \mathbf{x}_j}{R_{ij}}$$

#### 5. Stretch–Bend Coupling

$$E_{sb} = 2.51210\,(k_{ba}^{ijk}\Delta r_{ij} + k_{ba}^{kji}\Delta r_{jk})\,\Delta\theta$$

with $\Delta\theta$ in degrees and the two force constants resolved from the typed angle (falling back to the periodic-row `MMFFDFSB.PAR` table).

#### 6. Out-of-Plane Bending

$$E_{oop} = \tfrac12\,143.9325\,(\pi/180)^2\,k_{oop}\,\chi^2$$

where $\chi$ is the angle between the out-of-plane bond and the plane of the other three substituents. RDKit's SURDOX02 rule is reproduced: the term is skipped when the type quadruple has no parameters.

#### 7. Buffered Coulomb Electrostatics

$$E_{qq} = 332.0716\,\frac{q_i q_j}{R_{ij} + 0.05}$$

with MMFF94 partial charges from the PBCI/BCI tables; 1-4 pairs carry the 0.75 scale and the default dielectric is constant (`D = 1`). The partial-charge expression is MMFF.V eq. 15 and includes the special formal-charge cases for charged atom types.

### Implementation: `Mmff94Builder`

The builder constructs the typed force field from a parsed molecule:

```rust
use sci_form::forcefield::mmff94::{Mmff94Builder, Mmff94Variant};

let mol = sci_form::parse("CCO")?;
let terms = Mmff94Builder::build_typed(&mol, Mmff94Variant::Mmff94);
let (energy, gradient) = Mmff94Builder::total_energy(&terms, &coords);
```

`compute_mmff94_energy` and `compute_mmff94_energy_breakdown` are the simpler
root-level entry points. The full-energy gate against RDKit lives in
`tests/mmff94_validation.rs` (fixtures `mmff94_rdkit.json` and
`mmff94_rdkit_lib.json`).

### Gradient Validation

sci-form provides a `validate_gradients()` utility that checks analytical gradients against central-difference numerical gradients:

```rust
use sci_form::forcefield::mmff94::validate_gradients;

let max_err = validate_gradients(&term, &coords, 1e-5);
assert!(max_err < 1e-4, "gradient error: {max_err}");
```

The F100 gate compares the full energy (bond, angle, stretch-bend, out-of-plane, torsion, buffered 14-7 van der Waals and buffered electrostatics) and the partial charges against RDKit on the same coordinates. The seven-molecule corpus is intentionally small; it is a parity gate, not a parameter-coverage claim. The measured deviation, confidence region and limitations are recorded in [Scientific validation](/validation/scientific-validation).

### References

1. Halgren, T. A. *Merck Molecular Force Field.* J. Comput. Chem. **1996**, 17, 490–519.
2. Halgren, T. A. *MMFF VII. Characterization of MMFF94, MMFF94s, and other widely available force fields.* J. Comput. Chem. **1999**, 20, 730–748.
