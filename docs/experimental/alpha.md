# Alpha Modules

The alpha tier is now mostly a compatibility layer. Only three research lines
remain gated: density functional theory, the machine-learned force field and
reaction dynamics. Everything else on this page is core and needs no feature
flag.

## Module map

| Module | State | What it does |
|---|---|---|
| Density functional theory | gated (`alpha-dft`) | Kohn-Sham SVWN/PBE with a minimal Gaussian basis |
| Machine-learned force field | gated (`alpha-mlff`) | Behler-Parrinello descriptors and a small neural network |
| Reaction dynamics | gated (`alpha-reaction-dynamics`) | Approach frames, CI-NEB images and departure frames |
| ReaxFF | core | Reactive force field with bond orders and analytical gradients |
| Electron-repulsion integrals | core | Obara-Saika recurrences and the Boys function |
| Conformal geometric algebra | core | Motor-based rigid rotations and dihedral refinement |
| Growing String Method | core (`alpha-gsm` alias) | Reaction path and saddle search |
| Semidefinite relaxation | core | Convex distance-geometry embedding |
| Live molecular dynamics | core (`alpha-dynamics-live` alias) | Frame-by-frame Verlet/Langevin integration |
| IMD bridge | core | Interactive molecular-dynamics steering |
| Electrical double layer | core | Helmholtz, Gouy-Chapman and Stern models |
| Periodic adapters | core (`alpha-periodic-linear` alias) | k-meshes, Bloch phases and band integration |
| Kinetics | core (`alpha-kinetics` alias) | Transition-state theory and microkinetic networks |
| Render bridge | core (`alpha-render-bridge` alias) | Chart and trajectory payloads plus domain builders |

## Validation at a glance

The full report, including the confidence region of every method, is in
[Scientific validation](/validation/scientific-validation). The gated modules
are summarized here because they are the ones that still need a decision.

| Module | Compared with | Measured separation | Confidence region | Main limitation |
|---|---|---|---|---|
| Density functional theory | PySCF 2.14.0, STO-3G, SVWN/PBE | total energy 7.2e-5 Ha; gap 9.7e-3 eV | 6 small molecules (H₂, H₂O, CH₄, NH₃, N₂, CO) | target is 1e-5 Ha; `coulomb_energy` is zero; ECP is not fitted; no exact exchange |
| Machine-learned force field | independent NumPy Behler-Parrinello oracle | AEV exact; energy 5.1e-14; force 6.4e-6 | tiny networks; 8 molecules; two parameter sets | no trained production weights; no MD17/SPICE; the ANI engine has no external gate |
| Reaction dynamics | ASE 3.30 NEB (`improvedtangent` + FIRE) on the shared UFF and PM3 surfaces | butane 3.232 vs 3.249 kcal/mol (0.017); PM3 tautomerisation 12.631 vs 12.670 kcal/mol (0.038) | one same-topology conformational path and one connectivity-changing path, both with minimised endpoints | approach/departure frames are validated by geometric contract, not as barrier references |

The promoted modules keep their detailed gates in the core documentation and in
the [validation report](/validation/scientific-validation).

---

## Density functional theory (`alpha-dft`, gated)

**Module:** `sci_form::dft` (feature `alpha-dft`; F77: dE ≤ 7.2e-5 Ha vs PySCF,
dgap ≤ 9.7e-3 eV)

Kohn–Sham DFT with a minimal Gaussian basis. SVWN (LDA) and PBE (GGA) are
always available; PBE0 is compiled when `alpha-dft-hybrid` is enabled. The
binding runs a neutral molecule at multiplicity 1 (the core switches to UKS
when the electron count is odd) and is intended for systems up to roughly 20
atoms. It does not expose charge or multiplicity.

<SvgDiagram src="/svg/alpha-dft.svg" alt="Kohn–Sham DFT (alpha-dft)" />

### Rust

```rust
use sci_form::dft::{solve_ks_dft, DftConfig, DftMethod};

let conf = sci_form::embed("CCO", 42)?;
let pos: Vec<[f64;3]> = conf.coords.chunks(3).map(|c| [c[0],c[1],c[2]]).collect();

let config = DftConfig {
    method: DftMethod::Pbe,
    max_iterations: 200,
    ..Default::default()
};
let result = solve_ks_dft(&conf.elements, &pos, &config)?;
// result.total_energy (Ha), total_energy_ev, homo_energy, lumo_energy,
// gap, converged, scf_iterations, n_basis, n_electrons,
// n_grid_points, n_alpha, n_beta, unrestricted, method,
// mulliken_charges, orbital_energies, orbital_energies_ev,
// electronic_energy, nuclear_repulsion, xc_energy, coulomb_energy
```

The low-level solver validates the geometry, atomic numbers (`1..=118`),
functional, iteration/tolerance settings, charge and multiplicity. For
open-shell or charged systems use `DftConfig { charge, multiplicity,
unrestricted, .. }`; the scripting bindings do not expose those knobs.

#### Nuclear gradient (Rust only)

```rust
use sci_form::dft::{ks_nuclear_gradient, DftConfig};

let g = ks_nuclear_gradient(&conf.elements, &pos, &DftConfig::default())?;
// g.gradients: Vec<[f64; 3]>  dE/dR in Hartree/Bohr, one triple per atom
// g.rms_gradient, g.max_gradient: Hartree/Bohr;  g.energy: total energy (Ha)
```

The gradient is the analytic frozen-density force plus the Pulay term and is
validated against the derivative of the converged energy (F80, 3·10⁻⁷ Ha/Bohr
on H₂O₂). It is **not** exposed in Python, WASM or the CLI. See
[Kohn–Sham DFT](/algorithm/ks-dft#nuclear-gradient) for the unit history.

### WASM / TypeScript

```typescript
import { alpha_compute_dft } from 'sci-form-wasm/alpha';

const result = JSON.parse(alpha_compute_dft(elements_json, coords_json, "pbe"));
// DftResult: total_energy, total_energy_ev, electronic_energy,
// nuclear_repulsion, xc_energy, coulomb_energy, homo_energy,
// lumo_energy, gap, converged, scf_iterations, n_basis, n_electrons,
// n_grid_points, n_alpha, n_beta, unrestricted, method,
// mulliken_charges, orbital_energies, orbital_energies_ev,
// orbital_energies_beta, density, coefficients, coefficients_beta
```

The WASM payload includes the dense `density`/`coefficients` arrays
(`n_basis²` each); they dominate the JSON for larger molecules.

### Python

```python
from sci_form.alpha import alpha_compute_dft

result = alpha_compute_dft(elements, coords, method="pbe")
# total_energy_hartree, energy (eV), electronic_energy, coulomb_energy,
# nuclear_repulsion, xc_energy, homo_energy, lumo_energy, gap,
# converged, scf_iterations, n_basis, n_electrons, n_grid_points,
# n_alpha, n_beta, unrestricted, method,
# mulliken_charges, orbital_energies, orbital_energies_ev
```

The deprecated alias is `dft_calculate`. `method` accepts `svwn`/`lda`,
`pbe`/`gga`, and `pbe0`/`pbe-0`/`hybrid` when the hybrid feature is built.

### Validation and measured example

The bindings reject a non-3N coordinate array, empty geometry, invalid atomic
numbers (`Z=0` or `Z>118`) and unknown functionals. The core also rejects bad
SCF controls and unsupported basis sets.

Water geometry from the PySCF fixture (`[0,0,0, 0.757,0.586,0,
-0.757,0.586,0]`, Å) at the binding's default Medium grid:

| Quantity | SVWN | PBE | Reference (PySCF, VeryFine) |
|---|---:|---:|---:|
| Total energy (Ha) | −74.731830 | −75.225329 | −74.731897 / −75.225413 |
| HOMO–LUMO gap (eV) | 10.186 | 10.230 | 10.186 / 10.230 |
| SCF iterations | 7 | 7 | — |

PBE0 (hybrid build) gives −75.245512 Ha and a 14.497 eV gap for the same
geometry; it is a different method from the pure SVWN/PBE path.

## ReaxFF reactive force field (core)

**Module:** `sci_form::forcefield::reaxff` (core since 2026-10-13, F78;
`alpha::reaxff` re-export)

Reactive force field: every bond follows a bond order that depends on the
distance, so bonds break and form without a predefined topology. The energy is the
full expression of Chenoweth, van Duin and Goddard (*J. Phys. Chem. A* **2008**, 112,
1040), with their parameters for combustion of C, H and O:

| Term | Name in `terms` |
|---|---|
| Bonds, with the extra stability of the C≡O triple bond | `bond` |
| Over- and under-coordination | `coordination` |
| Lone pairs and C₂ correction | `lone_pair` |
| Valence angles, double-bond penalty, three-body conjugation | `angle`, `penalty`, `coalition` |
| Torsions and four-body conjugation | `torsion`, `conjugation` |
| Hydrogen bonds | `hydrogen_bond` |
| Shielded Morse van der Waals, for all pairs | `van_der_waals` |
| Shielded Coulomb and charging energy of the atoms | `coulomb`, `polarization` |

Only C, H and O have published parameters. In Python and WASM a molecule with nitrogen
uses the simplified model of 3.4.0 instead: `model` is then `simplified-chon`, Python also
gives a `UserWarning`, and the energies are qualitative and cannot be compared with
those of C/H/O molecules. Other elements are an error. `ReaxffForceField::from_ffield` reads another `ffield.reax.*` file with elements up to Ne
(Rust only; the terms are checked against LAMMPS with the C/H/O file).

The zero of energy is isolated neutral atoms. The parameters were fitted for
hydrocarbon oxidation: check them against a reference before using them for other
chemistry.

### Rust

```rust
use sci_form::forcefield::reaxff::{compute_reaxff_energy_and_gradient, ReaxffForceField};

let (energy, grad) =
    compute_reaxff_energy_and_gradient(&coords_flat, &elements, &ReaxffForceField::cho())?;
println!("ReaxFF energy: {:.4} kcal/mol", energy.total());
// grad: [∂E/∂x0, ∂E/∂y0, ∂E/∂z0, ...] in kcal/(mol·Å)
```

`compute_reaxff_energy` leaves out the gradient. `ReaxffParams`,
`compute_reaxff_gradient` and the rest of the 3.4 API still compile. They are the old
simplified model and are deprecated. All of them reject an empty
geometry, non-3N or non-finite coordinates, coincident atoms and elements without
parameters.

### WASM / TypeScript

```typescript
import { alpha_compute_reaxff_gradient } from 'sci-form-wasm/alpha';

const result = JSON.parse(alpha_compute_reaxff_gradient(elements_json, coords_json));
// { energy_kcal_mol, gradient }
```

### Python

```python
from sci_form.alpha import alpha_compute_reaxff_gradient

result = alpha_compute_reaxff_gradient(elements, coords)
print(result.energy_kcal_mol)  # kcal/mol
print(result.gradient)         # flat, one triple per atom
```

The deprecated alias is `reaxff_gradient`.

### Measured example

| System | Atoms | Energy (kcal/mol) | Gradient components | Sum of components |
|---|---:|---:|---:|---:|
| H₂ (0.74 Å) | 2 | −105.812 | 6 | 0.0 |
| Water | 3 | −237.062 | 9 | 0.0 |
| Methane | 5 | −463.164 | 15 | 2.2e-16 |

The near-zero sum is Newton's third law for an isolated molecule.

The companion `alpha_compute_reaxff_energy` returns
`{bonded, coulomb, van_der_waals, total, terms, charges, model}`. `bonded` adds the terms that
depend on bond orders and the hydrogen bonds; `coulomb` includes the charging energy of
the atoms; `terms` has each term by name. For water: `bonded=-314.993`,
`coulomb=-19.328`, `van_der_waals=97.259`, charge of O −0.525 e.

### Validation

`tests/alpha_reaxff_validation.rs` compares each term with LAMMPS `pair_style reaxff`
(22 Jul 2025) on 67 geometries: 21 molecules, each one also with random displacements,
a water dimer, and one bond of methane and of water stretched from 0.8 to 3 Å.

| Quantity | Largest deviation |
|---|---:|
| Any energy term, total energy | 7e-7 kcal/mol |
| Atomic charges | 3e-12 e |
| Forces | 0.33 kcal/mol/Å |
| Gradient against finite differences of the energy | 5e-7 kcal/mol/Å |

The forces differ because LAMMPS leaves out the response of the charges, whose
equations use slightly different constants from the energy. The gradient here includes
it. The reference is written by `scripts/validation/oracle_reaxff_lammps.py`.

The model has the small steps of ReaxFF itself where a bond, an angle or a torsion
crosses its bond-order cutoff.

---

## EEM partial charges (`alpha-reaxff` surface)

**Module:** `sci_form::forcefield::reaxff::eem` (core; the
`alpha_compute_eem_charges` binding is built with `alpha-reaxff`)

Electronegativity-equalization charges minimize

$$E_q = \sum_i \left(\chi_i q_i + \eta_i q_i^2\right)
+ \sum_{i<j} \frac{14.4\, q_i q_j}{\left(r_{ij}^3+(\gamma_i\gamma_j)^{-3/2}\right)^{1/3}}$$

subject to $\sum_i q_i = Q_\text{total}$ (the bindings use $Q=0$). The
Lagrange-multiplier system is solved by LU factorization.

<SvgDiagram src="/svg/alpha-eem.svg" alt="EEM partial charges" />

### Rust

```rust
use sci_form::forcefield::reaxff::eem::{default_eem_params, solve_eem};

let params: Vec<_> = elements.iter().map(|&z| default_eem_params(z)).collect();
let charges = solve_eem(&coords_flat, &params, 0.0)?;
let total: f64 = charges.iter().sum();
```

`solve_eem` validates `3N` finite coordinates, at least one atom, finite
parameters and a finite total charge; a singular system is an error. The
Rust API accepts a nonzero `total_charge`; the Python/WASM binding fixes it at
zero.

### WASM / TypeScript

```typescript
import { alpha_compute_eem_charges } from 'sci-form-wasm/alpha';

const result = JSON.parse(alpha_compute_eem_charges(elements_json, coords_json));
// { charges: [...], total_charge: 0.0 }
```

### Python

```python
from sci_form.alpha import alpha_compute_eem_charges

result = alpha_compute_eem_charges(elements, coords)
print(result.charges, result.total_charge)
```

### Validation and measured values

The binding rejects non-3N coordinates, non-finite coordinates, empty
geometries and invalid atomic numbers (`Z=0` or `Z>118`). H, C, N and O have
element-specific parameters (another published set than the one of the C/H/O ReaxFF
energy, which has its own charges); other valid elements use the generic
`chi=5.0, eta=7.0, gamma=0.9` set, so their charges are qualitative.

| System | Charges (e) | Total |
|---|---|---:|
| Water | −0.617220, +0.308702, +0.308518 | 0.0 |
| H₂ (0.74 Å) | 0.0, 0.0 | 0.0 |
| CO (1.13 Å) | +0.271660, −0.271660 | 0.0 |
| FeH (1.5 Å, generic Fe) | −0.078131, +0.078131 | 0.0 |

H₂ is symmetric and neutral, and every total is zero.

The parameters follow the ReaxFF convention: the hardness term is $\eta q^2$, so
the diagonal of the matrix is $2\eta$, and $\gamma$ is in Å⁻¹. Versions up to
3.4.0 used $\eta$ and $\gamma^3$, which gave oxygen a positive charge.

---

## Machine-learned force field (`alpha-mlff`, gated)

**Module:** `sci_form::mlff` (feature `alpha-mlff`; F79: AEV exact,
E 5.1e-14, F 6.4e-6; TorchANI/MD17 gaps)

Machine-learned force field using Behler–Parrinello symmetry functions (AEVs)
and element-specific dense networks.

<SvgDiagram src="/svg/alpha-mlff.svg" alt="Machine-learned force field (alpha-mlff)" />

### Rust

```rust
use sci_form::mlff::{compute_aevs_checked, compute_mlff, MlffConfig, SymmetryFunctionParams};

let params = SymmetryFunctionParams::default(); // 5.2 Å / 3.5 Å, 32 values
let aevs = compute_aevs_checked(&elements, &positions, &params)?;

let config = MlffConfig {
    aev_params: params,
    element_nets, // HashMap<u8, InferenceNet>
};
let result = compute_mlff(&elements, &positions, &config)?;
// result.energy (eV), atomic_energies, forces: Vec<[f64; 3]>
```

`MlffConfig` has no `Default`; the element networks are required. The
`InferenceNet::validate(aev_len)` check enforces non-empty layers, matching
input/output dimensions, weight/bias lengths, finite parameters and a single
scalar output.

### WASM / TypeScript

```typescript
import { alpha_compute_aevs, alpha_compute_mlff } from 'sci-form-wasm/alpha';

const aev = JSON.parse(alpha_compute_aevs(elements_json, coords_json, params_json));
// { n_atoms, aev_length, aevs: [[...], ...] }

const mlff = JSON.parse(alpha_compute_mlff(elements_json, coords_json, config_json));
// { energy, atomic_energies, forces: [[fx,fy,fz], ...] }
```

`params_json` may be `""`, `{}` or a partial object; missing fields use
`SymmetryFunctionParams::default()`. The MLFF config is:

```json
{
  "aev_params": {},
  "element_nets": {
    "8": { "layers": [
      { "in_features": 32, "out_features": 1,
        "weights": [ ... ], "bias": [0.0], "activation": "Linear" }
    ] }
  }
}
```

Activation names are `Gelu`, `Relu`, `Celu` and `Linear`.

### Python

```python
from sci_form.alpha import alpha_compute_aevs, alpha_compute_mlff

aev = alpha_compute_aevs(elements, coords)  # radial_cutoff=5.2, angular_cutoff=3.5
print(aev.n_atoms, aev.aev_length, len(aev.aevs[0]))

mlff = alpha_compute_mlff(elements, coords, config_dict)
print(mlff.energy, mlff.atomic_energies, len(mlff.forces))  # forces are flat 3N
```

### Validation, defaults and measured values

The AEV binding rejects non-3N coordinates, non-finite coordinates, empty
geometries, `Z=0`/`Z>118`, non-positive or NaN cutoffs, empty parameter grids
and non-finite descriptors. The default grid is Behler–Parrinello style: radial
16 shifts × 1 eta = 16, angular 4 shifts × 1 eta × 4 zetas = 16, for
**32 values per atom**. Up to 3.3 it had 320, because each feature was repeated;
networks sized for 320 inputs need explicit `aev_params`. For water at the default 5.2 Å cutoff the
first radial value is `1.7425422017858958`.

MLFF additionally rejects missing element networks, empty layers, dimension
mismatches, non-finite weights/biases and non-finite energies/forces.

The F79 fixture (water, tiny networks, default parameters) gives
`energy = 0.5329488298066036 eV` with force components matching the NumPy
reference to `6.4e-6`. A zero network returns `energy = 0`, three zero atomic
energies and zero forces, which is used as the binding smoke test.

### Parallelization

`compute_aevs` outer atom loop: each atom's AEV is fully independent →
`rayon::par_iter` activated by `features = ["parallel"]`. Scales O(1) per atom
with thread count.

---

## Electron-repulsion integrals and Boys function (core)

**Module:** `sci_form::scf::obara_saika` (core since 2026-10-14, F80:
Boys 5.6e-14, ERI 3.1e-14)

Obara–Saika building blocks for Gaussian integrals: the Boys function
$F_n(x)$, the primitive $(ss|ss)$ ERI and the Schwarz screening bound.

<SvgDiagram src="/svg/eri-boys.svg" alt="Electron-repulsion integrals and the Boys function" />

**Units:** exponents in **Bohr⁻²**, centers in **Bohr**, ERIs in **Hartree**
and Schwarz bounds in **√Hartree**. The bindings do not convert Å; convert
inputs explicitly before calling.

### Rust

```rust
use sci_form::scf::obara_saika::{
    boys_function_checked, eri_ssss_checked, schwarz_bound_checked, ShellPairData,
};

let f0 = boys_function_checked(0, 2.5)?; // 0.5462919717851479
let ab = ShellPairData::new_checked(1.0, [0.0,0.0,0.0], 1.0, [1.0,0.0,0.0])?;
let cd = ShellPairData::new_checked(1.0, [0.0,1.0,0.0], 1.0, [0.0,2.0,0.0])?;
let eri = eri_ssss_checked(&ab, &cd)?;   // 0.8789112566814015 Ha
let q = schwarz_bound_checked(1.0, [0.0,0.0,0.0], 1.0, [1.0,0.0,0.0])?;
// q² = (ab|ab) = 1.608867239636225 Ha
```

The unchecked `boys_function`, `eri_ssss`, `schwarz_bound` and
`ShellPairData::new` remain for internal callers; the checked variants reject
invalid inputs.

### WASM / TypeScript

```typescript
import { alpha_boys_function, alpha_eri_ssss, alpha_schwarz_bound }
  from 'sci-form-wasm/alpha';

const f0 = JSON.parse(alpha_boys_function(0, 2.5)).value;
const eri = JSON.parse(alpha_eri_ssss(shellA, shellB, shellC, shellD)).eri;
const q = JSON.parse(alpha_schwarz_bound(1, '[0,0,0]', 1, '[1,0,0]')).schwarz_bound;
```

Shell objects are `{ "alpha": 1.0, "center": [x, y, z] }`.

### Python

```python
from sci_form.alpha import alpha_boys_function, alpha_eri_ssss, alpha_schwarz_bound

f0 = alpha_boys_function(0, 2.5)
eri = alpha_eri_ssss(
    1.0, [0, 0, 0], 1.0, [1, 0, 0],
    1.0, [0, 1, 0], 1.0, [0, 2, 0],
)
q = alpha_schwarz_bound(1.0, [0, 0, 0], 1.0, [1, 0, 0])
```

### Validation and measured values

- Boys: `x` finite and ≥ 0, `n ≤ 10 000`; invalid values are errors.
- Shell pairs: exponents finite and > 0, centers finite.
- ERI/Schwarz: result finite and non-negative; invalid pairs are errors.

| Quantity | Value |
|---|---:|
| $F_0(0)$ | 1.0 |
| $F_0(2.5)$ | 0.5462919717851479 |
| $F_1(2.5)$ | 0.09284139463224986 |
| $F_2(0)$ | 0.2 |
| Example ERI | 0.8789112566814015 Ha |
| Schwarz bound (pair 0↔1 Bohr) | 1.2684113053880532 √Ha |
| Self ERI = bound² | 1.608867239636225 Ha |

F80 compares Boys against SciPy and ERIs/Schwarz against PySCF/libcint on
random exponent/center quartets (seed 42).

---

## Conformal geometric algebra (core)

**Module:** `sci_form::cga` (core since 2026-10-14, F81: motors 3.4e-15 vs
Rodrigues+clifford)

CGA motors rotate a molecular subtree about an arbitrary bond axis exactly
(rotation + translation in one multivector), avoiding small-angle Cartesian
torsion updates.

<SvgDiagram src="/svg/cga-dihedral.svg" alt="Torsion with a conformal geometric algebra motor" />

Coordinates are in **Å** and angles in **radians**. The dihedral convention is
the mirror convention ($\equiv -\text{NumPy} \bmod 2\pi$): a **positive motor
angle decreases** the dihedral by the same amount.

### Rust

```rust
use sci_form::cga::{
    apply_motor_to_subtree_checked, dihedral_motor_checked, refine_torsion_cga,
};

let motor = dihedral_motor_checked(axis_a, axis_b, angle_rad)?;
let new_coords = apply_motor_to_subtree_checked(&coords_flat, &subtree, &motor)?;

// Scan: snapshots at 2π·step/n_steps (not a target-seeking solver).
let snapshots = refine_torsion_cga(&coords_flat, bond_a, bond_b, &subtree, 50);
// snapshots: Vec<Vec<f64>>
```

The checked builder rejects non-finite axis points/angle and a zero-length
axis; the checked subtree application rejects empty/partial/non-finite
coordinates and out-of-range atom indices.

### WASM / TypeScript

```typescript
import { alpha_rotate_dihedral_cga, alpha_refine_torsion_cga } from 'sci-form-wasm/alpha';

const rotated = JSON.parse(alpha_rotate_dihedral_cga(
  coords_json, subtree_json, axis_a_json, axis_b_json, angle_rad,
));
// { coords: [...] }

const refined = JSON.parse(alpha_refine_torsion_cga(
  elements_json, coords_json, smiles, torsion_json, target_angle_rad,
));
// { coords: [...] }
```

### Python

```python
from sci_form.alpha import alpha_rotate_dihedral_cga, alpha_refine_torsion_cga

rotated = alpha_rotate_dihedral_cga(coords, subtree, axis_a, axis_b, angle_rad)
refined = alpha_refine_torsion_cga(
    elements, coords, bonds, [i, j, k, l], target_angle_rad
)
# both return flat coordinate lists
```

`alpha_refine_torsion_cga` in Python/WASM **does** seek a target dihedral; it
computes the current angle, rotates by `current - target` (shortest wrapped
difference), and returns the new coordinates. The Rust `refine_torsion_cga`
function is the lower-level scan.

### Validation and measured example

The bindings reject empty/partial/non-finite coordinates, out-of-range subtree
or torsion indices, out-of-range bonds, non-finite axis points/angles/targets,
and a zero-length axis. Refinement additionally requires the SMILES atom count
to match `elements`.

For butane (`CCCC`, 14 atoms from the seed-42 embedding), torsion 0-1-2-3:

| Operation | Result |
|---|---|
| Initial dihedral | 1.0474799129650227 rad |
| Rotate subtree by +0.5 rad | dihedral change −0.5 rad |
| Refine target 0.0 | 0.0 rad |
| Refine target 1.0 | 1.0000000000000004 rad |
| Refine target 3.0 | 3.0000000000000004 rad |

---

## Growing String Method (core, `alpha-gsm` alias)

**Module:** `sci_form::gsm` (core since 2026-11-08; F82 validated:
MB barrier 1.6e-3 vs ASE; arc-length fix)

Interpolates a reaction path and searches for the highest-energy node
(transition-state candidate) by growing a string from both endpoints.

<SvgDiagram src="/svg/alpha-gsm.svg" alt="Growing string method" />

**Units:** coordinates Å, energies kcal/mol (UFF/MMFF/ReaxFF) and
kcal/(mol·Å) for gradients.

### Rust

```rust
use sci_form::gsm::{
    find_transition_state_with_backend, interpolate_node_checked, GsmConfig,
    GsmEnergyBackend,
};

let node = interpolate_node_checked(&reactant, &product, 0.5)?;
let config = GsmConfig { max_nodes: 9, ..Default::default() };
let result = find_transition_state_with_backend(
    "CCCC", &reactant, &product, GsmEnergyBackend::Uff, &config,
)?;
// result.ts_coords, ts_energy, activation_energy, reverse_barrier,
// path_energies, path_coords, ts_node_index, n_nodes, energy_evaluations
```

`interpolate_node` remains the unchecked low-level function. `GsmConfig::validate`
requires `max_nodes >= 3`, finite positive `step_size`/`fd_step`, finite
non-negative `grad_tol` and `max_iter >= 1`.

### WASM / TypeScript

```typescript
import {
  alpha_gsm_interpolate, alpha_gsm_backend_plan,
  alpha_gsm_compare_backends, alpha_gsm_find_ts,
  alpha_gsm_find_ts_with_method,
} from 'sci-form-wasm/alpha';

const node = JSON.parse(alpha_gsm_interpolate(reactant_json, product_json, 0.5));
// { coords: [...] }

const plan = JSON.parse(alpha_gsm_backend_plan('CCCC'));
// [{ backend, available, suitable_for_reaction_path, ... }]

const comparison = JSON.parse(
  alpha_gsm_compare_backends('CCCC', coords_json, '["uff"]'),
);
// [{ backend, status, energy_kcal_mol, converged, warnings, limitations, error }]

const ts = JSON.parse(
  alpha_gsm_find_ts('CCCC', reactant_json, product_json, config_json),
);
// { backend, ts_coords, ts_energy, activation_energy, reverse_barrier,
//   path_energies, path_coords, ts_node_index, n_nodes, energy_evaluations }
```

`alpha_gsm_find_ts` uses **UFF**; use `alpha_gsm_find_ts_with_method` to select
`mmff94`, `eht`, `pm3`, `xtb`, `gfn1`, `gfn2`, `hf3c` or `reaxff`. There is
no `converged` field in `GsmResult`; completion is reflected by the path and
metadata.

### Python

```python
from sci_form.alpha import (
    alpha_gsm_interpolate, alpha_gsm_backend_plan,
    alpha_gsm_compare_backends, alpha_gsm_find_ts,
)

node = alpha_gsm_interpolate(reactant, product, 0.5)
plan = alpha_gsm_backend_plan("CCCC")
comparison = alpha_gsm_compare_backends("CCCC", coords, ["uff"])
result = alpha_gsm_find_ts("CCCC", reactant, product, n_nodes=9, method="uff")
print(result.activation_energy, result.reverse_barrier, result.ts_energy)
```

Python/WASM reject non-3N or mismatched coordinate arrays, non-finite
coordinates, `t` outside `[0,1]`, `n_nodes < 3`, invalid backends and
malformed configs.

**Endpoint limitation.** GSM assumes both endpoints are relaxed minima.
ETKDG/embedded coordinates that have not been force-field-minimized can leave
large interpolation forces and even negative barriers. For butane (`CCCC`)
with both endpoints minimized with UFF (seed 42 and seed 3, `n_nodes=9`):

```text
TS energy        = 13.3373 kcal/mol
activation       = 10.4264 kcal/mol
reverse barrier  = 11.5724 kcal/mol
```

With the **MMFF94** backend on the same embedded endpoints (`n_nodes=5`):

```text
TS energy        = 7.9889955844 kcal/mol
activation       = 3.0381823549 kcal/mol
reverse barrier  = 4.9663380950 kcal/mol
```

PM3 backend smoke test (H₂ `[H][H]`, endpoints 0.74 → 1.20 Å, `n_nodes=3`):

```text
backend = pm3
TS energy = -718.5825715282076 eV
activation = 1.2884430263351305 eV
path energies = [-719.8710, -698.2734, -664.5521] eV
energy evaluations = 276, runtime ≈ 0.02 s
```

The negative reverse barrier is expected because the stretched endpoint is
not a minimum; this is a backend smoke test, not a quantitative barrier.

The same H₂ smoke test now measures every available backend (`n_nodes=3`, 276
energy evaluations). xTB is deterministic across replays:

| Backend | TS energy | Activation | Reverse | Runtime |
|---|---:|---:|---:|---:|
| PM3 | −718.5825715282076 eV | 1.2884430263351305 eV | −54.03047828446972 eV | 0.02 s |
| xTB (GFN2) | −616.6311506734645 eV | −0.42710728660608765 eV | −26.657136987426043 eV | 0.51 s |
| GFN1 | −650.533799529669 eV | −0.36089904631433 eV | −34.43871150562188 eV | 0.48 s |
| GFN2 | −616.6311506734645 eV | −0.42710728660608765 eV | −26.657136987426043 eV | 0.36 s |
| HF-3c | −681.8535417330825 eV | 1.0599499575856726 eV | −58.27451457044401 eV | 0.63 s |
| ReaxFF | −102.96138935285788 kcal/mol | 2.8501748237921163 kcal/mol | −32.99303472230302 kcal/mol | <0.01 s |

The negative barriers are expected for a raw 0.74→1.20 Å stretch: the
endpoints are not minima, so this validates the backend wiring and units, not
a quantitative barrier. xTB/GFN1/GFN2/HF-3c/ReaxFF all echo their backend and
preserve the 3-node path; xTB replays bit-for-bit.

EHT is reported as available but **not suitable for reaction-path barriers**;
`alpha_gsm_find_ts_with_method(..., 'eht')` returns an explicit error. The
backend name is echoed in `GsmResult.backend` and the energy unit follows the
capability table (`kcal/mol` for force fields, `eV`/`hartree` otherwise; the
returned path is converted to kcal/mol).

The quantitative F82 gate uses an analytic double well and ASE CI-NEB; the
UFF/MMFF path is exploratory and should be reported with the backend and
endpoint preparation.

---

## Semidefinite relaxation embedding (core)

**Module:** `sci_form::sdr` (core since 2026-10-14, F83: embeds 7e-15,
beats CVXPY)

Embeds atoms in 3D from pairwise distances by alternating PSD and
distance-constraint projections (semidefinite relaxation of distance
geometry). The result is a flat `3N` coordinate array; the input is a set of
distance triples, not a SMILES graph.

<SvgDiagram src="/svg/sdr-embedding.svg" alt="Semidefinite relaxation embedding" />

### Rust

```rust
use sci_form::sdr::{sdr_embed_checked, SdrConfig};

let pairs = vec![(0, 1, 1.5), (0, 2, 1.5), (1, 2, 1.5)];
let config = SdrConfig {
    max_iter: 500,
    tol: 1e-6,
    ..Default::default()
};
let result = sdr_embed_checked(3, &pairs, &config)?;
// result.coords, num_atoms, convergence,
// max_distance_error, retries_avoided
```

`SdrConfig::validate` requires `max_iter >= 1`, finite positive `tol`,
finite `svt_tau >= 0` and `svt_decay ∈ (0,1]`. The checked entry point also
requires at least one atom/pair, distinct in-range indices and finite positive
distances. The unchecked `sdr_embed` remains for internal callers.

### WASM / TypeScript

```typescript
import { alpha_sdr_embed } from 'sci-form-wasm/alpha';

const result = JSON.parse(alpha_sdr_embed(distance_pairs_json, 3, config_json));
// {
//   coords: [x0,y0,z0,...],
//   num_atoms: 3,
//   convergence: { iterations, converged, final_residual,
//                  neg_eigenvalues_removed },
//   max_distance_error, retries_avoided
// }
```

`config_json` may be `{}` or partial (`{"max_iter":1}`); missing fields use
`SdrConfig::default()`.

### Python

```python
from sci_form.alpha import alpha_sdr_embed

result = alpha_sdr_embed(
    [(0, 1, 1.5), (0, 2, 1.5), (1, 2, 1.5)],
    3,
    max_iterations=500,
    tolerance=1e-6,
)
print(result.coords, result.convergence.converged, result.max_distance_error)
```

### Validation and measured example

The bindings reject zero atoms, empty pair lists, out-of-range or equal
indices, non-finite/non-positive distances, `max_iterations=0` and
`tolerance<=0`.

For an equilateral triangle with target distance 1.5 Å:

```text
coords ≈ [0.866025, 0, 0,
          -0.433013, -0.75, 0,
          -0.433013,  0.75, 0]
distances = 1.5000000000000007 / 1.5000000000000004 / 1.5 Å
convergence = true after 1 iteration
final_residual = 1.78e-16
max_distance_error = 6.66e-16 Å
retries_avoided = 0
```

F83 compares the projections and embedding against NumPy and CVXPY
(`sdr_ref.json`).

---

## Live molecular dynamics and IMD bridge (core)

**Module:** `sci_form::dynamics_live` (core since 2026-11-08; F84 validated: UFF forces 3.6e-13 vs RDKit; steering → `imd` core)

**A8 (`alpha-dynamics-live`):** Real-time molecular dynamics integration (Verlet / velocity Verlet) with per-frame callbacks — suitable for interactive visualization or frame streaming to a WebSocket.

**A9 (`alpha-imd`):** IMD (Interactive Molecular Dynamics) wire-protocol implementation for connecting to running NAMD or GROMACS simulations. Reads force/coordinate streams and sends external forces back.

Both are implicitly included in `alpha-imd` (A9 depends on A8).

### WASM / TypeScript

```typescript
import { LiveSimulation } from 'sci-form-wasm/alpha';

const sim = new LiveSimulation(elements_json, coords_json, config_json);
sim.on_frame(frameJson => {
    const frame = JSON.parse(frameJson);
    // frame.coords, frame.step, frame.kinetic_energy, frame.potential_energy
    render(frame.coords);
});
sim.start();
```

---

## Electrical double layer (core)

**Module:** `sci_form::edl` (core since 2026-10-14, F86: worst 2e-14 vs Grahame/Stern)

Defines serializable electrical double-layer inputs and outputs for electrochemical interface work. Models include Helmholtz (compact-layer only), Gouy-Chapman (diffuse-layer only), and Gouy-Chapman-Stern (coupled compact/diffuse). Contains CPU reference solvers and adapters for CPM, EEQ, and ALPB coupling.

### Rust

```rust
use sci_form::edl::*;

// The public dispatcher is potential-based for every model.
let config = EdlConfig {
    model: EdlModel::GouyChapmanStern,
    ionic_strength_m: 0.1,
    ..Default::default()
};
let profile = compute_edl_profile(0.2, &config)?;
assert!((profile.total_interfacial_drop_v - 0.2).abs() < 1e-9);
println!("Capacitance: {:.3} F/m²", profile.differential_capacitance.total_f_per_m2);

// Explicit charge-based entry points: Helmholtz and GCS take σ (C/m²),
// Gouy-Chapman takes φ (V). Convert with the helpers when needed.
let sigma = surface_charge_from_potential(0.2, &config)?;
let gcs = compute_gcs_profile(sigma, &config)?;
let phi = surface_potential_from_charge(sigma, &config)?;
let gc = compute_gouy_chapman_profile(phi, &config)?;
let helmholtz = compute_helmholtz_profile(sigma, &config)?;

// Scan capacitance over a potential range (V).
let scan = scan_edl_capacitance(-0.5, 0.5, 50, &config)?;
for (v, c) in &scan {
    println!("  V={:6.3}, C={:10.6}", v, c);
}

// A charge-density scan is available separately.
let charge_scan = scan_edl_capacitance_from_charge(-0.05, 0.05, 21, &config)?;
```

### Python

```python
import sci_form

# Potential-based dispatcher and model-specific helpers (all take volts).
profile = sci_form.compute_edl_profile(
    surface_potential_v=0.2, model="gcs", ionic_strength_m=0.1
)
print(f"Total drop: {profile.total_interfacial_drop_v:.4f} V")

helmholtz = sci_form.compute_helmholtz_profile(0.2, ionic_strength_m=0.1)
gc = sci_form.compute_gouy_chapman_profile(0.2, ionic_strength_m=0.1)
gcs = sci_form.compute_gcs_profile(0.2, ionic_strength_m=0.1, stern_thickness_a=3.0)

# Capacitance vs potential
scan_data = sci_form.compute_edl_capacitance_scan(
    v_min=-0.5, v_max=0.5, n_points=50
)

# Visualization payloads
edl_plot = sci_form.compute_edl_chart(0.2)
cap_plot = sci_form.compute_capacitance_chart(v_min=-0.5, v_max=0.5, n_points=50)
```

### WASM / TypeScript

```typescript
import {
    compute_edl_profile,
    compute_helmholtz_profile,
    compute_gouy_chapman_profile,
    compute_gcs_profile,
    compute_edl_capacitance_scan,
} from 'sci-form-wasm/alpha';

// Profile computation
const profile = JSON.parse(compute_edl_profile(
    0.2,           // surface_potential_v
    "gcs",         // model
    0.1,           // ionic_strength_m
    298.15,        // temperature_k
    128,           // n_points
    12.0           // extent_angstrom
));
console.log(`Capacitance: ${profile.capacitance_total_f_per_m2.toFixed(6)} F/m²`);

// Scan
const scan = JSON.parse(compute_edl_capacitance_scan(-0.5, 0.5, 50, 0.1, "gcs"));
console.log(`Scan points: ${scan.length}`);
```

### CLI

```bash
# Individual model profiles (surface potential in V)
sci-form edl-helmholtz --potential 0.2 --ionic-strength 0.1 --temperature 298.15
sci-form edl-gouy-chapman --potential 0.2 --ionic-strength 0.1
sci-form edl-gcs --potential 0.2 --ionic-strength 0.1 --stern-thickness 3.0

# Standard dispatcher
sci-form edl-profile --potential 0.2 --model gcs --ionic-strength 0.1

# Scan mode
sci-form edl-capacitance-scan --v-min=-0.5 --v-max=0.5 --n-points 50 --model gcs
```

---

## Periodic linear-scaling adapters (core)

**Module:** base in `sci_form::kmesh` (core, F88) + KPM/RandNLA adapters in core `periodic_linear`

Defines reusable periodic spectral contracts and CPU reference reciprocal-space helpers. Supports Monkhorst-Pack and gamma-centered k-meshes, Bloch-phase factors, k-point integration, band structure, and density-of-states calculations. Integrates with future KPM and randomized low-rank adapters.

### Rust

```rust
use nalgebra::DMatrix;
use sci_form::periodic_linear::*;

// Generate the k-mesh (Monkhorst-Pack or Gamma-centred).
let mesh = monkhorst_pack_mesh(&KMeshConfig {
    grid: [6, 6, 6],
    centering: KMeshCentering::MonkhorstPack,
})?;
println!("n_k = {}, weights sum = {:.6}", mesh.points.len(),
    mesh.points.iter().map(|p| p.weight).sum::<f64>());

// Bloch phase exp(2*pi*i k.R) for one translation.
let (cos_theta, sin_theta) = bloch_phase(mesh.points[0].fractional, [1, 0, 0]);
println!("Bloch phase: {cos_theta} + {sin_theta}i");

// Assemble H(k) = sum_R H_R cos(2*pi*k.R) and S(k) for every k-point.
// The real adapter is cosine-only: list both +R and -R blocks so the
// imaginary parts cancel for a Hermitian model.
let onsite = DMatrix::from_row_slice(1, 1, &[-1.0]);
let hop = DMatrix::from_row_slice(1, 1, &[-0.5]);
let blocks = [(&onsite, [0, 0, 0]), (&hop, [1, 0, 0]), (&hop, [-1, 0, 0])];
let (hamiltonians, overlaps) = assemble_periodic_operators(&blocks, &[], &mesh);
assert_eq!(hamiltonians.len(), mesh.points.len());
assert!(overlaps.iter().all(|s| s == &DMatrix::identity(1, 1)));

// One operator per k-point feeds the KPM/RandNLA adapters.
let dos = compute_periodic_kpm_dos_from_operators(
    &hamiltonians,
    &PeriodicKpmAdapterConfig {
        kmesh: KMeshConfig { grid: [6, 6, 6], centering: KMeshCentering::MonkhorstPack },
        ..Default::default()
    },
)?;
println!("n_k = {}, DOS peak = {:?}", dos.diagnostics.n_kpoints,
    dos.total_dos.iter().cloned().fold(f64::NEG_INFINITY, f64::max));

// BZ integration of a per-k-point scalar with the mesh weights.
let value = bz_integrate_scalar(&[1.0; 216], &mesh.points.iter().map(|p| p.weight).collect::<Vec<_>>());
println!("Integrated value: {value}");

// EHT band structure adapter (elements/positions/lattice, not operators).
let bs = compute_band_structure_adapter(
    &[6, 6],
    &[[0.0, 0.0, 0.0], [1.42, 0.0, 0.0]],
    &[[2.46, 0.0, 0.0], [-1.23, 2.13, 0.0], [0.0, 0.0, 10.0]],
    8,
    &BandStructureAdapterConfig::default(),
)?;
println!("band edges: {:?}", bs.band_edges);

// Core chart helpers (no alpha feature required).
let path = sci_form::kmesh::kpath_standard(20);
println!("k-path vertices: {:?}", path.vertices);
// `fermi_surface_from_bands(&blocks, None, 40, 40)` traces the kz = 0 contour.
```

A mesh must have positive dimensions; the total point count is computed with
checked multiplication and capped at `2^20` points, so `[0,·,·]`, negative
Python grids and accidental `[1000,1000,1000]` requests are rejected instead
of overflowing or allocating unbounded memory. Python raises `ValueError`;
WASM returns `{"error": "..."}`. A `[2,1,1]` Monkhorst-Pack mesh has
`fractional_coords = [[-0.25,0,0], [0.25,0,0]]` and weights summing to 1.

Real-space operator blocks used by the DOS and Fermi-surface charts must be
square, finite and symmetric; lattice translations must fit in `i32`. The
previous parser silently wrapped out-of-range translations and passed
non-symmetric matrices to the symmetric eigensolver.

`solve_periodic_randnla` requires a positive k-mesh, exactly one
Hamiltonian/overlap per k-point with matching matrix dimensions, `sketch_size
>= 1` (or omitted) and an `n_electrons` that leaves at least one occupied and
one unoccupied state.
Python raises `ValueError`; WASM returns `{"error": "..."}`. For the two-orbital
chain on a `[2,1,1]` mesh with `n_electrons=2`, the measured result is
`homo=-0.9999999999999997`, `lumo=1.0`, gap `2.0` eV, residual `2.2e-16` and
no fallback.

`bloch_phase`, `build_bloch_hamiltonian` and the BZ integrators require finite
k-points, values and vectors; BZ weights must be finite and non-negative.
`validate_kmesh_weights` returns `false` for negative/non-finite weights or an
invalid tolerance instead of accepting a negative-weight sum. Python raises
`ValueError` for the non-boolean entry points; WASM returns `{"error": "..."}`.

`compute_arrhenius_chart` requires equal-length, non-empty arrays of finite
positive temperatures (K) and rates (s⁻¹). It returns the `arrhenius` series
`x = 1000/T` (1000/K) and `y = ln(k)` (ln(s⁻¹)); the whole chart must be finite,
so subnormal temperatures that make `1000/T` overflow return an error instead
of `null`/`inf` points.

`compute_dos_chart` requires equal-length, non-empty, finite arrays with
strictly increasing energies and non-negative DOS; it returns a single `dos`
series with eV / a.u. units. `compute_edl_chart` requires a finite surface
potential and a finite positive ionic strength; `compute_capacitance_chart`
additionally requires `n_points >= 2` and a finite potential range. The
returned chart is validated as a whole: every x/y pair must have matching
lengths and finite values. A finite but extreme input that drives the profile
to `inf`/`NaN` (for example `10^6 V` or a `10^300 M` ionic strength) returns an
error instead of a chart with `null`/`inf` series. Python raises `ValueError`;
WASM returns `{"error": "..."}`. For 0.2 V and 0.1 M, the Gouy-Chapman chart
has two series and starts at `[0.20000000000000007, 0.1889214584530636]` V.

`compute_band_structure_chart` requires `Z=1..118`, finite coordinates and a
non-collinear lattice with positive volume; `compute_kpoint_path_chart` requires
`n_points_per_segment >= 1`. A three-segment standard path with 3 points per
segment returns 10 k-points. Violations raise `ValueError` in Python and
`{"error": "..."}` in WASM.

`compute_periodic_dos` additionally requires `order >= 1`, `n_points >= 2`, a
finite `e_min < e_max` window and a finite Fermi energy when supplied; invalid
values raise `ValueError` in Python and return `{"error": "..."}` in WASM.

### Python

The periodic helpers live at the package root (they are not in
`sci_form.alpha`), and require an `alpha-periodic-linear` build:

```python
import sci_form

mesh = sci_form.compute_kmesh([4, 4, 4], "monkhorst-pack")  # or "gamma"
print(f"n_k = {mesh.n_points}, weights sum = {sum(mesh.weights)}")
print(sci_form.bloch_phase(0.5, 0.0, 0.0, 1, 0, 0))  # (cos, sin)

assembled = sci_form.assemble_periodic_operators(
    '[{"matrix":[[-1.0]],"translation":[0,0,0]},'
    '{"matrix":[[-0.5]],"translation":[1,0,0]},'
    '{"matrix":[[-0.5]],"translation":[-1,0,0]}]',
)  # overlap defaults to the identity
```

### WASM / TypeScript

```typescript
import { alpha_periodic_kpath_standard, compute_kmesh } from 'sci-form-wasm/alpha';

const mesh = JSON.parse(compute_kmesh('[4,4,4]', 'monkhorst-pack'));
console.log(`n_k = ${mesh.n_points}, weights sum = ${mesh.weights.reduce((a, b) => a + b, 0)}`);

// Core k-path helper (no alpha feature required)
const kpath = JSON.parse(alpha_periodic_kpath_standard(20));
console.log(kpath.vertices);
```

### EHT band structure (WASM)

`alpha_periodic_band_structure_eht` builds the Bloch Hamiltonian/overlap from
EHT and solves the generalized eigenproblem along a k-path. Positions are
Cartesian **Å**, lattice vectors are **Å**, bands/fermi/gaps are **eV**, and
`n_electrons` is the electron count of the periodic cell.

```typescript
import { alpha_periodic_band_structure_eht } from 'sci-form-wasm/alpha';

const bs = JSON.parse(alpha_periodic_band_structure_eht(
  '[6,6]', '[0,0,0,1.42,0,0]',
  '[[2.46,0,0],[-1.23,2.13,0],[0,0,10]]',
  '{"n_kpoints_per_segment":10}',
  8,
));
// { kpoints, bands, n_bands, n_kpoints, fermi_energy,
//   direct_gap, indirect_gap, high_symmetry_points }
```

`config_json` may be `{}` or partial; missing fields use
`BandStructureConfig::default()` (Γ→X→M→Γ, 50 points/segment). The binding and
core reject finite/invalid lattice vectors (zero cell volume), non-finite
k-points, empty paths/short paths, zero k-points per segment, `n_electrons=0`,
an electron count above `2 × n_basis`, and malformed JSON. Parser errors are
returned as valid `{error}` JSON (a previous path returned a raw string).

Two-atom carbon sheet from the call above (8 electrons, 10 points/segment; the
second atom is not on the honeycomb site, so this is not graphene):

```text
n_kpoints = 31, n_bands = 8
fermi_energy = -9.340720879006353 eV
high_symmetry_points = [G:0, X:10, M:20, G:30]
direct_gap = 2.4752 eV, indirect_gap = 1.5349 eV
```

This is the WASM EHT band-structure adapter; it is not the Rust
`periodic_linear::compute_band_structure_adapter` (which returns band edges)
and has no Python binding.

### CLI

```bash
sci-form kmesh --grid 4 4 4 --centering monkhorst-pack
# Output: {n_points, grid, centering, weights_sum, weights, points}
```

---

---

## Kinetics and microkinetic networks (core)

**Module:** `sci_form::kinetics` (core since 2026-11-08; F87 validated: Eyring 1.9e-16, equilibrium 8e-16; Cantera gap)

Defines elementary-step, HTST, and microkinetic trace contracts for catalytic and surface-chemistry workflows. Computes transition-state-theory rates, temperature sweeps, and microkinetic steady-state solutions. Integrates with GSM and MBH for barrier estimation.

### Rust

```rust
use sci_form::kinetics::*;

// Single temperature HTST rate
let step = ElementaryStep {
    step_id: "A→B".into(),
    activation_free_energy_ev: 0.45,
    reaction_free_energy_ev: -0.10,
    prefactor_s_inv: None,
};
let state = ThermodynamicState {
    temperature_k: 298.15,
    pressure_bar: 1.0,
};
let rate = evaluate_htst_rate(&step, state)?;
println!("k_f = {:.3e} s⁻¹, k_r = {:.3e} s⁻¹", 
    rate.forward_rate_s_inv, rate.reverse_rate_s_inv);

// Temperature sweep
let temperatures = vec![200.0, 300.0, 400.0, 500.0];
let sweep = evaluate_htst_temperature_sweep(&step, &temperatures, 1.0)?;
for result in &sweep {
    println!("T={:6.1}K: k_f={:10.3e}, K_eq={:8.4}", 
        result.state.temperature_k, result.forward_rate_s_inv, result.equilibrium_constant);
}

// Microkinetic network solver
let network = vec![step];
let trace = solve_microkinetic_network(&network, &state)?;
println!("Converged: {}, steps: {}", trace.converged, trace.iteration_count);
```

### Python

```python
from sci_form.alpha import htst_rate, htst_temperature_sweep

# Single point
rate = htst_rate(
    activation_free_energy_ev=0.45,
    reaction_free_energy_ev=-0.10,
    temperature_k=298.15
)
print(f"k_f = {rate.forward_rate_s_inv:.3e} s⁻¹")

# Temperature sweep
results = htst_temperature_sweep(
    activation_free_energy_ev=0.45,
    reaction_free_energy_ev=-0.10,
    temperatures_k=[200.0, 300.0, 400.0, 500.0]
)
for r in results:
    print(f"T={r['temperature_k']:.1f}K: k_f={r['forward_rate_s_inv']:.3e}")
```

### WASM / TypeScript

```typescript
import { compute_htst_rate, compute_htst_sweep } from 'sci-form-wasm/alpha';

// Single point
const rate = JSON.parse(compute_htst_rate(0.45, -0.10, 298.15));
console.log(`k_f = ${rate.forward_rate_s_inv.toExponential(3)} s⁻¹`);

// Sweep
const temps = [200, 300, 400, 500];
const sweep = JSON.parse(compute_htst_sweep(0.45, -0.10, JSON.stringify(temps)));
sweep.forEach(r => console.log(`T=${r.temperature_k}K: k_f=${r.forward_rate_s_inv.toExponential(3)}`));
```

### CLI

```bash
# Single rate
sci-form htst-rate --activation 0.45 --reaction -0.10 --temperature 298.15

# Output: {step_id, forward_rate_s_inv, reverse_rate_s_inv, equilibrium_constant, temperature_k}
```

---

## Render bridge (core, `alpha-render-bridge` alias)
**Module:** `sci_form::render_bridge` (core since 2026-11-08, F90); `alpha::render_bridge` alias

Defines solver-agnostic payloads for charts, traces, and trajectory visualizations. Shared chart generator for EDL profiles, band structures, microkinetic population traces, Arrhenius plots, and capacitance scans. Converts computed results into Arrow RecordBatch format for transport to web frontends or Jupyter notebooks.

### Rust

```rust
use sci_form::render_bridge::*;
use sci_form::edl::*;
use sci_form::kinetics::*;

// EDL profile chart
let profile = compute_gouy_chapman_profile(0.2, &EdlConfig::default())?;
let chart = edl_profile_chart(&profile);
println!("Chart: {}", chart.title);  // "EDL profile (Gouy-Chapman)"
for series in &chart.series {
    println!("  {}: {} points", series.label, series.x.len());
}

// Arrhenius plot from temperature sweep
let step = ElementaryStep { /* ... */ };
let temps = vec![200.0, 300.0, 400.0, 500.0];
let sweep = evaluate_htst_temperature_sweep(&step, &temps, 1.0)?;
let arrhenius = arrhenius_chart(&sweep);
println!("Arrhenius plot ready: {} series", arrhenius.series.len());

// Pack to transportable format
let batch = pack_chart_payload(&chart);
println!("Packed: {} columns", batch.float_columns.len());

// Verify numeric round-trip
let valid = verify_chart_round_trip(&chart, 1e-10);
println!("Numeric round-trip valid: {}", valid);

// Transport packing requires a rectangular batch: every series must have the
// same number of points (the bare helper keeps its historical layout).
let batch = pack_chart_payload_checked(&chart)?;
```

### Python

```python
import sci_form

# EDL visualization
plot = sci_form.compute_edl_chart(surface_potential_v=0.2, ionic_strength_m=0.1)
print(f"Title: {plot.title}")
print(f"Series: {plot.series}")
for s in plot.series:
    print(f"  - {s.label}: {len(s.x)} points ({s.x_unit} vs {s.y_unit})")

# Capacitance scan visualization
cap_plot = sci_form.compute_capacitance_chart(v_min=-0.5, v_max=0.5, n_points=50)
print(f"Cap plot: {cap_plot.title}, {len(cap_plot.series)} traces")
```

### WASM / TypeScript

```typescript
import { pack_chart_payload_wasm } from 'sci-form-wasm/alpha';

const chartPayload = {
    title: "My EDL Profile",
    series: [
        {
            series_id: "potential",
            label: "Electrostatic Potential",
            x: [0, 0.1, 0.2, ...],
            y: [1.2, 1.1, 0.95, ...],
            x_unit: "Å",
            y_unit: "V"
        }
    ]
};

const packed = JSON.parse(pack_chart_payload_wasm(JSON.stringify(chartPayload)));
console.log(`Packed chart: ${packed.n_columns} columns, ${packed.column_names.join(', ')}`);
```

`pack_chart_payload` (Python/WASM) uses the checked variant: every series must
have the same number of points because an Arrow-style record batch is
rectangular. A chart with different-length series is still a valid chart for
`validate_chart_schema`, but packing returns `ValueError`/`{"error": "..."}`.
`round_trip_ok` covers the numeric x/y columns; title, labels and units remain
in the surrounding chart payload.

`compute_trajectory_chart` and `compute_reaction_coordinate_chart` run the same
GSM path. Reactant and product must be distinct, finite `3N` arrays and the
backend must be one of the supported names; identical endpoints, bad backends
and malformed coordinates are input errors (`ValueError` in Python,
`{"error": "..."}` in WASM). Valid ethane endpoints (seeds 1/2, UFF) give 11
path nodes; the first path energy is 1.7475424004842728 kcal/mol and the second
accumulated coordinate is 0.37784954214178074 Å.

---

## Enabling alpha features

### Rust

```toml
[dependencies]
sci-form = { version = "3.5", features = ["alpha-dft", "alpha-mlff"] }

# All still-gated alpha modules:
sci-form = { version = "3.5", features = [
    "alpha-dft", "alpha-mlff", "alpha-reaction-dynamics"
] }

# Alpha + parallelization:
sci-form = { version = "3.5", features = ["alpha-mlff", "parallel"] }
```

The old `alpha-gsm`, `alpha-kinetics`, `alpha-periodic-linear`,
`alpha-dynamics-live` and `alpha-render-bridge` names are no-op aliases for
core modules. They keep old manifests resolving; they do not enable extra
code.

### WASM / npm

```bash
npm install sci-form-wasm
```

```typescript
// Subpath import — alpha functions only
import { alpha_compute_dft, alpha_compute_reaxff_gradient } from 'sci-form-wasm/alpha';

// Or default import for stable + alpha mixed usage
import init, * as sf from 'sci-form-wasm';
await init();
sf.alpha_compute_dft(elements_json, coords_json, "pbe");
```

### Python

```python
# Alpha submodule
from sci_form.alpha import dft_calculate, reaxff_gradient, alpha_compute_mlff

# Or import the whole alpha namespace
import sci_form.alpha as alpha
result = alpha.dft_calculate(elements, coords)
```

### Build with all alpha features (WASM)

```bash
pnpm wasm:build:all-alpha
# Equivalent to:
bash crates/wasm/build.sh --web-only --web-features "alpha-dft alpha-mlff alpha-reaction-dynamics"
bash crates/wasm/build.sh --web-only --web-features "alpha-dft alpha-mlff alpha-render-bridge alpha-reaction-dynamics"
```

> Always build through `crates/wasm/build.sh` (directly or through the
> `pnpm wasm:build*` scripts).  Calling `wasm-pack` by hand regenerates
> `pkg/package.json` from scratch and drops the `snippets` entry that
> `wasm-bindgen-rayon` needs at runtime, as well as the `./alpha` and
> `./beta` subpath exports.

---

## Reaction dynamics (`alpha-reaction-dynamics`, gated)

**Module:** `sci_form::alpha::reaction_dynamics`

Builds a full 3D reaction path: **approach frames** (the fragments are
approached along the reactive axis), **CI-NEB images** (the transition state
is located by a climbing-image NEB) and **departure frames** (the product
separates from the reactive complex).

> **The CI-NEB reaction segment has two external parity gates.** For
> same-topology conformational paths, the Rust CI-NEB is compared against ASE
> 3.30 (`improvedtangent` + FIRE) on the shared UFF energy and analytic
> gradient: the butane torsion fixture reports **3.232 vs 3.249 kcal/mol**
> (absolute difference **0.017**, gate `0.05`). For a connectivity-changing
> path, PM3 supplies a topology-independent surface: `CC=O -> C=C-O` reports
> **12.631 vs 12.670 kcal/mol** (absolute difference **0.038**, gate `0.1`).
> UFF/MMFF are rejected for connectivity changes because they carry one fixed
> topology; PM3, GFN1/GFN2, xTB and HF-3c describe both sides. The approach
> and departure frames are geometric scans; they are validated against their
> frame/energy contract, not as transition-state barriers. See
> [scope boundaries](/audit/scope-exclusions).

<SvgDiagram src="/svg/alpha-reaction-dynamics.svg" alt="Reaction dynamics (alpha-reaction-dynamics)" />

The default config (`500` NEB iterations, `5.0 kcal/mol/Å` threshold,
`optimise_complex=true` with `1000` endpoint-relaxation steps, a
`0.02 kcal/mol/Å` RMS-gradient threshold and a `0.02 Å` endpoint step)
relaxes both endpoints with the shared constrained optimizer before the band
search; the measured `CCO → OCC` self-consistency case reports
`neb_converged=true` with finite frames. Tightening the threshold or
disabling endpoint relaxation can leave `neb_converged=false`; inspect the
three convergence fields rather than assuming success.

### Quantitative ASE NEB gate

The regression is `reaction_dynamics_3d_matches_ase_butane_reference` in
`tests/alpha_reaction_dynamics_3d.rs`. It loads
`tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json`, checks that
both ASE-minimised endpoints have a force below `0.01 kcal/mol/Å`, fixes them
through `fixed_start_coords`/`fixed_end_coords`, and requires the Rust
barrier to stay within `0.05 kcal/mol` of the stored ASE value. Regenerate
the fixture (ASE is a development-only dependency) with:

```bash
python scripts/validation/ase_neb_reference.py \
  --out tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json
```

`fixed_start_coords` and `fixed_end_coords` must be supplied together and
must each contain exactly `3N` finite values in reactant atom order (the
product array is the mapped product geometry in that same order); they bypass
endpoint embedding and relaxation, which is what makes the external comparison
reproducible.
`reaction_dynamics_3d_endpoint_relaxation_reaches_ase_minimum` separately
checks that the pipeline's endpoint optimiser walks a perturbed butane
endpoint back to within `1e-3 kcal/mol` of the ASE minimum.

### Connectivity-changing reactions

`reaction_dynamics_3d_matches_ase_pm3_tautomerization` validates the
`CC=O -> C=C-O` tautomerisation with fixed ASE-minimised endpoints, and
`connectivity_changing_reaction_default_pipeline_matches_ase` repeats it
through the default endpoint-relaxation and atom-mapping path. Regenerate the
PM3 fixture with:

```bash
python scripts/validation/ase_neb_reference.py --calculator pm3 \
  --reactant 'CC=O' --product 'C=C-O' --product-mapping '0,1,2,5,3,4,6' \
  --out tests/fixtures/reaction_dynamics_3d/tautomerization_pm3_ase.json
```

For a connectivity-changing reaction, write the product SMILES in the same
element order as the reactant (the default mapping is then the identity), or
supply `fixed_start_coords`/`fixed_end_coords` in reactant atom order. UFF and
MMFF return the explicit error `Reaction changes connectivity or bond order`
instead of producing a path with the wrong product topology.

### Rust

```rust
use sci_form::alpha::reaction_dynamics::{
    compute_reaction_dynamics_3d, ReactionDynamics3DConfig,
};

let config = ReactionDynamics3DConfig {
    method: "gfn2".to_string(),
    n_images: 30,
    ..Default::default()
};
let result = compute_reaction_dynamics_3d(&["[Cl-]", "CBr"], &["ClC", "[Br-]"], &config)?;
for frame in &result.frames {
    println!("{} {} {:.2} kcal/mol", frame.index, frame.phase, frame.energy_kcal_mol);
}
```

`compute_approach_dynamics(&["[Cl-]", "CBr"], &config)` runs the same
embedding and reactive-site machinery without products and returns only
`phase = "approach"` frames ordered from `far_distance` to
`reactive_distance`. Its `reaction_energy_kcal_mol` is always `0.0`, and the
`neb_*` fields are `None`. The scan is covered by
`approach_dynamics_contract`, which also pins the exact fixture energies and
separations. Departure frames are covered by
`departure_dynamics_separates_products`; see
[scope boundaries](/audit/scope-exclusions).

### Python, WASM / TypeScript and CLI

**Not exposed.** The 3D reaction path is expensive (the NEB needs `6·N` SCF runs
per gradient with the GFN2, PM3 and GFN1 backends) and its parity gate uses
Rust-side fixtures, so it is available **only from the Rust core**. There is no
`sci_form.alpha.compute_reaction_dynamics_3d`, no `sci-form-wasm/alpha` entry
and no `reaction-dynamics3d` CLI command. The stable, cheap
`compute_reaction_dynamics` (1D reaction coordinate) and the simplified NEB
remain available on every surface. Bindings for the 3D path are future work.

---

## Stability Contract

- Alpha modules may **change API shape** between minor versions.
- Alpha modules are **not covered** by the stable-API backward-compatibility promise.
- Each alpha module has integration tests; check `tests/alpha_*` for current coverage.
- Graduating to **beta** requires: passing all tests, documented API, basic benchmarks.
- Graduating from beta to **stable** requires: 2+ real-world validation cases, no known edge-case failures.
