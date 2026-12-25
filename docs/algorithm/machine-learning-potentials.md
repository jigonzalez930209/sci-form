# Machine Learning Potentials (ANI)

The ANI (ANAKIN-ME) family of machine-learning potentials delivers energies
close to DFT at speeds near classical force fields. `sci-form` has a pure-Rust
ANI inference engine, and it evaluates the **trained ANI-2x network** of
Devereux *et al.* (*J. Chem. Theory Comput.* 2020, 16, 4192). The weights come
from TorchANI's `aiqm/ani-model-zoo` (MIT licence) and are converted to
sci-form's format, unmodified. sci-form did not train them; see
[ANI-2x](../guide/ani2x.md) for attribution, the weight files and usage.

> The reference, measured deviation, confidence region and limitations for this
> method are recorded in [Scientific validation](/validation/scientific-validation).

## Architecture

At its core, ANI maps local chemical environments to atomic energy contributions using a fully connected neural network (NN).

<SvgDiagram src="/svg/ani-architecture.svg" alt="ANI inference: neighbour list, atomic environment vectors, per-element networks and analytic forces." />

### 1. Neighbour lists
A cell list (`crates/qm/src/ani/neighbor.rs`) finds every pair within the
model's radial cutoff (5.1 Å for ANI-2x). Atoms are binned into cells whose
side is at least the cutoff, which gives O(N) scaling for uniform systems. For
sparse inputs (distant fragments) the side is widened until there are at most
max(8N, 27) cells, so memory stays proportional to the atom count.

### 2. Atomic Environment Vectors (AEVs)
`crates/qm/src/ani/engine.rs` follows TorchANI and NeuroChem exactly. For atom *i*:

```text
radial   G = 0.25 · exp(-η_R (r_ij - s_R)²) · f_c(r_ij; 5.1 Å)
angular  G = 2 · ((1 + cos(θ_ijk - θ_s)) / 2)^ζ · exp(-η_A ((r_ij + r_ik)/2 - s_A)²)
             · f_c(r_ij; 3.5 Å) · f_c(r_ik; 3.5 Å),   θ_ijk = acos(0.95 · cos θ)
```

`f_c` is the cosine cutoff. The constants (η_R = 19.7, 16 radial shifts,
η_A = 12.5, ζ = 14.1, 8 angular shifts, 4 angle sections) are read from the
weights file, stored float32-rounded as TorchANI evaluates them.

### 3. Neural network ensemble
Each element (H, C, N, O, S, F, Cl) has its own network (for example
1008-256-192-160-1 for H) with CELU(α = 0.1) hidden activations
(`crates/qm/src/ani/nn.rs`). ANI-2x is an ensemble of 8 such network sets: the
energy is the mean of their outputs plus the self-atomic energies of the atoms.

### 4. Analytical gradients (forces)
Forces are the exact negative gradient of the ensemble energy. They
back-propagate through every network and through the AEV equations, and they
are checked against five-point finite differences.

## AEV layout

There are **two different descriptor layouts** in the repository, and they are not interchangeable.

### `sci_form::ani` — TorchANI layout

The AEV of one atom has **1008** entries for ANI-2x:

| Block | Layout | Entries |
|-------|--------|---------|
| Radial | 7 neighbour-species blocks in the model's order (H, C, N, O, S, F, Cl), 16 shifts each | 112 |
| Angular | 28 unordered species pairs in row-major upper-triangle order (TorchANI `triu_index`), each 8 shifts × 4 sections, shift-major | 896 |

Each unordered neighbour pair (*j*, *k*) contributes once.

### `sci_form::ml::symmetry_functions` — species-agnostic layout (feature `alpha-mlff`)

The generalized descriptor module used by the MLFF path (`crates/dynamics/src/ml/symmetry_functions.rs`) is a different, species-agnostic layout:

| Block | Layout | Entries |
|-------|--------|---------|
| Radial | the **full (eta, shift) grid**: `radial_etas.len() × radial_shifts.len()` = 16 × 16 = 256 values, eta-major then shift-minor | 256 |
| Angular | `angular_shifts.len() × angular_etas.len() × angular_zetas.len()` = 4 × 4 × 4 = 64 values | 64 |

Total descriptor length: **320**. The element labels do not enter the descriptor at all. The radial block used to be filled with a zip of the shift and eta lists (only 16 of the 256 slots were ever computed); both the implementation and the F79 oracle now use the full grid.

## ANI-TM extended AEVs

`aevs-tm` computes atomic environment vectors for a 24-element ANI-TM set
(base ANI-2x plus Si, P, Br, I, Ti, Cr, Mn, Fe, Co, Ni, Cu, Zn, Ru, Pd, Ag,
Pt, Au):

H, C, N, O, F, Si, P, S, Cl, Ti, Cr, Mn, Fe, Co, Ni, Cu, Zn, Br, Ru, Pd, Ag,
I, Pt, Au.

The default ANI-TM parameters use radial/angular cutoffs of 6.5/4.5 Å and a
larger symmetry-function grid than ANI-2x. One atom's AEV has **176256**
entries:

| Block | Layout | Entries |
|-------|--------|---------|
| Radial | 24 species × (12 eta × 12 shift) | 3456 |
| Angular | 300 unordered species pairs × (6 eta × 6 shift × 2 zeta × 8 theta) | 172800 |

```bash
$ sci-form aevs-tm "[8,1,1]" "$WATER"
{
  "aev_length": 176256,
  "aevs": [[1.2722657343158947, 0.29089551553524035, 2.2312095831493354e-05, "..."], "..."],
  "n_atoms": 3
}
```

The command returns descriptors only; it does not evaluate an ANI-TM energy.
Empty geometries, coordinate mismatches, non-finite coordinates and elements
outside the set are rejected. The checked Rust entry point also rejects
malformed `AevParams` (non-positive/non-finite cutoffs or empty parameter lists). The output is large (176256 floats per atom), so prefer deriving it
once and caching it.

## Weights

The weights are loaded at run time from a safetensors file
(`crates/qm/src/ani/model.rs`). Its `sci_form_ani` metadata entry carries the
AEV constants, species order, self-atomic energies, layer shapes and
activations, ensemble members, source commit, both MIT licence texts and the
citations. `scripts/ani/convert_ani2x.py` writes it from the NeuroChem files of
`aiqm/ani-model-zoo` without PyTorch.

The two official files (`ani2x-8x`, the ensemble, and `ani2x-member0`, one
network) are published on the `ani2x-weights-1` release, with their SHA-256
pinned in `ani::official`. Any other file in the same format loads as an
*unverified* custom model and is never labelled ANI-2x.

## Usage

### Rust API

```rust
use sci_form::ani::{AniConfig, AniModel};

let model = AniModel::from_path("ani2x-8x.safetensors".as_ref())?;
let elements = [8u8, 1, 1];
let positions = [[0.0, 0.0, 0.117], [0.0, 0.757, -0.469], [0.0, -0.757, -0.469]];
let r = model.compute(&elements, &positions, &AniConfig::default())?;
println!("E = {} Ha, spread {} Ha, {}", r.energy, r.energy_std, r.model);
// or, with geometry validation: sci_form::compute_ani(&elements, &positions, &model)?
```

### Python API

```python
import sci_form
from sci_form.ani import load_ani2x

model = load_ani2x()   # downloads once, verifies SHA-256, caches
ani = sci_form.compute_ani([8, 1, 1], coords, model)   # H, C, N, O, S, F, Cl
print(ani.energy, ani.forces, ani.model)               # Hartree, Hartree/Å
```

### CLI

```bash
sci-form ani "[8,1,1]" "$WATER" --weights ani2x-8x.safetensors
```

## Benchmarks & Validation

The `ani::` engine has an external gate: parity with **TorchANI 2.16
`ANI2x()`** in float64 (`tests/ani2x_parity.rs`, fixtures from
`scripts/ani/make_parity_fixtures.py`). The fixture generator first checks that
TorchANI holds exactly the 448 weight tensors, self energies and AEV constants
of the converted file. On seven molecules (water, ethanol, benzene,
2-chloro-4-fluorothiophene, trialanine, a water pair 5 Å apart, an isolated H)
the maximum deviations are **3.4 × 10⁻¹³ Ha** in total energy (each of the 8
members within 10⁻⁷ Ha) and **1.5 × 10⁻⁹ Ha/Å** in force. The gate is
10⁻⁷ Ha and 10⁻⁶ Ha/Å, and `scripts/release-check.sh` runs it before every
release.

The accuracy of ANI-2x against DFT and experiment is that of the published
model; see Devereux *et al.* 2020. sci-form adds no error beyond the deviations
above.

The separate `ml::symmetry_functions` route (feature `alpha-mlff`, F79) is
still validated against an independent NumPy implementation
(`tests/alpha_mlff_validation.rs`).

> **History.** Before 3.1.0 the `ani::` engine used synthetic test weights and
> an AEV layout that differed from TorchANI (5.2 Å cutoff, other grids, no
> 0.25 radial factor, no self energies). Those weights and that layout were
> removed in 3.1.0.
