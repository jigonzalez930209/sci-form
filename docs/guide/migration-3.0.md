# Migrating from 2.x to 3.0

`sci-form` 3.0 splits the single crate into a Cargo workspace, replaces the
finite-difference xTB gradients with analytic ones and adds standard chemical
IO. The facade crate `sci-form` keeps every 2.3 path and function, so most
projects only bump the version. Read this page if you use ANI, install the
Python package by name, or compare gradients and trajectories bit-for-bit.

> Coming from 1.x? Read the [1.x → 2.0 guide](./migration-2.0.md) first.

## The 60-second version

| If you | Do this |
|---|---|
| Depend on `sci-form` in Rust | Bump to `3.0`; facade paths and types are unchanged |
| Use `sci_form::ani` or `compute_ani*` in Rust | Enable the `experimental-ani` feature |
| Install with `pip install sciforma` | Install `sci-form-rs`; `import sci_form` is unchanged |
| Use `sci-form-wasm` from npm | Bump to `3.0`; JSON entry points are unchanged, typed-array entry points are new |
| Only need conformers and UFF in the browser | Use the 139 KB `sci-form-conformer` npm package (from 3.0.1) |
| Use the CLI | Bump to `3.0`; commands are unchanged |
| Compare xTB gradients, NEB paths or MD trajectories with 2.x | Expect differences below `1e-6 eV/Å` per gradient component; regenerate reference data |
| Want only conformers, force fields or QM | Optionally depend on `sci-form-conformer`, `sci-form-ff` or `sci-form-qm` directly |

## 1. Rust: the facade and the new subcrates

`sci-form` is now a facade over six crates:

| Crate | Contents |
|---|---|
| `sci-form-core` | Molecular graph, SMILES/SMARTS/SMIRKS, `geometry`, `units`, `io` |
| `sci-form-conformer` | ETKDG, distance geometry, alignment, RMSD |
| `sci-form-ff` | UFF, MMFF94, Gasteiger/EEQ charges, optimizers |
| `sci-form-qm` | EHT, PM3, GFN0/1/2-xTB, HF-3c, UHF/ROHF, D4, ESP/DOS |
| `sci-form-spectroscopy` | IR/Hessian, NMR, UV-Vis, thermochemistry |
| `sci-form-dynamics` | MD, NEB, GSM, metadynamics, OPES |

The facade re-exports the same items, so these types are identical:
`sci_form::xtb::XtbResult` and `sci_form_qm::xtb::XtbResult` are one type.
You do not have to change imports. Depend on a subcrate directly only if you
want a smaller build: `sci-form-conformer` compiles in about 43 % less time
than the facade on a fresh target.

```toml
# Before
sci-form = "2.3"

# After: unchanged code, or a smaller dependency
sci-form = "3.0"
# sci-form-conformer = "3.0"
```

Do not mix 2.x and 3.x crates in one build: the subcrates must all be `3.0`.

## 2. ANI is behind `experimental-ani`

In 2.x the `ani` module was compiled by default. Its networks are built from
internal test weights, not trained ANI-2x parameters, so 3.0 moves it behind an
opt-in feature.

```toml
sci-form = { version = "3.0", features = ["experimental-ani"] }
```

Without the feature, `sci_form::ani`, `compute_ani` and the related helpers do
not exist and the build fails with an unresolved-path error.

The published Python wheel and the npm package are built with
`experimental-ani`, so `compute_ani` and `compute_aevs_tm` remain available
there. From 3.0.1, `sci-form-qm` and `sci-form-dynamics` used directly gate
`ani` behind their own `experimental-ani` feature as well.

For production ML potentials, use external trained weights with the
`mlip-safetensors` feature (section 6).

## 3. Python: the package is now `sci-form-rs`

The PyPI distribution was renamed to avoid a name clash. The import name is
unchanged.

```bash
# Before
pip install sciforma

# After
pip uninstall sciforma
pip install sci-form-rs
```

```python
import sci_form  # unchanged
```

In `requirements.txt` or `pyproject.toml`, replace `sciforma` with
`sci-form-rs>=3.0`.

New in 3.0 for Python:

- `sci_form.interop.rdkit.from_rdkit_mol` / `to_rdkit_mol` convert RDKit
  molecules.
- `sci_form.interop.ase.from_ase_atoms` / `to_ase_atoms` and the ASE
  calculator `SciFormCalculator` plug `sci-form` into ASE optimizers and MD.

## 4. Units and coordinates

3.0 adds typed units and a coordinate view. Nothing was removed, and results
still return `f64` fields as before.

Five facade functions now take `positions: impl IntoCoordsRef` instead of
`&[[f64; 3]]`: `compute_xtb`, `compute_pm3`, `compute_uff_energy`,
`compute_mmff94_energy` and `compute_population`. They accept
`&[[f64; 3]]`, `&Vec<[f64; 3]>`, `&[[f64; 3]; N]`, the flat forms `&[f64]`,
`&Vec<f64>`, `&[f64; N]`, and `CoordsRef`. Existing calls compile unchanged.
If a call passes another type that used to coerce to a slice (for example
`&Box<[[f64; 3]]>`), add `.as_slice()` or `&*`.

```rust
use sci_form::{compute_xtb, Energy, EnergyUnit};

let r = compute_xtb(&elements, &positions)?;
let e: Energy = r.energy();          // stored in eV
println!("{:.6} Ha", e.as_hartree());
println!("{:.3} kcal/mol", e.as_kcal_mol());
```

`energy()` is available on the PM3, xTB (GFN1/GFN2) and HF-3c results.
`CoordsRef` and `Geometry` (`Geometry::from_flat`, `from_triples`,
`from_conformer`) convert between the flat `[x0, y0, z0, …]` and the
`[[x, y, z]; N]` layouts.

## 5. Numerical changes in xTB gradients

2.x computed GFN1/GFN2 gradients with `6N` displaced SCC calculations. 3.0
uses analytic gradients from one SCC. Signatures are unchanged
(`compute_xtb_gradient`, `compute_gfn1_gradient`, …), and a charged variant,
`compute_xtb_gradient_charged`, is new.

What changes for you:

- Gradient components differ from 2.x by less than `1e-6 eV/Å` (a few
  `1e-7 eV/Å` on typical organics). Tests that
  compare against stored 2.x gradients with a tighter tolerance must be
  regenerated.
- NEB, MD and reaction-dynamics runs with xTB use the analytic engine. They
  are about 10× faster at 50 atoms, and long trajectories diverge from 2.x
  runs after many steps, as any chaotic trajectory does under a small
  perturbation.
- `sci_form::xtb::gradients::compute_xtb_gradient_fd` keeps the finite-difference path when you need it.
- HF-3c and PM3 gradients are unchanged.

## 6. New, opt-in features

| Feature / API | What it adds |
|---|---|
| `sci_form::io` (always on) | SDF/MOL V2000+V3000, PDB, mmCIF, extended XYZ, QCSchema readers and writers |
| `mlip-safetensors` | Load SHA-256-verified external `.safetensors` MLIP weights (Rust only) |
| `xtalforge` (feature of `sci-form-core`) | `PeriodicBackend` and `UnitCell` adapter for `xtalforge-core 1.14.2` |
| WASM typed arrays | `Float64Array` entry points for embedding, UFF/MMFF94, EHT, xTB and MD |
| WASM threads | Optional `wasm-bindgen-rayon` with COOP/COEP detection and single-thread fallback |

## 7. Checklist

- [ ] Bump every `sci-form*` crate to `3.0`.
- [ ] Add `experimental-ani` if you use ANI from Rust.
- [ ] Replace `sciforma` with `sci-form-rs` in Python dependency files.
- [ ] Regenerate stored xTB gradient or trajectory references.
- [ ] Run your test suite.
