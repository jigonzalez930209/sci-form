# ANI-2x neural-network potential

sci-form evaluates **ANI-2x**, the trained neural-network potential of
Devereux, Smith, Huddleston, Barros, Zubatyuk, Isayev and Roitberg, using
the original weights published by the TorchANI project. sci-form did not
train these networks. It converts them to its own file format and checks
that its numbers match TorchANI.

::: info Attribution
**Model:** ANI-2x. C. Devereux *et al.*, *J. Chem. Theory Comput.* **2020**,
16, 4192–4202. [doi:10.1021/acs.jctc.0c00121](https://doi.org/10.1021/acs.jctc.0c00121)

**Weights:** [`aiqm/ani-model-zoo`](https://github.com/aiqm/ani-model-zoo),
`resources/ani-2x_8x`, MIT licence, © 2020 AIQM. They are converted without
modification by `scripts/ani/convert_ani2x.py`.

**Reference implementation:** [TorchANI](https://github.com/aiqm/torchani),
MIT licence. Please also cite TorchANI (Gao *et al.*, *J. Chem. Inf. Model.*
2020, 60, 3408) and ANI-1 (Smith *et al.*, *Chem. Sci.* 2017, 8, 3192).
The full licence texts are in
[`THIRD_PARTY_NOTICES.md`](https://github.com/jigonzalez930209/sci-form/blob/main/THIRD_PARTY_NOTICES.md).
:::

## What it is for

ANI-2x predicts energies and forces close to the DFT level used to train it
(ωB97X/6-31G(d)), at a small fraction of the cost. Its domain:

- **Elements:** H, C, N, O, S, F and Cl only.
- **Systems:** neutral, closed-shell organic molecules near equilibrium,
  and their conformers and torsions.
- **Not for:** metals and other elements, charged or open-shell species,
  bond breaking far from equilibrium, or periodic systems (sci-form's ANI
  has no periodic boundary conditions).

Energies are in **Hartree** and include the self-atomic energies, as in
TorchANI. Forces are in **Hartree/Å**.

## Getting the weights

The weights are not bundled in the crate, wheel or npm package, because the
ensemble is about 55 MB. They are published as assets of the
[`ani2x-weights-1`](https://github.com/jigonzalez930209/sci-form/releases/tag/ani2x-weights-1)
release:

| File | Contents | Size | SHA-256 |
| :--- | :--- | :--- | :--- |
| `ani2x-8x.safetensors` | the 8-network ensemble (the ANI-2x model) | ≈ 55 MB | `97dbd1be04cc48525f9de25e41281ce17f90dc713e5b80b110427b03a76cded3` |
| `ani2x-member0.safetensors` | one network of the ensemble | ≈ 7 MB | `056714f6e113961ca672ea5174039652f0846c69abcdeea0d9adc9f70d0b2117` |

The single-network file is lighter, which helps in browsers, but it is
**not** the ensemble and is less accurate. It is labelled "ANI-2x member 0 —
single network, not the ensemble". sci-form recognises both official files
by the `model_id` they carry and refuses a file that claims to be official
but has a different checksum. You can also load other Behler–Parrinello
networks in the same format. They load as *unverified* and are never
labelled ANI-2x.

## Usage

ANI is built with the `experimental-ani` feature. It is enabled in the
published Python wheel and npm package.

### Rust

```rust
use sci_form::ani::AniModel;

let model = AniModel::from_path("ani2x-8x.safetensors".as_ref())?;
let r = sci_form::compute_ani(&[8, 1, 1], &positions, &model)?;
println!("{} Ha (±{} Ha across members) — {}", r.energy, r.energy_std, r.model);
```

### Python

```python
import sci_form
from sci_form.ani import load_ani2x

model = load_ani2x()          # downloads once, verifies SHA-256, caches
r = sci_form.compute_ani([8, 1, 1], coords, model)
print(r.energy, r.energy_std, r.model)
```

`load_ani2x(member0=True)` selects the single-network file, and
`load_ani2x("path/to/file")` loads a local file. The cache is
`$SCI_FORM_CACHE` if set, otherwise `%LOCALAPPDATA%\sci-form` on Windows and
`$XDG_CACHE_HOME/sci-form` or `~/.cache/sci-form` elsewhere.

### JavaScript / TypeScript

```js
import init, { AniModel } from 'sci-form-wasm';
await init();
const url = 'https://github.com/jigonzalez930209/sci-form/releases/download/ani2x-weights-1/ani2x-member0.safetensors';
const bytes = new Uint8Array(await (await fetch(url)).arrayBuffer());
const model = AniModel.fromBytes(bytes);
const result = JSON.parse(model.compute('[8,1,1]', JSON.stringify(coords)));
```

GitHub release downloads do not send CORS headers, so a browser app should
serve the file from its own origin.

### CLI

```bash
sci-form ani '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' \
  --weights ani2x-8x.safetensors      # or set SCI_FORM_ANI2X_WEIGHTS
```

## The result

| Field | Meaning |
| :--- | :--- |
| `energy` | ensemble-mean total energy (Ha), self energies included |
| `forces` | −∂E/∂r (Ha/Å), analytic |
| `atomic_energies` | per-atom contributions (Ha); they sum to `energy` |
| `member_energies` | total energy of each network (Ha) |
| `energy_std` | spread across members (Ha), a rough uncertainty signal |
| `model` | the model's label and attribution |
| `verified` | `true` only for an official file whose checksum matched |

## How it is validated

`scripts/ani/make_parity_fixtures.py` first checks that TorchANI 2.16's
`ANI2x()` holds exactly the 448 weight tensors, self energies and AEV
constants of the converted file. It then records reference energies,
per-member energies and forces for seven molecules (water, ethanol,
benzene, 2-chloro-4-fluorothiophene, trialanine, a water pair 5 Å apart and
an isolated H atom). sci-form matches them to **3.4 × 10⁻¹³ Ha** in energy
and **1.5 × 10⁻⁹ Ha/Å** in force. The gate is 10⁻⁷ Ha and 10⁻⁶ Ha/Å, and it
blocks every release (`tests/ani2x_parity.rs`). The forces are also checked
against finite differences.

## ANI-TM

`compute_aevs_tm` computes experimental extended descriptors for 24 elements
that include transition metals. No trained ANI-TM weights exist, so sci-form
offers these descriptors only and no ANI-TM energies.
