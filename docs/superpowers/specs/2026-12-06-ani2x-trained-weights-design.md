# ANI-2x with trained TorchANI weights — design

Date: 2026-12-06 · Status: draft for approval · Target release: `3.1.0`

## Intent

`sci-form`'s ANI engine runs on internally generated test weights
(`make_test_model`, sine/cosine numbers). The published `compute_ani` in Rust,
Python (`sci-form-rs`) and npm (`sci-form-wasm`) therefore returns energies that
look valid and mean nothing. The user wants the real, trained ANI-2x network
from TorchANI converted to our format and used everywhere, with clear notice in
the documentation and in every surface that we use that third-party trained
network, who made it and how to cite it.

This is phase 1 of a two-phase plan agreed with the user: ANI-2x first (cheapest,
verifiable, a validated base for later Behler–Parrinello-family models), then
MatterSim (89 elements, MOFs) under a separate design. See
`reports/Potenciales ML para MOFs y proteínas.md` for the survey behind the order.

## Goals

- Energies and forces that match TorchANI's `ANI2x()` (8-model ensemble) on the
  same geometries, to numerical precision.
- No fabricated weights reachable from any public API.
- Attribution and licence notice wherever ANI is exposed: docs, README,
  docstrings, Python/TS/CLI help, the result object, a third-party notices file,
  CHANGELOG, and the weights file's own metadata.
- One reproducible conversion path from the upstream files to our file.

## Non-goals

- Element coverage beyond ANI-2x (H, C, N, O, S, F, Cl). Metals come in phase 2.
- Periodic boundary conditions for ANI.
- Retraining or fine-tuning.
- Shipping the weights inside the crate, wheel or npm package (size, below).

## Anti-goals

- Any path where a user gets an ANI energy without knowing it comes from the
  TorchANI ANI-2x network, or gets numbers from untrained weights.
- Calling it "ANI-2x" without proven parity with TorchANI.

## Facts this design rests on (verified 2026-12-06)

- Upstream: `github.com/aiqm/ani-model-zoo`, `resources/ani-2x_8x/` — MIT
  licence (© 2020 AIQM). TorchANI code is MIT (© 2018- Xiang Gao and other ANI
  developers). Neither licence excludes the parameters.
- Files: `rHCNOSFCl-5.1R_16-3.5A_a8-4.params` (AEV constants),
  `sae_linfit.dat` (self-atomic energies, Hartree), `train0..7/networks/`
  (`ANN-<El>.nnf` = bz2-compressed text layer spec, plus raw little-endian
  float32 `.wparam` [out×in, row-major] and `.bparam` files).
- Constants: Rcr 5.1, Rca 3.5, EtaR [19.7], ShfR 16 values 0.8…4.83125
  (step 0.26875), EtaA [12.5], Zeta [14.1], ShfA 8 values 0.8…3.1625,
  ShfZ 4 values π/8…7π/8; species order H, C, N, O, S, F, Cl; AEV length 1008.
- Networks: H 256-192-160-1, C 224-192-160-1, N/O 192-160-128-1,
  S/F/Cl 160-128-96-1; hidden activation code 9 = CELU(α = 0.1), output code 6
  = identity (TorchANI `neurochem._get_activation`).
- Ensemble: arithmetic mean of the 8 members; total energy = mean network
  energy + Σ SAE(Z_i). TorchANI's `ANI2x()` also exposes per-member energies.
- Size: ≈1.71 M parameters per member → ≈55 MB float32 for the ensemble,
  ≈7 MB for one member. crates.io caps a crate at 10 MB.

### Where our engine differs from TorchANI today (all must be fixed)

| Item | Ours | TorchANI ANI-2x |
|---|---|---|
| Radial cutoff | 5.2 Å | 5.1 Å |
| Radial shifts | step 0.275 | step 0.26875 |
| Angular grids | 4 ShfA × 8 θ | 8 ShfA × 4 ShfZ, ShfZ offset π/8 |
| Species order | H C N O **F S** Cl | H C N O **S F** Cl |
| Radial prefactor | 1 | 0.25 |
| Angle | `acos(cos θ)` | `acos(0.95 · cos θ)` |
| Angular loop order | η, ShfA, ζ, θs | η, ζ, ShfA, ShfZ |
| CELU α | 1.0 | 0.1 |
| Self energies | none | SAE per element |
| Ensemble | single net | mean of 8 |
| Neighbour cutoff | `AniConfig.cutoff` 5.2 | Rcr |

The analytic forces in `gradients.rs` must follow every change.

## Approaches considered

1. **Publish the converted file as a GitHub Release asset, SHA-256 pinned
   (chosen).** Convert once, attach `ani2x-8x.safetensors` to a sci-form
   release, pin its checksum in the code. Rust/WASM take a path or bytes;
   Python downloads and caches on first use, like TorchANI itself.
2. Conversion script only, no redistribution: legally cleanest, but every user
   must run a converter before ANI works.
3. Embed one member (≈7 MB) in the Python wheel: works offline, but less
   accurate than the ensemble and impossible for crates.io and npm.

The user chose the recommended path ("vamos con tu recomendación").

## Design

### 1. Converter — `scripts/ani/convert_ani2x.py`

- Pure Python standard library + NumPy; no PyTorch. Reads a local checkout or
  download of `ani-model-zoo/resources/ani-2x_8x` pinned to a commit SHA.
- Parses the `.params`, `sae_linfit.dat` and the bz2 `.nnf` layer specs;
  validates shapes against the layer spec as TorchANI does.
- Writes a safetensors file: tensors `m{k}.{El}.l{n}.weight` / `.bias`
  (float32, original precision), plus JSON metadata: format version, AEV
  constants, species order, SAE, per-layer activation and α, ensemble size,
  source repo + commit SHA, upstream licence texts, citations.
- `--members` option to emit a subset (e.g. member 0 for browsers).

### 2. Rust engine (`sci-form-qm::ani`)

- `AniModel` loaded from safetensors bytes or path: AEV constants, species
  order, SAE, ensemble of per-element nets, provenance. Rejects files without
  the required metadata. A safetensors reader shared with `sci-form-dynamics`
  moves to `sci-form-core` (qm cannot depend on dynamics).
- `AevParams` and species mapping come from the model, not from hard-coded
  defaults; `default_ani2x_params()` is replaced by the file's constants.
- AEV, network and force code fixed per the table above; `Activation::Celu`
  carries α.
- Inference: f64 arithmetic on f32-stored weights; returns total energy
  (Hartree, SAE included), forces (Hartree/Å), per-atom energies, per-member
  energies and the ensemble standard deviation (a cheap uncertainty signal),
  and a `model` provenance string.
- Official files are identified by a `model_id` in the metadata, not by file
  name (bytes from WASM have none). Two official ids, each with a pinned
  SHA-256: `ani2x-8x` (full ensemble) and `ani2x-member0` (one network,
  labelled "ANI-2x member 0 — single network, not the ensemble"). A file that
  claims an official id with another checksum is an error; any other id loads
  with `verified: false` and its own provenance string, never the "ANI-2x"
  label. *(Builder-check call.)*
- The generic path stays, through `AniModel` only: a user may load their own
  Behler–Parrinello network from a safetensors file with the same metadata
  schema; its results carry that file's provenance. The old ad-hoc binary
  format (`load_weights`/`save_weights`) and the
  `HashMap<u8, FeedForwardNet>` entry points are removed in favour of
  `AniModel`. *(Builder-check call.)*

### 3. Remove fabricated weights from public APIs

- `compute_ani_test`, the no-model facade `compute_ani(elements, positions)`
  and `make_tm_test_models` stop being public; `make_test_model` stays under
  `#[cfg(test)]`.
- The facade `compute_ani` takes a model. This changes an `Experimental`-tier
  API, documented in CHANGELOG and the migration notes; hence `3.1.0`.
- ANI-TM: no trained weights exist, so only its descriptors
  (`compute_aevs_tm`) stay public; its fake-weight energy path goes. Its
  descriptor values are frozen: ANI-TM gets its own parameter type and keeps
  its current conventions, so the ANI-2x fixes do not change its output.
  *(Builder-check call.)*

### 4. Bindings and CLI

- Python: `sci_form.ani.load_ani2x(path=None)` → model. Without a path it
  downloads the release asset into the user cache dir, verifies SHA-256 and
  reuses it afterwards; `compute_ani(elements, coords, model)`.
- WASM: `AniModel.fromBytes(Uint8Array)`; the TS guide shows fetching the asset
  (full ensemble or the one-member file).
- CLI: `sci-form ani --weights <path>`; a clear error explains how to get the
  file.

### 5. Attribution and licence notice

- `THIRD_PARTY_NOTICES.md` with both MIT texts and copyright lines.
- New docs page `docs/guide/ani2x.md`: what ANI-2x is, its domain (neutral and
  charged-agnostic organic molecules with H C N O S F Cl, ωB97X/6-31G(d)
  level), how to get the weights, citation, limitations. Linked from the
  stability matrix, Python/TS/Rust guides and the README.
- Docstrings of every ANI entry point, Python/TS/CLI help text and the result's
  `model` field name the source and licence.
- Citations: Devereux et al., *J. Chem. Theory Comput.* 2020, 16, 4192–4202
  (DOI to be verified against the ACS page before publishing); Smith, Isayev,
  Roitberg, *Chem. Sci.* 2017 (ANI-1); Gao et al., *J. Chem. Inf. Model.* 2020
  (TorchANI).

### 6. Validation

- Oracle: TorchANI 2.16.0 (PyPI, released 2026-12-04) `ANI2x()` in float64 in a throwaway venv, generating
  JSON fixtures (total energy, per-member energies, forces) for water,
  ethanol, benzene, a molecule with S/F/Cl, a tripeptide, and one geometry
  near the cutoff. The fixture generator script is committed; fixtures too.
- The fixture script first checks that TorchANI's loaded state dict equals
  the tensors in our converted file (same upstream commit), so a parity
  failure can only be an engine bug. Member-0 fixtures use TorchANI's
  per-member energy for member 0.
- Gates: |ΔE| ≤ 1e-7 Ha, max |ΔF| ≤ 1e-6 Ha/Å per component; forces also
  checked against five-point finite differences of our energy.
- Where tests get the weights: the converter is deterministic and runs from
  the pinned upstream commit into a cache under `target/ani2x/`; parity tests
  read `SCI_FORM_ANI2X_WEIGHTS` and are `#[ignore]` without it. They are
  blocking in `scripts/release-check.sh` (the project's authoritative gate),
  which downloads the upstream files and converts them. Unit tests that need
  no weights run everywhere. The weights never enter git or a package.
  *(Builder-check call.)*
- Unit tests for the converter (shape checks, round-trip of one network).

### 7. Release and stability

- Stability matrix: ANI-2x moves from Experimental to Beta once the parity
  gates pass; the `experimental-ani` feature name stays for compatibility.
- Publishing the weights asset and `3.1.0` are separate, explicit user-approved
  steps (CI publishes to production on `v*` tags).
- The assets go on a dedicated non-`v*` release, `ani2x-weights-1`, so
  creating it does not trigger the release workflow. Download URL:
  `https://github.com/jigonzalez930209/sci-form/releases/download/ani2x-weights-1/<file>`.
  Order: weights release first (checksums verified after upload), then
  `3.1.0`, whose wheels freeze that URL and SHA-256. *(Builder-check call.)*

## Left to the builder

- Exact safetensors metadata schema and Rust type names.
- Cache directory resolution in Python (`platformdirs`-style, stdlib only).
- How ensemble members share AEVs (compute once, run 8 nets).
- Performance work (batched matrix products) as long as parity holds.

## Risks

- The DOI of the ANI-2x paper is from memory until checked.
- Downloading TorchANI + PyTorch CPU (~200 MB) is needed once, only for the
  oracle fixtures, not for users.
- 55 MB is heavy for browsers; the one-member file is the browser default in
  the docs, with its lower accuracy stated.
