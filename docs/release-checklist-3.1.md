# Release checklist `3.1.0` — ANI-2x with trained weights

**Status: released 2026-12-06.** The `v3.1.0` tag, the crates.io packages, the Python wheels and the npm packages are live; the weights are on the `ani2x-weights-1` release. 3.1.0 replaces ANI's internal test weights with
TorchANI's trained ANI-2x network (Devereux *et al.*, *J. Chem. Theory
Comput.* 2020, 16, 4192; weights from `aiqm/ani-model-zoo` at commit
`3a3368bb1b6d3ae707235f7f1dedcbb7b8b8cbc2`, MIT licence). Nothing outside
ANI changes. The design is in
`docs/superpowers/specs/2026-12-06-ani2x-trained-weights-design.md`.

## Frozen scope

| Item | Delivered surface | Evidence |
|---|---|---|
| Weights | `ani2x-8x.safetensors` (54,865,800 B) and `ani2x-member0.safetensors`, converted unmodified by `scripts/ani/convert_ani2x.py`, published on the `ani2x-weights-1` release, not bundled | SHA-256 pinned in `ani::official`; the gate rebuilds both from upstream and checks they are byte-identical |
| Engine | TorchANI-exact AEVs, CELU(0.1) networks, 8-member ensemble, self energies, analytic forces | `tests/ani2x_parity.rs`: max \|ΔE\| **3.4e-13 Ha**, max \|ΔF\| **1.5e-9 Ha/Å** against TorchANI 2.16 `ANI2x()` on 7 molecules (gates 1e-7 / 1e-6) |
| Bindings | Rust `compute_ani(e, x, &AniModel)`; Python `AniModel`, `sci_form.ani.load_ani2x`; WASM `AniModel.fromBytes`; CLI `ani --weights` | Python download tests (cache, tampered file, interrupted download); WASM and CLI guide tests |
| Attribution | `THIRD_PARTY_NOTICES.md`, `docs/guide/ani2x.md`, the `model` field of every result, metadata of the files | docs build; stale "test weights" grep is empty |

## Breaking changes (ANI only)

- `compute_ani` takes a model in Rust, Python and the CLI; WASM's free
  `compute_ani` is replaced by the `AniModel` class.
- Removed: `compute_ani_with_models`, `ani::{api, weights, aev, gradients}`,
  `default_ani2x_params`, `make_tm_test_models`, `AniTmResult`,
  `AniConfig::cutoff`.
- See `docs/guide/migration-3.0.md#ani-3-1`.

## Gate checks

- [x] Version `3.1.0` in every manifest, `Cargo.lock` and the README status line.
- [x] `CHANGELOG.md` has a `v3.1.0` section with the breaking change and the parity numbers.
- [x] `scripts/release-check.sh`, including the new step "ANI-2x weights + TorchANI parity": ALL CHECKS PASSED for `39a8183`.
- [x] `ani2x-weights-1` release created with both files; re-downloaded and SHA-256 verified.
- [x] `v3.1.0` tagged; every job of the Release workflow succeeded (crates.io, PyPI, npm, GitHub Release, docs).
- [x] Smoke test from the registries with the official weights: `sci-form-rs` 3.1.0 (PyPI) and
      `sci-form-wasm` 3.1.0 (npm) both give water −76.38823117448054 Ha, `verified = true`;
      Fe is rejected with the supported-element list; crates.io shows 3.1.0 for every crate.

## Known follow-ups (from the final review, not blocking)

- Non-physical constants in a custom file (ζ ≤ 0, η < 0) give inf/NaN instead of an error.
- The safetensors header length is cast with `as usize` (truncates on wasm32).
- The unverified-label rename only matches the spelling "ani-2x".
- `load_ani2x` downloads have no timeout and concurrent downloads share one `.part` file.
- Stale ANI text in a `crates/qm/Cargo.toml` comment, `.github/copilot-instructions.md` and two audit docs.
- WASM `AniModel` lacks `species`/`ensembleSize`; CHANGELOG omits that `Activation` lost `Eq`.
