# Release checklist `3.1.0` — ANI-2x with trained weights

**Status: candidate.** 3.1.0 replaces ANI's internal test weights with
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
- [ ] `scripts/release-check.sh`, including the new step "ANI-2x weights + TorchANI parity": ALL CHECKS PASSED.
- [ ] `ani2x-weights-1` release created with both files; re-downloaded and SHA-256 verified.
- [ ] `v3.1.0` tagged; crates.io, PyPI and npm published and smoke-tested.
