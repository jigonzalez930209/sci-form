# Release checklist `3.0.0` — Stage 4

**Status: released 2026-12-06; patch `3.0.1` released the same day (see the end of this file).** The `v3.0.0` tag, all eight crates.io
packages, the Python wheel and the npm package are live. This checklist
freezes the `v3.0` scope: the modular workspace, the analytic xTB gradient
engine, standard chemical IO, external-weight MLIP loading and the lightweight
WASM package. It follows the 2.3 policy: the V2 research gaps remain explicitly
alpha and are **not** promoted by this release.

## Frozen scope

| Workstream | Delivered surface | Evidence |
|---|---|---|
| A — workspace | `sci-form-core`, `-ff`, `-conformer`, `-qm`, `-spectroscopy`, `-dynamics` and the `sci-form` facade; `xtalforge-core 1.14.2` adapter | facade parity test; compile-time gate **42.9 %** (`≥ 40 %`); per-crate checks |
| B — xTB gradients | one-SCC analytic GFN1/GFN2 gradients, analytic D4 two-body/ATM, analytic γ/AES/STO derivatives | five-point `≤ 1e-8 eV/Å`; `tblite` energy-derivative parity **`1.44e-7 eV/Å`** worst; net force/torque `< 1e-10`; N=50 speedup **`10.6–10.8×`** |
| C — IO and MLIP | SDF/MOL V2000+V3000, PDB, mmCIF, extended XYZ, QCSchema; SHA-256 external-weight `.safetensors` | round-trip, malformed-input and official QCSchema schema tests; no embedded weights |
| D — WASM | typed-array hot paths, npm `sci-form-conformer` **139 KB Brotli** (`< 500 KB`), COOP/COEP parallelism with fallback | typed/JSON parity; Node fallback; real Chromium COOP/COEP test; size gate |

## Release decisions

- `experimental-ani` is included in the published Python and WASM feature
  sets: the API documentation and integration tests already expose
  `compute_ani`/`compute_aevs_tm`.
- `beta-mbh` is forwarded from the facade to `sci-form-dynamics`; the CLI
  all-feature build and GSM+MBH+HTST gate require it.
- `mlip-safetensors`/`mlip-onnx` remain native Rust-only features; the
  feature-parity check records that explicitly.
- The six V2 scientific gaps from `release-checklist-2.3.md` remain open and
  alpha. No V2 candidate is promoted by `3.0.0`.

## Gate checks

- [x] Version `3.0.0` in `Cargo.toml`, CLI, Python, WASM, `pyproject.toml`,
      the Python shim and `package.json`.
- [x] `CHANGELOG.md` has a `v3.0.0 - Stage 4` section with the final parity
      and speed numbers.
- [x] CI/release feature lists agree; `scripts/check_feature_parity.py`
      passes.
- [x] `cargo fmt --all --check` and full-feature `clippy -D warnings` pass.
- [x] Full Rust workspace with every experimental feature: 72 suites,
      **2475 passed, 0 failed, 83 ignored**.
- [x] Doctests with every experimental feature: 14 passed.
- [x] Python wheel with the published feature set: **254 passed, 1 skipped**.
- [x] CLI guide with every command compiled in: **83 passed**.
- [x] Parity gates: `tblite_gradient_parity` `1.443e-7 eV/Å`;
      `xtb_gradient_speed` `10.78×`, `max|Δg| 3.528e-7 eV/Å`.
- [x] Documentation site builds.
- [x] WASM node feature check; typed/JSON parity and browser fallback are
      covered by the release gate.
- [x] `scripts/release-check.sh` passed and wrote `.release-check.ok` for
      commit `7b00803`. This included CLI packaging, the published WASM build
      and Node tests, the Python wheel pytest, the cross-language check and the
      documentation build.
- [x] Tag `v3.0.0` and publish after the local gate stamp.

## Published artifacts

- GitHub Release: <https://github.com/jigonzalez930209/sci-form/releases/tag/v3.0.0>
- crates.io: `sci-form`, `sci-form-core`, `sci-form-ff`,
  `sci-form-conformer`, `sci-form-qm`, `sci-form-dynamics`,
  `sci-form-spectroscopy` and `sci-form-cli` at `3.0.0`.
- PyPI: `sci-form-rs 3.0.0`.
- npm: `sci-form-wasm 3.0.0`.
- Documentation: <https://jigonzalez930209.github.io/sci-form/>

The six subcrates are published before the facade in dependency order;
`release.yml` now does this automatically.

## Release commands

```bash
# Full local publication gate (CLI packages, Python wheel, WASM, docs)
scripts/release-check.sh

# Only after .release-check.ok matches HEAD:
scripts/release.sh 3.0.0
```

## Known limitations and boundaries

- `tblite`'s native gradient API is not thermodynamically consistent with its
  own energy (`~9e-4 eV/Å` on the fixtures); the parity oracle is the
  five-point energy derivative.
- The V2 gaps (hybrid DFT/RI-MP2/QM-MM electrostatic embedding/EPR
  anisotropy/coupled Raman/XPS/RISM/pKa) remain alpha and are unchanged.
- HF-3c and the legacy PM3 NDDO fallback keep numerical gradients; PM3 uses
  the stationary-density form.
- The workspace DAG deviates from the literal blueprint where the blueprint
  would create cycles; the authoritative graph and justification are in
  [`workspace-dag.md`](./workspace-dag.md).
- Published binaries are built by the release workflow from the tagged
  commit; the local gate verifies the CLI package, wheel and npm package
  before the tag is created.

## Patch `3.0.1`

Post-release review of `3.0.0` against the maturity roadmap.

- [x] `experimental-ani` gate in `sci-form-qm` and `sci-form-dynamics`;
      facade forwards to both.
- [x] `compute_xtb_gradient_charged` input validation, with a regression test
      that fails without the fix.
- [x] npm package renamed to `sci-form-conformer` and published by
      `release.yml` (`publish-npm-conformer`).
- [x] `sciforma` shim published by `release.yml` (`publish-python-shim`);
      install docs and release notes use `sci-form-rs`.
- [x] 3.0 migration guide and Stage 3 changes in `CHANGELOG.md`.
- [x] `scripts/release-check.sh` passed for `5b6288f` (73 test binaries,
      doctests, CLI, Python wheel, WASM, cross-language, docs).
- [x] Tag `v3.0.1` pushed and `main` fast-forwarded to the 3.0 line.
- [x] Published 2026-12-06: the eight crates at `3.0.1`, PyPI `sci-form-rs`
      and `sciforma` `3.0.1`, npm `sci-form-wasm` and `sci-form-conformer`
      `3.0.1`, GitHub Release, documentation (deployed by the tag's release
      run, which the `github-pages` environment allows for `v*` tags).
- [x] First CI run on `main` with the workspace matrix exposed two
      wall-clock assertions in `sci-form-qm` unit tests (k-mesh assembly,
      EDL scan) that failed under rayon-pool contention; they now check
      results only. Test-only change, no republish.
- [x] The compile-time gate is machine-dependent: `43 %` on the release
      machine, `34 %` on the 4-vCPU GitHub runner (the conformer's
      `wide → simba → nalgebra` critical path is serial). CI now reports it as
      a warning; the blocking `≥ 40 %` gate runs in `scripts/release-check.sh`.

Accepted, unchanged: ANI keeps its internal test weights behind
`experimental-ani` (the published Python and WASM builds include it, as in
3.0.0); removing them is deferred until trained external weights replace them.
