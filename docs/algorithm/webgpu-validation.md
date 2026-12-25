# WebGPU Validation

::: tip Status
The browser harness is **present** at `crates/wasm/examples/vite-webgpu-hybrid/`.
It builds the web WASM package with `experimental-gpu`, runs CPU/hybrid/GPU
comparisons and fills `window.__SCI_FORM_WEBGPU_REPORT__` for the Playwright
runner.
:::

<SvgDiagram src="/svg/webgpu-validation-flow.svg" alt="WebGPU validation harness" />

## Artifacts

| Artifact | Path | State |
|----------|------|-------|
| WASM WebGPU runtime | `crates/wasm/src/webgpu.rs` | Present |
| Browser benchmark harness | `crates/wasm/examples/vite-webgpu-hybrid/` | Present |
| Playwright runner | `tests/integration/test_webgpu_harness.js` | Present |
| Report comparison tool | `tests/integration/compare_webgpu_reports.js` | Present |
| Regression policy | `tests/fixtures/webgpu_regression_policy.json` | Present |

## Running the harness

```bash
npm run webgpu:benchmark:build     # web WASM + Vite production build
npm run webgpu:test                # build, preview, Playwright, write report
npm run webgpu:test -- --allow-no-webgpu --allow-skips
```

On distributions where the bundled Playwright Chromium is unsupported, set
`SCI_FORM_CHROMIUM=/usr/bin/google-chrome` (or another installed Chromium) to
use the system browser.

The harness runs the ESP grid and the EHT HOMO orbital grid on water and benzene
(`profile=smoke`; the density grid is included in the full profile). Each
operation is measured against its CPU reference and compared numerically.
Without a WebGPU adapter the CPU reference still runs and hybrid/GPU
comparisons are reported as `skip` with the CPU-fallback note.

Measured on Chrome 158 / `BrowserWebGpu` with `iterations=3`:

| Case / operation | Max abs difference | RMS difference |
|---|---|---|
| water / ESP grid | `1.13e-6` | finite |
| benzene / ESP grid | `3.35e-7` | finite |
| water / orbital grid | `1.19e-7` | finite |
| benzene / orbital grid | `2.46e-7` | finite |

All 12 comparisons passed in that run. Timings are not published as a
performance claim; use the report JSON and `webgpu:compare` to track them.

## What *is* runnable

### Comparing two reports

`npm run webgpu:compare` works today. It takes two report JSON files and checks the candidate against the baseline using `tests/fixtures/webgpu_regression_policy.json`:

```bash
npm run webgpu:compare -- \
  --baseline build/webgpu/baseline.json \
  --candidate build/webgpu/latest-report.json
```

What it checks:

- a comparison that previously passed must not regress to `fail` or `skip`
- numerical drift (`maxAbsDiff`, `rmsDiff`) must stay within the policy multipliers and floors
- GPU speedup retention against the previous baseline
- optional absolute mode-time regression checks (disabled by default in the policy)

The policy file:

```json
{
  "status": { "requirePassIfBaselinePassed": true, "failOnMissingComparison": true },
  "accuracy": { "maxAbsMultiplier": 2.0, "rmsMultiplier": 2.0, "maxAbsFloor": 1e-8, "rmsFloor": 1e-8 },
  "performance": { "minSpeedupRetention": 0.75, "enforceModeTiming": false, "maxModeSlowdownRatio": 1.35 }
}
```

Generate them with `npm run webgpu:test`; the report path defaults to `build/webgpu/latest-report.json`.

## Where the WebGPU path is actually covered

The WebGPU compute path is covered on the **Rust side**, by the GPU-vs-CPU gates in `src/gpu/`, by the timing benchmarks in `tests/regression/test_gpu_candidates.rs`, and by the hard parity gate in `tests/gpu_parity.rs`. CI only *compiles* the native GPU feature; the tests run in `scripts/release-check.sh` on the maintainer machine. On a machine without an adapter the parity tests skip unless `SCIFORM_REQUIRE_GPU=1` is set.

Concretely, the checks that exist today are:

| Check | Where | What it asserts |
|-------|-------|-----------------|
| `test_fixed_point_accumulation_matches_cpu_energy` | `crates/qm/src/gpu/mmff94_gpu.rs` | The fixed-point GPU accumulation reproduces the CPU MMFF94 energy |
| `test_tiled_cpu_matches_untiled` | `crates/qm/src/gpu/mmff94_gpu.rs` | The tiled CPU path matches the untiled one |
| `test_eri_packing_round_trip_matches_cpu` | `crates/qm/src/gpu/two_electron_gpu.rs` | The GPU ERI packing round-trips to the CPU integrals |
| `test_cpu_fallback_creation`, `test_best_available_never_panics` | `crates/qm/src/gpu/context.rs` | A missing or broken adapter falls back to CPU instead of panicking |
| `test_with_report_falls_back_to_cpu` | `crates/qm/src/gpu/mmff94_gpu.rs` | The activation report records the CPU fallback |
| `bench_*` | `tests/regression/test_gpu_candidates.rs` | Timing of the GPU candidate paths against their CPU baselines (ESP grid, orbital grid, density grid, Fock build, isosurface, sTDA, …) |
| `*_matches_cpu` | `tests/gpu_parity.rs` | Hard parity assertions on a real adapter: vector add, s-only ERI, Fock build, gamma matrix, orbital/density grids, ESP grid, EEQ and CPM |

Important caveat, stated so it is not over-read: **CI machines have no GPU**. CI only compiles the native feature; the parity assertions run on real hardware in the release gate (or on a dedicated GPU runner with `SCIFORM_REQUIRE_GPU=1`). Without an adapter they skip and therefore verify only the CPU-fallback contract.

### Measured parity (native wgpu 29, AMD Radeon 680M / RADV, 2026-11-07)

`SCIFORM_REQUIRE_GPU=1 cargo test --release --features experimental-gpu --test gpu_parity`
runs eight real-device comparisons on the maintainer machine:

| Kernel | Reference | Max abs difference | Gate |
|---|---|---|---|
| vector add | CPU f32 | 0 | 1e-5 |
| ERI, 20-atom H chain (s-only) | CPU STO-3G | 2.1e-6 a.u. | 5e-3 |
| Fock build (H₂O) | CPU G(P) | 4.9e-7 | 5e-3 |
| gamma matrix (H₂O) | CPU SCC-DFTB | 2.1e-8 | 1e-5 |
| orbital grid (H₂O HOMO) | CPU ψ(r) | 6.5e-7 | 5e-4 |
| density grid (H₂O) | CPU ρ(r) | 4.2e-4 | 1e-3 |
| ESP grid (H₂O) | CPU point-charge ESP | 1.7e-6 Ha/e | 1e-4 |
| EEQ charges (benzene) | CPU EEQ2019 | 6.5e-4 e | 1e-3 |
| CPM charges (2-site) | CPU CPM | 3.5e-7 e | 1e-5 |
| HTST temperature sweep (320 points) | CPU Eyring/Arrhenius | 6.0e-6 relative | 1e-4 |
| periodic Bloch H(k)/S(k) (80 k-points) | CPU Bloch sum | 5.8e-8 | 1e-4 |
| EDL scan (40 biases, GCS) | CPU Gouy-Chapman-Stern | 1.1e-7 relative | 1e-3 |
| EDL profiles (40 biases, 64 points) | CPU profiles | 2.0e-6 relative | 1e-3 |

Two candidate kernels are deliberately **not** in the parity gate because they are
different models, not implementations of the same one:

- `d4_dispersion_gpu` uses a screened C6/C8 pair model instead of the production
  D4 reference-weighting engine; on benzene the two-body energies differ by
  ~1.5e-2 Hartree.
- `alpb_born_gpu` uses a simplified descreening integral and omits the OBC offset
  and adaptive cap; on benzene the Born radii differ by up to ~8 Å.

They remain available as GPU candidates and now say so in their module docs; the CPU
implementations are the reference for production numbers.

The HTST sweep (`crates/dynamics/src/kinetics/gpu.rs`), the periodic Bloch assembly
(`crates/qm/src/periodic_linear/gpu.rs`) and the EDL scan/profiles
(`crates/qm/src/edl/gpu.rs`) are real WGSL kernels. Chart packing remains CPU by design:
it is a memory-bound copy, and a GPU round-trip would be slower.

The ERI kernel is **s-only**. It rejects p/d/f bases before dispatch instead of
returning silently wrong integrals, and callers keep the CPU path.

## The WASM WebGPU layer that the harness used to exercise

The WASM package does expose a WebGPU runtime (`crates/wasm/src/webgpu.rs`):

- `init_webgpu()` — async initialisation, returns a JSON status string
- `webgpu_status()` — current runtime status as a JSON string
- `WasmExecutionMode` — `auto` | `cpu` | `gpu` | `hybrid`, parsed by `parse_execution_mode`

The status shape is stable:

```json
{"initialized":true,"backend":"BrowserWebGpu","gpu_available":true,
 "max_storage_buffer_size":134217728,"max_workgroup_size_x":256,
 "max_workgroup_size_y":256,"max_workgroup_invocations":256,"error":null}
```

Before initialisation, or after a failed initialisation, the fallback is:

```json
{"initialized":false,"backend":"CPU-fallback","gpu_available":false,"error":null}
```

`gpu_available` describes the **current runtime**, not the hardware: it is
false until `init_webgpu()` succeeds. A failed initialisation stores its error,
so a later synchronous `webgpu_status()` returns the same `error` string; a
retry can re-probe. In Node (no `navigator.gpu`) `init_webgpu()` returns the
fallback with `"error":"WebGPU is unavailable: navigator.gpu is missing in this
JavaScript environment"` instead of aborting the WASM instance. The export is
WASM-only: Python and the Rust root API do not expose `webgpu_status`; native
callers probe with `GpuContext::try_create`.

The accelerated surfaces that accept an `execution_mode` argument are:

| Export | Module |
|--------|--------|
| `compute_esp_grid_accelerated`, `compute_esp_grid_accelerated_typed` | `crates/wasm/src/esp.rs` |
| `eht_orbital_grid_accelerated`, `eht_orbital_grid_accelerated_typed` | `crates/wasm/src/eht.rs` |
| `eht_density_grid_accelerated`, `eht_density_grid_accelerated_typed` | `crates/wasm/src/eht.rs` |
| `compute_orbital_mesh_accelerated` | `crates/wasm/src/mesh.rs` |

To build a WASM package with the WebGPU runtime compiled in:

```bash
cd crates/wasm
./build.sh --web-only --web-features "parallel experimental-gpu"
```

The CI `wasm` job builds exactly this configuration (`WASM_WEB_FEATURES: parallel experimental-gpu …`) and verifies the resulting Node.js package, but it does not execute the accelerated paths in a browser.

## Report contract

The report contains `webgpu` (`initialized`, `error`, `status`), a `summary`
(`passed`, `completed`, `skipped`, `failed`) and one entry per case. Each case
has `operations`, and each operation has `comparisons` with `status`
(`pass` / `fail` / `skip`), `backend`, `cpuMeanMs`, `modeMeanMs`,
`speedupVsCpu`, `maxAbsDiff`, `rmsDiff` and `note`. The harness writes the
report to `window.__SCI_FORM_WEBGPU_REPORT__`; the Playwright runner stores it
and `webgpu:compare` checks it against the regression policy.

The WASM ESP GPU path uses the same `DEFAULT_ESP_MIN_DISTANCE` clamp as the CPU
reference and the WGSL shader; the harness caught and fixed a missing uniform
that previously left the nuclear singularity unclamped (max abs difference
`2.65` before the fix).
