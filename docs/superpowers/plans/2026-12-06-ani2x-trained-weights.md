# ANI-2x Trained Weights Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace ANI's fabricated test weights with TorchANI's trained ANI-2x ensemble (converted, SHA-pinned, attributed) at TorchANI parity, and release `3.1.0`.

**Architecture:** A torch-free converter turns `aiqm/ani-model-zoo` files into one safetensors file with JSON metadata. `sci-form-qm::ani::AniModel` loads it (constants, species, SAE, 8 nets) and the AEV/NN/force code follows TorchANI conventions exactly. Bindings take a model object; Python downloads the pinned release asset.

**Tech Stack:** Rust (nalgebra, serde_json, sha2), Python stdlib + NumPy (converter), TorchANI 2.16.0 + PyTorch CPU (oracle only, throwaway venv), PyO3, wasm-bindgen.

**Spec:** `docs/superpowers/specs/2026-12-06-ani2x-trained-weights-design.md`

## Global Constraints

- Upstream: `aiqm/ani-model-zoo`, `resources/ani-2x_8x/`, pinned to one commit SHA recorded in the converter and the file metadata.
- Constants: Rcr 5.1, Rca 3.5, EtaR [19.7], ShfR 0.8 + 0.26875·k (k=0..15), EtaA [12.5], Zeta [14.1], ShfA 0.8 + 0.3375·k (k=0..7), ShfZ π/8 + k·π/4 (k=0..3) — always read from the upstream `.params`, never hard-coded in Rust.
- Species order H, C, N, O, S, F, Cl. Radial term `0.25·exp(-EtaR(r-ShfR)²)·fc`. Angle `acos(0.95·cosθ)`. Angular term `2·((1+cos(θ-ShfZ))/2)^Zeta·exp(-EtaA((rij+rik)/2-ShfA)²)·fc(rij)·fc(rik)`. Flatten order radial (EtaR, ShfR); angular (EtaA, Zeta, ShfA, ShfZ). Species-pair index = row-major upper triangle.
- Hidden activation CELU(α=0.1); output identity. Energy = mean over members of Σ_i net_Z(AEV_i) + Σ_i SAE(Z_i), Hartree; forces Hartree/Å.
- Weights stored float32, arithmetic in f64.
- Official `model_id`s: `ani2x-8x`, `ani2x-member0`; label for member0: "ANI-2x member 0 — single network, not the ensemble".
- Release host: GitHub release `ani2x-weights-1`; URL `https://github.com/jigonzalez930209/sci-form/releases/download/ani2x-weights-1/<file>`; files `ani2x-8x.safetensors`, `ani2x-member0.safetensors`.
- Parity gates: |ΔE| ≤ 1e-7 Ha; max |ΔF| ≤ 1e-6 Ha/Å per component.
- Feature flag name stays `experimental-ani`; stability tier becomes Beta.
- No weights in git or any package. Heavy cargo runs via `scripts/cargo-guard.sh … --profile numeric`.
- Every publish step (weights release, `v3.1.0` tag) happens only after the full gate passes; `v*` tags deploy to production.

## Review Focus

1. Element outside the model's species (e.g. Fe, Na) → typed error naming the element and the supported list; no panic, no zero energy. (Task 5)
2. Atom with no neighbours within Rcr (isolated atom, distant fragments) → finite energy = SAE + network on a zero AEV, zero force on it. (Task 5)
3. Truncated, corrupt or tampered weights file → error; a file whose metadata claims an official `model_id` with another SHA-256 → error. (Task 4)
4. Interrupted or corrupt Python download → checksum mismatch, partial file deleted, clear error; never reused from cache. (Task 7)
5. Two coincident atoms (r = 0) → validation error, not NaN from the angle term. (Task 5)

---

### Task 1: Shared safetensors reader in `sci-form-core`

**Files:**
- Create: `crates/core/src/safetensors.rs`
- Modify: `crates/core/src/lib.rs`, `crates/core/Cargo.toml`, `crates/dynamics/src/mlip_safetensors.rs`, `crates/dynamics/Cargo.toml`, `Cargo.toml` (feature wiring)

**Interfaces:**
- Produces: `pub struct SafeTensors { pub tensors: BTreeMap<String, Tensor>, pub metadata: BTreeMap<String, String> }`, `pub struct Tensor { pub shape: Vec<usize>, pub data: Vec<f64> }`, `pub fn parse(bytes: &[u8]) -> Result<SafeTensors, SciFormError>`; behind core feature `sha256 = ["dep:sha2"]`: `pub fn sha256_hex(bytes: &[u8]) -> String`.
- Wiring: core `mlip-safetensors` and `experimental-ani` enable `sha256`; dynamics `mlip-safetensors` = `["sci-form-core/sha256"]` and drops its own `sha2`; facade unchanged except it keeps forwarding.

- [ ] **Step 1:** Move the dynamics parser and its tests into `crates/core/src/safetensors.rs`; extend it to return `__metadata__` (string→string map) instead of skipping it. Add test `parse_returns_metadata` (hand-built buffer with `{"__metadata__":{"k":"v"},"t":{"dtype":"F32","shape":[2],"data_offsets":[0,8]}}` → metadata["k"]=="v", t.data==[1.0,2.0]).
- [ ] **Step 2:** Make `mlip_safetensors.rs` call `sci_form_core::safetensors::{parse, sha256_hex}`; delete its private copies.
- [ ] **Step 3:** Run `scripts/cargo-guard.sh test --profile numeric -p sci-form-core --lib safetensors` and `-p sci-form-dynamics --features mlip-safetensors --lib mlip_safetensors`, plus `cargo test --features mlip-safetensors --test mlip_external_weights`. Expected: all pass.
- [ ] **Step 4:** Commit `refactor(core): share the safetensors reader`.

### Task 2: Converter `scripts/ani/convert_ani2x.py`

**Files:**
- Create: `scripts/ani/convert_ani2x.py`, `scripts/ani/test_convert_ani2x.py`, `scripts/ani/fetch_upstream.sh`

**Interfaces:**
- Produces CLI: `python3 scripts/ani/convert_ani2x.py --upstream <dir ani-2x_8x> --out <file> [--members 0,1,...] [--model-id ani2x-8x|ani2x-member0]`.
- File layout: tensors `m{k}.{El}.l{n}.weight` (shape [out,in]) and `.bias`, float32; `__metadata__` has one key `sci_form_ani` whose value is JSON with keys `format_version` (1), `model_id`, `label`, `species` (symbols, order), `atomic_numbers`, `aev` {`Rcr`,`Rca`,`EtaR`,`ShfR`,`EtaA`,`Zeta`,`ShfA`,`ShfZ`}, `sae` {symbol: Hartree}, `members` (list of indices), `layers` {symbol: [{`in`,`out`,`activation`:"celu"|"identity",`alpha`}]}, `source` {`repo`,`commit`,`path`}, `licenses` (both MIT texts verbatim), `citations` (strings), `energy_unit` "hartree".
- `fetch_upstream.sh <commit> <dest>` downloads `ani-2x_8x.info`, the `.params`, `sae_linfit.dat` and `train0..7/networks/ANN-*.{nnf,wparam,bparam}` via raw GitHub URLs into `<dest>` (skip if present).

- [ ] **Step 1:** Write tests: `test_parse_params` (the 592-byte `.params` text → the Global Constraints values), `test_parse_sae` (→ 7 entries, H = -0.5978583943827134), `test_parse_nnf_layer_block` (one layer block copied from a real decompressed `ANN-H.nnf` → blocksize, nodes, activation, weights/biases file names and sizes), `test_output_is_deterministic` (convert a 1-member synthetic zoo twice → identical bytes).
- [ ] **Step 2:** Run `python3 -I -m pytest scripts/ani/test_convert_ani2x.py -q`. Expected: FAIL (module missing).
- [ ] **Step 3:** Implement. Map activation code 9 → celu/α 0.1, 6 → identity, anything else → error. Validate `in*out == wsize`, `out == bsize` like TorchANI. Deterministic output: sorted tensor names, `json.dumps(sort_keys=True, separators=(",",":"))`, fixed alignment.
- [ ] **Step 4:** Tests pass; run the real conversion from the pinned commit for `ani2x-8x` and `ani2x-member0` into `target/ani2x/`; record both SHA-256s.
- [ ] **Step 5:** Commit `feat(ani): torch-free ANI-2x converter`.

### Task 3: TorchANI oracle fixtures

**Files:**
- Create: `scripts/ani/make_parity_fixtures.py`, `tests/fixtures/ani2x_parity.json`

**Interfaces:**
- Fixture JSON: `{"torchani_version", "upstream_commit", "molecules": [{"name","elements":[Z],"positions":[[x,y,z]],"energy","member_energies":[8],"forces":[[...]]}]}` (Hartree, Hartree/Å, float64).

- [ ] **Step 1:** In a throwaway uv venv under the scratchpad (`torch` CPU, `torchani==2.16.0`), the script loads `torchani.models.ANI2x(periodic_table_index=True).double()`, first asserts every tensor of its state dict equals the converted `ani2x-8x.safetensors` tensors (float32 → float64 exact) and that its AEV constants equal the file's, then writes energies, per-member energies (`model.members_energies`) and forces (autograd) for: water, ethanol, benzene, 2-chloro-4-fluorothiophene (S, F, Cl), Ala-Ala-Ala tripeptide, a water dimer at O–O 5.0 Å (pairs near Rcr), a single isolated H atom.
- [ ] **Step 2:** Run it; commit the script and fixture `test(ani): TorchANI 2.16 parity fixtures`.

### Task 4: `AniModel` loading and official checksums

**Files:**
- Create: `crates/qm/src/ani/model.rs`
- Modify: `crates/qm/src/ani/mod.rs`, `crates/qm/Cargo.toml` (`experimental-ani = ["sci-form-core/experimental-ani"]`)

**Interfaces:**
- Produces: `pub struct AevConstants { pub rcr: f64, pub rca: f64, pub eta_r: Vec<f64>, pub shf_r: Vec<f64>, pub eta_a: Vec<f64>, pub zeta: Vec<f64>, pub shf_a: Vec<f64>, pub shf_z: Vec<f64> }` with `radial_len()`, `angular_len()`, `aev_len(n_species)`; `pub struct AniModel` with `from_bytes(&[u8]) -> Result<Self, String>`, `from_path(&Path) -> Result<Self, String>`, `model_id(&self) -> &str`, `label(&self) -> &str`, `verified(&self) -> bool`, `species(&self) -> &[u8]`, `ensemble_size(&self) -> usize`, `aev(&self) -> &AevConstants`, `self_energy(&self, z: u8) -> Option<f64>`, `members(&self) -> &[HashMap<u8, FeedForwardNet>]`; `pub mod official { pub const ANI2X_8X_SHA256: &str; pub const ANI2X_MEMBER0_SHA256: &str; pub const WEIGHTS_RELEASE: &str = "https://github.com/jigonzalez930209/sci-form/releases/download/ani2x-weights-1/"; }`.
- `Activation::Celu` becomes `Activation::Celu { alpha: f64 }` (nn.rs); `apply_activation`/derivative use it.

- [ ] **Step 1:** Tests in `model.rs`: `loads_synthetic_one_member_file` (file written by a test helper with the Task 2 schema), `rejects_missing_metadata`, `rejects_truncated_file`, `rejects_layer_shape_mismatch`, `official_id_with_wrong_sha_is_error`, `unknown_id_loads_unverified` (verified()==false, label is the file's own and never contains "ANI-2x" unless id is official).
- [ ] **Step 2:** Run `scripts/cargo-guard.sh test --profile numeric -p sci-form-qm --features experimental-ani --lib ani::model` → FAIL.
- [ ] **Step 3:** Implement on `sci_form_core::safetensors`. Fill the two SHA constants with Task 2's values.
- [ ] **Step 4:** Tests pass; commit `feat(ani): load ANI models from safetensors`.

### Task 5: TorchANI-exact engine, ensemble and forces

**Files:**
- Modify: `crates/qm/src/ani/aev.rs`, `crates/qm/src/ani/gradients.rs`, `crates/qm/src/ani/nn.rs`, `crates/qm/src/ani/api.rs`, `crates/qm/src/ani/aev_params.rs` (keep only what ANI-TM uses), `crates/qm/src/ani/ani_tm.rs`
- Test: `tests/ani2x_parity.rs` (facade, `required-features = ["experimental-ani"]` in `Cargo.toml`)

**Interfaces:**
- Consumes: Task 4 `AniModel`, `AevConstants`.
- Produces: `pub struct AniConfig { pub compute_forces: bool, pub output_aevs: bool }` (default true, false); `pub struct AniResult { pub energy: f64, pub forces: Vec<[f64;3]>, pub species: Vec<u8>, pub atomic_energies: Vec<f64>, pub member_energies: Vec<f64>, pub energy_std: f64, pub model: String, pub verified: bool, pub aevs: Option<Vec<Vec<f64>>> }`; `AniModel::compute(&self, elements: &[u8], positions: &[[f64;3]], config: &AniConfig) -> Result<AniResult, String>`. `atomic_energies` = ensemble-mean network energy + SAE per atom. `model` = the model's label plus " (TorchANI ani-model-zoo, MIT)" for official ids.
- ANI-TM: `AevParams`, `default_ani_tm_params`, `compute_aevs_tm[_checked]` keep current behaviour and values; `make_tm_test_models` deleted.

- [ ] **Step 1:** Tests: `parity_with_torchani` (reads `SCI_FORM_ANI2X_WEIGHTS` = path to `ani2x-8x.safetensors`; if unset prints `skipped: SCI_FORM_ANI2X_WEIGHTS not set` and returns; checks every fixture molecule to the Global gates, and member energies to 1e-7); `member0_matches_member_energy` (env `SCI_FORM_ANI2X_MEMBER0`, fixture member 0); in-crate unit tests with a synthetic model: `forces_match_five_point_fd` (≤ 1e-6), `unsupported_element_is_error` (Fe → message contains "Fe" or "Z=26" and the supported list), `isolated_atom_energy_is_sae_plus_net`, `coincident_atoms_are_rejected`, `ani_tm_descriptors_unchanged` (golden values of the current `compute_aevs_tm` for water captured before editing).
- [ ] **Step 2:** Capture the ANI-TM golden values first; run parity test with the env set → FAIL.
- [ ] **Step 3:** Rewrite AEV and gradients to the Global Constraints formulas, driven by `AevConstants` and the model's species order; neighbour list cutoff = `rcr`; compute AEVs once per geometry and run every member; ensemble mean and std. Reject r < 1e-8 pairs with a validation error.
- [ ] **Step 4:** `SCI_FORM_ANI2X_WEIGHTS=target/ani2x/ani2x-8x.safetensors SCI_FORM_ANI2X_MEMBER0=target/ani2x/ani2x-member0.safetensors scripts/cargo-guard.sh test --profile numeric --features experimental-ani --test ani2x_parity` and the qm lib tests → PASS.
- [ ] **Step 5:** Commit `feat(ani): TorchANI-exact ANI-2x engine with ensemble and forces`.

### Task 6: Remove fabricated weights; facade and CLI

**Files:**
- Modify: `crates/qm/src/ani/api.rs`, `crates/qm/src/ani/weights.rs` (delete file; move `make_test_model` to `nn.rs` under `#[cfg(test)]`), `src/lib.rs` (≈ lines 4025-4066), `crates/cli/src/calc_cmds.rs` (`cmd_ani`), `crates/cli/src/main.rs`, `crates/cli/src/args.rs` or wherever `Commands::Ani` is defined, `crates/cli/tests/guide.rs` if it lists `ani`

**Interfaces:**
- Produces: facade `pub fn compute_ani(elements: &[u8], positions: &[[f64;3]], model: &ani::AniModel) -> Result<ani::AniResult, SciFormError>` (validates geometry + atomic numbers; forces on). Removed: `compute_ani_test`, `compute_ani_with_models`, `ani::compute_ani(…, &HashMap)`, `compute_ani_batch` (re-add as `AniModel::compute_batch` only if a test needs it — none does), `weights::{load_weights, save_weights}`.
- CLI: `sci-form ani --weights <path> <elements> <coords>`; env `SCI_FORM_ANI2X_WEIGHTS` as fallback; missing file → exit 2 with the download URL and the citation line.

- [ ] **Step 1:** Grep proves no public item returns energies from `make_test_model`: `grep -rn make_test_model crates src` lists only `#[cfg(test)]` code.
- [ ] **Step 2:** CLI test in the guide suite: `ani` without weights exits non-zero and prints `ani2x-weights-1`.
- [ ] **Step 3:** `cargo clippy --workspace --all-targets --features "$(python3 scripts/_features.py RUST_EXPERIMENTAL_FEATURES)" -- -D warnings` clean; CLI guide test passes.
- [ ] **Step 4:** Commit `feat(ani)!: compute_ani takes a trained model; remove test weights`.

### Task 7: Python binding and `sci_form.ani`

**Files:**
- Modify: `crates/python/src/hf_ani_esp.rs`, `crates/python/src/lib.rs` (`__all__`), `crates/python/tests/test_bindings.py`, `tests/integration/test_python_integration.py`
- Create: `crates/python/python/sci_form/ani.py`, `crates/python/tests/test_ani_download.py`

**Interfaces:**
- Rust pyclass `AniModel` with `@staticmethod from_bytes(data: bytes)`, `@staticmethod from_path(path: str)`, properties `model_id`, `label`, `verified`, `ensemble_size`, `species`; `compute_ani(elements: list[int], coords: list[float] | ndarray, model: AniModel) -> AniResult` (fields of Task 5 `AniResult`, without `aevs`).
- `sci_form.ani.load_ani2x(path: str | None = None, *, member0: bool = False, cache_dir: str | None = None) -> AniModel`: no path → cache dir (`$SCI_FORM_CACHE` or `$XDG_CACHE_HOME/sci-form` or `~/.cache/sci-form`, Windows `%LOCALAPPDATA%\sci-form`); download `WEIGHTS_RELEASE + file` with `urllib.request` to a `.part` file, verify SHA-256 (constants mirrored from Rust, exposed by the binding as `sci_form.ANI2X_8X_SHA256` etc. so there is one source), rename; on mismatch delete and raise `RuntimeError` naming expected/actual SHA. Prints nothing; docstring carries the attribution.

- [ ] **Step 1:** Tests: `test_cache_hit_skips_download` (monkeypatched `urlopen` never called when a valid file is cached), `test_bad_checksum_deletes_partial` (fake download bytes → RuntimeError, no file left), `test_compute_ani_requires_model` (calling with two args → TypeError); integration test uses `SCI_FORM_ANI2X_WEIGHTS` and skips when unset, checking water energy against the fixture to 1e-7.
- [ ] **Step 2:** Implement; `maturin develop`-style build per `scripts/release-check.sh` python step; tests pass.
- [ ] **Step 3:** Commit `feat(python): AniModel and sci_form.ani.load_ani2x`.

### Task 8: WASM binding

**Files:**
- Modify: `crates/wasm/src/electronic.rs`, `tests/integration/test_wasm_integration.js` (≈ lines 3254-3275), `docs/guide/typescript.md`

**Interfaces:**
- `#[wasm_bindgen] pub struct AniModel` with `#[wasm_bindgen(js_name = fromBytes)] pub fn from_bytes(bytes: &[u8]) -> Result<AniModel, JsValue>`, getters `modelId`, `label`, `verified`, and `compute(&self, elements_json: &str, coords_flat_json: &str) -> String` (JSON of `AniResult`, or `{"error":…}`). The free function `compute_ani` is removed.

- [ ] **Step 1:** Integration test: if `SCI_FORM_ANI2X_WEIGHTS` is set, load bytes with `fs`, compute water, compare to fixture (1e-7); always check `AniModel.fromBytes(new Uint8Array([1,2,3]))` throws.
- [ ] **Step 2:** Implement; `node tests/integration/test_wasm_integration.js` passes on the node build.
- [ ] **Step 3:** Commit `feat(wasm): AniModel.fromBytes`.

### Task 9: Attribution, docs, stability

**Files:**
- Create: `THIRD_PARTY_NOTICES.md`, `docs/guide/ani2x.md`
- Modify: `README.md`, `docs/.vitepress/config.mts`, `docs/guide/stability-matrix.md`, `crates/core/src/experimental_status.rs`, `src/lib.rs` crate docs table, `docs/algorithm/machine-learning-potentials.md`, `docs/api/{rust,python,typescript,complete-supported-reference}.md`, `docs/guide/{python,rust,typescript,cli}.md`, `docs/guide/migration-3.0.md` (new "3.0 → 3.1" section), `CHANGELOG.md` (`v3.1.0`)

- [ ] **Step 1:** Verify the ANI-2x citation (authors, *J. Chem. Theory Comput.* 2020, 16, 4192–4202, DOI) against a primary source; also TorchANI (Gao et al., *JCIM* 2020) and ANI-1 (Smith et al., *Chem. Sci.* 2017).
- [ ] **Step 2:** Write the notices (both MIT texts + copyright lines), the guide page (what, domain: H C N O S F Cl neutral organic molecules at ωB97X/6-31G(d), not for metals/charged/open-shell/periodic; how to get weights per surface; ensemble vs member0; citation), and update every listed page. Stability matrix: ANI-2x Beta, oracle TorchANI 2.16 parity; ANI-TM stays Experimental (descriptors only).
- [ ] **Step 3:** `grep -rniE 'test weights|non-physical|randomly-initialized' docs README.md src crates --include=*.md --include=*.rs` shows no claim that ANI-2x uses test weights; `npm run docs:build` succeeds.
- [ ] **Step 4:** Commit `docs(ani): ANI-2x attribution, guide and stability`.

### Task 10: Gate wiring and `3.1.0` candidate

**Files:**
- Modify: `scripts/release-check.sh`, every manifest bumped in the 3.0.1 release (`Cargo.toml`s, `pyproject.toml`s, `package.json`, `README.md` status line), `Cargo.lock`, `docs/release-checklist-3.0.md` → new `docs/release-checklist-3.1.md`

- [ ] **Step 1:** `release-check.sh` step "ANI-2x weights + TorchANI parity": `scripts/ani/fetch_upstream.sh <commit> target/ani2x/upstream`, convert both files, check their SHA-256 equal the Rust constants, export the two env vars, run `--test ani2x_parity`; the python/wasm steps inherit the env.
- [ ] **Step 2:** Bump to `3.1.0`; CHANGELOG/checklist list the breaking `compute_ani` change and the parity numbers.
- [ ] **Step 3:** Run the full gate under the memory-capped scope (as for 3.0.1). Expected: `ALL CHECKS PASSED`.
- [ ] **Step 4:** Commit `release: prepare 3.1.0`.

### Task 11: Publish

- [ ] **Step 1:** `gh release create ani2x-weights-1 target/ani2x/ani2x-8x.safetensors target/ani2x/ani2x-member0.safetensors --title "ANI-2x weights (converted from TorchANI ani-model-zoo, MIT)" --notes-file <notes with attribution, licence, SHA-256s, source commit>` on the `dev` HEAD commit; download both back and verify SHA-256.
- [ ] **Step 2:** `echo 3.1.0 | scripts/release.sh 3.1.0`, then `git push origin dev:main`; watch the Release run to success.
- [ ] **Step 3:** Smoke test as a user: crates.io `sci-form 3.1.0` + `compute_ani` with the downloaded file; `pip install sci-form-rs==3.1.0` + `sci_form.ani.load_ani2x()` (downloads, verifies) + water energy equals the fixture; npm `sci-form-wasm@3.1.0` `AniModel.fromBytes`.
- [ ] **Step 4:** Commit post-release checklist `docs: record the 3.1.0 release`; push `dev` and `main` (no tag).
