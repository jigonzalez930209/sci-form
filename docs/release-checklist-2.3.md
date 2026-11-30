# Release checklist `2.3.0` — waves A, B and C together

**Status: released 2026-11-30.** The alpha-inclusive `2.3.0` tag and all
published artifacts are live. Branch `release/v2.3`; manifests at `2.3.0`;
clippy, validation suites and the local release gate are green; six scientific
gaps remain explicitly alpha.

- GitHub Release: <https://github.com/jigonzalez930209/sci-form/releases/tag/v2.3.0>
- crates.io: `sci-form 2.3.0`
- PyPI: `sciforma 2.3.0`
- npm: `sci-form-wasm 2.3.0` This checklist freezes the scope
for a single `2.3.0` release containing every V2 wave. It is deliberately
split into two decisions:

1. **Alpha-inclusive release — go.** All 15 V2 modules are built with
   `alpha-v2` in the published artifacts, labelled experimental, with the
   limitations below. This is the “publish everything together” path.
2. **Stable promotion of every candidate — no-go.** Six scientific gaps
   remain. They cannot be promoted to core or advertised as production
   methods until the listed tolerance is met. Shipping them behind
   `alpha-*` is not the same as promotion.

The existing stable promotions remain V2-10 and V2-14 (2.2.0), plus V2-11 and
V2-12 (2.1.0). No feature is silently removed.

## Frozen scope

All waves are in `feat/wave-c` (ancestor of the current audit history) and are
compiled by `alpha-v2`.

| ID | Capability | Promotion status | Best current evidence |
|---|---|---|---|
| V2-01 | Hybrid DFT (PBE0) | alpha | F101 PBE0 max error `4.10e-5 Ha` (L2, gate `1e-3`); unrestricted/range-separated and gradients pending |
| V2-02 | RI-MP2 | alpha | F102 correlation error `4.37e-8 Ha` (L2, gate `1e-6`); RI/local and Parity pending |
| V2-03 | QM/MM | alpha | F103 mechanical `5.28e-6 kcal/mol` (L2); electrostatic embedding gap `4.20 kcal/mol` vs `0.1` |
| V2-04 | EPR | alpha | F104 spin density `6.19e-6` (L2); anisotropic/g-tensor and ORCA benchmark pending |
| V2-05 | Raman/VCD/ROA | alpha | F105 uncoupled `1.04e-6` (L2); coupled response gap `21.4 %` vs `2 %`; F130 Raman MAE `82.35 cm⁻¹` vs `10` |
| V2-06 | XPS/XANES | alpha | F106 Koopmans `1.84e-5` (L2); ΔSCF/XANES and benchmarks pending |
| V2-07 | 3D-RISM | alpha | F107 ideal KH closure `6.66e-16` (L2); real solvent and excess chemical potential pending |
| V2-08 | pKa/redox | alpha | F108 MAE `6.64 pKa` vs `1.0`; F117 PBE0 MAE `2.33` vs `1.0` |
| V2-09 | FEP/BAR/MBAR | alpha | F109 estimators `2.49e-14`/`0.0101`; soft-core MD and experimental benchmark pending |
| V2-10 | Enhanced sampling | **core since 2.2** | F110 `0.0189`, F124 `0.2988`, F125 `0.3998`, F129, F134 `4.74e-11` |
| V2-11 | GCMC | **core since 2.1** | F116 `0.88 %`, F120 `0.73 %`, F131 `3.90 %`, F132 `2.55 %`; F121 empty-box gap `20.75 %` vs `10 %` |
| V2-12 | Reaction networks/kMC | **core since 2.1** | F126 5/5, F127 `0.11 %`, F128 deterministic, F133 `0.575 kcal/mol` |
| V2-13 | Universal MLIP | alpha | F113 units `0.0`, force consistency `6.87e-10`; real checkpoint and benchmark pending |
| V2-14 | Active learning | **core since 2.2** | F114 `0.0074`, F135 `0.398` |
| V2-15 | All-nuclide NMR | alpha | F115 driver/direct GIAO `0.0`; SCF reuse, basis/ECP coverage and benchmarks pending |

## Scientific gaps that block stable promotion

These are the only recorded `status: gap` rows after running
`v2_validation` and `v21_validation`:

| Ficha | Candidate | Observable | Value | Tolerance | Missing |
|---|---|---|---:|---:|---|
| F103 | V2-03 | electrostatic embedding total energy | 4.2027 | 0.1 | MM charges must enter the QM Hamiltonian |
| F105 | V2-05 | coupled isotropic polarizability | 21.36 % | 2 % | CPHF / coupled response |
| F108 | V2-08 | relative pKa (UHF protocol) | 6.6433 | 1.0 | optimised/conformer-averaged geometries, thermal corrections |
| F117 | V2-08 | relative pKa (PBE0/3-21G) | 2.325 | 1.0 | same protocol plus experimental benchmark |
| F121 | V2-11 | multisite empty-box loading | 20.75 % | 10 % | intramolecular/self-energy correction for multisite guests |
| F130 | V2-05 | Raman positions vs experiment | 82.35 cm⁻¹ | 10 cm⁻¹ | coupled response and/or a validated frequency model |

A stable 2.3 promotion requires closing all six or formally dropping the
affected candidates from the promoted set. The alpha-inclusive release does
**not** close them; it exposes them behind `alpha-*` and documents them.

## Alpha-inclusive release checks

- [x] Freeze `release/v2.3` from the audited `release/v2.2` head.
- [x] Version `2.3.0` in `Cargo.toml`, CLI, Python, WASM, `pyproject.toml`
      and `package.json`.
- [x] Changelog section `v2.3.0` listing every wave and the six gaps.
- [x] Release notes state “alpha-inclusive; V2-01…V2-15 are experimental
      unless explicitly promoted” (CHANGELOG + README).
- [x] `alpha-v2` enabled in CI, Python, WASM and release workflows; feature
      parity check green.
- [x] All V2 modules compile and are reachable on Rust, Python, WASM and CLI
      where documented.
- [x] `v2_validation` and `v21_validation` run and record every F-row.
- [x] The six gaps are present in `target/validation` and in the release
      notes; no gap is reported as PASS.
- [x] `scripts/release-check.sh` passes for the release commit (`3088b47`). The Rust test
      binaries run in a bounded pool (`SCI_FORM_TEST_JOBS`, default 8, x `SCI_FORM_TEST_THREADS`, default 3; `--tests`, so benches/examples are clippy-only); the
      `sci_form` lib binary runs alone so timing-sensitive tests are not
      distorted by concurrent binaries.
- [x] `cargo fmt`, full-workspace `clippy -D warnings`, feature parity and
      documentation build pass.
- [x] Python wheel, WASM package, CLI package and docs build from that commit.
- [x] Tag `v2.3.0` and publish after the local gate stamp.

## Stable-promotion track (blocked)

Promotion requires the section 8.2 gate in `docs/v2-roadmap.md`:
oracle with tolerance/confidence, failure mode, Rust/Python/CLI example,
docs + diagram + validation row, reproducible benchmark and no regression.
Minimum level for promotion is L3/L4.

| Candidate | Promotion blocker |
|---|---|
| V2-01 | no unrestricted/range-separated DFT, no gradient gate |
| V2-02 | no RI/local correlation, no parity |
| V2-03 | F103 electrostatic gap |
| V2-04 | no anisotropic tensor/g-tensor benchmark |
| V2-05 | F105 and F130 gaps |
| V2-06 | no ΔSCF/XANES benchmark |
| V2-07 | no real-solvent/excess-chemical-potential benchmark |
| V2-08 | F108 and F117 gaps |
| V2-09 | no soft-core MD/experimental benchmark |
| V2-13 | no real checkpoint/benchmark |
| V2-15 | no SCF reuse/basis/ECP benchmark |

V2-10, V2-11, V2-12 and V2-14 are already core; F121 does not block them
because it is an empty-box ideal-limit regression, not a production failure,
but it must be fixed before claiming the multisite ideal limit.

## Release commands

```bash
# Baseline gates
cargo fmt --all -- --check
python3 scripts/check_feature_parity.py
scripts/cargo-guard.sh test --profile numeric -p sci-form --features alpha-v2 --test v2_validation
scripts/cargo-guard.sh test --profile numeric -p sci-form --features alpha-v2 --test v21_validation

# Full local publication gate
scripts/release-check.sh --heavy

# Version bump and publication (only after the gate stamp)
scripts/bump_version.sh 2.3.0
scripts/release.sh 2.3.0
```

## Known limitations in `2.3.0` (alpha-inclusive)

- The six gaps above remain; they are not stabilised by shipping them.
- V2-01/02/06/07/15 are L2 prototypes, not production correlated/core-level
  methods.
- V2-03 is mechanical embedding by default; electrostatic embedding is not
  implemented.
- V2-05 uses uncoupled polarizability and UFF frequencies.
- V2-08 remains a screening protocol.
- V2-11 multisite empty-box loading is 20.75 % above the ideal limit.
- F82 (`alpha_gsm_validation::f82_ts_matches_ase_neb`) is a known alpha
  limitation: the growing-string search selects the higher Müller-Brown
  saddle (barrier 140.76 vs the ASE reference 106.03). It is ignored in the
  default release gate and is **not** part of the stable promotion set; the
  five curved-well GSM/NEB checks still pass.
- The 3D reaction dynamics scope is documented separately in
  [scope boundaries](./audit/scope-exclusions).
