# PASS-row revalidation

Generated 2026-11-29 17:55 UTC by `scripts/audit/revalidate_pass_rows.py`.

Each `PASS` row in the LIB and CLI audits is run individually here; the
script exits non-zero on the first failing row. The CLI commands are the
exact examples from `crates/cli/src/catalog.tsv`, executed with the built
`target/numeric/sci-form` binary, and their output is parsed and compared
with the values published in `functional-audit.md`.

## LIB PASS rows

| Row | Surface | Check | Result | Output |
|---|---|---|---|---|
| LIB-083 | compute_dos_chart (Python) | `pytest -k test_chart_builders_validate_and_report_series` | PASS | `.                                                                        [100%]` |
| LIB-083 | compute_dos_chart (WASM) | `node with SCI_FORM_TEST_FILTER='Chart builders validate inputs and return real series'` | PASS | `Using WASM package: crates/wasm/pkg-node/sci_form_wasm.js` |
| LIB-097 | compute_eht_gradient (Python) | `pytest -k test_eht_gradient` | PASS | `.                                                                        [100%]` |
| LIB-097 | compute_eht_gradient (WASM) | `node with SCI_FORM_TEST_FILTER='EHT gradient agrees with the Python surface and is translation invariant'` | PASS | `Using WASM package: crates/wasm/pkg-node/sci_form_wasm.js` |
| LIB-110 | compute_esp_with_config (Rust) | `cargo test --lib test_compute_esp_with_config_applies_min_distance_and_validates` | PASS | `running 1 test` |
| LIB-111 | compute_gb_solvation (Python) | `pytest -k gb_solvation` | PASS | `.......                                                                  [100%]` |
| LIB-111 | compute_gb_solvation (WASM) | `node with SCI_FORM_TEST_FILTER='GB solvation'` | PASS | `Using WASM package: crates/wasm/pkg-node/sci_form_wasm.js` |
| LIB-171 | parse_smiles / eht_volumetric_grid_info (WASM) | `node with SCI_FORM_TEST_FILTER='SMILES parsing and volumetric grid extents report stable payloads'` | PASS | `Using WASM package: crates/wasm/pkg-node/sci_form_wasm.js` |
| LIB-171 | compute_neb_path_with_method / neb single point (WASM) | `node with SCI_FORM_TEST_FILTER='NEB single-point energy and gradient validate input'` | PASS | `Using WASM package: crates/wasm/pkg-node/sci_form_wasm.js` |
| LIB-171 | compute_neb_path_with_method (WASM) | `node with SCI_FORM_TEST_FILTER='Configurable NEB validates image and iteration counts'` | PASS | `Using WASM package: crates/wasm/pkg-node/sci_form_wasm.js` |
| LIB-176 | compute_pm3 (Rust) | `cargo test --lib test_compute_pm3_single_point` | PASS | `running 1 test` |
| LIB-177 | compute_xtb (Rust) | `cargo test --lib test_compute_xtb_matches_gfn2` | PASS | `running 1 test` |
| LIB-178 | compute_gfn1 (Rust) | `cargo test --lib test_compute_gfn1_single_point` | PASS | `running 1 test` |
| LIB-179 | compute_gfn2 (Rust) | `cargo test --lib test_compute_gfn2_single_point` | PASS | `running 1 test` |

## CLI PASS rows

| Row | Command / check | Result | Output |
|---|---|---|---|---|
| CLI-001 | `embed` | PASS | `published value asserted` |
| CLI-005 | `canonical-smiles` | PASS | `published value asserted` |
| CLI-006 | `sssr` | PASS | `published value asserted` |
| CLI-007 | `stereo` | PASS | `published value asserted` |
| CLI-009 | `charges-configured` | PASS | `published value asserted` |
| CLI-010 | `tpsa` | PASS | `published value asserted` |
| CLI-011 | `ecfp` | PASS | `published value asserted` |
| CLI-012 | `ecfp-batch` | PASS | `published value asserted` |
| CLI-013 | `tanimoto` | PASS | `published value asserted` |
| CLI-014 | `rmsd` | PASS | `published value asserted` |
| CLI-019 | `eht` | PASS | `published value asserted` |
| CLI-020 | `pm3` | PASS | `published value asserted` |
| CLI-021 | `xtb` | PASS | `published value asserted` |
| CLI-022 | `gfn1` | PASS | `published value asserted` |
| CLI-023 | `gfn2` | PASS | `published value asserted` |
| CLI-025 | `uhf` | PASS | `published value asserted` |
| CLI-037 | `xtb-gradient` | PASS | `published value asserted` |
| CLI-042 | `uff-breakdown` | PASS | `published value asserted` |
| CLI-043 | `mmff94-breakdown` | PASS | `published value asserted` |
| CLI-055 | `extract-kinetics-diagnostics` | PASS | `published value asserted` |
| CLI-056 | `solve-microkinetic-network` | PASS | `published value asserted` |
| CLI-069 | `all-space-groups` | PASS | `published value asserted` |
| CLI-095 | `trajectory-chart` | PASS | `published value asserted` |
| CLI-096 | `reaction-coordinate-chart` | PASS | `published value asserted` |
