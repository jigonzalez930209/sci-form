# PASS-row revalidation

Generated 2026-11-28 22:22 UTC by `scripts/audit/revalidate_pass_rows.py`.

Each `PASS` row in the LIB and CLI audits is run individually here; the
script exits non-zero on the first failing row. The CLI commands are the
exact examples from `crates/cli/src/catalog.tsv`, executed with the built
`target/numeric/sci-form` binary.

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
| LIB-176–LIB-179 | compute_pm3 / compute_xtb / compute_gfn1 / compute_gfn2 (Rust) | `cargo test --lib test_semiempirical_single_point_contracts` | PASS | `running 1 test` |

## CLI PASS rows

| Row | Command / check | Result | Output |
|---|---|---|---|---|
| CLI-001 | `embed` | PASS | `{` |
| CLI-005 | `canonical-smiles` | PASS | `FC(Cl)(Br)I` |
| CLI-006 | `sssr` | PASS | `{` |
| CLI-007 | `stereo` | PASS | `{` |
| CLI-009 | `charges-configured` | PASS | `{` |
| CLI-010 | `tpsa` | PASS | `20.23` |
| CLI-011 | `ecfp` | PASS | `{` |
| CLI-012 | `ecfp-batch` | PASS | `[` |
| CLI-013 | `tanimoto` | PASS | `{"tanimoto": 0.333333}` |
| CLI-014 | `rmsd` | PASS | `{"rmsd":0.000000,"rotation":[[1.0000000000000002, 0.0, 2.220446049250313e-16], [2.220446049250313e-16, 1.0000000000000002, 0.0], [2.2204460492503136e-16, 4.930380657631324e-32, 1.0…` |
| CLI-019 | `eht` | PASS | `{` |
| CLI-020 | `pm3` | PASS | `{` |
| CLI-021 | `xtb` | PASS | `{` |
| CLI-022 | `gfn1` | PASS | `{` |
| CLI-023 | `gfn2` | PASS | `{` |
| CLI-025 | `uhf` | PASS | `{` |
| CLI-037 | `xtb-gradient` | PASS | `{` |
| CLI-042 | `uff-breakdown` | PASS | `[` |
| CLI-043 | `mmff94-breakdown` | PASS | `[` |
| CLI-055 | `extract-kinetics-diagnostics` | PASS | `{"is_steady_state":false,"mass_conservation_error":2.220446049250313e-16,"max_population":0.9800069400037741,"max_rate_of_change":7.94623340044654e-6,"total_population":1.000000000…` |
| CLI-056 | `solve-microkinetic-network` | PASS | `{"converged":false,"diagnostics":{"is_steady_state":false,"mass_conservation_error":0.0,"max_population":0.9800069400033228,"max_rate_of_change":0.00020007488134299312,"total_popul…` |
| CLI-069 | `all-space-groups` | PASS | `[` |
| CLI-095 | `trajectory-chart` | PASS | `{"series":[{"label":"E(path)","series_id":"path_energy","x":[0.0,1.0,2.0,3.0,4.0],"x_unit":"node","y":[6.993048432903878,5.971110190928622,6.993048432903878,5.971110190928622,6.993…` |
| CLI-096 | `reaction-coordinate-chart` | PASS | `{"series":[{"label":"E(rc)","series_id":"reaction_coordinate","x":[0.0,0.10000000000000005,0.2000000000000001,0.30000000000000016,0.4000000000000002],"x_unit":"A","y":[6.9930484329…` |
