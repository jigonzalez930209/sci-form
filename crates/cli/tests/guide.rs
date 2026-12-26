//! The built-in guide must describe the binary truthfully: every command has a
//! catalogue entry, and every example in the catalogue runs and exits 0.

use std::process::Command;

const CATALOG: &str = include_str!("../src/catalog.tsv");

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_sci-form")
}

fn commands_in_binary() -> Vec<String> {
    let out = Command::new(bin()).arg("--help").output().unwrap();
    let text = String::from_utf8_lossy(&out.stdout).to_string();
    let mut names = Vec::new();
    for line in text.lines() {
        // grouped list: two spaces, a name, padding, a description
        if let Some(rest) = line.strip_prefix("  ") {
            if let Some(name) = rest.split_whitespace().next() {
                if rest.len() > name.len() + 2
                    && name
                        .chars()
                        .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-')
                    && !rest.starts_with("sci-form")
                    && !rest.starts_with('-')
                {
                    names.push(name.to_string());
                }
            }
        }
    }
    names
}

#[test]
fn every_command_has_a_catalogue_entry() {
    let in_catalogue: Vec<&str> = CATALOG
        .lines()
        .filter_map(|l| l.split('\t').nth(1))
        .collect();
    let listed = commands_in_binary();
    assert!(listed.len() > 50, "the grouped list is missing: {listed:?}");
    for name in listed {
        assert!(
            in_catalogue.contains(&name.as_str()),
            "command '{name}' has no catalogue entry"
        );
    }
}

#[test]
fn every_example_runs() {
    let dir = std::path::Path::new(bin()).parent().unwrap().to_path_buf();
    let path = format!(
        "{}:{}",
        dir.display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let present = commands_in_binary();
    let mut checked = 0;
    for line in CATALOG.lines().filter(|l| !l.trim().is_empty()) {
        let mut f = line.splitn(3, '\t');
        let (_topic, name, example) = (f.next().unwrap(), f.next().unwrap(), f.next().unwrap());
        if !present.iter().any(|p| p == name) {
            continue; // feature-gated command not built into this binary
        }
        let out = Command::new("sh")
            .arg("-c")
            .arg(example)
            .env("PATH", &path)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "example for '{name}' failed: {example}\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        checked += 1;
    }
    assert!(checked > 50, "only {checked} examples were checked");
}

#[test]
fn bare_invocation_prints_the_guide() {
    let out = Command::new(bin()).output().unwrap();
    assert!(out.status.success());
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(text.contains("Try, in this order"));
    assert!(text.contains("sci-form embed"));
}

#[test]
fn completions_are_generated() {
    let out = Command::new(bin())
        .args(["completions", "bash"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).contains("sci-form"));
}

#[test]
fn batch_reports_partial_failure_with_exit_one() {
    use std::io::Write;
    use std::process::Stdio;

    let mut child = Command::new(bin())
        .arg("batch")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(b"CCO\nnot_a_smiles\n")
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert_eq!(
        out.status.code(),
        Some(1),
        "batch must report partial failure"
    );
    let records: Vec<serde_json::Value> = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(records.len(), 2);
    assert!(records[0]["error"].is_null());
    assert!(records[1]["error"].is_string());
}

#[test]
fn parse_rejects_an_unclosed_ring() {
    let out = Command::new(bin())
        .args(["parse", "C1CC"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("Unclosed ring"), "{text}");
}

#[test]
fn embed_diverse_rejects_invalid_input() {
    let out = Command::new(bin())
        .args(["embed-diverse", "not_a_smiles", "--n-conformers", "2"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("Embed-diverse error"), "{text}");
}

#[test]
fn embed_diverse_rejects_zero_attempts() {
    let out = Command::new(bin())
        .args(["embed-diverse", "CCO", "--n-conformers", "0"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("n-conformers"), "{text}");
}

#[test]
fn filter_diverse_rejects_mismatched_coordinates() {
    let out = Command::new(bin())
        .args([
            "filter-diverse",
            "[[0,0,0,1,0,0],[0,0,0]]",
            "--rmsd-cutoff",
            "1.0",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("same number of coordinates"), "{text}");
}

#[test]
fn filter_diverse_rejects_a_zero_cutoff() {
    let out = Command::new(bin())
        .args(["filter-diverse", "[[0,0,0,1,0,0]]", "--rmsd-cutoff", "0"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("rmsd-cutoff"), "{text}");
}

#[test]
fn ensemble_rejects_invalid_smiles() {
    let out = Command::new(bin())
        .args(["ensemble", "not_a_smiles"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("Ensemble error"), "{text}");
}

#[test]
fn ensemble_j_couplings_rejects_mismatched_energies() {
    let coords = "[[0,0,0,1,0,0,0,0,1]]";
    let out = Command::new(bin())
        .args(["ensemble-j-couplings", "CCO", coords, "[0.0,1.0]"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("same length"), "{text}");
}

#[test]
fn hf3c_rejects_an_unsupported_element_without_panicking() {
    let out = Command::new(bin())
        .args(["hf3c", "[26]", "[0,0,0]"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(text.contains("no STO-3G basis"), "{text}");
    assert!(!text.contains("panicked"), "{text}");
}

#[test]
fn cisd_reports_full_ci_for_water_and_rejects_invalid_inputs() {
    let water_elements = "[8,1,1]";
    let water_coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["cisd", water_elements, water_coords, "--n-states", "1"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["approximation"], "full");
    assert_eq!(value["n_csfs"], 141);
    assert!((value["correlation_energy"].as_f64().unwrap() + 0.04885).abs() < 1e-4);

    let zero = Command::new(bin())
        .args(["cisd", water_elements, water_coords, "--n-states", "0"])
        .output()
        .unwrap();
    assert_eq!(zero.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&zero.stderr).contains("n_states"));

    let radical = Command::new(bin())
        .args([
            "cisd",
            "[6,1,1,1]",
            "[0,0,0,1.09,0,0,-0.36,1.03,0,-0.36,-0.52,0.89]",
        ])
        .output()
        .unwrap();
    assert_eq!(radical.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&radical.stderr).contains("closed-shell"));
}

#[cfg(feature = "experimental-ani")]
#[test]
fn ani_requires_weights_and_reports_where_to_get_them() {
    let out = Command::new(bin())
        .env_remove("SCI_FORM_ANI2X_WEIGHTS")
        .args([
            "ani",
            "[8,1,1]",
            "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("ani2x-weights-1"), "{err}");
    assert!(err.contains("Devereux"), "{err}");
}

#[cfg(feature = "experimental-ani")]
#[test]
fn ani_runs_with_a_weights_file_and_rejects_uncovered_elements() {
    let toy = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/ani_toy.safetensors"
    );
    for element in ["[9]", "[16]", "[17]"] {
        let out = Command::new(bin())
            .args(["ani", element, "[0,0,0]", "--weights", toy, "--aevs"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "element {element}");
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["aevs"][0].as_array().unwrap().len(), 1008);
        assert_eq!(value["verified"], false);
    }
    let unsupported = Command::new(bin())
        .args(["ani", "[2]", "[0,0,0]", "--weights", toy])
        .output()
        .unwrap();
    assert_eq!(unsupported.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&unsupported.stderr).contains("He (Z=2)"));
}

#[test]
fn eeq_validates_input_and_accepts_a_negative_total_charge() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["eeq", elements, coords, "-t", "-1"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["total_charge"].as_f64().unwrap() + 1.0).abs() < 1e-9);
    let sum: f64 = value["charges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|q| q.as_f64().unwrap())
        .sum();
    assert!((sum + 1.0).abs() < 1e-9);

    let empty = Command::new(bin())
        .args(["eeq", "[]", "[]"])
        .output()
        .unwrap();
    assert_eq!(empty.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&empty.stderr).contains("empty geometry"));

    let mismatch = Command::new(bin())
        .args(["eeq", elements, "[0,0,0]"])
        .output()
        .unwrap();
    assert_eq!(mismatch.status.code(), Some(1));
    let mismatch_error = String::from_utf8_lossy(&mismatch.stderr);
    assert!(
        mismatch_error.contains("coords") || mismatch_error.contains("positions"),
        "{mismatch_error}"
    );

    let unsupported = Command::new(bin())
        .args(["eeq", "[92]", "[0,0,0]"])
        .output()
        .unwrap();
    assert_eq!(unsupported.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&unsupported.stderr).contains("Z=1..=86"));
}

#[test]
fn population_validates_inputs_and_reports_per_ao_populations() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["population", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["mulliken_populations"].as_array().unwrap().len(), 6);
    let sum: f64 = value["mulliken_charges"]
        .as_array()
        .unwrap()
        .iter()
        .map(|q| q.as_f64().unwrap())
        .sum();
    assert!(sum.abs() < 1e-9);

    for args in [
        vec!["population", "[]", "[]"],
        vec!["population", elements, "[0,0,0]"],
        vec!["population", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn dipole_reports_a_consistent_decomposition_and_validates_inputs() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["dipole", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["unit"], "Debye");
    assert!((value["magnitude"].as_f64().unwrap() - 2.480239).abs() < 1e-5);
    for axis in 0..3 {
        let total = value["vector"][axis].as_f64().unwrap();
        let parts = value["nuclear_dipole"][axis].as_f64().unwrap()
            + value["electronic_dipole"][axis].as_f64().unwrap();
        assert!((total - parts).abs() < 1e-9, "axis {axis}");
    }

    for args in [
        vec!["dipole", "[]", "[]"],
        vec!["dipole", elements, "[0,0,0]"],
        vec!["dipole", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn esp_reports_a_consistent_grid_and_validates_settings() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["esp", elements, coords, "-s", "1", "-p", "2"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["dims"], serde_json::json!([5, 7, 6]));
    assert_eq!(value["n_values"], 210);
    assert_eq!(
        value["values"].as_array().unwrap().len(),
        value["n_values"].as_u64().unwrap() as usize
    );

    for args in [
        vec!["esp", elements, coords, "-s", "-1"],
        vec!["esp", elements, coords, "-p", "-1"],
        vec!["esp", "[]", "[]"],
        vec!["esp", elements, "[0,0,0]"],
        vec!["esp", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn dos_validates_the_window_and_reports_grid_pairs() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args([
            "dos",
            elements,
            coords,
            "--e-min=-20",
            "--e-max=-5",
            "-n",
            "6",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let data = value["data"].as_array().unwrap();
    assert_eq!(data.len(), 6);
    assert_eq!(data[0][0].as_f64().unwrap(), -20.0);
    assert_eq!(data[5][0].as_f64().unwrap(), -5.0);
    assert!((data[1][1].as_f64().unwrap() - 1.251796).abs() < 1e-6);

    for args in [
        vec!["dos", elements, coords, "--e-min", "5"],
        vec!["dos", elements, coords, "-s", "-0.3"],
        vec!["dos", elements, coords, "-n", "1"],
        vec!["dos", "[]", "[]"],
        vec!["dos", elements, "[0,0,0]"],
        vec!["dos", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn dos_multimethod_reports_lowercase_methods_and_validates_inputs() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    for (method, gap) in [
        ("eht", 14.538810337714697),
        ("xtb", 14.629680908823435),
        ("hf3c", 27.11367030927162),
    ] {
        let out = Command::new(bin())
            .args([
                "dos-multimethod",
                elements,
                coords,
                "--method",
                method,
                "--e-min=-20",
                "--e-max=-5",
                "-n",
                "6",
            ])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "{method}");
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["method"], method);
        assert!(
            (value["gap"].as_f64().unwrap() - gap).abs() < 1e-6,
            "{method}"
        );
        assert_eq!(value["energies"].as_array().unwrap().len(), 6);
    }

    for args in [
        vec!["dos-multimethod", elements, coords, "--e-min", "5"],
        vec!["dos-multimethod", elements, coords, "-s", "-0.3"],
        vec!["dos-multimethod", elements, coords, "--method", "foo"],
        vec!["dos-multimethod", "[]", "[]"],
        vec!["dos-multimethod", elements, "[0,0,0]"],
        vec!["dos-multimethod", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn ir_spectrum_validates_parameters_and_keeps_assignments_element_aware() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["ir-spectrum-broadened", elements, coords, "--n-points", "3"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["wavenumbers"].as_array().unwrap().len(), 3);
    for peak in value["peaks"].as_array().unwrap() {
        let assignment = peak["assignment"].as_str().unwrap();
        assert!(!assignment.contains("C-"), "{assignment}");
        assert!(!assignment.contains("C="), "{assignment}");
    }

    for args in [
        vec!["ir-spectrum-broadened", elements, coords, "--n-points", "1"],
        vec!["ir-spectrum-broadened", elements, coords, "--gamma", "-5"],
        vec![
            "ir-spectrum-broadened",
            elements,
            coords,
            "--wn-min",
            "4000",
        ],
        vec![
            "ir-spectrum-broadened",
            elements,
            coords,
            "--wn-min",
            "5000",
            "--wn-max",
            "4000",
        ],
        vec![
            "ir-spectrum-broadened",
            elements,
            coords,
            "--broadening",
            "foo",
        ],
        vec![
            "ir-spectrum-broadened",
            elements,
            coords,
            "--step-size",
            "-0.01",
        ],
        vec![
            "ir-spectrum-broadened",
            elements,
            coords,
            "--step-size",
            "0",
        ],
        vec!["ir-spectrum-broadened", elements, coords, "--method", "uff"],
        vec!["ir-spectrum-broadened", "[]", "[]"],
        vec!["ir-spectrum-broadened", elements, "[0,0,0]"],
        vec!["ir-spectrum-broadened", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn semiempirical_gradients_match_their_energy_and_sum_to_zero() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    for (gradient_cmd, energy_cmd) in [("pm3-gradient", "pm3"), ("xtb-gradient", "xtb")] {
        let grad = Command::new(bin())
            .args([gradient_cmd, elements, coords])
            .output()
            .unwrap();
        assert_eq!(grad.status.code(), Some(0), "{gradient_cmd}");
        let value: serde_json::Value = serde_json::from_slice(&grad.stdout).unwrap();
        let gradients = value["gradients"].as_array().unwrap();
        assert_eq!(gradients.len(), 3);
        for axis in 0..3 {
            let sum: f64 = gradients.iter().map(|g| g[axis].as_f64().unwrap()).sum();
            assert!(sum.abs() < 1e-5, "{gradient_cmd} axis {axis}: {sum}");
        }

        let energy = Command::new(bin())
            .args([energy_cmd, elements, coords])
            .output()
            .unwrap();
        let energy_value: serde_json::Value = serde_json::from_slice(&energy.stdout).unwrap();
        assert!(
            (value["energy"].as_f64().unwrap() - energy_value["total_energy"].as_f64().unwrap())
                .abs()
                < 1e-6,
            "{gradient_cmd}"
        );
    }

    for args in [
        vec!["pm3-gradient", "[]", "[]"],
        vec!["pm3-gradient", elements, "[0,0,0]"],
        vec!["pm3-gradient", "[119]", "[0,0,0]"],
        vec!["xtb-gradient", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn eht_gradient_is_translationally_invariant_and_validates_inputs() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["eht-gradient", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let gradients = value["gradients"].as_array().unwrap();
    assert_eq!(gradients.len(), 3);
    for axis in 0..3 {
        let sum: f64 = gradients.iter().map(|g| g[axis].as_f64().unwrap()).sum();
        assert!(sum.abs() < 1e-6, "axis {axis}: {sum}");
    }
    let squares: f64 = gradients
        .iter()
        .flat_map(|g| g.as_array().unwrap())
        .map(|v| v.as_f64().unwrap().powi(2))
        .sum();
    let rms = (squares / 9.0).sqrt();
    assert!((value["rms_gradient"].as_f64().unwrap() - rms).abs() < 1e-9);

    for args in [
        vec!["eht-gradient", "[]", "[]"],
        vec!["eht-gradient", elements, "[0,0,0]"],
        vec!["eht-gradient", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn eht_geometry_optimization_validates_settings_and_records_the_trajectory() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args([
            "optimize-geometry-eht",
            elements,
            coords,
            "--max-steps",
            "3",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["n_steps"], 3);
    assert_eq!(value["positions"].as_array().unwrap().len(), 3);
    let energies = value["energies"].as_array().unwrap();
    assert_eq!(energies.len(), 4);
    assert!(energies.last().unwrap().as_f64().unwrap() <= energies[0].as_f64().unwrap());

    for args in [
        vec![
            "optimize-geometry-eht",
            elements,
            coords,
            "--max-steps",
            "0",
        ],
        vec![
            "optimize-geometry-eht",
            elements,
            coords,
            "--grad-threshold",
            "0",
        ],
        vec![
            "optimize-geometry-eht",
            elements,
            coords,
            "--energy-threshold",
            "0",
        ],
        vec![
            "optimize-geometry-eht",
            elements,
            coords,
            "--step-size",
            "0",
        ],
        vec![
            "optimize-geometry-eht",
            elements,
            coords,
            "--step-size",
            "-0.1",
        ],
        vec!["optimize-geometry-eht", "[]", "[]"],
        vec!["optimize-geometry-eht", elements, "[0,0,0]"],
        vec!["optimize-geometry-eht", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn framework_optimization_validates_settings_fixed_atoms_and_cells() {
    let smiles = "CCO";
    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    let out = Command::new(bin())
        .args(["optimize-framework", smiles, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["positions"].as_array().unwrap().len(), 9);
    assert_eq!(value["forces"].as_array().unwrap().len(), 9);
    assert!(value["n_iterations"].as_u64().unwrap() >= 1);
    assert!(value["energy"].as_f64().unwrap().is_finite());
    assert!(value["max_force"].as_f64().unwrap().is_finite());

    for args in [
        vec!["optimize-framework", smiles, coords, "--max-iter", "0"],
        vec!["optimize-framework", smiles, coords, "--force-tol", "0"],
        vec!["optimize-framework", smiles, coords, "--energy-tol", "0"],
        vec!["optimize-framework", smiles, coords, "--max-step", "0"],
        vec!["optimize-framework", smiles, coords, "--max-step", "-0.1"],
        vec![
            "optimize-framework",
            smiles,
            coords,
            "--fixed-atoms",
            "[99]",
        ],
        vec!["optimize-framework", smiles, coords, "--a", "10"],
        vec![
            "optimize-framework",
            smiles,
            coords,
            "--a",
            "-10",
            "--b",
            "10",
            "--c",
            "10",
        ],
        vec![
            "optimize-framework",
            smiles,
            coords,
            "--a",
            "10",
            "--b",
            "10",
            "--c",
            "10",
            "--alpha",
            "0",
        ],
        vec!["optimize-framework", "not_a_smiles", coords],
        vec!["optimize-framework", smiles, "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn uff_energy_matches_the_catalog_example_and_validates_inputs() {
    let smiles = "CCO";
    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    let out = Command::new(bin())
        .args(["uff", smiles, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["energy"].as_f64().unwrap() - 6.993048).abs() < 1e-6);
    assert_eq!(value["unit"], "kcal/mol");

    for args in [
        vec!["uff", "not_a_smiles", coords],
        vec!["uff", smiles, "[0,0,0]"],
        vec!["uff", smiles, "[]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn force_field_breakdowns_sum_to_their_totals() {
    let smiles = "CCO";
    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    for (cmd, total_cmd) in [("uff-breakdown", "uff"), ("mmff94-breakdown", "mmff94")] {
        let out = Command::new(bin())
            .args([cmd, smiles, coords])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "{cmd}");
        let terms: Vec<(String, f64)> = serde_json::from_slice(&out.stdout).unwrap();
        assert!(!terms.is_empty());
        let sum: f64 = terms.iter().map(|(_, value)| value).sum();
        if total_cmd == "uff" {
            assert!((sum - 6.99304843290388).abs() < 1e-9);
        } else {
            assert!((sum - 2.3253890756250906).abs() < 1e-9);
        }
    }
}

#[test]
fn sasa_reports_the_expected_water_area_and_validates_the_probe() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["sasa", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["total_sasa"].as_f64().unwrap() - 121.640012).abs() < 1e-5);
    assert_eq!(value["atom_sasa"].as_array().unwrap().len(), 3);
    assert_eq!(value["num_points"], 0);

    let vdw = Command::new(bin())
        .args(["sasa", elements, coords, "--probe-radius", "0"])
        .output()
        .unwrap();
    let vdw_value: serde_json::Value = serde_json::from_slice(&vdw.stdout).unwrap();
    assert!(vdw_value["total_sasa"].as_f64().unwrap() < value["total_sasa"].as_f64().unwrap());

    for args in [
        vec!["sasa", elements, coords, "--probe-radius", "-1"],
        vec!["sasa", "[]", "[]"],
        vec!["sasa", elements, "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn solvation_reports_nonpolar_and_gb_terms_with_sane_born_radii() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["solvation", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["energy_kcal_mol"].as_f64().unwrap() + 8.461086).abs() < 1e-5);
    assert_eq!(value["atom_contributions"].as_array().unwrap().len(), 3);
    assert!((value["total_sasa"].as_f64().unwrap() - 121.640012).abs() < 1e-5);

    let charged = Command::new(bin())
        .args([
            "solvation",
            elements,
            coords,
            "--charges",
            "[-0.5460852203904293,0.2730426101952145,0.2730426101952145]",
        ])
        .output()
        .unwrap();
    assert_eq!(charged.status.code(), Some(0));
    let charged_value: serde_json::Value = serde_json::from_slice(&charged.stdout).unwrap();
    assert!(
        (charged_value["electrostatic_energy_kcal_mol"]
            .as_f64()
            .unwrap()
            + 4.651071)
            .abs()
            < 1e-5
    );
    let radii = charged_value["born_radii"].as_array().unwrap();
    assert_eq!(radii.len(), 3);
    for radius in radii {
        let radius = radius.as_f64().unwrap();
        assert!((1.0..3.0).contains(&radius), "Born radius {radius}");
    }

    for args in [
        vec!["solvation", elements, coords, "--charges", "[0.0]"],
        vec!["solvation", elements, coords, "--probe-radius", "-1"],
        vec!["solvation", "[]", "[]"],
        vec!["solvation", elements, "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "experimental-alpb")]
#[test]
fn alpb_reports_gb_and_nonpolar_terms_and_validates_dielectric() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args([
            "alpb",
            elements,
            coords,
            "--charges",
            "[-0.5460852203904293,0.2730426101952145,0.2730426101952145]",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["electrostatic_energy"].as_f64().unwrap() + 4.6176410855913375).abs() < 1e-5);
    assert!((value["nonpolar_energy"].as_f64().unwrap() - 0.608200).abs() < 1e-5);
    assert_eq!(value["born_radii"].as_array().unwrap().len(), 3);

    for args in [
        vec!["alpb", elements, coords, "-d", "0"],
        vec!["alpb", elements, coords, "-d", "-1"],
        vec!["alpb", elements, coords, "-c", "[0.0]"],
        vec!["alpb", "[]", "[]"],
        vec!["alpb", elements, "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "experimental-d4")]
#[test]
fn d4_reports_two_and_three_body_terms_and_validates_inputs() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["d4", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["e2_body"].as_f64().unwrap() + 0.000356543).abs() < 1e-9);
    assert_eq!(value["e3_body"], 0.0);
    assert_eq!(value["coordination_numbers"].as_array().unwrap().len(), 3);

    let three = Command::new(bin())
        .args(["d4", elements, coords, "--three-body"])
        .output()
        .unwrap();
    let three_value: serde_json::Value = serde_json::from_slice(&three.stdout).unwrap();
    assert!(three_value["e3_body"].as_f64().unwrap().abs() > 0.0);
    assert!(
        (three_value["total_energy"].as_f64().unwrap()
            - (value["e2_body"].as_f64().unwrap() + three_value["e3_body"].as_f64().unwrap()))
        .abs()
            < 1e-15
    );

    for args in [
        vec!["d4", "[]", "[]"],
        vec!["d4", elements, "[0,0,0]"],
        vec!["d4", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "experimental-cpm")]
#[test]
fn cpm_reports_charges_and_validates_elements_and_dielectrics() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["cpm", elements, coords, "--mu-ev", "4.44"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["charges"].as_array().unwrap().len(), 3);
    assert!((value["total_charge"].as_f64().unwrap() + 0.667557).abs() < 1e-5);
    assert!((value["electrostatic_energy"].as_f64().unwrap() + 3.922668).abs() < 1e-5);
    assert_eq!(value["converged"], true);

    for args in [
        vec!["cpm", "[]", "[]"],
        vec!["cpm", elements, "[0,0,0]"],
        vec!["cpm", "[119]", "[0,0,0]"],
        vec!["cpm", elements, coords, "-d", "0"],
        vec!["cpm", elements, coords, "-d", "-1"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn simplified_neb_path_validates_parameters_and_coordinates() {
    let smiles = "CCO";
    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    let out = Command::new(bin())
        .args([
            "simplified-neb-path",
            smiles,
            coords,
            coords,
            "--n-images",
            "3",
            "--n-iter",
            "2",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let images = value["images"].as_array().unwrap();
    assert_eq!(images.len(), 3);
    for (index, image) in images.iter().enumerate() {
        assert_eq!(image["index"], index);
        assert!(image["potential_energy_kcal_mol"]
            .as_f64()
            .unwrap()
            .is_finite());
    }

    for args in [
        vec![
            "simplified-neb-path",
            smiles,
            coords,
            coords,
            "--n-images",
            "1",
        ],
        vec![
            "simplified-neb-path",
            smiles,
            coords,
            coords,
            "--n-iter",
            "0",
        ],
        vec![
            "simplified-neb-path",
            smiles,
            coords,
            coords,
            "--spring-k",
            "-0.1",
        ],
        vec![
            "simplified-neb-path",
            smiles,
            coords,
            coords,
            "--step-size",
            "0",
        ],
        vec![
            "simplified-neb-path",
            smiles,
            coords,
            coords,
            "--step-size",
            "-0.01",
        ],
        vec!["simplified-neb-path", "not_a_smiles", coords, coords],
        vec!["simplified-neb-path", smiles, "[0,0,0]", coords],
        vec!["simplified-neb-path", smiles, "[]", "[]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn neb_energy_and_gradient_agree_across_backends() {
    let smiles = "CCO";
    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    for method in ["uff", "mmff94", "pm3", "xtb", "hf3c"] {
        let energy = Command::new(bin())
            .args(["neb-energy", smiles, coords, "--method", method])
            .output()
            .unwrap();
        assert_eq!(energy.status.code(), Some(0), "{method}");
        let energy_value: serde_json::Value = serde_json::from_slice(&energy.stdout).unwrap();
        assert!(energy_value["energy_kcal_mol"]
            .as_f64()
            .unwrap()
            .is_finite());

        let gradient = Command::new(bin())
            .args(["neb-gradient", smiles, coords, "--method", method])
            .output()
            .unwrap();
        assert_eq!(gradient.status.code(), Some(0), "{method}");
        let gradient_value: serde_json::Value = serde_json::from_slice(&gradient.stdout).unwrap();
        assert_eq!(
            gradient_value["gradient_kcal_mol_ang"]
                .as_array()
                .unwrap()
                .len(),
            27
        );
        assert!(
            (gradient_value["energy_kcal_mol"].as_f64().unwrap()
                - energy_value["energy_kcal_mol"].as_f64().unwrap())
            .abs()
                < 1e-9,
            "{method}"
        );
    }

    for cmd in ["neb-energy", "neb-gradient"] {
        for args in [
            vec![cmd, smiles, coords, "--method", "foo"],
            vec![cmd, "not_a_smiles", coords],
            vec![cmd, smiles, "[0,0,0]"],
        ] {
            let out = Command::new(bin()).args(args).output().unwrap();
            assert_eq!(out.status.code(), Some(1), "{cmd}");
        }
    }
}

#[cfg(feature = "alpha-gsm")]
#[test]
fn gsm_backends_plan_and_compare_validate_the_molecule() {
    let plan = Command::new(bin())
        .args(["gsm-backend-plan", "CCO"])
        .output()
        .unwrap();
    assert_eq!(plan.status.code(), Some(0));
    let plan_value: serde_json::Value = serde_json::from_slice(&plan.stdout).unwrap();
    let plan = plan_value.as_array().unwrap();
    assert!(plan.iter().any(|entry| entry["backend"] == "uff"));
    let eht = plan.iter().find(|entry| entry["backend"] == "eht").unwrap();
    assert_eq!(eht["suitable_for_reaction_path"], false);

    let empty = Command::new(bin())
        .args(["gsm-backend-plan", ""])
        .output()
        .unwrap();
    assert_eq!(empty.status.code(), Some(1));

    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    let one = Command::new(bin())
        .args([
            "gsm-compare-backends",
            "CCO",
            coords,
            "--methods",
            "[\"uff\"]",
        ])
        .output()
        .unwrap();
    assert_eq!(one.status.code(), Some(0));
    let one_value: serde_json::Value = serde_json::from_slice(&one.stdout).unwrap();
    let results = one_value.as_array().unwrap();
    assert_eq!(results.len(), 1);
    assert_eq!(results[0]["status"], "success");
    assert!((results[0]["energy_kcal_mol"].as_f64().unwrap() - 6.993048).abs() < 1e-5);

    let all = Command::new(bin())
        .args(["gsm-compare-backends", "CCO", coords, "--methods", "[]"])
        .output()
        .unwrap();
    assert!(
        serde_json::from_slice::<serde_json::Value>(&all.stdout)
            .unwrap()
            .as_array()
            .unwrap()
            .len()
            > 1
    );

    for args in [
        vec![
            "gsm-compare-backends",
            "CCO",
            coords,
            "--methods",
            "[\"foo\"]",
        ],
        vec!["gsm-compare-backends", "", coords],
        vec!["gsm-compare-backends", "CCO", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-kinetics")]
#[test]
fn htst_rate_matches_the_eyring_closed_form_and_validates_inputs() {
    let out = Command::new(bin())
        .args([
            "htst-rate",
            "--activation-free-energy",
            "0.5",
            "--reaction-free-energy",
            "0.1",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["forward_rate_s_inv"].as_f64().unwrap() - 21953.948275).abs() < 1e-5);
    assert!((value["reverse_rate_s_inv"].as_f64().unwrap() - 1076124.509121).abs() < 1e-5);
    assert!((value["equilibrium_constant"].as_f64().unwrap() - 0.020400936963).abs() < 1e-12);

    let exergonic = Command::new(bin())
        .args([
            "htst-rate",
            "--activation-free-energy",
            "0.5",
            "--reaction-free-energy",
            "-0.1",
        ])
        .output()
        .unwrap();
    assert_eq!(exergonic.status.code(), Some(0));

    for args in [
        vec![
            "htst-rate",
            "--activation-free-energy",
            "-0.1",
            "--reaction-free-energy",
            "0.1",
        ],
        vec![
            "htst-rate",
            "--activation-free-energy",
            "0.5",
            "--reaction-free-energy",
            "0.1",
            "-t",
            "0",
        ],
        vec![
            "htst-rate",
            "--activation-free-energy",
            "0.5",
            "--reaction-free-energy",
            "0.1",
            "-t",
            "-10",
        ],
        vec![
            "htst-rate",
            "--activation-free-energy",
            "nan",
            "--reaction-free-energy",
            "0.1",
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-kinetics")]
#[test]
fn microkinetic_commands_honor_steps_and_report_diagnostics() {
    let diag = Command::new(bin())
        .args(["extract-kinetics-diagnostics"])
        .output()
        .unwrap();
    assert_eq!(diag.status.code(), Some(0));
    let diag_value: serde_json::Value = serde_json::from_slice(&diag.stdout).unwrap();
    assert!(diag_value["total_population"].as_f64().unwrap() > 0.99);
    assert!(diag_value["mass_conservation_error"].as_f64().unwrap() < 1e-12);

    let network = Command::new(bin())
        .args(["solve-microkinetic-network", "--n-steps", "5"])
        .output()
        .unwrap();
    assert_eq!(network.status.code(), Some(0));
    let network_value: serde_json::Value = serde_json::from_slice(&network.stdout).unwrap();
    assert_eq!(network_value["n_steps"], 5);
    let populations = network_value["final_populations"].as_array().unwrap();
    let sum: f64 = populations.iter().map(|p| p.as_f64().unwrap()).sum();
    assert!((sum - 1.0).abs() < 1e-12);

    let three = Command::new(bin())
        .args([
            "solve-microkinetic-steady-state",
            "--n-steps",
            "3",
            "--tol",
            "1e-5",
        ])
        .output()
        .unwrap();
    let three_value: serde_json::Value = serde_json::from_slice(&three.stdout).unwrap();
    assert_eq!(three_value["n_steps"], 3);
    assert_eq!(three_value["converged"], false);

    let converged = Command::new(bin())
        .args([
            "solve-microkinetic-steady-state",
            "--n-steps",
            "200",
            "--tol",
            "1e-5",
        ])
        .output()
        .unwrap();
    let converged_value: serde_json::Value = serde_json::from_slice(&converged.stdout).unwrap();
    assert_eq!(converged_value["n_steps"], 200);
    assert_eq!(converged_value["converged"], true);
    assert!(
        converged_value["residual"].as_f64().unwrap() <= converged_value["tol"].as_f64().unwrap()
    );

    for network in [
        "{}",
        "{\"species\":[],\"steps\":[],\"stoichiometry\":[],\"initial_populations\":[],\"total_time_s\":0.001,\"n_frames\":2,\"state\":{\"temperature_k\":298.15,\"pressure_bar\":1.0}}",
    ] {
        let out = Command::new(bin())
            .args(["extract-kinetics-diagnostics", "--network", network])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-kinetics")]
#[test]
fn gsm_mbh_htst_analysis_rejects_degenerate_paths_and_reports_a_saddle() {
    let staggered = "[-0.7622005939483643,-0.005560997873544693,-0.06853387504816055,0.7405127882957458,-0.03335829824209213,0.02481810934841633,-1.1345206499099731,-0.16261477768421173,0.9831891059875488,-1.065557837486267,1.0133341550827026,-0.3401004374027252,-1.2027016878128052,-0.8066222071647644,-0.6562017798423767,1.0532429218292236,0.8923130631446838,0.5541571974754333,1.2244774103164673,0.046977680176496506,-0.9764147400856018,1.1467477083206177,-0.94446861743927,0.4790864884853363]";
    let rotated = "[-0.7622005939483643,-0.005560997873544693,-0.06853387504816055,0.7405127882957458,-0.03335829824209213,0.02481810934841633,-1.1345206499099731,-0.16261477768421173,0.9831891059875488,-1.065557837486267,1.0133341550827026,-0.3401004374027252,-1.2027016878128052,-0.8066222071647644,-0.6562017798423767,1.0166638527471474,-0.9459421551808677,0.5956059592434211,1.138005458612453,0.8061207930075355,0.6415978722955222,1.2531789627994288,0.038952066795897966,-0.9413357028920126]";
    let out = Command::new(bin())
        .args([
            "analyze-gsm-mbh-htst-step",
            "CC",
            staggered,
            rotated,
            "--n-nodes",
            "11",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(value["activation_energy_kcal_mol"].as_f64().unwrap() > 0.0);
    assert!(value["reverse_barrier_kcal_mol"].as_f64().unwrap() > 0.0);
    assert!(value["imaginary_frequency_cm1"].as_f64().unwrap() < 0.0);
    assert!(value["n_nodes"].as_u64().unwrap() >= 3);

    for args in [
        vec![
            "analyze-gsm-mbh-htst-step",
            "CC",
            staggered,
            staggered,
            "--n-nodes",
            "5",
        ],
        vec![
            "analyze-gsm-mbh-htst-step",
            "[H][H]",
            "[0,0,0,0.74,0,0]",
            "[0,0,0,0.9,0,0]",
            "--n-nodes",
            "7",
        ],
        vec![
            "analyze-gsm-mbh-htst-step",
            "CC",
            staggered,
            rotated,
            "--method",
            "foo",
        ],
        vec!["analyze-gsm-mbh-htst-step", "CC", "[0,0,0]", rotated],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn whim_reports_planar_water_and_validates_geometry() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["whim", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let eigenvalues = value["eigenvalues"].as_array().unwrap();
    assert_eq!(eigenvalues.len(), 3);
    assert_eq!(eigenvalues[2], 0.0);
    assert!(eigenvalues[0].as_f64().unwrap() >= eigenvalues[1].as_f64().unwrap());
    assert!((value["total_spread"].as_f64().unwrap() - 0.09834814).abs() < 1e-8);

    for args in [
        vec!["whim", "[]", "[]"],
        vec!["whim", elements, "[0,0,0]"],
        vec!["whim", elements, coords, "--weighting", "foo"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn rdf_reports_pair_counts_and_validates_sampling() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["rdf", elements, coords, "--n-points", "16"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["n_pairs"], 3);
    assert_eq!(value["radii"].as_array().unwrap().len(), 16);
    assert_eq!(value["rdf_unweighted"].as_array().unwrap().len(), 16);

    for args in [
        vec!["rdf", elements, coords, "--beta", "0"],
        vec!["rdf", elements, coords, "--beta", "-10"],
        vec!["rdf", elements, coords, "--r-max", "0"],
        vec!["rdf", elements, coords, "--r-max", "-1"],
        vec!["rdf", elements, coords, "--n-points", "1"],
        vec!["rdf", elements, coords, "--charges", "[0.0]"],
        vec!["rdf", "[]", "[]"],
        vec!["rdf", elements, "[0,0,0]"],
        vec!["rdf", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn getaway_handles_planar_molecules_and_validates_bonds() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["getaway", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let leverages = value["leverages"].as_array().unwrap();
    assert_eq!(leverages.len(), 3);
    for leverage in leverages {
        assert!((leverage.as_f64().unwrap() - 2.0 / 3.0).abs() < 1e-12);
    }
    assert!((value["hat_total"].as_f64().unwrap() - 1.0).abs() < 1e-12);
    assert!(value["r_total"].as_f64().unwrap() > 0.0);

    let explicit = Command::new(bin())
        .args(["getaway", elements, coords, "--bonds", "[[0,1],[0,2]]"])
        .output()
        .unwrap();
    assert_eq!(explicit.status.code(), Some(0));
    let explicit_value: serde_json::Value = serde_json::from_slice(&explicit.stdout).unwrap();
    assert_eq!(value["hat_total"], explicit_value["hat_total"]);

    for args in [
        vec!["getaway", "[]", "[]"],
        vec!["getaway", elements, "[0,0,0]"],
        vec!["getaway", elements, coords, "--max-lag", "0"],
        vec!["getaway", elements, coords, "--bonds", "[[0,9]]"],
        vec!["getaway", elements, coords, "--bonds", "[[0,0]]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "experimental-ani")]
#[test]
fn aevs_tm_reports_the_extended_layout_and_validates_elements() {
    let elements = "[8,1,1]";
    let coords = "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]";
    let out = Command::new(bin())
        .args(["aevs-tm", elements, coords])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["n_atoms"], 3);
    assert_eq!(value["aev_length"], 176256);
    let aevs = value["aevs"].as_array().unwrap();
    assert_eq!(aevs.len(), 3);
    assert_eq!(aevs[0].as_array().unwrap().len(), 176256);

    for args in [
        vec!["aevs-tm", "[]", "[]"],
        vec!["aevs-tm", elements, "[0,0,0]"],
        vec!["aevs-tm", "[119]", "[0,0,0]"],
        vec!["aevs-tm", "[2]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn random_forest_validates_the_training_matrix_and_hyperparameters() {
    let features = "[[1,2],[3,4],[5,6],[7,8]]";
    let targets = "[1,2,3,4]";
    let out = Command::new(bin())
        .args(["train-random-forest", features, targets])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["model_type"], "random_forest");
    assert_eq!(value["n_estimators"], 100);
    assert_eq!(value["predictions"].as_array().unwrap().len(), 4);
    assert!(value["train_rmse"].as_f64().unwrap().is_finite());

    for args in [
        vec!["train-random-forest", features, targets, "--n-trees", "0"],
        vec!["train-random-forest", features, targets, "--max-depth", "0"],
        vec![
            "train-random-forest",
            features,
            targets,
            "--min-samples-split",
            "1",
        ],
        vec![
            "train-random-forest",
            features,
            targets,
            "--min-samples-leaf",
            "0",
        ],
        vec![
            "train-random-forest",
            features,
            targets,
            "--sample-fraction",
            "0",
        ],
        vec![
            "train-random-forest",
            features,
            targets,
            "--sample-fraction",
            "1.5",
        ],
        vec![
            "train-random-forest",
            features,
            targets,
            "--sample-fraction",
            "-0.1",
        ],
        vec!["train-random-forest", "[[1,2],[3]]", "[1,2]"],
        vec!["train-random-forest", "[[1,2],[3,4]]", "[1]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn gradient_boosting_validates_the_training_matrix_and_hyperparameters() {
    let features = "[[1,2],[3,4],[5,6],[7,8]]";
    let targets = "[1,2,3,4]";
    let out = Command::new(bin())
        .args(["train-gradient-boosting", features, targets])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["model_type"], "gradient_boosting");
    assert_eq!(value["n_estimators"], 100);
    assert_eq!(value["predictions"].as_array().unwrap().len(), 4);
    assert!(value["train_rmse"].as_f64().unwrap().is_finite());

    for args in [
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--n-estimators",
            "0",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--learning-rate",
            "0",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--learning-rate",
            "-0.1",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--max-depth",
            "0",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--min-samples-split",
            "1",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--min-samples-leaf",
            "0",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--subsample",
            "0",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--subsample",
            "1.5",
        ],
        vec![
            "train-gradient-boosting",
            features,
            targets,
            "--subsample",
            "-0.1",
        ],
        vec!["train-gradient-boosting", "[[1,2],[3]]", "[1,2]"],
        vec!["train-gradient-boosting", "[[1,2],[3,4]]", "[1]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn assign_peaks_validates_frequency_intensity_and_mode_lengths() {
    let out = Command::new(bin())
        .args([
            "assign-peaks",
            "[1000.0,3000.0]",
            "[10.0,20.0]",
            "[6,6,8,1,1,1,1,1,1]",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["assignments"].as_array().unwrap().len(), 2);
    assert!(!value["functional_groups"].as_array().unwrap().is_empty());

    for args in [
        vec!["assign-peaks", "[1000]", "[10,20]", "[6]"],
        vec!["assign-peaks", "[]", "[]", "[6]"],
        vec!["assign-peaks", "[1000]", "[10]", "[]"],
        vec![
            "assign-peaks",
            "[1000]",
            "[10]",
            "[6]",
            "--mode-displacements",
            "[[[0,0,0]],[[0,0,0]]]",
        ],
        vec![
            "assign-peaks",
            "[1000]",
            "[10]",
            "[6]",
            "--mode-displacements",
            "[[[0,0]]]",
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn cell_validates_lattice_lengths_and_angles() {
    let out = Command::new(bin())
        .args(["cell", "--a", "5.43", "--b", "5.43", "--c", "5.43"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["volume"].as_f64().unwrap() - 160.103007).abs() < 1e-5);
    assert_eq!(value["lattice"][1][0], 0.0);
    assert_eq!(value["lattice"][2][2], 5.43);

    for args in [
        vec!["cell", "--a", "0", "--b", "5", "--c", "5"],
        vec!["cell", "--a", "-5", "--b", "5", "--c", "5"],
        vec!["cell", "--a", "5", "--b", "5", "--c", "5", "--alpha", "0"],
        vec!["cell", "--a", "5", "--b", "5", "--c", "5", "--gamma", "180"],
        vec![
            "cell", "--a", "5", "--b", "5", "--c", "5", "--alpha", "0", "--beta", "0", "--gamma",
            "0",
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn assemble_validates_topology_metal_cell_and_supercell() {
    let out = Command::new(bin())
        .args([
            "assemble",
            "--topology",
            "pcu",
            "--a",
            "10",
            "--metal",
            "30",
            "--geometry",
            "octahedral",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["atoms"].as_array().unwrap().len(), 7);
    assert_eq!(value["labels"].as_array().unwrap().len(), 7);
    assert_eq!(value["cell"]["lattice"][0][0], 10.0);
    for atom in value["atoms"].as_array().unwrap() {
        for coord in atom["frac_coords"].as_array().unwrap() {
            let coord = coord.as_f64().unwrap();
            assert!((0.0..1.0).contains(&coord), "{coord}");
        }
    }

    let supercell = Command::new(bin())
        .args(["assemble", "--supercell", "2"])
        .output()
        .unwrap();
    let supercell_value: serde_json::Value = serde_json::from_slice(&supercell.stdout).unwrap();
    assert_eq!(supercell_value["atoms"].as_array().unwrap().len(), 56);

    for args in [
        vec!["assemble", "--topology", "foo"],
        vec!["assemble", "--geometry", "foo"],
        vec!["assemble", "--a", "0"],
        vec!["assemble", "--a", "-10"],
        vec!["assemble", "--metal", "0"],
        vec!["assemble", "--metal", "119"],
        vec!["assemble", "--supercell", "0"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }

    let negative = Command::new(bin())
        .args(["assemble", "--supercell", "-1"])
        .output()
        .unwrap();
    assert_eq!(negative.status.code(), Some(2));
}

#[test]
fn space_group_lookup_and_listing_are_consistent() {
    let by_number = Command::new(bin())
        .args(["space-group", "--number", "14"])
        .output()
        .unwrap();
    assert_eq!(by_number.status.code(), Some(0));
    let number_value: serde_json::Value = serde_json::from_slice(&by_number.stdout).unwrap();
    assert_eq!(number_value["number"], 14);
    assert_eq!(number_value["symbol"], "P 21/c");
    assert_eq!(number_value["operations"].as_array().unwrap().len(), 4);

    let by_symbol = Command::new(bin())
        .args(["space-group", "--symbol", "P21/c"])
        .output()
        .unwrap();
    assert_eq!(by_symbol.status.code(), Some(0));
    let symbol_value: serde_json::Value = serde_json::from_slice(&by_symbol.stdout).unwrap();
    assert_eq!(symbol_value["number"], 14);

    let cubic = Command::new(bin())
        .args(["space-group", "--number", "225"])
        .output()
        .unwrap();
    let cubic_value: serde_json::Value = serde_json::from_slice(&cubic.stdout).unwrap();
    assert_eq!(cubic_value["operations"].as_array().unwrap().len(), 192);

    let all = Command::new(bin())
        .arg("all-space-groups")
        .output()
        .unwrap();
    assert_eq!(all.status.code(), Some(0));
    let all_value: serde_json::Value = serde_json::from_slice(&all.stdout).unwrap();
    let all = all_value.as_array().unwrap();
    assert_eq!(all.len(), 230);
    assert_eq!(all[0], serde_json::json!([1, "P 1"]));
    assert_eq!(all[229], serde_json::json!([230, "I a -3 d"]));

    for args in [
        vec!["space-group", "--number", "0"],
        vec!["space-group", "--number", "231"],
        vec!["space-group", "--symbol", "foo"],
        vec!["space-group"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
    for args in [
        vec!["space-group", "--number", "14", "--symbol", "P 1"],
        vec!["space-group", "--number", "-1"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(2));
    }
}

#[test]
fn periodic_molecule_validates_cells_coordinates_and_tolerance() {
    let elements = "[6,6]";
    let frac = "[[0,0,0],[0.5,0.5,0.5]]";
    let out = Command::new(bin())
        .args([
            "periodic-molecule",
            elements,
            frac,
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["n_atoms"], 2);
    assert_eq!(value["cart_coords"][1], serde_json::json!([2.5, 2.5, 2.5]));
    assert_eq!(value["cell"]["lattice"][0][0], 5.0);

    for args in [
        vec![
            "periodic-molecule",
            "[]",
            "[]",
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
        ],
        vec![
            "periodic-molecule",
            elements,
            "[[0,0,0]]",
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
        ],
        vec![
            "periodic-molecule",
            "[6]",
            "[[0,0,0],[0.5,0.5,0.5]]",
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
        ],
        vec![
            "periodic-molecule",
            "[119]",
            "[[0,0,0]]",
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
        ],
        vec![
            "periodic-molecule",
            elements,
            frac,
            "--a",
            "0",
            "--b",
            "5",
            "--c",
            "5",
        ],
        vec![
            "periodic-molecule",
            elements,
            frac,
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
            "--alpha",
            "0",
        ],
        vec![
            "periodic-molecule",
            elements,
            frac,
            "--a",
            "5",
            "--b",
            "5",
            "--c",
            "5",
            "--bond-tolerance",
            "-0.1",
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn hapticity_detects_a_metallocene_and_validates_bonds() {
    let water = Command::new(bin())
        .args([
            "hapticity",
            "[8,1,1]",
            "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]",
        ])
        .output()
        .unwrap();
    assert_eq!(water.status.code(), Some(0));
    let water_value: serde_json::Value = serde_json::from_slice(&water.stdout).unwrap();
    assert_eq!(water_value["interactions"].as_array().unwrap().len(), 0);

    let mut coords = vec![0.0f64, 0.0, 0.0];
    for (z, phase) in [(1.65f64, 0.0f64), (-1.65, 36.0)] {
        for k in 0..5 {
            let angle = (phase + 72.0 * k as f64).to_radians();
            coords.extend_from_slice(&[1.2 * angle.cos(), 1.2 * angle.sin(), z]);
        }
    }
    let mut bonds = Vec::new();
    for offset in [1usize, 6] {
        for k in 0..5 {
            bonds.push([offset + k, offset + (k + 1) % 5]);
        }
    }
    let elements =
        serde_json::to_string(&[26u8].iter().chain([6u8; 10].iter()).collect::<Vec<_>>()).unwrap();
    let coords = serde_json::to_string(&coords).unwrap();
    let bonds = serde_json::to_string(&bonds).unwrap();
    let out = Command::new(bin())
        .args(["hapticity", &elements, &coords, "--bonds", &bonds])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["is_metallocene"], true);
    assert_eq!(value["n_interactions"], 2);
    for interaction in value["interactions"].as_array().unwrap() {
        assert_eq!(interaction["hapticity"], 5);
    }

    for args in [
        vec!["hapticity", "[]", "[]"],
        vec!["hapticity", "[8,1,1]", "[0,0,0]"],
        vec![
            "hapticity",
            "[8,1,1]",
            "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]",
            "--bonds",
            "[[0,9]]",
        ],
        vec![
            "hapticity",
            "[8,1,1]",
            "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]",
            "--bonds",
            "[[0,0]]",
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn cif_expand_symmetry_lists_the_whole_cell() {
    let path = std::env::temp_dir().join(format!("sci_form_symmetry_{}.cif", std::process::id()));
    std::fs::write(
        &path,
        "data_NaCl\n_cell_length_a 5.64\n_cell_length_b 5.64\n_cell_length_c 5.64\n_symmetry_space_group_name_H-M 'F m -3 m'\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nNa1 0 0 0\nCl1 0.5 0.5 0.5\n",
    )
    .unwrap();
    for (extra, atoms) in [(None, 2), (Some("--expand-symmetry"), 8)] {
        let out = Command::new(bin())
            .arg("parse-cif")
            .args(extra)
            .arg(&path)
            .output()
            .unwrap();
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["atom_sites"].as_array().unwrap().len(), atoms);
    }
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn cif_parse_write_roundtrip_and_validation() {
    use std::io::Write;
    use std::process::Stdio;

    let cif = "data_test\n_cell_length_a 5.0\n_cell_length_b 5.0\n_cell_length_c 5.0\n_cell_angle_alpha 90.0\n_cell_angle_beta 90.0\n_cell_angle_gamma 90.0\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nNa1 Na 0.0 0.0 0.0 1.0\n";
    let mut child = Command::new(bin())
        .args(["parse-cif", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(cif.as_bytes())
        .unwrap();
    let parsed = child.wait_with_output().unwrap();
    assert_eq!(parsed.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&parsed.stdout).unwrap();
    assert_eq!(value["cell_params"]["a"], 5.0);
    assert_eq!(value["atom_sites"][0]["atomic_number"], 11);

    let mut child = Command::new(bin())
        .args(["write-cif", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(&parsed.stdout)
        .unwrap();
    let written = child.wait_with_output().unwrap();
    assert_eq!(written.status.code(), Some(0));
    let written_text = String::from_utf8_lossy(&written.stdout);
    assert!(written_text.contains("_cell_length_a"));
    assert!(written_text.contains("Na1"));

    let mut child = Command::new(bin())
        .args(["parse-cif", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(&written.stdout)
        .unwrap();
    let roundtrip = child.wait_with_output().unwrap();
    let roundtrip_value: serde_json::Value = serde_json::from_slice(&roundtrip.stdout).unwrap();
    assert_eq!(roundtrip_value["atom_sites"][0]["label"], "Na1");

    for bad in [
        "data_t\n_cell_length_b 5\n_cell_length_c 5\n",
        "data_t\n_cell_length_a 0\n_cell_length_b 5\n_cell_length_c 5\n",
        "data_t\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 5\n",
        "data_t\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 5\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nXx1 Xx 0 0 0\n",
        "data_t\n_cell_length_a 5\n_cell_length_b 5\n_cell_length_c 5\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nNa1 Na 0 0 0 -1\n",
    ] {
        let mut child = Command::new(bin())
            .args(["parse-cif", "-"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.as_mut().unwrap().write_all(bad.as_bytes()).unwrap();
        let out = child.wait_with_output().unwrap();
        assert_eq!(out.status.code(), Some(1), "{bad}");
    }

    let mut child = Command::new(bin())
        .args(["write-cif", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.as_mut().unwrap().write_all(b"{}").unwrap();
    let out = child.wait_with_output().unwrap();
    assert_eq!(out.status.code(), Some(1));
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn kmesh_reports_full_points_and_validates_centering() {
    let out = Command::new(bin()).arg("kmesh").output().unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["grid"], serde_json::json!([4, 4, 1]));
    assert_eq!(value["n_points"], 16);
    assert_eq!(value["centering"], "monkhorst-pack");
    let points = value["points"].as_array().unwrap();
    assert_eq!(points.len(), 16);
    let sum: f64 = points.iter().map(|p| p["weight"].as_f64().unwrap()).sum();
    assert!((sum - 1.0).abs() < 1e-12);

    let gamma = Command::new(bin())
        .args([
            "kmesh",
            "--nx",
            "3",
            "--ny",
            "3",
            "--nz",
            "1",
            "--centering",
            "Gamma",
        ])
        .output()
        .unwrap();
    assert_eq!(gamma.status.code(), Some(0));
    let gamma_value: serde_json::Value = serde_json::from_slice(&gamma.stdout).unwrap();
    assert_eq!(gamma_value["centering"], "gamma");
    assert!(gamma_value["points"]
        .as_array()
        .unwrap()
        .iter()
        .any(|p| p["fractional"] == serde_json::json!([0.0, 0.0, 0.0])));

    let upper = Command::new(bin())
        .args(["kmesh", "--centering", "MP"])
        .output()
        .unwrap();
    assert_eq!(upper.status.code(), Some(0));

    for args in [
        vec!["kmesh", "--nx", "0"],
        vec!["kmesh", "--ny", "0"],
        vec!["kmesh", "--nz", "0"],
        vec!["kmesh", "--centering", "foo"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn periodic_dos_reports_a_nonzero_spectrum_and_validates_the_window() {
    let h = "[{\"matrix\":[[-1.0,-0.2],[-0.2,-0.6]],\"translation\":[0,0,0]},{\"matrix\":[[-0.3,0.0],[0.0,-0.2]],\"translation\":[1,0,0]},{\"matrix\":[[-0.3,0.0],[0.0,-0.2]],\"translation\":[-1,0,0]}]";
    let out = Command::new(bin())
        .args([
            "compute-periodic-dos",
            h,
            "--nx",
            "4",
            "--ny",
            "1",
            "--nz",
            "1",
            "--e-min=-3",
            "--e-max=1",
            "--n-points",
            "20",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["energies_ev"].as_array().unwrap().len(), 20);
    assert_eq!(value["total_dos"].as_array().unwrap().len(), 20);
    assert_eq!(value["n_kpoints"], 4);
    assert!(value["total_dos"]
        .as_array()
        .unwrap()
        .iter()
        .any(|v| v.as_f64().unwrap() > 1e-9));

    for args in [
        vec!["compute-periodic-dos", h, "--order", "0"],
        vec!["compute-periodic-dos", h, "--e-min", "1", "--e-max", "1"],
        vec!["compute-periodic-dos", h, "--e-min", "2", "--e-max", "1"],
        vec!["compute-periodic-dos", h, "--n-points", "1"],
        vec!["compute-periodic-dos", h, "--nx", "0"],
        vec!["compute-periodic-dos", h, "--centering", "foo"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn periodic_randnla_reports_dispersion_and_validates_sketch_size() {
    let h = "[{\"matrix\":[[-1.0,-0.2],[-0.2,-0.6]],\"translation\":[0,0,0]},{\"matrix\":[[-0.3,0.0],[0.0,-0.2]],\"translation\":[1,0,0]},{\"matrix\":[[-0.3,0.0],[0.0,-0.2]],\"translation\":[-1,0,0]}]";
    let s = "[{\"matrix\":[[1.0,0.0],[0.0,1.0]],\"translation\":[0,0,0]}]";
    let out = Command::new(bin())
        .args([
            "solve-periodic-randnla",
            h,
            s,
            "--n-electrons",
            "2",
            "--nx",
            "4",
            "--ny",
            "1",
            "--nz",
            "1",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["n_kpoints"], 4);
    assert_eq!(value["kpoint_results"].as_array().unwrap().len(), 4);
    assert!((value["band_gap_ev"].as_f64().unwrap() - 0.476301285963152).abs() < 1e-12);
    assert_eq!(value["used_fallback"], false);

    for args in [
        vec!["solve-periodic-randnla", h, s, "--sketch-size", "0"],
        vec!["solve-periodic-randnla", h, s, "--n-electrons", "0"],
        vec!["solve-periodic-randnla", h, s, "--n-electrons", "5"],
        vec!["solve-periodic-randnla", h, s, "--nx", "0"],
        vec!["solve-periodic-randnla", h, s, "--centering", "foo"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn bloch_phase_matches_the_definition_and_accepts_negative_indices() {
    let out = Command::new(bin())
        .args(["bloch-phase", "--k-x", "0.5"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["k"], serde_json::json!([0.5, 0.0, 0.0]));
    assert_eq!(value["translation"], serde_json::json!([1, 0, 0]));
    assert!((value["cos"].as_f64().unwrap() + 1.0).abs() < 1e-12);
    assert!(value["sin"].as_f64().unwrap().abs() < 1e-12);

    let negative = Command::new(bin())
        .args(["bloch-phase", "--k-x", "-0.25", "--t-x", "2"])
        .output()
        .unwrap();
    assert_eq!(negative.status.code(), Some(0));
    let negative_value: serde_json::Value = serde_json::from_slice(&negative.stdout).unwrap();
    assert_eq!(negative_value["translation"], serde_json::json!([2, 0, 0]));
    assert!((negative_value["cos"].as_f64().unwrap() + 1.0).abs() < 1e-12);

    let diagonal = Command::new(bin())
        .args([
            "bloch-phase",
            "--k-x",
            "0.1",
            "--k-y",
            "0.2",
            "--k-z",
            "0.3",
            "--t-x",
            "1",
            "--t-y",
            "1",
            "--t-z",
            "1",
        ])
        .output()
        .unwrap();
    let diagonal_value: serde_json::Value = serde_json::from_slice(&diagonal.stdout).unwrap();
    assert!((diagonal_value["cos"].as_f64().unwrap() + 0.8090169943749472).abs() < 1e-12);
    assert!((diagonal_value["sin"].as_f64().unwrap() + 0.5877852522924734).abs() < 1e-12);

    for coordinate in ["nan", "inf"] {
        let out = Command::new(bin())
            .args(["bloch-phase", "--k-x", coordinate])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn build_bloch_hamiltonian_uses_the_cosine_sum_and_validates_blocks() {
    let h = "[{\"matrix\":[[-1.0]],\"translation\":[0,0,0]},{\"matrix\":[[-0.5]],\"translation\":[1,0,0]},{\"matrix\":[[-0.5]],\"translation\":[-1,0,0]}]";
    for (k, expected) in [("0.0", -2.0), ("0.25", -1.0), ("0.5", 0.0), ("-0.25", -1.0)] {
        let out = Command::new(bin())
            .args(["build-bloch-hamiltonian", h, "--k-x", k])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "k={k}");
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["n_basis"], 1);
        assert_eq!(value["matrix_shape"], serde_json::json!([1, 1]));
        assert!((value["matrix"][0][0].as_f64().unwrap() - expected).abs() < 1e-12);
        assert!((value["eigenvalues"][0].as_f64().unwrap() - expected).abs() < 1e-12);
    }

    for args in [
        vec!["build-bloch-hamiltonian", "[]"],
        vec![
            "build-bloch-hamiltonian",
            "[{\"matrix\":[[1.0,2.0],[3.0]],\"translation\":[0,0,0]}]",
        ],
        vec![
            "build-bloch-hamiltonian",
            "[{\"matrix\":[[1.0]],\"translation\":[0,0,0]},{\"matrix\":[[1.0,2.0],[3.0,4.0]],\"translation\":[1,0,0]}]",
        ],
        vec![
            "build-bloch-hamiltonian",
            "[{\"matrix\":[[1.0]],\"translation\":[0,0]}]",
        ],
        vec!["build-bloch-hamiltonian", h, "--k-x", "nan"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn assemble_periodic_operators_uses_identity_overlap_and_reports_every_k_point() {
    let h = "[{\"matrix\":[[-1.0]],\"translation\":[0,0,0]},{\"matrix\":[[-0.5]],\"translation\":[1,0,0]},{\"matrix\":[[-0.5]],\"translation\":[-1,0,0]}]";
    let out = Command::new(bin())
        .args([
            "assemble-periodic-operators",
            h,
            "--nx",
            "2",
            "--ny",
            "1",
            "--nz",
            "1",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["n_kpoints"], 2);
    assert_eq!(value["n_basis"], 1);
    assert_eq!(value["assembled"], true);
    assert_eq!(value["kpoints"].as_array().unwrap().len(), 2);
    assert_eq!(value["overlaps"], serde_json::json!([[[1.0]], [[1.0]]]));
    assert_eq!(
        value["hamiltonians"],
        serde_json::json!([[[-1.0]], [[-1.0]]])
    );

    let h2 = "[{\"matrix\":[[-1.0,0.0],[0.0,-0.5]],\"translation\":[0,0,0]}]";
    let s2 = "[{\"matrix\":[[1.0,0.0],[0.0,1.0]],\"translation\":[0,0,0]}]";
    let with_overlap = Command::new(bin())
        .args([
            "assemble-periodic-operators",
            h2,
            s2,
            "--nx",
            "2",
            "--ny",
            "1",
            "--nz",
            "1",
        ])
        .output()
        .unwrap();
    assert_eq!(with_overlap.status.code(), Some(0));
    let with_overlap_value: serde_json::Value =
        serde_json::from_slice(&with_overlap.stdout).unwrap();
    assert_eq!(with_overlap_value["n_basis"], 2);
    assert_eq!(
        with_overlap_value["overlaps"],
        serde_json::json!([[[1.0, 0.0], [0.0, 1.0]], [[1.0, 0.0], [0.0, 1.0]]])
    );

    for args in [
        vec!["assemble-periodic-operators", "[]"],
        vec!["assemble-periodic-operators", h2, s2, "--nx", "0"],
        vec!["assemble-periodic-operators", h2, s2, "--centering", "foo"],
        vec![
            "assemble-periodic-operators",
            "[{\"matrix\":[[1.0]],\"translation\":[0,0,0]},{\"matrix\":[[1.0,2.0],[3.0,4.0]],\"translation\":[1,0,0]}]",
        ],
        vec!["assemble-periodic-operators", h2, "[{\"matrix\":[[1.0]],\"translation\":[0,0,0]}]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn validate_electron_count_uses_spin_degenerate_capacity_and_positive_dimensions() {
    for (electrons, bands, kpoints, valid) in [
        (2, 4, 8, true),
        (64, 4, 8, true),
        (65, 4, 8, false),
        (0, 4, 8, true),
        (0, 0, 8, false),
        (0, 4, 0, false),
    ] {
        let out = Command::new(bin())
            .args([
                "validate-electron-count",
                "--n-electrons",
                &electrons.to_string(),
                "--n-bands",
                &bands.to_string(),
                "--n-kpoints",
                &kpoints.to_string(),
            ])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0));
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(
            value["valid"], valid,
            "electrons={electrons}, bands={bands}, kpoints={kpoints}"
        );
    }

    for args in [
        vec!["validate-electron-count"],
        vec![
            "validate-electron-count",
            "--n-electrons",
            "-1",
            "--n-bands",
            "4",
            "--n-kpoints",
            "8",
        ],
        vec![
            "validate-electron-count",
            "--n-electrons",
            "2",
            "--n-bands",
            "4",
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(2));
    }
}

#[cfg(feature = "alpha-edl")]
#[test]
fn edl_commands_take_surface_potentials_for_every_model() {
    let profile = Command::new(bin())
        .args(["edl-profile", "--model", "gcs", "--potential", "0.05"])
        .output()
        .unwrap();
    assert_eq!(profile.status.code(), Some(0));
    let profile_value: serde_json::Value = serde_json::from_slice(&profile.stdout).unwrap();
    assert!((profile_value["total_interfacial_drop_v"].as_f64().unwrap() - 0.05).abs() < 1e-9);
    assert!(
        profile_value["capacitance_total_f_per_m2"]
            .as_f64()
            .unwrap()
            > 0.0
    );
    assert!(
        (profile_value["surface_charge_c_per_m2"].as_f64().unwrap() - 0.007119727237821016).abs()
            < 1e-12
    );
    assert_eq!(
        profile_value["distance_axis_angstrom"]
            .as_array()
            .unwrap()
            .len(),
        128
    );

    let helmholtz = Command::new(bin())
        .args(["edl-helmholtz", "--potential", "0.1"])
        .output()
        .unwrap();
    assert_eq!(helmholtz.status.code(), Some(0));
    let helmholtz_value: serde_json::Value = serde_json::from_slice(&helmholtz.stdout).unwrap();
    assert!((helmholtz_value["total_drop_v"].as_f64().unwrap() - 0.1).abs() < 1e-12);
    assert!(
        (helmholtz_value["capacitance_f_per_m2"].as_f64().unwrap() - 0.177083756256).abs() < 1e-12
    );
    assert!(
        (helmholtz_value["surface_charge_c_per_m2"].as_f64().unwrap() - 0.0177083756256).abs()
            < 1e-12
    );

    let gc = Command::new(bin())
        .args(["edl-gouy-chapman", "--potential", "0.1"])
        .output()
        .unwrap();
    assert_eq!(gc.status.code(), Some(0));
    let gc_value: serde_json::Value = serde_json::from_slice(&gc.stdout).unwrap();
    assert!((gc_value["total_drop_v"].as_f64().unwrap() - 0.1).abs() < 1e-12);
    assert!(
        (gc_value["surface_charge_c_per_m2"].as_f64().unwrap() - 0.12731570950368584).abs() < 1e-12
    );

    let gcs = Command::new(bin())
        .args(["edl-gcs", "--potential", "0.1"])
        .output()
        .unwrap();
    assert_eq!(gcs.status.code(), Some(0));
    let gcs_value: serde_json::Value = serde_json::from_slice(&gcs.stdout).unwrap();
    let compact = gcs_value["compact_layer_drop_v"].as_f64().unwrap();
    let diffuse = gcs_value["diffuse_layer_drop_v"].as_f64().unwrap();
    assert!((compact + diffuse - 0.1).abs() < 1e-9);
    assert!((gcs_value["total_drop_v"].as_f64().unwrap() - 0.1).abs() < 1e-9);
    assert!(compact > 0.0 && diffuse > 0.0);

    let negative = Command::new(bin())
        .args(["edl-helmholtz", "--potential", "-0.1"])
        .output()
        .unwrap();
    assert_eq!(negative.status.code(), Some(0));
    let negative_value: serde_json::Value = serde_json::from_slice(&negative.stdout).unwrap();
    assert!((negative_value["total_drop_v"].as_f64().unwrap() + 0.1).abs() < 1e-12);
    assert!(negative_value["surface_charge_c_per_m2"].as_f64().unwrap() < 0.0);

    let scan = Command::new(bin())
        .args([
            "edl-capacitance-scan",
            "--v-min=-0.1",
            "--v-max=0.1",
            "-n",
            "5",
        ])
        .output()
        .unwrap();
    assert_eq!(scan.status.code(), Some(0));
    let scan_value: Vec<(f64, f64)> = serde_json::from_slice(&scan.stdout).unwrap();
    assert_eq!(scan_value.len(), 5);
    assert!((scan_value[0].0 + 0.1).abs() < 1e-12);
    assert!((scan_value[4].0 - 0.1).abs() < 1e-12);
    assert!((scan_value[0].1 - scan_value[4].1).abs() < 1e-9);
    assert!(scan_value[2].1 < scan_value[0].1);
}

#[cfg(feature = "alpha-edl")]
#[test]
fn edl_commands_reject_invalid_configurations() {
    for args in [
        vec!["edl-profile", "--model", "foo"],
        vec!["edl-profile", "--potential", "nan"],
        vec!["edl-profile", "--ionic-strength", "0"],
        vec!["edl-profile", "--temperature", "-1"],
        vec!["edl-profile", "--n-points", "1"],
        vec!["edl-profile", "--extent", "0"],
        vec!["edl-helmholtz", "--potential", "inf"],
        vec!["edl-gouy-chapman", "--ionic-strength", "-0.1"],
        vec!["edl-gcs", "--stern-thickness", "0"],
        vec!["edl-capacitance-scan", "--n-points", "1"],
        vec!["edl-capacitance-scan", "--v-min", "nan"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(all(feature = "alpha-render-bridge", feature = "alpha-edl"))]
#[test]
fn edl_charts_use_potential_series_and_validate_inputs() {
    let profile = Command::new(bin())
        .args(["edl-chart", "--potential", "-0.1"])
        .output()
        .unwrap();
    assert_eq!(profile.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&profile.stdout).unwrap();
    assert_eq!(value["series_count"], 2);
    assert_eq!(value["series"][0]["series_id"], "potential");
    assert_eq!(value["series"][1]["series_id"], "charge_density");
    assert_eq!(value["series"][0]["x"].as_array().unwrap().len(), 128);
    assert!(value["series"][0]["y"][0].as_f64().unwrap() < 0.0);

    let capacitance = Command::new(bin())
        .args([
            "capacitance-chart",
            "-n",
            "5",
            "--model",
            "gcs",
            "--v-min=-0.1",
            "--v-max=0.1",
        ])
        .output()
        .unwrap();
    assert_eq!(capacitance.status.code(), Some(0));
    let capacitance_value: serde_json::Value = serde_json::from_slice(&capacitance.stdout).unwrap();
    let charges = capacitance_value["series"][0]["y"].as_array().unwrap();
    assert!(charges[0].as_f64().unwrap() < 0.0);
    assert!(charges[2].as_f64().unwrap().abs() < 1e-12);
    assert!(charges[4].as_f64().unwrap() > 0.0);
    assert!(
        (charges[4].as_f64().unwrap() - 0.014287717523357864).abs() < 1e-12,
        "charge = {}",
        charges[4]
    );
    let capacitances = capacitance_value["series"][1]["y"].as_array().unwrap();
    assert!((capacitances[0].as_f64().unwrap() - capacitances[4].as_f64().unwrap()).abs() < 1e-12);
    assert!(capacitances[2].as_f64().unwrap() < capacitances[0].as_f64().unwrap());

    for args in [
        vec!["edl-chart", "--potential", "nan"],
        vec!["edl-chart", "--ionic-strength", "0"],
        vec!["capacitance-chart", "-n", "1"],
        vec!["capacitance-chart", "--v-min", "nan"],
        vec!["capacitance-chart", "-n", "3", "--model", "foo"],
        vec!["capacitance-chart", "-n", "3", "-i", "0"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(all(feature = "alpha-render-bridge", feature = "alpha-kinetics"))]
#[test]
fn kinetics_charts_validate_rates_temperatures_and_frames() {
    let arrhenius = Command::new(bin())
        .args([
            "arrhenius-chart",
            "--temperatures",
            "[300,400,500]",
            "--rates",
            "[0.001,0.1,5.0]",
        ])
        .output()
        .unwrap();
    assert_eq!(arrhenius.status.code(), Some(0));
    let arrhenius_value: serde_json::Value = serde_json::from_slice(&arrhenius.stdout).unwrap();
    let series = &arrhenius_value["series"][0];
    assert_eq!(series["series_id"], "arrhenius");
    assert_eq!(series["x"], serde_json::json!([1000.0 / 300.0, 2.5, 2.0]));
    assert!(series["y"][0].as_f64().unwrap() < series["y"][2].as_f64().unwrap());

    let thermal = Command::new(bin())
        .args([
            "thermal-prop-chart",
            "--activation-free-energy",
            "0.5",
            "--reaction-free-energy",
            "-0.1",
            "--temperatures",
            "[300,400]",
        ])
        .output()
        .unwrap();
    assert_eq!(thermal.status.code(), Some(0));
    let thermal_value: serde_json::Value = serde_json::from_slice(&thermal.stdout).unwrap();
    assert_eq!(thermal_value["series_count"], 2);
    assert_eq!(
        thermal_value["series"][1]["series_id"],
        "equilibrium_constant"
    );

    let portrait = Command::new(bin())
        .args(["phase-portrait-chart", "--n-steps", "5"])
        .output()
        .unwrap();
    assert_eq!(portrait.status.code(), Some(0));
    let portrait_value: serde_json::Value = serde_json::from_slice(&portrait.stdout).unwrap();
    assert_eq!(
        portrait_value["series"][0]["x"].as_array().unwrap().len(),
        5
    );

    let network = "{\"species\":[\"A\",\"B\"],\"steps\":[{\"step_id\":\"A->B\",\"activation_free_energy_ev\":0.5,\"reaction_free_energy_ev\":-0.1,\"prefactor_s_inv\":null}],\"stoichiometry\":[[[0,-1.0],[1,1.0]]],\"initial_populations\":[1.0,0.0],\"total_time_s\":0.001,\"n_frames\":10,\"state\":{\"temperature_k\":298.15,\"pressure_bar\":1.0}}";
    let override_frames = Command::new(bin())
        .args([
            "phase-portrait-chart",
            "--network",
            network,
            "--n-steps",
            "3",
        ])
        .output()
        .unwrap();
    assert_eq!(override_frames.status.code(), Some(0));
    let override_value: serde_json::Value =
        serde_json::from_slice(&override_frames.stdout).unwrap();
    assert_eq!(
        override_value["series"][0]["x"].as_array().unwrap().len(),
        3
    );

    for args in [
        vec![
            "arrhenius-chart",
            "--temperatures",
            "[0,400]",
            "--rates",
            "[1,2]",
        ],
        vec![
            "arrhenius-chart",
            "--temperatures",
            "[300,400]",
            "--rates",
            "[0,2]",
        ],
        vec!["arrhenius-chart", "--temperatures", "[]", "--rates", "[]"],
        vec![
            "arrhenius-chart",
            "--temperatures",
            "[300,400]",
            "--rates",
            "[1]",
        ],
        vec![
            "thermal-prop-chart",
            "--activation-free-energy",
            "-0.1",
            "--reaction-free-energy",
            "0.1",
            "--temperatures",
            "[300]",
        ],
        vec![
            "thermal-prop-chart",
            "--activation-free-energy",
            "0.5",
            "--reaction-free-energy",
            "0.1",
            "--temperatures",
            "[]",
        ],
        vec!["phase-portrait-chart", "--n-steps", "1"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(all(feature = "alpha-render-bridge", feature = "alpha-periodic-linear"))]
#[test]
fn periodic_charts_validate_grids_and_arrays() {
    let band = Command::new(bin())
        .args([
            "band-structure-chart",
            "[6]",
            "[0,0,0]",
            "[3,0,0,0,3,0,0,0,3]",
            "--n-kpoints-per-segment",
            "3",
        ])
        .output()
        .unwrap();
    assert_eq!(band.status.code(), Some(0));
    let band_value: serde_json::Value = serde_json::from_slice(&band.stdout).unwrap();
    assert_eq!(band_value["title"], "Band Structure");
    assert_eq!(band_value["series_count"], 4);
    assert_eq!(band_value["series"][0]["x"].as_array().unwrap().len(), 10);

    let dos = Command::new(bin())
        .args([
            "dos-chart",
            "--energies",
            "[-1,0,1]",
            "--dos-values",
            "[0.1,0.5,0.1]",
        ])
        .output()
        .unwrap();
    assert_eq!(dos.status.code(), Some(0));
    let dos_value: serde_json::Value = serde_json::from_slice(&dos.stdout).unwrap();
    assert_eq!(
        dos_value["series"][0]["x"],
        serde_json::json!([-1.0, 0.0, 1.0])
    );

    let path = Command::new(bin())
        .args(["kpoint-path-chart", "--n-points-per-segment", "5"])
        .output()
        .unwrap();
    assert_eq!(path.status.code(), Some(0));
    let path_value: serde_json::Value = serde_json::from_slice(&path.stdout).unwrap();
    assert_eq!(path_value["series_count"], 3);
    assert_eq!(path_value["series"][0]["x"].as_array().unwrap().len(), 16);

    let chain = "[{\"matrix\":[[-1.0]],\"translation\":[0,0,0]},{\"matrix\":[[-0.5]],\"translation\":[1,0,0]},{\"matrix\":[[-0.5]],\"translation\":[-1,0,0]}]";
    let fermi = Command::new(bin())
        .args([
            "fermi-surface-chart",
            chain,
            "--fermi-energy-ev",
            "-1.0",
            "--n-kx",
            "4",
            "--n-ky",
            "4",
        ])
        .output()
        .unwrap();
    assert_eq!(fermi.status.code(), Some(0));
    let fermi_value: serde_json::Value = serde_json::from_slice(&fermi.stdout).unwrap();
    assert_eq!(fermi_value["series_count"], 1);

    for args in [
        vec![
            "band-structure-chart",
            "[6]",
            "[0,0]",
            "[3,0,0,0,3,0,0,0,3]",
        ],
        vec![
            "band-structure-chart",
            "[6]",
            "[0,0,0]",
            "[3,0,0,0,3,0,0,0,3]",
            "--n-kpoints-per-segment",
            "0",
        ],
        vec!["band-structure-chart", "[]", "[]", "[3,0,0,0,3,0,0,0,3]"],
        vec!["dos-chart", "--energies", "[0,1]", "--dos-values", "[1]"],
        vec!["dos-chart", "--energies", "[1,0]", "--dos-values", "[1,1]"],
        vec!["dos-chart", "--energies", "[0,1]", "--dos-values", "[-1,1]"],
        vec!["kpoint-path-chart", "--n-points-per-segment", "0"],
        vec!["fermi-surface-chart", chain, "--n-kx", "1"],
        vec!["fermi-surface-chart", chain, "--fermi-energy-ev", "nan"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(all(feature = "alpha-render-bridge", feature = "alpha-gsm"))]
#[test]
fn gsm_charts_report_paths_and_validate_inputs() {
    let coords = "[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]";
    let trajectory = Command::new(bin())
        .args(["trajectory-chart", "CCO", coords, coords])
        .output()
        .unwrap();
    assert_eq!(trajectory.status.code(), Some(0));
    let trajectory_value: serde_json::Value = serde_json::from_slice(&trajectory.stdout).unwrap();
    assert_eq!(trajectory_value["title"], "GSM Trajectory");
    assert_eq!(trajectory_value["series_count"], 2);
    assert_eq!(
        trajectory_value["series"][0]["x"],
        trajectory_value["series"][1]["x"]
    );

    let reaction = Command::new(bin())
        .args(["reaction-coordinate-chart", "CCO", coords, coords])
        .output()
        .unwrap();
    assert_eq!(reaction.status.code(), Some(0));
    let reaction_value: serde_json::Value = serde_json::from_slice(&reaction.stdout).unwrap();
    assert_eq!(
        reaction_value["series"][0]["series_id"],
        "reaction_coordinate"
    );
    assert_eq!(
        reaction_value["series"][0]["x"].as_array().unwrap().len(),
        reaction_value["series"][0]["y"].as_array().unwrap().len()
    );

    for args in [
        vec!["trajectory-chart", "not_a_smiles", coords, coords],
        vec!["trajectory-chart", "CCO", "[0,0,0]", coords],
        vec!["trajectory-chart", "CCO", coords, coords, "--method", "foo"],
        vec!["reaction-coordinate-chart", "not_a_smiles", coords, coords],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn chart_serialization_round_trips_and_rejects_invalid_payloads() {
    let chart = "{\"title\":\"t\",\"series\":[{\"series_id\":\"s\",\"label\":\"S\",\"x\":[0,1],\"y\":[0,1],\"x_unit\":\"V\",\"y_unit\":\"A\"}]}";
    let to_json = Command::new(bin())
        .args(["chart-to-json", chart])
        .output()
        .unwrap();
    assert_eq!(to_json.status.code(), Some(0));
    let wrapped: serde_json::Value = serde_json::from_slice(&to_json.stdout).unwrap();
    assert_eq!(wrapped["format"], "json");
    assert_eq!(wrapped["version"], "1.0");
    assert_eq!(wrapped["data"]["title"], "t");

    let from_wrapper = Command::new(bin())
        .args(["chart-from-json", &serde_json::to_string(&wrapped).unwrap()])
        .output()
        .unwrap();
    assert_eq!(from_wrapper.status.code(), Some(0));
    let round_tripped: serde_json::Value = serde_json::from_slice(&from_wrapper.stdout).unwrap();
    assert_eq!(round_tripped["series"][0]["series_id"], "s");

    let validate = Command::new(bin())
        .args(["validate-chart-schema", chart])
        .output()
        .unwrap();
    assert_eq!(validate.status.code(), Some(0));
    let validate_value: serde_json::Value = serde_json::from_slice(&validate.stdout).unwrap();
    assert_eq!(validate_value["valid"], true);

    use std::io::Write;
    use std::process::Stdio;
    let mut child = Command::new(bin())
        .arg("chart-from-json")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .as_mut()
        .unwrap()
        .write_all(chart.as_bytes())
        .unwrap();
    let stdin_out = child.wait_with_output().unwrap();
    assert_eq!(stdin_out.status.code(), Some(0));
    assert!(serde_json::from_slice::<serde_json::Value>(&stdin_out.stdout).is_ok());

    let mismatch = "{\"title\":\"t\",\"series\":[{\"series_id\":\"s\",\"label\":\"S\",\"x\":[0,1],\"y\":[0],\"x_unit\":\"V\",\"y_unit\":\"A\"}]}";
    let duplicate = "{\"title\":\"t\",\"series\":[{\"series_id\":\"s\",\"label\":\"S\",\"x\":[0],\"y\":[0],\"x_unit\":\"V\",\"y_unit\":\"A\"},{\"series_id\":\"s\",\"label\":\"T\",\"x\":[0],\"y\":[0],\"x_unit\":\"V\",\"y_unit\":\"A\"}]}";
    let empty_id = "{\"title\":\"t\",\"series\":[{\"series_id\":\"\",\"label\":\"S\",\"x\":[],\"y\":[],\"x_unit\":\"\",\"y_unit\":\"\"}]}";
    for payload in [mismatch, duplicate, empty_id] {
        let out = Command::new(bin())
            .args(["chart-to-json", payload])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
        let out = Command::new(bin())
            .args(["chart-from-json", payload])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
        let out = Command::new(bin())
            .args(["validate-chart-schema", payload])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0));
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["valid"], false);
    }
}

#[cfg(feature = "alpha-redox-pka")]
#[test]
fn pka_and_redox_report_relative_cycles_and_validate_inputs() {
    let acid = "CC(=O)O";
    let base = "CC(=O)[O-]";
    let pka = Command::new(bin())
        .args([
            "pka",
            acid,
            base,
            "--reference-acid",
            acid,
            "--reference-base",
            base,
            "--reference-pka",
            "4.76",
            "--n-conformers",
            "1",
        ])
        .output()
        .unwrap();
    assert_eq!(pka.status.code(), Some(0));
    let pka_value: serde_json::Value = serde_json::from_slice(&pka.stdout).unwrap();
    assert!((pka_value["pka"].as_f64().unwrap() - 4.76).abs() < 1e-12);
    assert_eq!(pka_value["relative"], true);
    assert!(pka_value["delta_g_kcal_mol"].as_f64().unwrap().is_finite());

    let absolute = Command::new(bin())
        .args(["pka", acid, base, "--n-conformers", "1"])
        .output()
        .unwrap();
    assert_eq!(absolute.status.code(), Some(0));
    let absolute_value: serde_json::Value = serde_json::from_slice(&absolute.stdout).unwrap();
    assert_eq!(absolute_value["relative"], false);
    assert!(absolute_value["pka"].as_f64().unwrap().is_finite());

    let redox = Command::new(bin())
        .args([
            "redox",
            acid,
            base,
            "--n-electrons",
            "1",
            "--n-conformers",
            "1",
        ])
        .output()
        .unwrap();
    assert_eq!(redox.status.code(), Some(0));
    let redox_value: serde_json::Value = serde_json::from_slice(&redox.stdout).unwrap();
    let absolute_potential = redox_value["absolute_potential_v"].as_f64().unwrap();
    let vs_reference = redox_value["potential_vs_reference_v"].as_f64().unwrap();
    assert!((absolute_potential - vs_reference - 4.44).abs() < 1e-12);
    assert_eq!(redox_value["relative"], false);

    let relative = Command::new(bin())
        .args([
            "redox",
            acid,
            base,
            "--n-electrons",
            "1",
            "--n-conformers",
            "1",
            "--reference-oxidized",
            acid,
            "--reference-reduced",
            base,
            "--reference-potential",
            "0.0",
        ])
        .output()
        .unwrap();
    assert_eq!(relative.status.code(), Some(0));
    let relative_value: serde_json::Value = serde_json::from_slice(&relative.stdout).unwrap();
    assert!((relative_value["potential_vs_reference_v"].as_f64().unwrap()).abs() < 1e-12);
    assert_eq!(relative_value["relative"], true);

    for args in [
        vec!["pka", acid, base, "--reference-acid", acid],
        vec![
            "pka",
            acid,
            base,
            "--reference-acid",
            acid,
            "--reference-base",
            base,
            "--reference-pka",
            "nan",
        ],
        vec!["pka", "not_a_smiles", base],
        vec!["pka", acid, base, "--method", "foo"],
        vec!["pka", acid, base, "--n-conformers", "0"],
        vec!["redox", acid, base, "--n-electrons", "0"],
        vec!["redox", acid, base, "--n-electrons", "5"],
        vec!["redox", acid, base, "--n-electrons", "1", "--method", "foo"],
        vec![
            "redox",
            acid,
            base,
            "--n-electrons",
            "1",
            "--reference-oxidized",
            acid,
        ],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-epr")]
#[test]
fn epr_reports_the_hydrogen_hyperfine_and_validation_errors() {
    let out = Command::new(bin())
        .args([
            "epr",
            "[1]",
            "[0,0,0]",
            "--nucleus",
            "1",
            "--multiplicity",
            "2",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["entries"].as_array().unwrap().len(), 1);
    assert!((value["entries"][0]["a_iso_mhz"].as_f64().unwrap() - 1420.405751).abs() < 1e-6);
    assert!(
        (value["entries"][0]["spin_density_au"].as_f64().unwrap() - 0.3946941451474386).abs()
            < 1e-12
    );
    assert_eq!(value["multiplicity"], 2);

    for args in [
        vec!["epr", "[1]", "[0,0]"],
        vec!["epr", "[1]", "[0,0,0]", "--nucleus", "6"],
        vec!["epr", "[1]", "[0,0,0]", "--multiplicity", "1"],
        vec!["epr", "[1]", "[0,0,0]", "--multiplicity", "0"],
        vec!["epr", "[1]", "[0,0,0]", "--charge", "1"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-mp2")]
#[test]
fn mp2_reports_the_water_correlation_energy_and_rejects_open_shells() {
    let water = "[0,0,0,0.9572,0,0,-0.239987,0.927297,0]";
    let out = Command::new(bin())
        .args(["mp2", "[8,1,1]", water])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["hf_energy_hartree"].as_f64().unwrap() + 74.96297768393549).abs() < 1e-9);
    assert!(
        (value["correlation_energy_hartree"].as_f64().unwrap() + 0.03552066349518875).abs() < 1e-9
    );
    assert_eq!(value["n_basis"], 7);
    assert_eq!(value["n_occupied"], 5);
    assert_eq!(value["n_virtual"], 2);

    for args in [
        vec!["mp2", "[1]", "[0,0,0]"],
        vec!["mp2", "[2]", "[0,0,0]"],
        vec!["mp2", "[]", "[]"],
        vec!["mp2", "[8,1,1]", "[0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-core-spectroscopy")]
#[test]
fn xps_reports_core_binding_and_validates_filters_and_multiplicity() {
    let methane =
        "[0,0,0,0.629,0.629,0.629,0.629,-0.629,-0.629,-0.629,0.629,-0.629,-0.629,-0.629,0.629]";
    let out = Command::new(bin())
        .args(["xps", "[6,1,1,1,1]", methane, "--elements-filter", "[6]"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["bindings"].as_array().unwrap().len(), 1);
    let binding = value["bindings"][0]["binding_energy_ev"].as_f64().unwrap();
    assert!((200.0..400.0).contains(&binding), "C 1s = {binding}");
    assert!(value["bindings"][0]["localization"].as_f64().unwrap() > 0.9);

    for args in [
        vec!["xps", "[6]", "[0,0,0]", "--elements-filter", "[92]"],
        vec!["xps", "[6]", "[0,0,0]", "--elements-filter", "[]"],
        vec!["xps", "[6]", "[0,0,0]", "--elements-filter", "foo"],
        vec!["xps", "[6]", "[0,0,0]", "--multiplicity", "0"],
        vec!["xps", "[6]", "[0,0,0]", "--multiplicity", "2"],
        vec!["xps", "[6]", "[0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn gcmc_empty_box_matches_the_ideal_gas_and_validates_payloads() {
    let framework = "{\"cell\":{\"lattice\":[[10,0,0],[0,10,0],[0,0,10]]},\"atoms\":[]}";
    let guest = "{\"epsilon_kcal_mol\":0.0,\"sigma_angstrom\":3.0,\"charge\":0.0}";
    let config = "{\"temperature_k\":300,\"pressures_bar\":[1],\"equilibration_steps\":50000,\"production_steps\":200000,\"sample_interval\":20}";
    let out = Command::new(bin())
        .args(["gcmc", framework, guest, config])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let point = &value["points"][0];
    let ideal = 1.0e5 * 1.0e-27 / (1.380649e-23 * 300.0);
    let loading = point["mean_loading"].as_f64().unwrap();
    assert!(
        (loading - ideal).abs() / ideal < 0.15,
        "loading = {loading}, ideal = {ideal}"
    );
    assert_eq!(point["n_samples"], 10_000);
    assert_eq!(point["pressure_bar"], 1.0);
    assert!(point["fugacity_bar"].as_f64().unwrap() > 0.0);

    let bad_guest = "{\"epsilon_kcal_mol\":0.0,\"sigma_angstrom\":0.0,\"charge\":0.0}";
    let bad_config = "{\"temperature_k\":300,\"pressures_bar\":[],\"equilibration_steps\":100,\"production_steps\":100,\"sample_interval\":10}";
    let zero_steps = "{\"temperature_k\":300,\"pressures_bar\":[1],\"equilibration_steps\":0,\"production_steps\":100,\"sample_interval\":10}";
    let negative_pressure = "{\"temperature_k\":300,\"pressures_bar\":[-1],\"equilibration_steps\":100,\"production_steps\":100,\"sample_interval\":10}";
    let zero_cell = "{\"cell\":{\"lattice\":[[0,0,0],[0,10,0],[0,0,10]]},\"atoms\":[]}";
    for args in [
        vec!["gcmc", "notjson", guest, config],
        vec!["gcmc", framework, "notjson", config],
        vec!["gcmc", framework, guest, "notjson"],
        vec!["gcmc", framework, bad_guest, config],
        vec!["gcmc", framework, guest, bad_config],
        vec!["gcmc", framework, guest, zero_steps],
        vec!["gcmc", framework, guest, negative_pressure],
        vec!["gcmc", zero_cell, guest, config],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn network_discovery_validates_deserialized_rules() {
    let config = "{\"initial_species\":[\"C\"],\"rules\":[{\"name\":\"C1\",\"reactants\":[\"C\"],\"products\":[\"CC\"],\"barrier_ev\":0.05,\"prefactor_s_inv\":1e12}],\"max_depth\":2,\"max_species\":10}";
    let out = Command::new(bin())
        .args(["network", config])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["species"].as_array().unwrap().len(), 2);
    assert_eq!(value["edges"].as_array().unwrap().len(), 1);
    assert_eq!(value["edges"][0]["rule"], "C1");
    assert_eq!(value["edges"][0]["barrier_ev"], 0.05);

    let rule = "{\"name\":\"C1\",\"reactants\":[\"C\"],\"products\":[\"CC\"],\"barrier_ev\":0.05}";
    for config in [
        "{\"initial_species\":[],\"rules\":[],\"max_depth\":1,\"max_species\":10}".to_string(),
        "{\"initial_species\":[\"C\"],\"rules\":[],\"max_depth\":1,\"max_species\":10}".to_string(),
        format!(
            "{{\"initial_species\":[\"C\"],\"rules\":[{rule}],\"max_depth\":0,\"max_species\":10}}"
        ),
        format!(
            "{{\"initial_species\":[\"C\"],\"rules\":[{rule}],\"max_depth\":1,\"max_species\":0}}"
        ),
        format!(
            "{{\"initial_species\":[\"not_a_smiles\"],\"rules\":[{rule}],\"max_depth\":1,\"max_species\":10}}"
        ),
        "{\"initial_species\":[\"C\"],\"rules\":[{\"name\":\"C1\",\"reactants\":[],\"products\":[\"CC\"],\"barrier_ev\":0.05}],\"max_depth\":1,\"max_species\":10}".to_string(),
        "{\"initial_species\":[\"C\"],\"rules\":[{\"name\":\"C1\",\"reactants\":[\"C\"],\"products\":[],\"barrier_ev\":0.05}],\"max_depth\":1,\"max_species\":10}".to_string(),
        "{\"initial_species\":[\"C\"],\"rules\":[{\"name\":\"C1\",\"reactants\":[\"C\"],\"products\":[\"CC\"],\"barrier_ev\":-1.0}],\"max_depth\":1,\"max_species\":10}".to_string(),
        "{\"initial_species\":[\"C\"],\"rules\":[{\"name\":\"C1\",\"reactants\":[\"C\"],\"products\":[\"CC\"],\"barrier_ev\":0.05,\"prefactor_s_inv\":0}],\"max_depth\":1,\"max_species\":10}".to_string(),
        "notjson".to_string(),
    ] {
        let out = Command::new(bin())
            .args(["network", &config])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "config: {config}");
    }
}

#[cfg(feature = "alpha-raman")]
#[test]
fn raman_vcd_and_roa_validate_settings_and_report_finite_modes() {
    let water = "[0,0,0,0.9572,0,0,-0.239987,0.927297,0]";
    let raman = Command::new(bin())
        .args(["raman", "O", "[8,1,1]", water])
        .output()
        .unwrap();
    assert_eq!(raman.status.code(), Some(0));
    let raman_value: serde_json::Value = serde_json::from_slice(&raman.stdout).unwrap();
    let modes = raman_value["modes"].as_array().unwrap();
    assert_eq!(modes.len(), 3);
    assert_eq!(modes[0]["mode_index"], 6);
    assert!((modes[0]["frequency_cm1"].as_f64().unwrap() - 1539.5722).abs() < 0.05);
    assert!((modes[0]["activity"].as_f64().unwrap() - 8.8933).abs() < 0.01);
    for mode in modes {
        assert!(mode["activity"].as_f64().unwrap().is_finite());
        let rho = mode["depolarization"].as_f64().unwrap();
        assert!((0.0..=0.75).contains(&rho), "depolarization = {rho}");
    }

    let vcd = Command::new(bin())
        .args(["vcd", "O", "[8,1,1]", water])
        .output()
        .unwrap();
    assert_eq!(vcd.status.code(), Some(0));
    let vcd_value: serde_json::Value = serde_json::from_slice(&vcd.stdout).unwrap();
    assert_eq!(vcd_value["modes"].as_array().unwrap().len(), 3);
    for mode in vcd_value["modes"].as_array().unwrap() {
        assert!(mode["rotational_strength"].as_f64().unwrap().is_finite());
    }

    let roa = Command::new(bin())
        .args(["roa", "O", "[8,1,1]", water])
        .output()
        .unwrap();
    assert_eq!(roa.status.code(), Some(0));
    let roa_value: serde_json::Value = serde_json::from_slice(&roa.stdout).unwrap();
    let roa_modes = roa_value["modes"].as_array().unwrap();
    assert_eq!(roa_modes.len(), 3);
    for mode in roa_modes {
        assert!(mode["circular_intensity"].as_f64().unwrap().is_finite());
        assert!(mode["raman_activity"].as_f64().unwrap().is_finite());
    }

    for args in [
        vec!["raman", "O", "[8,1,1]", water, "--step", "0"],
        vec!["raman", "O", "[8,1,1]", water, "--step", "-0.01"],
        vec!["raman", "O", "[8,1,1]", water, "--step", "nan"],
        vec!["raman", "not_a_smiles", "[8,1,1]", water],
        vec!["raman", "O", "[8,1,1]", "[0,0]"],
        vec!["vcd", "O", "[8,1,1]", water, "--min-frequency", "-1"],
        vec!["vcd", "O", "[8,1,1]", water, "--min-frequency", "nan"],
        vec!["roa", "O", "[8,1,1]", water, "--min-frequency", "-1"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-qmmm")]
#[test]
fn qmmm_reports_the_energy_decomposition_and_rejects_singular_charges() {
    let system = "{\"qm_elements\":[8,1,1],\"qm_positions\":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],\"mm_elements\":[8],\"mm_positions\":[[0,0,5]],\"mm_charges\":[-0.5]}";
    let out = Command::new(bin())
        .args(["qmmm", system, "{}"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["qm_energy_kcal_mol"].as_f64().unwrap() + 47039.97870065027).abs() < 1e-9);
    assert!((value["qm_mm_energy_kcal_mol"].as_f64().unwrap() - 0.21693176554652638).abs() < 1e-9);
    assert_eq!(value["mm_mm_energy_kcal_mol"], 0.0);
    assert_eq!(value["n_qm"], 3);
    assert_eq!(value["n_mm"], 1);
    let total = value["qm_energy_kcal_mol"].as_f64().unwrap()
        + value["qm_mm_energy_kcal_mol"].as_f64().unwrap()
        + value["mm_mm_energy_kcal_mol"].as_f64().unwrap();
    assert!((value["total_energy_kcal_mol"].as_f64().unwrap() - total).abs() < 1e-9);

    let no_mm = "{\"qm_elements\":[8,1,1],\"qm_positions\":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],\"mm_elements\":[],\"mm_positions\":[],\"mm_charges\":[]}";
    let out = Command::new(bin())
        .args(["qmmm", no_mm, "{}"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["qm_mm_energy_kcal_mol"], 0.0);
    assert_eq!(value["mm_mm_energy_kcal_mol"], 0.0);

    let two_mm = "{\"qm_elements\":[8,1,1],\"qm_positions\":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],\"mm_elements\":[8,8],\"mm_positions\":[[0,0,5],[0,0,7]],\"mm_charges\":[0.5,-0.5]}";
    let with_mm_mm = Command::new(bin())
        .args(["qmmm", two_mm, "{}"])
        .output()
        .unwrap();
    let with_mm_mm_value: serde_json::Value = serde_json::from_slice(&with_mm_mm.stdout).unwrap();
    assert!(with_mm_mm_value["mm_mm_energy_kcal_mol"].as_f64().unwrap() < 0.0);
    let without_mm_mm = Command::new(bin())
        .args(["qmmm", two_mm, "{\"include_mm_mm\":false}"])
        .output()
        .unwrap();
    let without_mm_mm_value: serde_json::Value =
        serde_json::from_slice(&without_mm_mm.stdout).unwrap();
    assert_eq!(without_mm_mm_value["mm_mm_energy_kcal_mol"], 0.0);

    let coincident_qm_mm = "{\"qm_elements\":[8,1,1],\"qm_positions\":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],\"mm_elements\":[8],\"mm_positions\":[[0,0,0]],\"mm_charges\":[-0.5]}";
    let coincident_mm = "{\"qm_elements\":[8,1,1],\"qm_positions\":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],\"mm_elements\":[8,8],\"mm_positions\":[[0,0,5],[0,0,5]],\"mm_charges\":[0.5,-0.5]}";
    let charged_xtb = "{\"qm_elements\":[8,1,1],\"qm_positions\":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],\"mm_elements\":[],\"mm_positions\":[],\"mm_charges\":[]}";
    for (system, config) in [
        ("notjson", "{}"),
        (system, "notjson"),
        ("{\"qm_elements\":[],\"qm_positions\":[],\"mm_elements\":[],\"mm_positions\":[],\"mm_charges\":[]}", "{}"),
        ("{\"qm_elements\":[8],\"qm_positions\":[],\"mm_elements\":[],\"mm_positions\":[],\"mm_charges\":[]}", "{}"),
        ("{\"qm_elements\":[8],\"qm_positions\":[[0,0,0]],\"mm_elements\":[8],\"mm_positions\":[[0,0,5]],\"mm_charges\":[]}", "{}"),
        (coincident_qm_mm, "{}"),
        (coincident_mm, "{}"),
        (charged_xtb, "{\"method\":\"xtb\",\"qm_charge\":-1}"),
        (charged_xtb, "{\"qm_multiplicity\":0}"),
    ] {
        let out = Command::new(bin())
            .args(["qmmm", system, config])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "system={system}, config={config}");
    }
}

#[cfg(feature = "alpha-free-energy")]
#[test]
fn free_energy_estimators_recover_a_constant_offset_and_validate_samples() {
    let samples = "[{\"origin_state\":0,\"reduced_potentials\":[0,1.5]},{\"origin_state\":1,\"reduced_potentials\":[0,1.5]}]";
    for estimator in ["fep", "bar", "mbar"] {
        let out = Command::new(bin())
            .args(["free-energy", samples, "--estimator", estimator])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "{estimator}");
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["estimator"], estimator);
        assert_eq!(value["delta_f_kbt"], serde_json::json!([0.0, 1.5]));
        assert!((value["delta_g_kcal_mol"][1].as_f64().unwrap() - 0.888727424570645).abs() < 1e-12);
        assert_eq!(value["converged"], true);
    }

    let partial_config = Command::new(bin())
        .args([
            "free-energy",
            samples,
            "--estimator",
            "mbar",
            "--config",
            "{\"tolerance\":1e-8}",
        ])
        .output()
        .unwrap();
    assert_eq!(partial_config.status.code(), Some(0));

    for args in [
        vec!["free-energy", "[]", "--estimator", "mbar"],
        vec![
            "free-energy",
            "[{\"origin_state\":0,\"reduced_potentials\":[0,1.5]}]",
            "--estimator",
            "mbar",
        ],
        vec![
            "free-energy",
            "[{\"origin_state\":0,\"reduced_potentials\":[0]},{\"origin_state\":1,\"reduced_potentials\":[0]}]",
            "--estimator",
            "mbar",
        ],
        vec!["free-energy", samples, "--estimator", "foo"],
        vec![
            "free-energy",
            samples,
            "--estimator",
            "mbar",
            "--config",
            "{\"n_states\":3}",
        ],
        vec![
            "free-energy",
            samples,
            "--estimator",
            "mbar",
            "--config",
            "{\"tolerance\":0}",
        ],
        vec![
            "free-energy",
            samples,
            "--estimator",
            "mbar",
            "--config",
            "{\"max_iterations\":0}",
        ],
        vec!["free-energy", "notjson", "--estimator", "mbar"],
        vec!["free-energy", samples, "--estimator", "fep", "--config", "{\"n_states\":3}"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-enhanced-sampling")]
#[test]
fn metadynamics_and_opes_run_the_requested_steps_and_validate_configs() {
    for (command, deposit_key, output_key) in [
        ("metadynamics", "gaussians", "free_energy"),
        ("opes", "kernels", "free_energy"),
    ] {
        let out = Command::new(bin())
            .args([command, "CCO", "--steps", "200"])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "{command}");
        let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(value["steps"], 200);
        assert_eq!(value["cv_trace"].as_array().unwrap().len(), 201);
        assert!(!value[deposit_key].as_array().unwrap().is_empty());
        assert_eq!(value["final_coords"].as_array().unwrap().len(), 27);
        assert!(value[output_key]["values"]
            .as_array()
            .unwrap()
            .iter()
            .all(|v| v.as_f64().unwrap().is_finite()));

        let partial = Command::new(bin())
            .args([
                command,
                "CCO",
                "--steps",
                "10",
                "--config",
                "{\"sigma\":0.2}",
            ])
            .output()
            .unwrap();
        assert_eq!(partial.status.code(), Some(0), "{command} partial config");

        for args in [
            vec![command, "CCO", "--steps", "0"],
            vec![command, "CCO", "--steps", "10", "--config", "{\"sigma\":0}"],
            vec![
                command,
                "CCO",
                "--steps",
                "10",
                "--config",
                "{\"bias_factor\":1}",
            ],
            vec![
                command,
                "CCO",
                "--steps",
                "10",
                "--config",
                "{\"pace_steps\":0}",
            ],
            vec![command, "not_a_smiles", "--steps", "10"],
            vec![command, "CCO", "--steps", "10", "--coords", "[0,0,0]"],
            vec![command, "CCO", "--steps", "10", "--config", "notjson"],
        ] {
            let out = Command::new(bin()).args(args).output().unwrap();
            assert_eq!(out.status.code(), Some(1), "{command}");
        }
    }
}

#[test]
fn conformal_calibration_reports_the_residual_quantile() {
    let out = Command::new(bin())
        .args(["conformal", "[1,2,3]", "[1.1,2.1,3.1]", "--coverage", "0.9"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!((value["radius"].as_f64().unwrap() - 0.1).abs() < 1e-12);
    assert_eq!(value["coverage"], 0.9);
    assert_eq!(value["n_calibration"], 3);

    for args in [
        vec!["conformal", "[1,2]", "[1]", "--coverage", "0.9"],
        vec!["conformal", "[]", "[]", "--coverage", "0.9"],
        vec!["conformal", "[1,2]", "[1,2]", "--coverage", "0"],
        vec!["conformal", "[1,2]", "[1,2]", "--coverage", "1"],
        vec!["conformal", "[1,2]", "[1,2]", "--coverage", "nan"],
        vec!["conformal", "[1,\"x\"]", "[1,2]", "--coverage", "0.9"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-rism")]
#[test]
fn rism_ideal_gas_limit_and_validation() {
    let beta_u = "[0,0,0,0,0,0,0,0]";
    let susceptibility = "[0.03,0.03,0.03,0.03,0.03,0.03,0.03,0.03]";
    let config = "{\"nx\":2,\"ny\":2,\"nz\":2,\"box_length_angstrom\":8,\"temperature_k\":300,\"bulk_density_angstrom3\":0.03,\"max_iterations\":20,\"mixing\":0.5,\"tolerance\":1e-6}";
    let out = Command::new(bin())
        .args(["rism", beta_u, susceptibility, config])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["converged"], true);
    assert!((value["mean_g"].as_f64().unwrap() - 1.0).abs() < 1e-8);
    assert!((value["max_g"].as_f64().unwrap() - 1.0).abs() < 1e-8);
    assert_eq!(value["residual"], 0.0);
    assert_eq!(value["shape"], serde_json::json!([2, 2, 2]));
    assert_eq!(value["g"].as_array().unwrap().len(), 8);

    for (beta_u, susceptibility, config) in [
        (beta_u, susceptibility, "{\"nx\":1,\"ny\":2,\"nz\":2}"),
        (
            beta_u,
            susceptibility,
            "{\"nx\":2,\"ny\":2,\"nz\":2,\"mixing\":0}",
        ),
        (
            beta_u,
            susceptibility,
            "{\"nx\":2,\"ny\":2,\"nz\":2,\"tolerance\":0}",
        ),
        (
            beta_u,
            susceptibility,
            "{\"nx\":2,\"ny\":2,\"nz\":2,\"temperature_k\":0}",
        ),
        (
            beta_u,
            susceptibility,
            "{\"nx\":18446744073709551615,\"ny\":2,\"nz\":2}",
        ),
        ("[]", "[]", "{\"nx\":2,\"ny\":2,\"nz\":2}"),
        (
            "[1,\"x\",0,0]",
            susceptibility,
            "{\"nx\":2,\"ny\":2,\"nz\":2}",
        ),
        (beta_u, susceptibility, "notjson"),
    ] {
        let out = Command::new(bin())
            .args(["rism", beta_u, susceptibility, config])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn kmc_conserves_mass_and_validates_the_network() {
    let config = "{\"species\":[{\"id\":\"A\",\"initial_count\":10},{\"id\":\"B\",\"initial_count\":0}],\"steps\":[{\"step\":{\"step_id\":\"A-to-B\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1,\"prefactor_s_inv\":1e12},\"reactants\":[[0,1]],\"products\":[[1,1]]}],\"state\":{\"temperature_k\":300,\"pressure_bar\":1},\"max_events\":20,\"max_time_s\":1.0,\"seed\":7,\"frame_stride\":5}";
    let out = Command::new(bin()).args(["kmc", config]).output().unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["final_counts"], serde_json::json!([0, 10]));
    assert_eq!(value["stopped_on_limit"], false);
    assert!(!value["events"].as_array().unwrap().is_empty());
    assert_eq!(value["frames"].as_array().unwrap().len(), 3);
    for event in value["events"].as_array().unwrap() {
        assert_eq!(
            event["counts"][0].as_u64().unwrap() + event["counts"][1].as_u64().unwrap(),
            10
        );
    }

    let replay = Command::new(bin()).args(["kmc", config]).output().unwrap();
    assert_eq!(replay.stdout, out.stdout);

    let partial = "{\"species\":[{\"id\":\"A\",\"initial_count\":10},{\"id\":\"B\",\"initial_count\":0}],\"steps\":[{\"step\":{\"step_id\":\"A-to-B\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1,\"prefactor_s_inv\":1e12},\"reactants\":[[0,1]],\"products\":[[1,1]]}],\"state\":{\"temperature_k\":300,\"pressure_bar\":1},\"max_events\":5}";
    let partial_out = Command::new(bin()).args(["kmc", partial]).output().unwrap();
    assert_eq!(partial_out.status.code(), Some(0));

    for config in [
        "{\"species\":[],\"steps\":[]}".to_string(),
        "{\"species\":[{\"id\":\"A\",\"initial_count\":1}],\"steps\":[]}".to_string(),
        "{\"species\":[{\"id\":\"A\",\"initial_count\":1}],\"steps\":[{\"step\":{\"step_id\":\"x\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1},\"reactants\":[[0,1]],\"products\":[[1,1]]}]}".to_string(),
        "{\"species\":[{\"id\":\"A\",\"initial_count\":1}],\"steps\":[{\"step\":{\"step_id\":\"x\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1},\"reactants\":[[0,1]],\"products\":[[0,0]]}]}".to_string(),
        "{\"species\":[{\"id\":\"A\",\"initial_count\":1}],\"steps\":[{\"step\":{\"step_id\":\"x\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1},\"reactants\":[[0,1]],\"products\":[[0,1]]}],\"max_events\":0}".to_string(),
        "{\"species\":[{\"id\":\"A\",\"initial_count\":1}],\"steps\":[{\"step\":{\"step_id\":\"x\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1},\"reactants\":[[0,1]],\"products\":[[0,1]]}],\"frame_stride\":0}".to_string(),
        "{\"species\":[{\"id\":\"A\",\"initial_count\":1}],\"steps\":[{\"step\":{\"step_id\":\"x\",\"activation_free_energy_ev\":0.05,\"reaction_free_energy_ev\":-0.1},\"reactants\":[[0,1]],\"products\":[[0,1]]}],\"max_time_s\":0}".to_string(),
        "notjson".to_string(),
    ] {
        let out = Command::new(bin()).args(["kmc", &config]).output().unwrap();
        assert_eq!(out.status.code(), Some(1), "{config}");
    }
}

#[cfg(feature = "alpha-dft-hybrid")]
#[test]
fn pbe0_reports_converged_water_and_fails_on_non_convergence() {
    let water = "[0,0,0,0.9572,0,0,-0.239987,0.927297,0]";
    let out = Command::new(bin())
        .args(["pbe0", "[8,1,1]", water, "--max-iterations", "50"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value["converged"], true);
    assert_eq!(value["method"], "Pbe0");
    assert_eq!(value["n_electrons"], 10);
    assert_eq!(value["n_basis"], 7);
    assert!((value["total_energy"].as_f64().unwrap() + 75.24554704189438).abs() < 1e-9);
    assert!((value["gap"].as_f64().unwrap() - 14.491445021611185).abs() < 1e-9);

    for args in [
        vec!["pbe0", "[8,1,1]", water, "--max-iterations", "0"],
        vec!["pbe0", "[8,1,1]", water, "--max-iterations", "1"],
        vec!["pbe0", "[8,1,1]", "[0,0]"],
        vec!["pbe0", "[]", "[]"],
        vec!["pbe0", "[1]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[cfg(feature = "alpha-nmr-all")]
#[test]
fn nmr_all_and_isotopes_report_the_registry_and_driver() {
    let isotopes = Command::new(bin())
        .args(["nmr-isotopes", "6"])
        .output()
        .unwrap();
    assert_eq!(isotopes.status.code(), Some(0));
    let isotopes_value: serde_json::Value = serde_json::from_slice(&isotopes.stdout).unwrap();
    assert_eq!(isotopes_value.as_array().unwrap().len(), 1);
    assert_eq!(isotopes_value[0]["label"], "13C");

    let none = Command::new(bin())
        .args(["nmr-isotopes", "0"])
        .output()
        .unwrap();
    assert_eq!(none.status.code(), Some(0));
    assert_eq!(
        serde_json::from_slice::<serde_json::Value>(&none.stdout).unwrap(),
        serde_json::json!([])
    );

    let water = "[0,0,0,0.9572,0,0,-0.239987,0.927297,0]";
    let all = Command::new(bin())
        .args(["nmr-all", "[8,1,1]", water])
        .output()
        .unwrap();
    assert_eq!(all.status.code(), Some(0));
    let all_value: serde_json::Value = serde_json::from_slice(&all.stdout).unwrap();
    let nuclei = all_value["nuclei"].as_array().unwrap();
    let labels: Vec<&str> = nuclei
        .iter()
        .map(|n| n["nucleus"].as_str().unwrap())
        .collect();
    assert_eq!(labels, ["1H", "17O"]);
    assert!(nuclei.iter().all(|n| n["scf_converged"] == true));
    assert_eq!(nuclei[0]["n_target_atoms"], 2);
    assert_eq!(nuclei[1]["n_target_atoms"], 1);

    for args in [
        vec!["nmr-all", "[8,1,1]", "[0,0]"],
        vec!["nmr-all", "[]", "[]"],
        vec!["nmr-all", "[8,1,1]", water, "--max-scf-iterations", "0"],
        vec!["nmr-all", "[8,1,1]", water, "--multiplicity", "0"],
        vec!["nmr-all", "[119]", "[0,0,0]"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

#[test]
fn active_learning_proposes_and_validates_the_request() {
    let model = "{\"trees\":[],\"n_trees\":0,\"oob_score\":null}";
    let request = format!(
        "{{\"model\":{model},\"labeled\":[{{\"features\":[0.0],\"target\":0.0}},{{\"features\":[1.0],\"target\":0.0}}],\"candidates\":[[0.0],[0.25],[0.5],[0.75],[1.0]],\"acquisition\":{{\"kind\":\"distance\"}},\"n\":1}}"
    );
    let out = Command::new(bin())
        .args(["active-learning", &request])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value, serde_json::json!([2]));

    for request in [
        format!("{{\"model\":{model},\"labeled\":[{{\"features\":[0.0],\"target\":0.0}}],\"candidates\":[],\"acquisition\":{{\"kind\":\"distance\"}},\"n\":1}}"),
        format!("{{\"model\":{model},\"labeled\":[{{\"features\":[0.0],\"target\":0.0}}],\"candidates\":[[1.0]],\"acquisition\":{{\"kind\":\"distance\"}},\"n\":0}}"),
        format!("{{\"model\":{model},\"labeled\":[{{\"features\":[0.0],\"target\":0.0}}],\"candidates\":[[1.0]],\"acquisition\":{{\"kind\":\"hybrid\",\"uncertainty_weight\":1.5}},\"n\":1}}"),
        format!("{{\"model\":{model},\"labeled\":[{{\"features\":[0.0,1.0],\"target\":0.0}}],\"candidates\":[[1.0]],\"acquisition\":{{\"kind\":\"distance\"}},\"n\":1}}"),
        format!("{{\"model\":{model},\"labeled\":[],\"candidates\":[[1.0]],\"acquisition\":{{\"kind\":\"distance\"}},\"n\":1}}"),
        format!("{{\"model\":{model},\"labeled\":[{{\"features\":[0.0],\"target\":0.0}}],\"candidates\":[[1.0]],\"acquisition\":{{\"kind\":\"foo\"}},\"n\":1}}"),
        "notjson".to_string(),
    ] {
        let out = Command::new(bin())
            .args(["active-learning", &request])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "{request}");
    }
}

#[test]
fn ecfp_batch_validates_bit_width_and_preserves_order() {
    let out = Command::new(bin())
        .args([
            "ecfp-batch",
            "[\"CCO\",\"c1ccccc1\"]",
            "-r",
            "2",
            "-n",
            "1024",
        ])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(0));
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(value.as_array().unwrap().len(), 2);
    assert_eq!(value[0]["n_bits"], 1024);
    assert_eq!(value[1]["n_bits"], 1024);
    assert!(!value[0]["on_bits"].as_array().unwrap().is_empty());

    let empty = Command::new(bin())
        .args(["ecfp-batch", "[]", "-r", "2", "-n", "1024"])
        .output()
        .unwrap();
    assert_eq!(empty.status.code(), Some(0));
    assert_eq!(
        serde_json::from_slice::<serde_json::Value>(&empty.stdout).unwrap(),
        serde_json::json!([])
    );

    for args in [
        vec!["ecfp-batch", "[\"CCO\"]", "-n", "0"],
        vec!["ecfp-batch", "[\"CCO\"]", "-n", "63"],
        vec!["ecfp-batch", "[\"not_a_smiles\"]", "-n", "1024"],
        vec!["ecfp-batch", "notjson", "-n", "1024"],
    ] {
        let out = Command::new(bin()).args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
    }
}

/// A batch says which of its entries lose fragments, on stderr only.
#[test]
fn batch_commands_warn_about_dropped_fragments() {
    let out = Command::new(bin())
        .args(["ecfp-batch", r#"["CCO","CCO.O","CC.O"]"#])
        .output()
        .unwrap();
    assert!(out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(stderr.matches("warning: ").count(), 2, "{stderr}");
    let fingerprints: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(fingerprints.as_array().unwrap().len(), 3);

    let input = std::env::temp_dir().join(format!("sci-form-batch-{}.smi", std::process::id()));
    std::fs::write(&input, "CCO\nCCO.O\n").unwrap();
    let out = Command::new(bin())
        .args(["batch", "--input"])
        .arg(&input)
        .output()
        .unwrap();
    std::fs::remove_file(&input).unwrap();
    assert!(out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(stderr.matches("warning: ").count(), 1, "{stderr}");
}
