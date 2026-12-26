//! EHT, SASA, population, dipole, ESP, DOS, cell, assemble, ANI, PM3, xTB, GFN, HF-3c command handlers.

use crate::format::{
    fail, gasteiger_charges_from_geometry, parse_bond_list, parse_elems_coords, perceive_bonds,
};

pub fn cmd_eht(elements: &str, coords: &str, k: Option<f64>) {
    let (elems, flat, _) = parse_elems_coords(elements, coords);
    if flat.len() != elems.len() * 3 {
        fail(format!(
            "Invalid 'coords' length {}. Expected {} values (3 per atom).",
            flat.len(),
            elems.len() * 3
        ));
    }
    let positions: Vec<[f64; 3]> = flat
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    // `--k` omitted means "engine default"; an explicit value must be
    // positive (blocker C-M5: no magic-number sentinel).
    let k_opt = match k {
        None => None,
        Some(v) if v > 0.0 => Some(v),
        Some(v) => fail(format!(
            "Invalid 'k' value '{v}'. Expected a positive number (omit --k for the default 1.75)."
        )),
    };
    match sci_form::eht::solve_eht(&elems, &positions, k_opt) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("EHT error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_sasa(elements: &str, coords: &str, probe_radius: f64) {
    let (elems, flat, _) = parse_elems_coords(elements, coords);
    match sci_form::compute_sasa(&elems, &flat, Some(probe_radius)) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("SASA error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_population(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_population(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("Population error: {}", e);
            std::process::exit(1);
        }
    }
}

/// Report which compute backend (GPU or CPU fallback) this build selected.
///
/// The command never fails: a CPU-only build, a host without an adapter and a
/// process started with `SCIFORM_DISABLE_GPU=1` all print a structured report
/// with the reason instead of exiting non-zero.
pub fn cmd_gpu_status() {
    let report = sci_form::gpu::context::GpuContext::best_available().activation_report();
    let payload = serde_json::json!({
        "backend": report.backend,
        "feature_enabled": report.feature_enabled,
        "gpu_available": report.gpu_available,
        "runtime_ready": report.runtime_ready,
        "state": format!("{:?}", report.state),
        "reason": report.reason,
        "disable_env_set": std::env::var_os("SCIFORM_DISABLE_GPU").is_some(),
    });
    println!("{}", serde_json::to_string_pretty(&payload).unwrap());
}

pub fn cmd_dipole(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_dipole(&elems, &positions) {
        Ok(result) => {
            if result.magnitude > 30.0 {
                eprintln!(
                    "warning: EHT Mulliken dipole magnitude ({:.2} D) exceeds 30 D; \
                     EHT dipoles are non-quantitative for strongly polarized/nitro systems.",
                    result.magnitude
                );
            }
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
        }
        Err(e) => {
            eprintln!("Dipole error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_esp(elements: &str, coords: &str, spacing: f64, padding: f64) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_esp(&elems, &positions, spacing, padding) {
        Ok(grid) => println!(
            "{{\"origin\":{:?},\"spacing\":{},\"dims\":{:?},\"n_values\":{},\"values\":{:?}}}",
            grid.origin,
            grid.spacing,
            grid.dims,
            grid.values.len(),
            grid.values
        ),
        Err(e) => {
            eprintln!("ESP error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_dos(elements: &str, coords: &str, sigma: f64, e_min: f64, e_max: f64, n_points: usize) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_dos(&elems, &positions, sigma, e_min, e_max, n_points) {
        Ok(result) => {
            let pairs: Vec<_> = result
                .energies
                .iter()
                .zip(result.total_dos.iter())
                .map(|(e, d)| format!("[{:.4},{:.6}]", e, d))
                .collect();
            println!(
                "{{\"sigma\":{},\"data\":[{}]}}",
                result.sigma,
                pairs.join(",")
            );
        }
        Err(e) => {
            eprintln!("DOS error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_cell(a: f64, b: f64, c: f64, alpha: f64, beta: f64, gamma: f64) {
    let params = sci_form::materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    if let Err(error) = params.validate() {
        crate::format::fail(format!("Cell error: {error}"));
    }
    let cell = sci_form::materials::UnitCell::from_parameters(&params);
    let vol = cell.volume();
    let p = cell.parameters();
    let snap = |value: f64| if value.abs() < 1e-12 { 0.0 } else { value };
    let lattice: Vec<[f64; 3]> = cell.lattice.iter().map(|row| row.map(snap)).collect();
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "a": p.a,
            "b": p.b,
            "c": p.c,
            "alpha": p.alpha,
            "beta": p.beta,
            "gamma": p.gamma,
            "volume": vol,
            "lattice": lattice,
        }))
        .unwrap()
    );
}

pub fn cmd_assemble(topology: &str, a: f64, metal: u8, geometry: &str, supercell: usize) {
    if !a.is_finite() || a <= 0.0 {
        fail(format!(
            "Assemble error: lattice parameter a must be finite and > 0 Å (got {a})"
        ));
    }
    if metal == 0 || metal > 118 {
        fail(format!(
            "Assemble error: metal atomic number must be in 1..=118 (got {metal})"
        ));
    }
    if supercell == 0 {
        fail("Assemble error: supercell must be >= 1");
    }
    let geom = match geometry {
        "linear" => sci_form::materials::CoordinationGeometry::Linear,
        "trigonal" => sci_form::materials::CoordinationGeometry::Trigonal,
        "tetrahedral" => sci_form::materials::CoordinationGeometry::Tetrahedral,
        "square_planar" => sci_form::materials::CoordinationGeometry::SquarePlanar,
        "octahedral" => sci_form::materials::CoordinationGeometry::Octahedral,
        _ => {
            fail(crate::format::invalid_value(
                "'geometry'",
                geometry,
                &[
                    "linear",
                    "trigonal",
                    "tetrahedral",
                    "square_planar",
                    "octahedral",
                ],
            ));
        }
    };
    let topo = sci_form::materials::Topology::from_name(topology)
        .unwrap_or_else(|e| fail(format!("Topology error: {e}")));
    let node = sci_form::materials::Sbu::metal_node(metal, 0.0, geom);
    let linker = sci_form::materials::Sbu::linear_linker(&[6, 6], 1.4, "carboxylate");
    let cell = sci_form::materials::UnitCell::cubic(a);
    let mut structure = sci_form::assemble_framework(&node, &linker, &topo, &cell);
    if supercell > 1 {
        structure = structure.make_supercell(supercell, supercell, supercell);
    }
    println!("{}", serde_json::to_string_pretty(&structure).unwrap());
}

#[cfg(feature = "experimental-ani")]
pub fn cmd_ani(elements: &str, coords: &str, weights: Option<std::path::PathBuf>, aevs: bool) {
    use sci_form::ani::official;
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let Some(path) = weights.or_else(|| std::env::var_os("SCI_FORM_ANI2X_WEIGHTS").map(Into::into))
    else {
        eprintln!(
            "ANI error: no weights given. Download the converted TorchANI ANI-2x weights\n  {}{}\n\
             (SHA-256 {}) and pass --weights <file> or set SCI_FORM_ANI2X_WEIGHTS.\n\
             {}.",
            official::WEIGHTS_RELEASE,
            official::ANI2X_8X_FILE,
            official::ANI2X_8X_SHA256,
            official::ATTRIBUTION
        );
        std::process::exit(2);
    };
    let model = match sci_form::ani::AniModel::from_path(&path) {
        Ok(model) => model,
        Err(e) => {
            eprintln!("ANI error: {e}");
            std::process::exit(2);
        }
    };
    if !model.verified() {
        eprintln!("note: {}", model.provenance());
    }
    let config = sci_form::ani::AniConfig {
        compute_forces: true,
        output_aevs: aevs,
    };
    if let Err(e) = sci_form::validation::validate_geometry(&elems, &positions) {
        eprintln!("ANI error: {e}");
        std::process::exit(1);
    }
    match model.compute(&elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("ANI error: {e}");
            std::process::exit(1);
        }
    }
}

pub fn cmd_pm3(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_pm3(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("PM3 error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_pm3_opt(elements: &str, coords: &str, max_steps: usize, grad_tol: f64) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let mut flat: Vec<f64> = positions.iter().flat_map(|p| [p[0], p[1], p[2]]).collect();
    let mut steps = 0usize;
    let mut last_err: Option<String> = None;

    // Both `total_energy` (eV) and `compute_pm3_gradient` (eV/Å) share consistent units.
    // Convert max|g| criterion to L2 norm upper bound only as a safeguard; we check max|g|
    // explicitly at the end.
    let engine = sci_form::optimization::bfgs::RustBfgsEngine {
        iter_limit_max: max_steps,
        strict_grad_tolerance: grad_tol,
        backtracking_line_search_limit: 15,
    };
    let (_final_e, _bfgs_conv) = engine.execute_minimization(&mut flat, |x, grad_out| {
        steps += 1;
        let pos: Vec<[f64; 3]> = x.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        match (
            sci_form::compute_pm3(&elems, &pos),
            sci_form::compute_pm3_gradient(&elems, &pos),
        ) {
            (Ok(res), Ok(gres)) => {
                for (i, g) in gres.gradients.iter().enumerate() {
                    grad_out[i * 3] = g[0];
                    grad_out[i * 3 + 1] = g[1];
                    grad_out[i * 3 + 2] = g[2];
                }
                res.total_energy
            }
            (Err(e), _) | (_, Err(e)) => {
                last_err = Some(e.to_string());
                for v in grad_out.iter_mut() {
                    *v = 0.0;
                }
                1e12
            }
        }
    });

    if let Some(err) = last_err {
        eprintln!("PM3-opt error: {err}");
        std::process::exit(1);
    }

    let final_pos: Vec<[f64; 3]> = flat.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
    let res = match sci_form::compute_pm3(&elems, &final_pos) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("PM3-opt error: {e}");
            std::process::exit(1);
        }
    };
    let gres = match sci_form::compute_pm3_gradient(&elems, &final_pos) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("PM3-opt gradient error: {e}");
            std::process::exit(1);
        }
    };
    let max_grad = gres
        .gradients
        .iter()
        .flat_map(|g| g.iter())
        .map(|v| v.abs())
        .fold(0.0f64, f64::max);
    let converged = res.converged && max_grad <= grad_tol;

    let payload = serde_json::json!({
        "coords": flat,
        "heat_of_formation": res.heat_of_formation,
        "total_energy": res.total_energy,
        "energy_unit": res.energy_unit,
        "homo_energy": res.homo_energy,
        "lumo_energy": res.lumo_energy,
        "gap": res.gap,
        "mulliken_charges": res.mulliken_charges,
        "max_grad": max_grad,
        "steps": steps,
        "converged": converged,
        "scf_converged": res.converged,
        "notes": res.notes,
    });
    println!("{}", serde_json::to_string_pretty(&payload).unwrap());
}

pub fn cmd_xtb(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_xtb(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("xTB error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_gfn1(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::xtb::solve_gfn1(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("GFN1-xTB error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_gfn2(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::xtb::solve_gfn2(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("GFN2-xTB error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_hf3c(elements: &str, coords: &str, cis_states: usize) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::hf::api::HfConfig {
        n_cis_states: cis_states,
        corrections: true,
        ..Default::default()
    };
    match sci_form::hf::api::solve_hf3c(&elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("HF-3c error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_stereo(smiles: &str, coords: Option<&str>) {
    // `--coords` omitted means "topology only" (blocker C-M5).
    let flat: Vec<f64> = match coords {
        None => vec![],
        Some(raw) => serde_json::from_str(raw).unwrap_or_else(|e| {
            fail(crate::format::bad_json("'coords'", raw, &e));
        }),
    };
    match sci_form::analyze_stereo(smiles, &flat) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("Stereo error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_solvation(elements: &str, coords: &str, charges: Option<&str>, probe_radius: f64) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    // `--charges` omitted means "non-polar contribution only"
    // (blocker C-M5).
    match charges {
        None => {
            let r = sci_form::compute_nonpolar_solvation(&elems, &positions, Some(probe_radius))
                .unwrap_or_else(|e| fail(format!("Solvation error: {e}")));
            println!("{}", serde_json::to_string_pretty(&r).unwrap());
        }
        Some(raw) => {
            let q: Vec<f64> = serde_json::from_str(raw).unwrap_or_else(|e| {
                fail(crate::format::bad_json("'charges'", raw, &e));
            });
            let r = sci_form::compute_gb_solvation(
                &elems,
                &positions,
                &q,
                Some(78.5),
                Some(1.0),
                Some(probe_radius),
            )
            .unwrap_or_else(|e| fail(format!("Solvation error: {e}")));
            println!("{}", serde_json::to_string_pretty(&r).unwrap());
        }
    }
}

pub fn cmd_sssr(smiles: &str) {
    match sci_form::compute_sssr(smiles) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("SSSR error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_ecfp(smiles: &str, radius: usize, n_bits: usize) {
    match sci_form::compute_ecfp(smiles, radius, n_bits) {
        Ok(fp) => println!("{}", serde_json::to_string_pretty(&fp).unwrap()),
        Err(e) => {
            eprintln!("ECFP error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_tanimoto(smiles1: &str, smiles2: &str, radius: usize, n_bits: usize) {
    let fp1 = match sci_form::compute_ecfp(smiles1, radius, n_bits) {
        Ok(fp) => fp,
        Err(e) => {
            eprintln!("ECFP error for '{}': {}", smiles1, e);
            std::process::exit(1);
        }
    };
    let fp2 = match sci_form::compute_ecfp(smiles2, radius, n_bits) {
        Ok(fp) => fp,
        Err(e) => {
            eprintln!("ECFP error for '{}': {}", smiles2, e);
            std::process::exit(1);
        }
    };
    let t = sci_form::compute_tanimoto(&fp1, &fp2);
    println!("{{\"tanimoto\": {:.6}}}", t);
}

// ─── Cross-surface parity commands ─────────────────────────────────────────

pub fn cmd_ecfp_batch(smiles_list: &str, radius: usize, n_bits: usize) {
    let smiles: Vec<String> = serde_json::from_str(smiles_list).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'smiles list'", smiles_list, &e));
    });
    let refs: Vec<&str> = smiles.iter().map(|s| s.as_str()).collect();
    crate::print_fragment_warnings(refs.iter().copied());
    match sci_form::compute_ecfp_batch(&refs, radius, n_bits) {
        Ok(fps) => println!("{}", serde_json::to_string_pretty(&fps).unwrap()),
        Err(e) => {
            eprintln!("ECFP batch error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_charges_configured(
    smiles: &str,
    max_iter: usize,
    initial_damping: f64,
    convergence_threshold: f64,
) {
    let config = sci_form::charges::gasteiger::GasteigerConfig {
        max_iter,
        initial_damping,
        convergence_threshold,
    };
    match sci_form::compute_charges_configured(smiles, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("Charges error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_ensemble_j_couplings(
    smiles: &str,
    conformer_coords: &str,
    energies_kcal: &str,
    temperature_k: f64,
) {
    let conformers: Vec<Vec<f64>> = serde_json::from_str(conformer_coords).unwrap_or_else(|e| {
        fail(crate::format::bad_json(
            "'conformer coords'",
            conformer_coords,
            &e,
        ));
    });
    let energies: Vec<f64> = serde_json::from_str(energies_kcal).unwrap_or_else(|e| {
        fail(crate::format::bad_json(
            "'conformer energies'",
            energies_kcal,
            &e,
        ));
    });
    match sci_form::compute_ensemble_j_couplings(smiles, &conformers, &energies, temperature_k) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("Ensemble J-coupling error: {}", e);
            std::process::exit(1);
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn cmd_ir_spectrum_broadened(
    elements: &str,
    coords: &str,
    method: &str,
    gamma: f64,
    wn_min: f64,
    wn_max: f64,
    n_points: usize,
    broadening: &str,
    step_size: Option<f64>,
    smiles: Option<&str>,
) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    // `--step-size` omitted means "engine default" (blocker C-M5).
    let step = step_size;
    let analysis = if method.eq_ignore_ascii_case("uff") {
        let smiles = match smiles {
            Some(s) => s,
            None => fail("Missing '--smiles': it is required for method=uff."),
        };
        sci_form::compute_vibrational_analysis_uff(smiles, &elems, &positions, step)
    } else {
        sci_form::compute_vibrational_analysis(&elems, &positions, method, step)
    };
    let analysis = match analysis {
        Ok(a) => a,
        Err(e) => {
            eprintln!("Vibrational analysis error: {}", e);
            std::process::exit(1);
        }
    };
    let spectrum = sci_form::compute_ir_spectrum_broadened(
        &analysis, gamma, wn_min, wn_max, n_points, broadening,
    );
    let spectrum = match spectrum {
        Ok(s) => s,
        Err(e) => {
            eprintln!("IR spectrum error: {}", e);
            std::process::exit(1);
        }
    };
    println!("{}", serde_json::to_string_pretty(&spectrum).unwrap());
}

pub fn cmd_cisd(elements: &str, coords: &str, n_states: usize) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::hf::compute_cisd_from_geometry(&elems, &positions, n_states) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result.cisd).unwrap()),
        Err(error) => {
            eprintln!("CISD error: {error}");
            std::process::exit(1);
        }
    }
}

pub fn cmd_dos_multimethod(
    elements: &str,
    coords: &str,
    method: &str,
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let dos_method: sci_form::dos::multi_method::DosMethod = method
        .parse()
        .unwrap_or_else(|e| fail(format!("DOS method error: {e}")));
    match sci_form::dos::multi_method::compute_dos_multimethod(
        &elems, &positions, dos_method, sigma, e_min, e_max, n_points,
    ) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("DOS error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_eht_gradient(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::eht::gradients::compute_eht_gradient(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("EHT gradient error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_optimize_geometry_eht(
    elements: &str,
    coords: &str,
    max_steps: usize,
    grad_threshold: f64,
    energy_threshold: f64,
    step_size: f64,
) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::eht::gradients::EhtOptConfig {
        max_steps,
        grad_threshold,
        energy_threshold,
        step_size,
    };
    match sci_form::eht::gradients::optimize_geometry_eht(&elems, &positions, Some(config)) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("EHT optimization error: {}", e);
            std::process::exit(1);
        }
    }
}

#[cfg(feature = "experimental-ani")]
pub fn cmd_aevs_tm(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let params = sci_form::ani::ani_tm::default_ani_tm_params();
    let aevs = match sci_form::ani::ani_tm::compute_aevs_tm_checked(&elems, &positions, &params) {
        Ok(aevs) => aevs,
        Err(error) => crate::format::fail(format!("ANI-TM AEV error: {error}")),
    };
    let aev_length = aevs.first().map(|a| a.len()).unwrap_or(0);
    let payload = serde_json::json!({
        "n_atoms": elems.len(),
        "aev_length": aev_length,
        "aevs": aevs,
    });
    println!("{}", serde_json::to_string_pretty(&payload).unwrap());
}

pub fn cmd_whim(elements: &str, coords: &str, weighting: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let w: sci_form::ml::whim::WhimWeighting = weighting
        .parse()
        .unwrap_or_else(|e| fail(format!("WHIM weighting error: {e}")));
    match sci_form::ml::whim::compute_whim_checked(&elems, &positions, w) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => crate::format::fail(format!("WHIM error: {error}")),
    }
}

pub fn cmd_rdf(
    elements: &str,
    coords: &str,
    charges: Option<&str>,
    beta: f64,
    r_max: f64,
    n_points: usize,
) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    // `--charges` omitted means "derive them with Gasteiger" (blocker C-M5).
    let q = match charges {
        None => match gasteiger_charges_from_geometry(&elems, &positions) {
            Ok(q) => q,
            Err(e) => {
                fail(format!("Gasteiger charge error: {e}"));
            }
        },
        Some(raw) => serde_json::from_str(raw).unwrap_or_else(|e| {
            fail(crate::format::bad_json("'charges'", raw, &e));
        }),
    };
    match sci_form::ml::rdf_descriptors::compute_rdf_checked(
        &elems, &positions, &q, beta, r_max, n_points,
    ) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => crate::format::fail(format!("RDF error: {error}")),
    }
}

pub fn cmd_getaway(elements: &str, coords: &str, bonds: Option<&str>, max_lag: usize) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let bond_list = match parse_bond_list(bonds) {
        Some(b) => b,
        None => perceive_bonds(&elems, &positions, 0.3),
    };
    match sci_form::ml::getaway::compute_getaway_checked(&elems, &positions, &bond_list, max_lag) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => crate::format::fail(format!("GETAWAY error: {error}")),
    }
}

fn rmse(predictions: &[f64], targets: &[f64]) -> f64 {
    if predictions.is_empty() {
        return 0.0;
    }
    let sum: f64 = predictions
        .iter()
        .zip(targets.iter())
        .map(|(p, t)| (p - t) * (p - t))
        .sum();
    (sum / predictions.len() as f64).sqrt()
}

fn parse_training_data(features: &str, targets: &str) -> (Vec<Vec<f64>>, Vec<f64>) {
    let feats: Vec<Vec<f64>> = serde_json::from_str(features).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'features'", features, &e));
    });
    let tgts: Vec<f64> = serde_json::from_str(targets).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'targets'", targets, &e));
    });
    if feats.len() != tgts.len() {
        eprintln!(
            "features length {} != targets length {}",
            feats.len(),
            tgts.len()
        );
        std::process::exit(1);
    }
    (feats, tgts)
}

#[allow(clippy::too_many_arguments)]
pub fn cmd_train_random_forest(
    features: &str,
    targets: &str,
    n_trees: usize,
    max_depth: usize,
    min_samples_split: usize,
    min_samples_leaf: usize,
    sample_fraction: f64,
    seed: u64,
) {
    let (feats, tgts) = parse_training_data(features, targets);
    let config = sci_form::ml::advanced_models::RandomForestConfig {
        n_trees,
        tree_config: sci_form::ml::advanced_models::TreeConfig {
            max_depth,
            min_samples_split,
            min_samples_leaf,
            max_features: 0,
        },
        sample_fraction,
        seed,
    };
    let model =
        match sci_form::ml::advanced_models::train_random_forest_checked(&feats, &tgts, &config) {
            Ok(model) => model,
            Err(error) => crate::format::fail(format!("Random forest error: {error}")),
        };
    let predictions: Vec<f64> = feats.iter().map(|f| model.predict(f)).collect();
    let payload = serde_json::json!({
        "model_type": "random_forest",
        "n_estimators": model.n_trees,
        "n_samples": tgts.len(),
        "train_rmse": rmse(&predictions, &tgts),
        "predictions": predictions,
    });
    println!("{}", serde_json::to_string_pretty(&payload).unwrap());
}

#[allow(clippy::too_many_arguments)]
pub fn cmd_train_gradient_boosting(
    features: &str,
    targets: &str,
    n_estimators: usize,
    learning_rate: f64,
    max_depth: usize,
    min_samples_split: usize,
    min_samples_leaf: usize,
    subsample: f64,
    seed: u64,
) {
    let (feats, tgts) = parse_training_data(features, targets);
    let config = sci_form::ml::advanced_models::GradientBoostingConfig {
        n_estimators,
        learning_rate,
        tree_config: sci_form::ml::advanced_models::TreeConfig {
            max_depth,
            min_samples_split,
            min_samples_leaf,
            max_features: 0,
        },
        subsample,
        seed,
    };
    let model = match sci_form::ml::advanced_models::train_gradient_boosting_checked(
        &feats, &tgts, &config,
    ) {
        Ok(model) => model,
        Err(error) => crate::format::fail(format!("Gradient boosting error: {error}")),
    };
    let predictions: Vec<f64> = feats.iter().map(|f| model.predict(f)).collect();
    let payload = serde_json::json!({
        "model_type": "gradient_boosting",
        "n_estimators": model.n_estimators,
        "n_samples": tgts.len(),
        "train_rmse": rmse(&predictions, &tgts),
        "predictions": predictions,
    });
    println!("{}", serde_json::to_string_pretty(&payload).unwrap());
}

pub fn cmd_assign_peaks(
    frequencies: &str,
    intensities: &str,
    elements: &str,
    mode_displacements: Option<&str>,
) {
    let freqs: Vec<f64> = serde_json::from_str(frequencies).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'frequencies'", frequencies, &e));
    });
    let ints: Vec<f64> = serde_json::from_str(intensities).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'intensities'", intensities, &e));
    });
    let elems: Vec<u8> = serde_json::from_str(elements).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'elements'", elements, &e));
    });
    // `--mode-displacements` omitted means "the modes are unknown"
    // (blocker C-M5).
    let displacements: Option<Vec<Vec<[f64; 3]>>> = mode_displacements.map(|raw| {
        serde_json::from_str(raw).unwrap_or_else(|e| {
            fail(crate::format::bad_json("'mode displacements'", raw, &e));
        })
    });
    match sci_form::ir::peak_assignment::assign_peaks_checked(
        &freqs,
        &ints,
        &elems,
        displacements.as_deref(),
    ) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => crate::format::fail(format!("assign-peaks error: {error}")),
    }
}

pub fn cmd_space_group(number: Option<u16>, symbol: Option<&str>) {
    let group = match (number, symbol) {
        (Some(n), _) => sci_form::materials::space_groups::space_group_by_number(n),
        (None, Some(s)) => sci_form::materials::space_groups::space_group_by_symbol(s),
        (None, None) => {
            fail("Missing '--number' or '--symbol'. Supported: '--number' (1-230) or '--symbol'.");
        }
    };
    match group {
        Some(sg) => println!("{}", serde_json::to_string_pretty(&sg).unwrap()),
        None => {
            let message = match number {
                Some(n) => format!("Invalid 'number' '{n}'. Supported: an ITC number in 1-230."),
                None => format!(
                    "Invalid 'symbol' '{}'. Supported: a Hermann-Mauguin symbol, e.g. 'P 21/c'.",
                    symbol.unwrap_or_default()
                ),
            };
            fail(message);
        }
    }
}

pub fn cmd_all_space_groups() {
    let groups: Vec<(u16, String)> = sci_form::materials::space_groups::all_space_groups()
        .into_iter()
        .map(|(n, s)| (n, s.to_string()))
        .collect();
    println!("{}", serde_json::to_string_pretty(&groups).unwrap());
}

#[allow(clippy::too_many_arguments)]
pub fn cmd_periodic_molecule(
    elements: &str,
    frac_coords: &str,
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
    bond_tolerance: Option<f64>,
) {
    let elems: Vec<u8> = serde_json::from_str(elements).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'elements'", elements, &e));
    });
    let frac: Vec<[f64; 3]> = serde_json::from_str(frac_coords).unwrap_or_else(|e| {
        fail(crate::format::bad_json(
            "'fractional coords'",
            frac_coords,
            &e,
        ));
    });
    let params = sci_form::materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    if let Err(error) = params.validate() {
        fail(format!("Cell error: {error}"));
    }
    let cell = sci_form::materials::UnitCell::from_parameters(&params);
    match sci_form::periodic::build_periodic_molecule_checked(&elems, &frac, &cell, bond_tolerance)
    {
        Ok(pm) => println!("{}", serde_json::to_string_pretty(&pm).unwrap()),
        Err(error) => fail(format!("Periodic molecule error: {error}")),
    }
}

pub fn cmd_hapticity(elements: &str, coords: &str, bonds: Option<&str>) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let bond_list = match parse_bond_list(bonds) {
        Some(b) => b,
        None => perceive_bonds(&elems, &positions, 0.3),
    };
    match sci_form::periodic::detect_hapticity_checked(&elems, &positions, &bond_list) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => crate::format::fail(format!("Hapticity error: {error}")),
    }
}

#[allow(clippy::too_many_arguments)]
pub fn cmd_optimize_framework(
    smiles: &str,
    coords: &str,
    method: &str,
    max_iter: usize,
    force_tol: f64,
    energy_tol: f64,
    max_step: f64,
    fixed_atoms: Option<&str>,
    cell: Option<[f64; 6]>,
) {
    let mol = match sci_form::parse(smiles) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("Parse error: {}", e);
            std::process::exit(1);
        }
    };
    let n = mol.graph.node_count();
    let flat: Vec<f64> = serde_json::from_str(coords).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'coords'", coords, &e));
    });
    if flat.len() != n * 3 {
        eprintln!("coords length {} != 3 * atoms {}", flat.len(), n);
        std::process::exit(1);
    }
    let elems: Vec<u8> = (0..n)
        .map(|i| mol.graph[sci_form::graph::NodeIndex::new(i)].element)
        .collect();
    let initial_positions: Vec<[f64; 3]> = flat
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();

    let opt_method: sci_form::materials::geometry_opt::OptMethod = method
        .parse()
        .unwrap_or_else(|e| fail(format!("Optimiser error: {e}")));
    // `--fixed-atoms` omitted means "fix no atom" (blocker C-M5).
    let fixed: Vec<usize> =
        crate::format::parse_usize_list(fixed_atoms, "'fixed atoms'").unwrap_or_default();
    let lattice = cell.map(|c| {
        let params = sci_form::materials::CellParameters {
            a: c[0],
            b: c[1],
            c: c[2],
            alpha: c[3],
            beta: c[4],
            gamma: c[5],
        };
        if let Err(error) = params.validate() {
            fail(format!("Cell error: {error}"));
        }
        sci_form::materials::UnitCell::from_parameters(&params).lattice
    });

    let config = sci_form::materials::geometry_opt::FrameworkOptConfig {
        method: opt_method,
        max_iter,
        force_tol,
        energy_tol,
        max_step,
        fixed_atoms: fixed,
        lattice,
    };

    // UFF-backed energy/force closure (UFF works in kcal/mol and kcal/mol/Å).
    let ff = sci_form::forcefield::builder::build_uff_force_field(&mol);
    const KCAL_PER_EV: f64 = 23.0605;
    let energy_force = |_els: &[u8], pos: &[[f64; 3]]| -> Result<(f64, Vec<[f64; 3]>), String> {
        let flat: Vec<f64> = pos.iter().flat_map(|p| p.iter().copied()).collect();
        let mut grad = vec![0.0f64; flat.len()];
        let energy_kcal = ff.compute_system_energy_and_gradients(&flat, &mut grad);
        let mut forces = vec![[0.0f64; 3]; pos.len()];
        for (i, f) in forces.iter_mut().enumerate() {
            f[0] = -grad[3 * i] / KCAL_PER_EV;
            f[1] = -grad[3 * i + 1] / KCAL_PER_EV;
            f[2] = -grad[3 * i + 2] / KCAL_PER_EV;
        }
        Ok((energy_kcal / KCAL_PER_EV, forces))
    };

    match sci_form::materials::geometry_opt::optimize_framework(
        &elems,
        &initial_positions,
        &energy_force,
        &config,
    ) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("Framework optimization error: {}", e);
            std::process::exit(1);
        }
    }
}

// ─── Capabilities that used to be Rust-only (blocker C-H2) ─────────────────

pub fn cmd_uhf(elements: &str, coords: &str, charge: i32, multiplicity: u32) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let r = sci_form::compute_uhf(&elems, &positions, charge, multiplicity)
        .unwrap_or_else(|e| fail(format!("UHF error: {e}")));
    println!("{}", serde_json::to_string_pretty(&r.summary()).unwrap());
}

pub fn cmd_rohf(elements: &str, coords: &str, charge: i32, multiplicity: u32) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let r = sci_form::compute_rohf(&elems, &positions, charge, multiplicity)
        .unwrap_or_else(|e| fail(format!("ROHF error: {e}")));
    println!("{}", serde_json::to_string_pretty(&r.summary()).unwrap());
}

pub fn cmd_pm3_gradient(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let r = sci_form::compute_pm3_gradient(&elems, &positions)
        .unwrap_or_else(|e| fail(format!("PM3 gradient error: {e}")));
    println!("{}", serde_json::to_string_pretty(&r).unwrap());
}

pub fn cmd_xtb_gradient(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let r = sci_form::compute_xtb_gradient(&elems, &positions)
        .unwrap_or_else(|e| fail(format!("xTB gradient error: {e}")));
    println!("{}", serde_json::to_string_pretty(&r).unwrap());
}

pub fn cmd_uff_breakdown(smiles: &str, coords: &str) {
    let flat: Vec<f64> = serde_json::from_str(coords)
        .unwrap_or_else(|e| fail(crate::format::bad_json("'coords'", coords, &e)));
    let terms = sci_form::compute_uff_energy_breakdown(smiles, &flat)
        .unwrap_or_else(|e| fail(format!("UFF breakdown error: {e}")));
    println!("{}", serde_json::to_string_pretty(&terms).unwrap());
}

pub fn cmd_mmff94_breakdown(smiles: &str, coords: &str) {
    let flat: Vec<f64> = serde_json::from_str(coords)
        .unwrap_or_else(|e| fail(crate::format::bad_json("'coords'", coords, &e)));
    let terms = sci_form::compute_mmff94_energy_breakdown(smiles, &flat)
        .unwrap_or_else(|e| fail(format!("MMFF94 breakdown error: {e}")));
    println!("{}", serde_json::to_string_pretty(&terms).unwrap());
}

pub fn cmd_tpsa(smiles: &str) {
    let tpsa = sci_form::compute_tpsa_from_smiles(smiles)
        .unwrap_or_else(|e| fail(format!("TPSA error: {e}")));
    println!("{}", serde_json::to_string_pretty(&tpsa).unwrap());
}

pub fn cmd_ensemble(smiles: &str) {
    let r = sci_form::predict_ensemble_from_smiles(smiles)
        .unwrap_or_else(|e| fail(format!("Ensemble error: {e}")));
    println!("{}", serde_json::to_string_pretty(&r).unwrap());
}

pub fn cmd_parse_cif(path: &str, expand_symmetry: bool) {
    let text = read_input(path);
    let parse = if expand_symmetry {
        sci_form::parse_cif_expanded
    } else {
        sci_form::parse_cif
    };
    let structure = parse(&text).unwrap_or_else(|e| fail(format!("CIF error: {e}")));
    println!("{}", serde_json::to_string_pretty(&structure).unwrap());
}

pub fn cmd_write_cif(path: &str) {
    let text = read_input(path);
    let structure: sci_form::materials::CifStructure = serde_json::from_str(&text)
        .unwrap_or_else(|e| fail(crate::format::bad_json("'structure'", &text, &e)));
    if let Err(error) = structure.validate() {
        fail(format!("CIF structure error: {error}"));
    }
    print!("{}", sci_form::write_cif(&structure));
}

/// Read a file, or standard input when the path is "-".
fn read_input(path: &str) -> String {
    use std::io::Read;
    if path == "-" {
        let mut buffer = String::new();
        std::io::stdin()
            .read_to_string(&mut buffer)
            .unwrap_or_else(|e| fail(format!("cannot read standard input: {e}")));
        return buffer;
    }
    std::fs::read_to_string(path).unwrap_or_else(|e| fail(format!("cannot read {path}: {e}")))
}

#[cfg(feature = "alpha-redox-pka")]
fn electrochemistry_config(
    method: &str,
    n_conformers: usize,
) -> sci_form::electrochemistry::ElectrochemistryConfig {
    use sci_form::electrochemistry::{ElectrochemistryConfig, ElectrochemistryMethod};
    let method = match method.to_ascii_lowercase().as_str() {
        "uhf" | "hf" => ElectrochemistryMethod::Uhf,
        "xtb" | "gfn2" => ElectrochemistryMethod::Xtb,
        #[cfg(feature = "alpha-dft-hybrid")]
        "pbe0" | "hybrid" => ElectrochemistryMethod::Pbe0,
        other => fail(format!(
            "Invalid electrochemistry method '{other}'. Expected {}.",
            if cfg!(feature = "alpha-dft-hybrid") {
                "'uhf', 'xtb' or 'pbe0'"
            } else {
                "'uhf' or 'xtb'"
            }
        )),
    };
    ElectrochemistryConfig {
        method,
        n_conformers,
        ..Default::default()
    }
}

#[cfg(feature = "alpha-redox-pka")]
pub fn cmd_calibrated_pka(acid: &str, base: &str) {
    match sci_form::compute_calibrated_pka(acid, base) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("pKa error: {error}")),
    }
}

#[cfg(feature = "alpha-redox-pka")]
pub fn cmd_pka(
    acid: &str,
    base: &str,
    reference_acid: Option<&str>,
    reference_base: Option<&str>,
    reference_pka: Option<f64>,
    method: &str,
    n_conformers: usize,
) {
    use sci_form::electrochemistry::PkaReference;
    let reference = match (reference_acid, reference_base, reference_pka) {
        (Some(acid), Some(base), Some(pka)) => Some(PkaReference {
            acid_smiles: acid.to_string(),
            base_smiles: base.to_string(),
            pka,
        }),
        (None, None, None) => None,
        _ => {
            fail("--reference-acid, --reference-base and --reference-pka must be supplied together")
        }
    };
    let config = electrochemistry_config(method, n_conformers);
    match sci_form::compute_pka(acid, base, reference.as_ref(), &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => {
            eprintln!("pKa error: {error}");
            std::process::exit(1);
        }
    }
}

#[cfg(feature = "alpha-redox-pka")]
#[allow(clippy::too_many_arguments)]
pub fn cmd_redox(
    oxidized: &str,
    reduced: &str,
    n_electrons: u32,
    reference_oxidized: Option<&str>,
    reference_reduced: Option<&str>,
    reference_potential: Option<f64>,
    method: &str,
    n_conformers: usize,
) {
    use sci_form::electrochemistry::RedoxReference;
    let reference = match (
        reference_oxidized,
        reference_reduced,
        reference_potential,
    ) {
        (Some(oxidized), Some(reduced), Some(potential)) => Some(RedoxReference {
            oxidized_smiles: oxidized.to_string(),
            reduced_smiles: reduced.to_string(),
            n_electrons,
            potential_v: potential,
        }),
        (None, None, None) => None,
        _ => fail(
            "--reference-oxidized, --reference-reduced and --reference-potential must be supplied together",
        ),
    };
    let config = electrochemistry_config(method, n_conformers);
    match sci_form::compute_redox_potential(
        oxidized,
        reduced,
        n_electrons,
        reference.as_ref(),
        &config,
    ) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => {
            eprintln!("Redox error: {error}");
            std::process::exit(1);
        }
    }
}

#[cfg(feature = "alpha-epr")]
pub fn cmd_epr(elements: &str, coords: &str, nucleus: Option<u8>, charge: i32, multiplicity: u32) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::epr::EprConfig {
        nucleus,
        charge,
        multiplicity,
    };
    match sci_form::compute_epr_hyperfine(&elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("EPR error: {error}")),
    }
}

#[cfg(feature = "alpha-mp2")]
pub fn cmd_mp2(elements: &str, coords: &str) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    match sci_form::compute_mp2_energy(&elems, &positions) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("MP2 error: {error}")),
    }
}

#[cfg(feature = "alpha-core-spectroscopy")]
pub fn cmd_xps(
    elements: &str,
    coords: &str,
    elements_filter: Option<&str>,
    charge: i32,
    multiplicity: u32,
) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let filter: Option<Vec<u8>> = elements_filter.map(|value| {
        serde_json::from_str(value).unwrap_or_else(|error| {
            fail(format!("Invalid --elements-filter JSON: {error}"));
        })
    });
    let config = sci_form::xps::XpsConfig {
        charge,
        multiplicity,
        elements: filter,
    };
    match sci_form::compute_xps_binding_energies(&elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("XPS error: {error}")),
    }
}

pub fn cmd_gcmc(framework_json: &str, guest_json: &str, config_json: &str) {
    let framework: sci_form::gcmc::GcmcFramework = serde_json::from_str(framework_json)
        .unwrap_or_else(|error| fail(format!("Invalid framework JSON: {error}")));
    let guest: sci_form::gcmc::GuestModel = serde_json::from_str(guest_json)
        .unwrap_or_else(|error| fail(format!("Invalid guest JSON: {error}")));
    let config: sci_form::gcmc::GcmcConfig = serde_json::from_str(config_json)
        .unwrap_or_else(|error| fail(format!("Invalid config JSON: {error}")));
    match sci_form::compute_gcmc_isotherm(&framework, &guest, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("GCMC error: {error}")),
    }
}

fn sampling_coords(smiles: &str, coords: Option<&str>, seed: u64) -> Vec<f64> {
    match coords {
        Some(value) => serde_json::from_str(value)
            .unwrap_or_else(|error| fail(format!("Invalid coords JSON: {error}"))),
        None => {
            let conformer = sci_form::embed(smiles, seed);
            if let Some(error) = conformer.error {
                fail(format!("Embed error: {error}"));
            }
            conformer.coords
        }
    }
}

pub fn cmd_metadynamics(
    smiles: &str,
    coords: Option<&str>,
    config_json: Option<&str>,
    steps: Option<usize>,
    seed: u64,
) {
    let mut config: sci_form::enhanced_sampling::MetaDynamicsConfig = match config_json {
        Some(value) => serde_json::from_str(value)
            .unwrap_or_else(|error| fail(format!("Invalid metadynamics config JSON: {error}"))),
        None => sci_form::enhanced_sampling::MetaDynamicsConfig::default(),
    };
    if let Some(steps) = steps {
        config.max_steps = steps;
    }
    config.seed = seed;
    let coords = sampling_coords(smiles, coords, seed);
    match sci_form::run_uff_metadynamics(smiles, &coords, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("Metadynamics error: {error}")),
    }
}

pub fn cmd_opes(
    smiles: &str,
    coords: Option<&str>,
    config_json: Option<&str>,
    steps: Option<usize>,
    seed: u64,
) {
    let mut config: sci_form::enhanced_sampling::OpesConfig = match config_json {
        Some(value) => serde_json::from_str(value)
            .unwrap_or_else(|error| fail(format!("Invalid OPES config JSON: {error}"))),
        None => sci_form::enhanced_sampling::OpesConfig::default(),
    };
    if let Some(steps) = steps {
        config.max_steps = steps;
    }
    config.seed = seed;
    let coords = sampling_coords(smiles, coords, seed);
    match sci_form::run_uff_opes(smiles, &coords, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("OPES error: {error}")),
    }
}

pub fn cmd_network(config_json: &str) {
    let config: sci_form::networks::TemplateNetworkConfig = serde_json::from_str(config_json)
        .unwrap_or_else(|error| fail(format!("Invalid network config JSON: {error}")));
    match config.discover() {
        Ok(network) => println!("{}", serde_json::to_string_pretty(&network).unwrap()),
        Err(error) => fail(format!("Network discovery error: {error}")),
    }
}

#[cfg(feature = "alpha-raman")]
pub fn cmd_raman(smiles: &str, elements: &str, coords: &str, step: f64) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::raman::RamanConfig {
        step_angstrom: step,
    };
    match sci_form::compute_raman_spectrum(smiles, &elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("Raman error: {error}")),
    }
}

#[cfg(feature = "alpha-raman")]
pub fn cmd_vcd(smiles: &str, elements: &str, coords: &str, min_frequency: f64) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::vcd_roa::VcdRoaConfig {
        raman: sci_form::raman::RamanConfig::default(),
        min_frequency_cm1: min_frequency,
    };
    match sci_form::compute_vcd_spectrum(smiles, &elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("VCD error: {error}")),
    }
}

#[cfg(feature = "alpha-raman")]
pub fn cmd_roa(smiles: &str, elements: &str, coords: &str, min_frequency: f64) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::vcd_roa::VcdRoaConfig {
        raman: sci_form::raman::RamanConfig::default(),
        min_frequency_cm1: min_frequency,
    };
    match sci_form::compute_roa_spectrum(smiles, &elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("ROA error: {error}")),
    }
}

#[cfg(feature = "alpha-qmmm")]
pub fn cmd_qmmm(system_json: &str, config_json: &str) {
    let system: sci_form::qmmm::QmMmSystem = serde_json::from_str(system_json)
        .unwrap_or_else(|error| fail(format!("Invalid QM/MM system JSON: {error}")));
    let config: sci_form::qmmm::QmMmConfig = serde_json::from_str(config_json)
        .unwrap_or_else(|error| fail(format!("Invalid QM/MM config JSON: {error}")));
    match sci_form::compute_qmmm_energy(&system, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("QM/MM error: {error}")),
    }
}

#[cfg(feature = "alpha-free-energy")]
pub fn cmd_free_energy(samples_json: &str, estimator: &str, config_json: Option<&str>) {
    use sci_form::free_energy::{FreeEnergyConfig, FreeEnergyEstimator};
    let samples: Vec<sci_form::free_energy::AlchemicalSample> = serde_json::from_str(samples_json)
        .unwrap_or_else(|error| fail(format!("Invalid samples JSON: {error}")));
    let estimator = match estimator.to_ascii_lowercase().as_str() {
        "fep" => FreeEnergyEstimator::Fep,
        "bar" => FreeEnergyEstimator::Bar,
        "mbar" => FreeEnergyEstimator::Mbar,
        other => fail(format!(
            "Invalid estimator '{other}'. Expected 'fep', 'bar' or 'mbar'."
        )),
    };
    let config: FreeEnergyConfig = match config_json {
        Some(value) => serde_json::from_str(value)
            .unwrap_or_else(|error| fail(format!("Invalid free-energy config JSON: {error}"))),
        None => FreeEnergyConfig::default(),
    };
    match sci_form::free_energy::estimate_free_energy(&samples, estimator, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("Free-energy error: {error}")),
    }
}

pub fn cmd_active_learning(request_json: &str) {
    let request: sci_form::active_learning::ActiveLearningRequest =
        serde_json::from_str(request_json)
            .unwrap_or_else(|error| fail(format!("Invalid active-learning request JSON: {error}")));
    match sci_form::active_learning::propose_active_learning(
        &request.model,
        &request.labeled,
        &request.candidates,
        &request.acquisition,
        request.n,
    ) {
        Ok(indices) => println!("{}", serde_json::to_string_pretty(&indices).unwrap()),
        Err(error) => fail(format!("Active-learning error: {error}")),
    }
}

pub fn cmd_conformal(predictions_json: &str, targets_json: &str, coverage: f64) {
    let predictions: Vec<f64> = serde_json::from_str(predictions_json)
        .unwrap_or_else(|error| fail(format!("Invalid predictions JSON: {error}")));
    let targets: Vec<f64> = serde_json::from_str(targets_json)
        .unwrap_or_else(|error| fail(format!("Invalid targets JSON: {error}")));
    match sci_form::active_learning::ConformalCalibrator::fit(&predictions, &targets, coverage) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("Conformal error: {error}")),
    }
}

#[cfg(feature = "alpha-rism")]
pub fn cmd_rism(beta_u_json: &str, susceptibility_json: &str, config_json: &str) {
    let beta_u: Vec<f64> = serde_json::from_str(beta_u_json)
        .unwrap_or_else(|error| fail(format!("Invalid beta-u JSON: {error}")));
    let susceptibility: Vec<f64> = serde_json::from_str(susceptibility_json)
        .unwrap_or_else(|error| fail(format!("Invalid susceptibility JSON: {error}")));
    let config: sci_form::rism::RismConfig = serde_json::from_str(config_json)
        .unwrap_or_else(|error| fail(format!("Invalid RISM config JSON: {error}")));
    match sci_form::solve_3d_rism(&beta_u, &susceptibility, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("3D-RISM error: {error}")),
    }
}

pub fn cmd_kmc(config_json: &str) {
    let config: sci_form::kmc::KmcConfig = serde_json::from_str(config_json)
        .unwrap_or_else(|error| fail(format!("Invalid kMC config JSON: {error}")));
    match sci_form::run_kinetic_monte_carlo(&config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("kMC error: {error}")),
    }
}

#[cfg(feature = "alpha-dft-hybrid")]
pub fn cmd_pbe0(elements: &str, coords: &str, max_iterations: usize) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::dft::ks_fock::DftConfig {
        method: sci_form::dft::ks_fock::DftMethod::Pbe0,
        max_iterations,
        ..Default::default()
    };
    match sci_form::dft::ks_fock::solve_ks_dft(&elems, &positions, &config) {
        Ok(result) if result.converged => {
            println!("{}", serde_json::to_string_pretty(&result).unwrap())
        }
        Ok(result) => fail(format!(
            "PBE0 SCF did not converge after {} iterations",
            result.scf_iterations
        )),
        Err(error) => fail(format!("PBE0 error: {error}")),
    }
}

#[cfg(feature = "alpha-nmr-all")]
pub fn cmd_nmr_all(
    elements: &str,
    coords: &str,
    charge: i32,
    multiplicity: u32,
    max_scf_iterations: usize,
    allow_basis_fallback: bool,
) {
    let (elems, _, positions) = parse_elems_coords(elements, coords);
    let config = sci_form::GiaoNmrConfig {
        charge,
        multiplicity,
        max_scf_iterations,
        allow_basis_fallback,
        ..Default::default()
    };
    match sci_form::nmr_all::compute_all_nmr(&elems, &positions, &config) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(error) => fail(format!("NMR error: {error}")),
    }
}

#[cfg(feature = "alpha-nmr-all")]
pub fn cmd_nmr_isotopes(element: u8) {
    let isotopes = sci_form::nmr_all::active_isotopes(element);
    println!("{}", serde_json::to_string_pretty(&isotopes).unwrap());
}
