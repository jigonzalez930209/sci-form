//! Real GPU-vs-CPU parity gate (native wgpu backend).
//!
//! These tests exercise the actual `wgpu` device. On a machine without a
//! compatible adapter they are skipped with a message; set
//! `SCIFORM_REQUIRE_GPU=1` to turn a missing adapter into a failure (useful
//! for a dedicated GPU runner).
//!
//! The thresholds are the ones used by the candidate benchmarks in
//! `tests/regression/test_gpu_candidates.rs`, promoted here to hard
//! assertions so a kernel regression cannot hide behind the benchmark
//! harness that turns panics into `SKIPPED` lines.
//!
//! Systems are deliberately small: the goal is numerical parity, not a
//! throughput comparison.

#![cfg(feature = "experimental-gpu")]

use sci_form::gpu::context::GpuContext;

fn gpu_context(label: &str) -> Option<GpuContext> {
    let ctx = GpuContext::best_available();
    if ctx.is_gpu_available() {
        eprintln!("{label}: {}", ctx.capabilities.backend);
        return Some(ctx);
    }

    let message = format!(
        "GPU unavailable for {label}: {}",
        ctx.activation_report().reason
    );
    if std::env::var_os("SCIFORM_REQUIRE_GPU").is_some() {
        panic!("{message}");
    }
    eprintln!("{message}; skipping");
    None
}

fn water() -> (Vec<u8>, Vec<[f64; 3]>) {
    (
        vec![8, 1, 1],
        vec![
            [0.000, 0.000, 0.117],
            [0.000, 0.757, -0.469],
            [0.000, -0.757, -0.469],
        ],
    )
}

fn benzene() -> (Vec<u8>, Vec<[f64; 3]>) {
    let conformer = sci_form::embed("c1ccccc1", 42);
    assert!(conformer.error.is_none(), "embed failed");
    let positions = conformer
        .coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|p| [p[0], p[1], p[2]])
        .collect();
    (conformer.elements, positions)
}

fn to_bohr(positions: &[[f64; 3]]) -> Vec<[f64; 3]> {
    const ANGSTROM_TO_BOHR: f64 = 1.889_725_988_6;
    positions
        .iter()
        .map(|p| {
            [
                p[0] * ANGSTROM_TO_BOHR,
                p[1] * ANGSTROM_TO_BOHR,
                p[2] * ANGSTROM_TO_BOHR,
            ]
        })
        .collect()
}

fn max_abs_diff(lhs: &[f64], rhs: &[f64]) -> f64 {
    assert_eq!(lhs.len(), rhs.len(), "length mismatch");
    lhs.iter()
        .zip(rhs)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max)
}

#[test]
fn vector_add_matches_cpu() {
    let Some(ctx) = gpu_context("vector add") else {
        return;
    };
    let lhs: Vec<f32> = (0..10_000).map(|i| (i as f32) * 0.25).collect();
    let rhs: Vec<f32> = (0..10_000).map(|i| 1.0 - (i as f32) * 0.125).collect();
    let gpu = ctx.vector_add_f32(&lhs, &rhs).expect("GPU vector add");
    let cpu: Vec<f32> = lhs.iter().zip(&rhs).map(|(a, b)| a + b).collect();
    let max_diff = cpu
        .iter()
        .zip(&gpu)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f32, f32::max);
    assert!(max_diff <= 1e-5, "vector add mismatch: {max_diff:e}");
}

#[test]
fn eri_matches_cpu() {
    let Some(ctx) = gpu_context("ERI") else {
        return;
    };
    // The GPU kernel is s-only; use a 20-atom hydrogen chain so every basis
    // function is an s function. p/d bases are covered by the rejection test
    // in src/gpu/two_electron_gpu.rs.
    let elements = vec![1u8; 20];
    let positions_bohr: Vec<[f64; 3]> = (0..20).map(|i| [i as f64 * 1.7, 0.0, 0.0]).collect();
    let basis = sci_form::scf::basis::BasisSet::sto3g(&elements, &positions_bohr);

    let cpu = sci_form::scf::two_electron::TwoElectronIntegrals::compute_parallel(&basis);
    let gpu =
        sci_form::gpu::two_electron_gpu::compute_eris_gpu(&ctx, &basis).expect("GPU ERI dispatch");
    let n = basis.n_basis;
    let mut worst = 0.0f64;
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                for l in 0..n {
                    worst = worst.max((cpu.get(i, j, k, l) - gpu.get(i, j, k, l)).abs());
                }
            }
        }
    }
    eprintln!("ERI H20 max |Δ| = {worst:e} a.u.");
    assert!(worst < 5e-5, "ERI mismatch: {worst:e}");
}

#[test]
fn fock_matches_cpu() {
    let Some(ctx) = gpu_context("Fock build") else {
        return;
    };
    let (elements, positions) = water();
    let system = sci_form::scf::types::MolecularSystem::from_angstrom(&elements, &positions, 0, 1);
    let basis =
        sci_form::scf::basis::BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let eris = sci_form::scf::two_electron::TwoElectronIntegrals::compute_parallel(&basis);
    let n = basis.n_basis;

    // Deterministic symmetric H_core and density trial matrices.
    let h_core: Vec<f64> = (0..n * n)
        .map(|idx| {
            let i = idx / n;
            let j = idx % n;
            if i == j {
                -1.0 - 0.1 * i as f64
            } else {
                0.02 / (1.0 + (i as f64 - j as f64).abs())
            }
        })
        .collect();
    let density_seed: Vec<f64> = (0..n * n)
        .map(|idx| {
            let i = idx / n;
            let j = idx % n;
            if i == j {
                0.5
            } else {
                0.01 * ((i + 2 * j) as f64).sin()
            }
        })
        .collect();
    let mut density = density_seed.clone();
    for i in 0..n {
        for j in 0..i {
            let value = 0.5 * (density_seed[i * n + j] + density_seed[j * n + i]);
            density[i * n + j] = value;
            density[j * n + i] = value;
        }
    }

    let eri_flat: Vec<f64> = (0..n * n * n * n)
        .map(|idx| {
            let l = idx % n;
            let k = (idx / n) % n;
            let j = (idx / (n * n)) % n;
            let i = idx / (n * n * n);
            eris.get(i, j, k, l)
        })
        .collect();
    let gpu = sci_form::gpu::fock_build_gpu::build_fock_gpu(&ctx, &h_core, &density, &eri_flat, n)
        .expect("GPU Fock dispatch");

    let mut cpu = h_core.clone();
    for i in 0..n {
        for j in 0..n {
            let mut g = 0.0;
            for k in 0..n {
                for l in 0..n {
                    let p = density[k * n + l];
                    g += p * (eris.get(i, j, k, l) - 0.5 * eris.get(i, k, j, l));
                }
            }
            cpu[i * n + j] += g;
        }
    }

    let worst = max_abs_diff(&cpu, &gpu);
    eprintln!("Fock H2O max |Δ| = {worst:e}");
    assert!(worst < 5e-5, "Fock mismatch: {worst:e}");
}

#[test]
fn gamma_matrix_matches_cpu() {
    let Some(ctx) = gpu_context("gamma matrix") else {
        return;
    };
    let (elements, positions) = water();
    let pos_bohr = to_bohr(&positions);
    let eta: Vec<f64> = elements
        .iter()
        .map(|&z| match z {
            1 => 0.4720,
            8 => 0.4991,
            _ => 0.3,
        })
        .collect();

    let cpu = sci_form::scf::fock_matrix::build_gamma_matrix(&eta, &pos_bohr);
    let gpu = sci_form::gpu::gamma_matrix_gpu::build_gamma_gpu(&ctx, &eta, &pos_bohr)
        .expect("GPU gamma dispatch");
    let n = cpu.nrows();
    let mut worst = 0.0f64;
    for i in 0..n {
        for j in 0..n {
            worst = worst.max((cpu[(i, j)] - gpu[(i, j)]).abs());
        }
    }
    eprintln!("Gamma H2O max |Δ| = {worst:e}");
    assert!(worst < 1e-5, "gamma matrix mismatch: {worst:e}");
}

#[test]
fn orbital_and_density_grids_match_cpu() {
    let Some(_ctx) = gpu_context("orbital/density grids") else {
        return;
    };
    let (elements, positions) = water();
    let system = sci_form::scf::types::MolecularSystem::from_angstrom(&elements, &positions, 0, 1);
    let config = sci_form::scf::scf_loop::ScfConfig {
        max_iterations: 20,
        energy_threshold: 1e-5,
        density_threshold: 1e-4,
        diis_size: 4,
        level_shift: 0.0,
        damping: 0.15,
        use_parallel_eri: true,
        parallel_threshold: 0,
    };
    let scf = sci_form::scf::scf_loop::run_scf(&system, &config);
    let basis =
        sci_form::scf::basis::BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let params =
        sci_form::gpu::orbital_grid::GridParams::from_molecule(&system.positions_bohr, 0.5, 3.0);

    let homo = scf.n_electrons / 2 - 1;
    let cpu_orbital = sci_form::gpu::orbital_grid::evaluate_orbital_cpu(
        &basis,
        &scf.mo_coefficients,
        homo,
        &params,
    );
    let (gpu_orbital, report) = sci_form::gpu::orbital_grid::evaluate_orbital_with_report(
        &basis,
        &scf.mo_coefficients,
        homo,
        &params,
    );
    assert!(
        report.used_gpu,
        "orbital grid did not use GPU: {}",
        report.note
    );
    let orbital_diff = max_abs_diff(&cpu_orbital.values, &gpu_orbital.values);
    eprintln!("Orbital grid H2O max |Δ| = {orbital_diff:e}");
    assert!(
        orbital_diff < 5e-5,
        "orbital grid mismatch: {orbital_diff:e}"
    );

    let density = sci_form::scf::density_matrix::build_density_matrix(
        &scf.mo_coefficients,
        scf.n_electrons / 2,
    );
    let cpu_density = sci_form::gpu::orbital_grid::evaluate_density_cpu(&basis, &density, &params);
    let (gpu_density, density_report) =
        sci_form::gpu::density_grid_gpu::evaluate_density_with_report(&basis, &density, &params);
    assert!(
        density_report.used_gpu,
        "density grid did not use GPU: {}",
        density_report.note
    );
    let density_diff = max_abs_diff(&cpu_density, &gpu_density);
    eprintln!("Density grid H2O max |Δ| = {density_diff:e}");
    assert!(
        density_diff < 1e-3,
        "density grid mismatch: {density_diff:e}"
    );
}

#[test]
fn esp_grid_matches_cpu() {
    let Some(_ctx) = gpu_context("ESP grid") else {
        return;
    };
    let (elements, positions) = water();
    let charges = [-0.8, 0.4, 0.4];
    let config = sci_form::esp::EspGridConfig {
        spacing: 0.7,
        padding: 2.0,
        ..Default::default()
    };

    let cpu = sci_form::esp::compute_esp_grid_with_config(&elements, &positions, &charges, config)
        .expect("CPU ESP grid");
    let (gpu, report) = sci_form::gpu::esp_grid_gpu::compute_esp_grid_with_report(
        &elements, &positions, &charges, config,
    );
    assert!(report.used_gpu, "ESP grid did not use GPU: {}", report.note);
    assert_eq!(cpu.values.len(), gpu.values.len());
    let worst = max_abs_diff(&cpu.values, &gpu.values);
    eprintln!("ESP grid H2O max |Δ| = {worst:e} Ha/e");
    assert!(worst < 5e-5, "ESP grid mismatch: {worst:e}");
}

#[test]
fn eeq_charges_match_cpu() {
    let Some(ctx) = gpu_context("EEQ charges") else {
        return;
    };
    let (elements, positions) = benzene();
    let config = sci_form::charges_eeq::EeqConfig::default();
    let cpu = sci_form::charges_eeq::compute_eeq_charges(&elements, &positions, &config);
    let gpu = sci_form::gpu::eeq_gpu::compute_eeq_charges_gpu(&ctx, &elements, &positions, &config)
        .expect("GPU EEQ dispatch");
    let charge_diff = max_abs_diff(&cpu.charges, &gpu.charges);
    let total_diff = (cpu.total_charge - gpu.total_charge).abs();
    eprintln!("EEQ benzene max |Δq| = {charge_diff:e}, |ΔQ| = {total_diff:e}");
    assert!(charge_diff < 1e-3, "EEQ charge mismatch: {charge_diff:e}");
    assert!(
        total_diff < 1e-6,
        "EEQ total charge mismatch: {total_diff:e}"
    );
}

#[test]
fn cpm_charges_match_cpu() {
    let Some(ctx) = gpu_context("CPM charges") else {
        return;
    };
    // Two small electrodes with the same potential; the 2-site closed form is
    // not used here, the CPU path is the reference.
    let positions = vec![
        [0.0, 0.0, 0.0],
        [1.4, 0.0, 0.0],
        [0.0, 0.0, 6.0],
        [1.4, 0.0, 6.0],
    ];
    let elements = vec![6, 6, 6, 6];
    let config = sci_form::cpm::CpmConfig::default();
    let cpu = sci_form::cpm::compute_cpm_charges(&elements, &positions, &config);
    let gpu = sci_form::gpu::cpm_gpu::compute_cpm_charges_gpu(&ctx, &elements, &positions, &config)
        .expect("GPU CPM dispatch");
    let charge_diff = max_abs_diff(&cpu.charges, &gpu.charges);
    eprintln!("CPM 2-site max |Δq| = {charge_diff:e}");
    assert!(charge_diff < 1e-5, "CPM charge mismatch: {charge_diff:e}");
}

#[cfg(feature = "alpha-kinetics")]
#[test]
fn htst_sweep_matches_cpu() {
    use sci_form::kinetics::{evaluate_htst_temperature_sweep, ElementaryStep};

    let Some(ctx) = gpu_context("HTST sweep") else {
        return;
    };
    let step = ElementaryStep {
        step_id: "parity".into(),
        activation_free_energy_ev: 0.65,
        reaction_free_energy_ev: -0.20,
        prefactor_s_inv: None,
    };
    let temperatures: Vec<f64> = (0..320).map(|i| 280.0 + 1.5 * i as f64).collect();
    let cpu = evaluate_htst_temperature_sweep(&step, &temperatures, 1.0).expect("CPU HTST");
    let gpu = sci_form::kinetics::gpu::evaluate_htst_sweep_gpu(&ctx, &step, &temperatures, 1.0)
        .expect("GPU HTST");
    assert_eq!(cpu.len(), gpu.len());
    let mut worst = 0.0f64;
    for (c, g) in cpu.iter().zip(&gpu) {
        for (a, b) in [
            (c.forward_rate_s_inv, g.forward_rate_s_inv),
            (c.reverse_rate_s_inv, g.reverse_rate_s_inv),
            (c.equilibrium_constant, g.equilibrium_constant),
        ] {
            worst = worst.max((a - b).abs() / a.abs().max(1e-300));
        }
    }
    eprintln!("HTST sweep max relative |Δ| = {worst:e}");
    assert!(worst < 1e-4, "HTST sweep mismatch: {worst:e}");
}

#[cfg(feature = "alpha-periodic-linear")]
#[test]
fn periodic_bloch_assembly_matches_cpu() {
    use nalgebra::DMatrix;
    use sci_form::periodic_linear::{monkhorst_pack_mesh, KMeshCentering, KMeshConfig};

    let Some(ctx) = gpu_context("periodic Bloch assembly") else {
        return;
    };
    let h0 = DMatrix::from_row_slice(2, 2, &[2.0, 0.1, 0.1, 1.5]);
    let h1 = DMatrix::from_row_slice(2, 2, &[0.2, -0.05, 0.15, 0.3]);
    let s0 = DMatrix::identity(2, 2);
    let s1 = DMatrix::from_row_slice(2, 2, &[0.1, 0.0, 0.0, 0.1]);
    let h_blocks: Vec<(&DMatrix<f64>, [i32; 3])> = vec![(&h0, [0, 0, 0]), (&h1, [1, 0, 0])];
    let s_blocks: Vec<(&DMatrix<f64>, [i32; 3])> = vec![(&s0, [0, 0, 0]), (&s1, [1, 0, 0])];
    let mesh = monkhorst_pack_mesh(&KMeshConfig {
        grid: [5, 4, 4],
        centering: KMeshCentering::MonkhorstPack,
    })
    .expect("mesh");
    assert!(mesh.points.len() >= 64);

    let (h_cpu, s_cpu) =
        sci_form::periodic_linear::assemble_periodic_operators(&h_blocks, &s_blocks, &mesh);
    let (h_gpu, s_gpu, used_gpu) =
        sci_form::periodic_linear::gpu::assemble_periodic_operators_gpu_with_report(
            &ctx, &h_blocks, &s_blocks, &mesh,
        );
    assert!(
        used_gpu,
        "periodic Bloch assembly silently fell back to CPU"
    );
    assert_eq!(h_gpu.len(), h_cpu.len());
    assert_eq!(s_gpu.len(), s_cpu.len());
    let mut worst = 0.0f64;
    for (g, c) in h_gpu.iter().zip(&h_cpu).chain(s_gpu.iter().zip(&s_cpu)) {
        for i in 0..g.nrows() {
            for j in 0..g.ncols() {
                worst = worst.max((g[(i, j)] - c[(i, j)]).abs());
            }
        }
    }
    eprintln!(
        "Periodic Bloch max |Δ| = {worst:e} ({} k-points)",
        mesh.points.len()
    );
    assert!(worst < 1e-4, "periodic Bloch mismatch: {worst:e}");
}

#[test]
fn edl_profiles_match_cpu() {
    use sci_form::edl::{compute_edl_profile, scan_edl_capacitance, EdlConfig, EdlModel};

    let Some(ctx) = gpu_context("EDL profiles") else {
        return;
    };
    let config = EdlConfig {
        model: EdlModel::GouyChapmanStern,
        ionic_strength_m: 0.1,
        numerics: sci_form::edl::EdlNumerics {
            n_points: 64,
            extent_angstrom: 10.0,
        },
        ..Default::default()
    };
    let values: Vec<f64> = (0..40).map(|i| -0.2 + 0.4 * i as f64 / 39.0).collect();
    let cpu_scan = scan_edl_capacitance(-0.2, 0.2, 40, &config).expect("CPU scan");
    let gpu_scan = sci_form::edl::gpu::scan_edl_capacitance_gpu(&ctx, -0.2, 0.2, 40, &config)
        .expect("GPU scan");
    let mut worst = 0.0f64;
    for (c, g) in cpu_scan.iter().zip(&gpu_scan) {
        worst = worst.max((c.1 - g.1).abs() / c.1.abs().max(1e-30));
    }
    eprintln!("EDL scan max relative |ΔC| = {worst:e}");
    assert!(worst < 5e-5, "EDL capacitance mismatch: {worst:e}");

    let cpu_profiles: Vec<_> = values
        .iter()
        .map(|&v| compute_edl_profile(v, &config).expect("CPU profile"))
        .collect();
    let gpu_profiles =
        sci_form::edl::gpu::compute_edl_profiles_gpu(&ctx, &values, &config).expect("GPU profiles");
    assert_eq!(cpu_profiles.len(), gpu_profiles.len());
    let mut worst_profile = 0.0f64;
    for (idx, (c, g)) in cpu_profiles.iter().zip(&gpu_profiles).enumerate() {
        assert!(
            g.used_gpu,
            "EDL profile at index {idx} ({} V) silently fell back to CPU",
            values[idx]
        );
        for (a, b) in [
            (&c.electrostatic_potential_v, &g.electrostatic_potential_v),
            (&c.field_strength_v_per_m, &g.field_strength_v_per_m),
            (&c.charge_density_c_per_m3, &g.charge_density_c_per_m3),
            (&c.ion_density_relative, &g.ion_density_relative),
            (&c.dielectric_profile, &g.dielectric_profile),
        ] {
            let scale = a.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1e-30);
            for (x, y) in a.iter().zip(b) {
                worst_profile = worst_profile.max((x - y).abs() / scale);
            }
        }
    }
    eprintln!("EDL profile max relative |Δ| = {worst_profile:e}");
    assert!(
        worst_profile < 5e-5,
        "EDL profile mismatch: {worst_profile:e}"
    );
}

#[test]
fn alpb_born_radii_gpu_matches_cpu_on_benzene() {
    let Some(ctx) = gpu_context("ALPB Born radii") else {
        return;
    };
    let (elements, positions) = benzene();
    let cpu = sci_form::solvation_alpb::compute_born_radii(&elements, &positions, 1.4).unwrap();
    let gpu =
        sci_form::gpu::alpb_born_gpu::compute_born_radii_gpu(&ctx, &elements, &positions, 1.4)
            .unwrap();
    let diff = max_abs_diff(&cpu.radii, &gpu.radii);
    assert!(diff < 1e-3, "ALPB Born GPU vs CPU max diff = {diff:e}");
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

#[test]
fn hct_born_radii_gpu_matches_cpu() {
    use sci_form::solvation_alpb::{descreening_scale, intrinsic_radius, OBC_OFFSET};
    let Some(ctx) = gpu_context("HCT Born radii") else {
        return;
    };
    let (elements, positions) = benzene();
    let gpu = sci_form::gpu::hct_born_gpu::compute_hct_born_radii_gpu(&ctx, &elements, &positions)
        .unwrap();
    let offset_radius = |i: usize| intrinsic_radius(elements[i]) - OBC_OFFSET;
    let cpu: Vec<f64> = (0..elements.len())
        .map(|i| {
            let rho = offset_radius(i);
            let mut integral = 0.0;
            for j in (0..elements.len()).filter(|&j| j != i) {
                let r = distance(positions[i], positions[j]);
                let s = descreening_scale(elements[j]) * offset_radius(j);
                // Shell-by-shell quadrature of ∫ dV / (4π x⁴) over sphere j
                // outside atom i.
                let (lo, hi) = (rho.max((r - s).abs()), r + s);
                let steps = 20_000;
                let h = (hi - lo) / steps as f64;
                for k in 0..steps {
                    let x = lo + (k as f64 + 0.5) * h;
                    integral += (s * s - (r - x).powi(2)) / (4.0 * r * x) / (x * x) * h;
                }
            }
            1.0 / (1.0 / rho - integral)
        })
        .collect();
    let diff = max_abs_diff(&cpu, &gpu);
    assert!(diff < 1e-3, "HCT Born GPU vs CPU max diff = {diff:e}");
}

#[test]
fn ani_radial_aev_gpu_matches_cpu_with_more_than_16_shifts() {
    let Some(ctx) = gpu_context("ANI radial AEV") else {
        return;
    };
    let (elements, positions) = benzene();
    let species: Vec<u32> = elements
        .iter()
        .map(|&z| if z == 6 { 1 } else { 0 })
        .collect();
    let eta = [19.7, 4.0];
    let rs: Vec<f64> = (0..20).map(|i| 0.8 + 0.2 * i as f64).collect();
    let (cutoff, n_species) = (5.2, 4);
    let gpu = sci_form::gpu::ani_aev_gpu::compute_radial_aev_gpu(
        &ctx, &species, &positions, &eta, &rs, cutoff, n_species,
    )
    .unwrap();

    let n_radial = eta.len() * rs.len();
    let mut cpu = vec![0.0; elements.len() * n_species * n_radial];
    for i in 0..elements.len() {
        for j in (0..elements.len()).filter(|&j| j != i) {
            let r = distance(positions[i], positions[j]);
            if r >= cutoff {
                continue;
            }
            let fc = 0.5 * (1.0 + (std::f64::consts::PI * r / cutoff).cos());
            for (ie, e) in eta.iter().enumerate() {
                for (ir, s) in rs.iter().enumerate() {
                    let block = (i * n_species + species[j] as usize) * n_radial;
                    cpu[block + ie * rs.len() + ir] += (-e * (r - s).powi(2)).exp() * fc;
                }
            }
        }
    }
    let diff = max_abs_diff(&cpu, &gpu);
    assert!(diff < 1e-4, "radial AEV GPU vs CPU max diff = {diff:e}");
}

/// Hydrogen chain long enough to cover Boys arguments between 25 and 30, where
/// the series used by the kernels needs more than 50 terms.
#[test]
fn one_electron_gpu_matches_cpu_on_s_basis() {
    use sci_form::scf::basis::BasisSet;
    let Some(ctx) = gpu_context("one-electron matrices") else {
        return;
    };
    let elements = vec![1u8; 12];
    let positions: Vec<[f64; 3]> = (0..12).map(|i| [1.1 * i as f64, 0.0, 0.0]).collect();
    let basis = BasisSet::sto3g(&elements, &positions);
    let gpu = sci_form::gpu::one_electron_gpu::compute_one_electron_gpu(
        &ctx, &basis, &elements, &positions,
    )
    .unwrap();
    assert!(gpu.used_gpu);
    let overlap = sci_form::scf::overlap_matrix::build_overlap_matrix(&basis);
    let kinetic = sci_form::scf::kinetic_matrix::build_kinetic_matrix(&basis);
    let nuclear =
        sci_form::scf::nuclear_matrix::build_nuclear_matrix(&basis, &elements, &positions);
    for (label, cpu, gpu) in [
        ("S", overlap, gpu.overlap),
        ("T", kinetic, gpu.kinetic),
        ("V", nuclear, gpu.nuclear),
    ] {
        let diff = max_abs_diff(cpu.as_slice(), &gpu);
        assert!(diff < 2e-5, "{label} GPU vs CPU max diff = {diff:e}");
    }
}

#[test]
fn mmff94_nonbonded_gpu_matches_cpu_on_cluster() {
    let Some(ctx) = gpu_context("MMFF94 nonbonded") else {
        return;
    };
    let (base_el, base_pos) = benzene();
    let mut elements = Vec::new();
    let mut positions = Vec::new();
    // Tile 5 benzene molecules (60 atoms >= GPU_DISPATCH_THRESHOLD=50).
    for copy in 0..5 {
        let shift = copy as f64 * 4.0;
        elements.extend_from_slice(&base_el);
        for p in &base_pos {
            positions.push([p[0] + shift, p[1], p[2]]);
        }
    }
    let n = elements.len();
    let coords: Vec<f64> = positions.iter().flat_map(|p| *p).collect();
    let charges: Vec<f64> = elements
        .iter()
        .map(|&z| if z == 6 { -0.15 } else { 0.15 })
        .collect();
    let vdw_radii: Vec<f64> = elements
        .iter()
        .map(|&z| if z == 6 { 1.9 } else { 1.4 })
        .collect();
    let vdw_epsilon: Vec<f64> = elements
        .iter()
        .map(|&z| if z == 6 { 0.06 } else { 0.02 })
        .collect();
    let cpu = sci_form::gpu::mmff94_gpu::compute_mmff94_nonbonded_cpu(
        &coords,
        &charges,
        &vdw_radii,
        &vdw_epsilon,
        &[],
        "cpu",
    );
    let gpu = sci_form::gpu::mmff94_gpu::compute_mmff94_nonbonded_gpu(
        &ctx,
        &coords,
        &charges,
        &vdw_radii,
        &vdw_epsilon,
        &[],
    )
    .unwrap();
    assert!(gpu.used_gpu);
    let rel_err = (cpu.total_energy - gpu.total_energy).abs() / cpu.total_energy.abs().max(1.0);
    assert!(
        rel_err < 1e-5,
        "MMFF94 GPU {} vs CPU {} (rel_err={rel_err:e})",
        gpu.total_energy,
        cpu.total_energy
    );
    let _ = n;
}

#[test]
fn stda_j_matrix_gpu_matches_cpu() {
    let Some(ctx) = gpu_context("sTDA J matrix") else {
        return;
    };
    let n_atoms = 8;
    let n_singles = 104;
    let q_matrix: Vec<f64> = (0..(n_atoms * n_singles))
        .map(|i| ((i as f64 + 1.0) * 0.13).sin() * 0.2)
        .collect();
    let mut gamma = vec![0.0; n_atoms * n_atoms];
    for i in 0..n_atoms {
        for j in 0..n_atoms {
            gamma[i * n_atoms + j] = 1.0 / (1.0 + (i as f64 - j as f64).abs());
        }
    }
    let cpu = sci_form::gpu::stda_gpu::compute_stda_j_matrix_gpu(
        &GpuContext::cpu_fallback(),
        &q_matrix,
        &gamma,
        n_atoms,
        n_singles,
    )
    .unwrap();
    let gpu = sci_form::gpu::stda_gpu::compute_stda_j_matrix_gpu(
        &ctx, &q_matrix, &gamma, n_atoms, n_singles,
    )
    .unwrap();
    let diff = max_abs_diff(&cpu, &gpu);
    assert!(diff < 1e-3, "sTDA J matrix GPU vs CPU max diff = {diff:e}");
}
