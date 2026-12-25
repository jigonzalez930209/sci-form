//! GPU-assisted CPM charges: GPU Coulomb matrix + CPU SCF update.
//!
//! Builds the dielectrically screened Coulomb coupling matrix **J** on the
//! GPU and then equilibrates the constant-potential charges on the CPU.
//!
//! # Contract with callers
//!
//! The CPU implementation in [`crate::cpm::compute_cpm_charges`] always
//! works; this module is the optional accelerator. The GPU path only replaces
//! the O(N²) construction of **J**.
//!
//! # Units
//!
//! `positions` are in **Å**; the coupling entries are in **eV·Å** and the
//! charges, grand potential and electrostatic energy in **e** and **eV**.
//!
//! # Numerical differences w.r.t. the CPU implementation
//!
//! The coupling is computed in `f32`, with an approximation of `erf` that is
//! good to about 1e-7. The equations are solved by the same CPU code
//! ([`crate::cpm::grand_potential::equilibrate`]).

use super::context::{
    bytes_to_f32_vec, ceil_div_u32, pack_uniform_values, ComputeBindingDescriptor,
    ComputeBindingKind, ComputeDispatchDescriptor, GpuContext, UniformValue,
};
use crate::cpm::grand_potential::{chi_element, equilibrate, eta_element};
use crate::cpm::{CpmConfig, CpmResult};

const EV_PER_ANGSTROM: f64 = 14.3996;

/// Computes constant-potential equilibrium charges using a GPU Coulomb matrix.
///
/// `elements` holds the atomic numbers and `positions` the Cartesian
/// coordinates in **Å**. The returned [`CpmResult`] holds the partial
/// charges (**e**), the total charge (**e**), the grand potential Ω and the
/// electrostatic energy (both **eV**), the applied potential (**eV**), the
/// number of iterations and the convergence flag.
///
/// # Errors
///
/// - `"elements/position length mismatch"` when the two slices differ in
///   length.
/// - `"System too small for GPU dispatch"` when fewer than two atoms are
///   supplied.
/// - `"No output from CPM Coulomb kernel"` when the dispatch returned no
///   read-back payload.
/// - `"Output size mismatch: expected {n}, got {m}"` when the kernel produced
///   the wrong number of matrix elements.
/// - Any error from [`GpuContext::run_compute`].
pub fn compute_cpm_charges_gpu(
    ctx: &GpuContext,
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &CpmConfig,
) -> Result<CpmResult, String> {
    let n = elements.len();
    if positions.len() != n {
        return Err("elements/position length mismatch".to_string());
    }
    if n < 2 {
        return Err("System too small for GPU dispatch".to_string());
    }

    let descriptor = cpm_coulomb_descriptor(elements, positions, config.dielectric);
    let mut outputs = ctx.run_compute(&descriptor)?.outputs;
    let bytes = outputs.pop().ok_or("No output from CPM Coulomb kernel")?;
    cpm_charges_from_coulomb(elements, &bytes, config)
}

/// Dispatch of the Coulomb kernel, for the native and the WebGPU runtimes.
pub fn cpm_coulomb_descriptor(
    elements: &[u8],
    positions: &[[f64; 3]],
    dielectric: f64,
) -> ComputeDispatchDescriptor {
    let n = positions.len();
    // xyz and the width of the Gaussian whose self-energy is the hardness.
    let atoms = elements.iter().zip(positions).flat_map(|(&z, p)| {
        let width = EV_PER_ANGSTROM / (std::f64::consts::PI.sqrt() * eta_element(z));
        [p[0], p[1], p[2], width]
    });
    ComputeDispatchDescriptor {
        label: "cpm coulomb".to_string(),
        shader_source: CPM_COULOMB_SHADER.to_string(),
        entry_point: "main".to_string(),
        workgroup_count: [ceil_div_u32(n, 16), ceil_div_u32(n, 16), 1],
        bindings: vec![
            ComputeBindingDescriptor {
                label: "atoms".to_string(),
                kind: ComputeBindingKind::StorageReadOnly,
                bytes: atoms.flat_map(|x| (x as f32).to_ne_bytes()).collect(),
            },
            ComputeBindingDescriptor {
                label: "params".to_string(),
                kind: ComputeBindingKind::Uniform,
                bytes: pack_uniform_values(&[
                    UniformValue::U32(n as u32),
                    UniformValue::U32(0),
                    UniformValue::U32(0),
                    UniformValue::U32(0),
                    UniformValue::F32(dielectric as f32),
                    UniformValue::F32(EV_PER_ANGSTROM as f32),
                    UniformValue::F32(0.0),
                    UniformValue::F32(0.0),
                ]),
            },
            ComputeBindingDescriptor {
                label: "output".to_string(),
                kind: ComputeBindingKind::StorageReadWrite,
                bytes: vec![0u8; n * n * 4],
            },
        ],
    }
}

/// Equilibrate the charges with the matrix read back from the kernel.
///
/// # Errors
///
/// If the read-back buffer does not hold an `n × n` matrix.
pub fn cpm_charges_from_coulomb(
    elements: &[u8],
    bytes: &[u8],
    config: &CpmConfig,
) -> Result<CpmResult, String> {
    let n = elements.len();
    let values = bytes_to_f32_vec(bytes);
    if values.len() != n * n {
        return Err(format!(
            "Output size mismatch: expected {}, got {}",
            n * n,
            values.len()
        ));
    }
    let coupling = nalgebra::DMatrix::from_fn(n, n, |i, j| f64::from(values[i * n + j]));
    let chi: Vec<f64> = elements.iter().map(|&z| chi_element(z)).collect();
    let eta: Vec<f64> = elements.iter().map(|&z| eta_element(z)).collect();
    Ok(equilibrate(
        &chi,
        &eta,
        &coupling,
        &config.with_absolute_potential(),
    ))
}

/// WGSL source of the CPM Coulomb-matrix kernel.
///
/// One invocation per matrix element (`@workgroup_size(16, 16, 1)`); the
/// kernel writes the dielectrically screened coupling
/// `J_ij = 14.3996 · erf(r_ij / s_ij) / (ε · r_ij)` (in **eV**, positions in
/// **Å**, `s_ij² = 2 (w_i² + w_j²)` from the Gaussian widths `w`) for `i ≠ j` and zero on the diagonal. The uniform block carries `n_atoms`, the
/// solvent dielectric constant ε (dimensionless), the Coulomb constant
/// 14.3996 eV·Å and two padding words.
pub const CPM_COULOMB_SHADER: &str = r#"
struct AtomPos {
    x: f32, y: f32, z: f32, width: f32,
};

struct Params {
    n_atoms: u32,
    _pad0: u32,
    _pad1: u32,
    _pad2: u32,
    dielectric: f32,
    ev_per_angstrom: f32,
    _pad3: f32,
    _pad4: f32,
};

@group(0) @binding(0) var<storage, read> positions: array<AtomPos>;
@group(0) @binding(1) var<uniform> params: Params;
@group(0) @binding(2) var<storage, read_write> output: array<f32>;

// Abramowitz and Stegun 7.1.26, |error| < 1.5e-7, for x >= 0.
fn erf(x: f32) -> f32 {
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let poly = t * (0.254829592 + t * (-0.284496736
        + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    return 1.0 - poly * exp(-x * x);
}

@compute @workgroup_size(16, 16, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    let j = gid.y;
    let n = params.n_atoms;
    if (i >= n || j >= n) { return; }
    if (i == j) {
        output[i * n + j] = 0.0;
        return;
    }

    let pi = positions[i];
    let pj = positions[j];
    let dx = pi.x - pj.x;
    let dy = pi.y - pj.y;
    let dz = pi.z - pj.z;
    let r = sqrt(dx * dx + dy * dy + dz * dz);

    let spread = sqrt(2.0 * (pi.width * pi.width + pj.width * pj.width));
    var screened = 1.1283791671 / spread;
    if (r > 1e-3 * spread) {
        screened = erf(r / spread) / r;
    }
    output[i * n + j] = params.ev_per_angstrom * screened / params.dielectric;
}
"#;
