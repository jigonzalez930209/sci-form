//! GPU-accelerated ALPB Born-radii evaluation.
//!
//! Computes the Onufriev–Bashford–Case (OBC) effective Born radii of the
//! ALPB generalised-Born solvation model on the GPU.
//!
//! # Contract with callers
//!
//! The CPU path in [`crate::solvation_alpb`] always works; this module is the
//! optional accelerator. The kernel refuses systems with fewer than three
//! atoms ("System too small for GPU dispatch") because the launch overhead
//! dominates there.
//!
//! # Units
//!
//! `positions` are in **Å**, `probe_radius` in **Å** and the returned radii
//! in **Å**.
//!
//! # Numerical parity with the CPU implementation
//!
//! The GPU kernel evaluates the exact same OBC-II analytical pairwise
//! descreening integral, radius offset, descreening factors and adaptive
//! Born radius cap as [`crate::solvation_alpb::compute_born_radii`], matching
//! CPU radii within `f32` precision (`< 1e-3 Å`).

use super::context::{
    bytes_to_f64_vec_from_f32, ceil_div_u32, f32_slice_to_bytes, pack_uniform_values,
    pack_vec3_positions_f32, ComputeBindingDescriptor, ComputeBindingKind,
    ComputeDispatchDescriptor, GpuContext, UniformValue,
};
use crate::solvation_alpb::{descreening_scale, intrinsic_radius, AlpbBornRadii, OBC_OFFSET};

const GPU_DISPATCH_THRESHOLD: usize = 3;

/// Computes OBC effective Born radii on the GPU.
///
/// `elements` holds the atomic numbers (proton counts), `positions` the
/// Cartesian coordinates in **Å** and `probe_radius` the solvent probe radius
/// in **Å**, which does not enter the model (as on the CPU). The returned [`AlpbBornRadii`] holds the effective radii (Å) and
/// the intrinsic Bondi radii (Å) that were used as the starting point.
///
/// # Errors
///
/// - `"System too small for GPU dispatch"` when fewer than three atoms are
///   supplied.
/// - `"elements/position length mismatch"` when the two slices differ in
///   length.
/// - `"No output from ALPB Born kernel"` when the dispatch returned no
///   read-back payload.
/// - `"ALPB Born output size mismatch: expected {n}, got {m}"` when the
///   kernel produced the wrong number of bytes.
/// - Any error from [`GpuContext::run_compute`].
pub fn compute_born_radii_gpu(
    ctx: &GpuContext,
    elements: &[u8],
    positions: &[[f64; 3]],
    _probe_radius: f64,
) -> Result<AlpbBornRadii, String> {
    let n = elements.len();
    if n < GPU_DISPATCH_THRESHOLD {
        return Err("System too small for GPU dispatch".to_string());
    }
    if positions.len() != n {
        return Err("elements/position length mismatch".to_string());
    }

    let intrinsic: Vec<f64> = elements.iter().map(|&z| intrinsic_radius(z)).collect();
    let rho: Vec<f32> = intrinsic.iter().map(|&radius| radius as f32).collect();
    let descreen: Vec<f32> = descreening_radii(elements);

    let mut max_dist = 0.0f64;
    for i in 0..n {
        for j in (i + 1)..n {
            let dx = positions[i][0] - positions[j][0];
            let dy = positions[i][1] - positions[j][1];
            let dz = positions[i][2] - positions[j][2];
            max_dist = max_dist.max((dx * dx + dy * dy + dz * dz).sqrt());
        }
    }
    let born_cap = (max_dist + 10.0).max(50.0) as f32;

    let params = pack_uniform_values(&[
        UniformValue::U32(n as u32),
        UniformValue::U32(0),
        UniformValue::U32(0),
        UniformValue::U32(0),
        UniformValue::F32(1.0),
        UniformValue::F32(0.8),
        UniformValue::F32(4.85),
        UniformValue::F32(born_cap),
    ]);

    let descriptor = ComputeDispatchDescriptor {
        label: "alpb born radii".to_string(),
        shader_source: ALPB_BORN_RADII_SHADER.to_string(),
        entry_point: "main".to_string(),
        workgroup_count: [ceil_div_u32(n, 64), 1, 1],
        bindings: vec![
            ComputeBindingDescriptor {
                label: "positions".to_string(),
                kind: ComputeBindingKind::StorageReadOnly,
                bytes: pack_vec3_positions_f32(positions),
            },
            ComputeBindingDescriptor {
                label: "rho".to_string(),
                kind: ComputeBindingKind::StorageReadOnly,
                bytes: f32_slice_to_bytes(&rho),
            },
            ComputeBindingDescriptor {
                label: "descreen".to_string(),
                kind: ComputeBindingKind::StorageReadOnly,
                bytes: f32_slice_to_bytes(&descreen),
            },
            ComputeBindingDescriptor {
                label: "params".to_string(),
                kind: ComputeBindingKind::Uniform,
                bytes: params,
            },
            ComputeBindingDescriptor {
                label: "output".to_string(),
                kind: ComputeBindingKind::StorageReadWrite,
                bytes: f32_slice_to_bytes(&vec![0.0f32; n]),
            },
        ],
    };

    let mut result = ctx.run_compute(&descriptor)?;
    let bytes = result
        .outputs
        .pop()
        .ok_or("No output from ALPB Born kernel")?;
    if bytes.len() != n * 4 {
        return Err(format!(
            "ALPB Born output size mismatch: expected {}, got {}",
            n * 4,
            bytes.len()
        ));
    }

    let radii = bytes_to_f64_vec_from_f32(&bytes);

    Ok(AlpbBornRadii { radii, intrinsic })
}

/// Scaled, offset radii `S_j·(ρ_j − 0.09 Å)` of the descreening spheres.
pub(super) fn descreening_radii(elements: &[u8]) -> Vec<f32> {
    elements
        .iter()
        .map(|&z| (descreening_scale(z) * (intrinsic_radius(z) - OBC_OFFSET).max(0.1)) as f32)
        .collect()
}

/// WGSL source of the ALPB Born-radii compute kernel.
///
/// One invocation per atom (`@workgroup_size(64, 1, 1)`); the kernel reads
/// the intrinsic radii (`rho`), the descreening radii and the atom positions and writes one effective
/// Born radius per atom (in **Å**) to the read-write output buffer. The
/// uniform block carries `n_atoms`, the OBC parameters α = 1.0, β = 0.8 and
/// γ = 4.85, and one padding word.
pub const ALPB_BORN_RADII_SHADER: &str = r#"
struct AtomPos {
    x: f32, y: f32, z: f32, _pad: f32,
};

struct Params {
    n_atoms: u32,
    _pad0: u32,
    _pad1: u32,
    _pad2: u32,
    alpha: f32,
    beta: f32,
    gamma: f32,
    born_cap: f32,
};

@group(0) @binding(0) var<storage, read> positions: array<AtomPos>;
@group(0) @binding(1) var<storage, read> rho: array<f32>;
@group(0) @binding(2) var<storage, read> descreen: array<f32>;
@group(0) @binding(3) var<uniform> params: Params;
@group(0) @binding(4) var<storage, read_write> output: array<f32>;

@compute @workgroup_size(64, 1, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    let n = params.n_atoms;
    if (i >= n) {
        return;
    }

    let rho_i = rho[i];
    let or_i = max(rho_i - 0.09, 0.1);
    let pos_i = positions[i];
    var psi: f32 = 0.0;

    for (var j: u32 = 0u; j < n; j = j + 1u) {
        if (i == j) {
            continue;
        }

        let pos_j = positions[j];
        let dx = pos_i.x - pos_j.x;
        let dy = pos_i.y - pos_j.y;
        let dz = pos_i.z - pos_j.z;
        let r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 1e-10) {
            continue;
        }
        let sr2 = descreen[j];
        if (r + sr2 < or_i) {
            continue;
        }

        let u = r + sr2;
        let l = max(or_i, abs(r - sr2));
        let inv_l = 1.0 / l;
        let inv_u = 1.0 / u;
        let c = select(0.0, 2.0 * (1.0 / or_i - inv_l), sr2 >= r + or_i);
        psi += 0.5 * (
            inv_l - inv_u
            + 0.25 * (inv_u * inv_u - inv_l * inv_l) * (r - sr2 * sr2 / r)
            + 0.5 * log(l / u) / r
            + c
        );
    }

    let psi_scaled = psi * or_i;
    let tanh_val = tanh(
        params.alpha * psi_scaled
        - params.beta * psi_scaled * psi_scaled
        + params.gamma * psi_scaled * psi_scaled * psi_scaled
    );

    let inv_r_eff = 1.0 / or_i - tanh_val / rho_i;
    output[i] = select(params.born_cap, min(1.0 / inv_r_eff, params.born_cap), inv_r_eff > 1e-10);
}
"#;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_alpb_gpu_threshold() {
        let ctx = GpuContext::cpu_fallback();
        let result =
            compute_born_radii_gpu(&ctx, &[8, 1], &[[0.0, 0.0, 0.0], [0.7, 0.0, 0.0]], 1.4);
        assert!(result.is_err());
    }
}
