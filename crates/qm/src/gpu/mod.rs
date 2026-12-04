//! GPU-accelerated compute infrastructure for quantum chemistry and visualization.
//!
//! This module provides a production-quality GPU pipeline for:
//!
//! - **Context** — wgpu device initialization with explicit CPU fallback
//! - **Backend report** — Every execution reports which backend was used and why
//! - **Orbital grid** — Evaluate ψ_i(r) on 3D grids (GPU or CPU)
//! - **Marching cubes** — Isosurface extraction from scalar fields
//! - **Isosurface** — High-level orbital mesh generation (dual-lobe, normal smoothing)
//! - **Memory budget** — WebGPU/WASM memory limit enforcement and pre-flight checks
//! - **Shader registry** — Centralized WGSL shader catalogue with tier classification
//! - **Pipeline coordinator** — Multi-kernel dispatch coordination with memory-aware scheduling
//! - **Two-electron GPU** — O(N⁴) ERI computation on GPU (Tier 1)
//! - **Fock build GPU** — Fock matrix F = H + G(P) construction on GPU (Tier 1)
//! - **One-electron GPU** — Overlap/kinetic/nuclear matrix build on GPU (Tier 2)
//! - **Density grid GPU** — Electron density ρ(r) on 3D grids (Tier 1)
//! - **ESP grid GPU** — Point-charge ESP evaluation on 3D grids (Tier 1)
//! - **D4 GPU** — Pairwise two-body D4 dispersion accumulation (Tier 3)
//! - **EEQ GPU** — Damped Coulomb matrix build for electronegativity equilibration (Tier 3)
//! - **CPM GPU** — Coulomb matrix build for constant-potential charges (Tier 3)
//!
//! # Feature Gates
//!
//! - `experimental-gpu-rendering` — Enables `#[repr(C)]` aligned types (bytemuck)
//! - `experimental-gpu` — Full wgpu runtime (Vulkan/Metal/DX12), includes rendering
//!
//! When `experimental-gpu` is disabled, all functions fall back to CPU
//! and the backend report makes the fallback explicit.

pub mod aligned_types;
/// ALPB Born radii GPU kernel (parity-tested; standalone experimental API).
pub mod alpb_born_gpu;
/// ANI AEV descriptor GPU kernel (standalone experimental kernel, no default caller).
pub mod ani_aev_gpu;
pub mod backend_report;
pub mod buffer_manager;
pub mod context;
/// CPM Coulomb matrix GPU kernel (used by WASM and parity tests).
pub mod cpm_gpu;
/// D4 dispersion GPU kernel (used by WASM and parity tests).
pub mod d4_dispersion_gpu;
/// Electron density 3D grid GPU kernel (connected to public API & WASM).
pub mod density_grid_gpu;
/// EEQ Coulomb matrix GPU kernel (used by WASM and parity tests).
pub mod eeq_gpu;
/// Electrostatic potential 3D grid GPU kernel (connected to public API & WASM).
pub mod esp_grid_gpu;
/// Fock matrix build GPU kernel (connected to HF-3c SCF above threshold).
pub mod fock_build_gpu;
pub mod gamma_matrix_gpu;
/// HCT Born radii GPU kernel (standalone experimental kernel, no default caller).
pub mod hct_born_gpu;
/// Numerical Hessian GPU displacement helper (tested in session algorithms).
pub mod hessian_gpu;
pub mod isosurface;
pub mod marching_cubes;
pub mod memory_budget;
/// MMFF94 nonbonded GPU kernel (standalone experimental kernel, no default caller).
pub mod mmff94_gpu;
pub mod one_electron_gpu;
/// Orbital 3D grid GPU kernel (connected to public API & WASM).
pub mod orbital_grid;
pub mod pipeline_coordinator;
pub mod shader_registry;
/// sTDA matmul GPU kernel (tested in session algorithms).
pub mod stda_gpu;
/// Two-electron ERI GPU kernel (connected to HF-3c s-only bases above threshold).
pub mod two_electron_gpu;
