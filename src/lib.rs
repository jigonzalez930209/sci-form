//! **sci-form** — computational chemistry library for conformer generation, quantum methods,
//! spectroscopy, molecular properties, and materials science.
//!
//! # What this library is (and is not)
//!
//! sci-form is a **fast, approximate** computational-chemistry toolkit. Its centre of gravity is
//! ETKDG-style 3D conformer generation (see [`conformer`], [`distgeom`], [`etkdg`]) plus a
//! collection of cheap electronic-structure and property models that run in milliseconds.
//!
//! It is **not** a general-purpose quantum-chemistry package:
//!
//! - **EHT** ([`eht`]) is a Hoffmann extended-Hückel treatment: valence-orbital, no electron
//!   correlation, no basis-set superposition, parameterised per element. It is a qualitative
//!   orbital picture (HOMO/LUMO gaps, orbital shapes), not a quantitative electronic-structure
//!   method.
//! - **PM3** ([`pm3`]) and **xTB** ([`xtb`], GFN0/GFN1/GFN2) are **semi-empirical / tight-binding
//!   approximations** with fitted parameters. Their energies are on their own internal scales
//!   (eV, Hartree) and are not directly comparable to experiment or to a correlated ab initio
//!   method.
//! - **UFF** ([`forcefield`]) and **MMFF94** ([`forcefield::mmff94`]) are **classical force
//!   fields** for geometry and energy ranking. They have no electronic structure at all and
//!   cannot produce orbitals, charges or spectra.
//! - **ANI** ([`ani`], gated behind `experimental-ani`) evaluates TorchANI's trained ANI-2x
//!   network (Devereux et al., JCTC 2020; weights from `aiqm/ani-model-zoo`, MIT), loaded at
//!   run time from the converted file; it matches TorchANI to ~1e-12 Ha. Organic molecules
//!   with H, C, N, O, S, F, Cl only.
//!
//! # Stability Matrix
//!
//! | Tier | Feature Gate | Subsystems | Contract |
//! | :--- | :--- | :--- | :--- |
//! | **Stable** | *(default)* | ETKDG (`embed`), UFF/MMFF94, EHT, PM3, GFN0/1/2-xTB, HF-3c, UHF/ROHF, CISD, EEQ, D3/D4, SASA, ALPB, CPM, EDL, IR/NMR/sTDA, SMIRKS, CIF/Materials | Production APIs; cross-validated against RDKit / PySCF / MOPAC / tblite |
//! | **Beta** | *(core / `beta-*`)* | KPM, RandNLA, Riemannian PSD, MBH (`beta-mbh`), CGA, SDR, GSM, HTST Kinetics, Live MD, ANI-2x (`experimental-ani`, trained TorchANI weights) | Validated against external oracles; API stable within minor versions |
//! | **Experimental** | `experimental-ani`, `experimental-gpu`, `alpha-*` | ANI-TM descriptors (`experimental-ani`), wgpu GPU kernels (`experimental-gpu`), DFT/MP2/QMMM/ReaxFF/MLIP (`alpha-*`) | Opt-in only; may change API or lack trained production weights |
//!
//! See [`experimental_status`] for the full module-by-module validation ledger.
//!
//! For quantitative energetics, use a correlated wave-function or DFT code. sci-form's value is
//! fast screening, geometry generation, and property estimation at scale.
//!
//! # Coordinate convention
//!
//! All coordinate arrays are **flat** `[x0, y0, z0, x1, y1, z1, ...]` in ångströms (Å).
//! The alternative "matrix" form is one `[x, y, z]` triple per atom, in Å, and is used by the
//! electronic-structure entry points.
//!
//! Element arrays are atomic numbers (`u8`): 1 = H, 6 = C, 7 = N, 8 = O, etc.
//! Atom indices are 0-based and refer to the order of atoms in the parsed molecule / element
//! array.
//!
//! # Unit conventions by method
//!
//! Units are not uniform across the crate, so check the doc of the specific function:
//!
//! | Quantity | Unit |
//! |---|---|
//! | Geometry (coordinates, bond lengths, cell parameters) | Å (cell angles in degrees) |
//! | UFF / MMFF94 energies | kcal/mol |
//! | UFF / MMFF94 gradients | kcal/mol/Å |
//! | EHT, PM3, xTB orbital energies and gaps | eV |
//! | PM3 / xTB (GFN0, GFN1, GFN2) total, electronic, repulsive and dispersion energies | eV |
//! | PM3 heat of formation | kcal/mol |
//! | HF-3c / HF total energies | Hartree |
//! | PM3 / xTB gradients | eV/Å |
//! | Vibrational frequencies, IR wavenumbers | cm⁻¹ |
//! | NMR chemical shifts and shieldings | ppm |
//! | NMR J-couplings | Hz |
//! | Dipole moment | Debye |
//! | Partial charges | elementary charge (e) |
//! | Electrostatic potential | Hartree/e |
//! | DOS/PDOS | 1/eV |
//! | Surface area | Å² |
//! | Pressure | bar |
//!
//! Energies are always **total system energies**, not per-atom normalised, unless the field
//! name says otherwise. Gradients are `dE/dR` with `R` in Å, so they carry the sign convention
//! "force = −gradient".
//!
//! # Architecture
//!
//! The crate is organized in layers from molecular construction up to derived properties:
//!
//! - **Parsing & topology** — [`smiles`], [`graph`], [`smarts`], [`smirks`], [`rings`], [`topology`]
//! - **Geometry** — [`distgeom`], [`etkdg`], [`conformer`], [`alignment`], [`forcefield`], [`optimization`]
//! - **Charges & surface** — [`charges`], [`charges_eeq`], [`dipole`], [`surface`], [`esp`], [`population`]
//! - **Electrochemistry** — [`cpm`]
//! - **Solvation** — [`solvation`], [`solvation_alpb`]
//! - **Electronic structure** — [`scf`], [`eht`], [`pm3`], [`xtb`], [`hf`], [`dos`]
//! - **Spectroscopy** — [`spectroscopy`], [`ir`], [`nmr`]
//! - **Neural potentials** — [`ani`]
//! - **ML & descriptors** — [`ml`], [`reactivity`]
//! - **Materials** — [`materials`], [`periodic`]
//! - **Transport & infra** — [`transport`], [`gpu`], [`mesh`]
//!
//! # How do I compute a property?
//!
//! | I want | Call | Result |
//! |---|---|---|
//! | A 3D conformer from SMILES | [`embed`] | flat Å coordinates |
//! | Many conformers, deduplicated | [`embed_diverse`], [`search_conformers_with_uff`] | ranked conformers + RMSD clusters |
//! | A batch of conformers in parallel | [`embed_batch`] | one result per SMILES |
//! | Partial charges | [`compute_charges`] | Gasteiger charges (e) |
//! | Force-field energy | [`compute_uff_energy`], [`compute_mmff94_energy`] | kcal/mol |
//! | Per-term energy breakdown | [`compute_uff_energy_breakdown`] | kcal/mol per term kind |
//! | Orbital energies / HOMO-LUMO gap | [`compute_population`], [`compute_gfn1`], [`compute_gfn2`] | eV |
//! | Dipole moment | [`compute_dipole`] | Debye |
//! | Frontier / Fukui reactivity | [`compute_frontier_descriptors`], [`compute_fukui_descriptors`] | per-atom descriptors |
//! | Electrostatic potential grid | [`compute_esp`] | Hartree/e on a grid |
//! | Density of states | [`compute_dos`] | 1/eV vs eV |
//! | Vibrational frequencies + IR | [`compute_vibrational_analysis`], [`compute_ir_spectrum`] | cm⁻¹ |
//! | NMR shifts and spectrum | [`predict_nmr_shifts`], [`compute_nmr_spectrum`], [`compute_giao_nmr`] | ppm |
//! | Solvation free energy | [`compute_gb_solvation`], [`compute_alpb_solvation`] | kcal/mol |
//! | Molecular volume / surface | [`compute_sasa`], [`materials`] | Å², Å³ |
//! | Crystallographic structure | [`parse_cif`], [`create_unit_cell`] | cell + sites |
//! | RMSD between two structures | [`compute_rmsd`] | Å |
//! | A molecular dynamics trajectory | [`compute_md_trajectory`] | frames + energies |
//! | A reaction path | [`compute_simplified_neb_path`] | images + energies |
//! | Is this method valid for my elements? | [`system_capabilities`], [`system_method_plan`] | support metadata |
//!
//! # Feature flags
//!
//! The default feature set is `parallel` (rayon-backed batch paths). The remaining flags gate
//! **experimental** modules that are not part of the stable surface:
//!
//! | Feature | Gates |
//! |---|---|
//! | `parallel` | rayon-parallel batch APIs (default **on**) |
//! | `experimental-gpu`, `experimental-gpu-rendering` | the `gpu` compute / mesh rendering backends |
//! | `alpha-cga`, `alpha-sdr`, `alpha-edl`, `alpha-render-bridge` | legacy aliases only: those modules are core |
//! | `alpha-reaction-dynamics` | the remaining gated reaction-dynamics module |
//! | `alpha-gsm`, `alpha-kinetics`, `alpha-periodic-linear`, `alpha-dynamics-live` | compatibility aliases only: GSM, kinetics, periodic-linear adapters and `dynamics_live` are core |
//! | `beta-mbh` | the remaining gated beta module (Multi-Basin Hopping) |
//! | `beta-cpm`, `beta-riemannian` | legacy aliases only: CPM and Riemannian are core |
//! | `beta-kpm`, `beta-randnla` | legacy aliases only: KPM and RandNLA are core |
//! | `alpha-dft` | the `dft` module |
//! | `alpha-mlff` | the `mlff` re-export module |
//! | `alpha-v2` | every v2.x candidate below (`docs/v2-roadmap.md`) |
//! | `alpha-dft-hybrid` | the PBE0 variant of `dft::ks_fock::DftMethod` |
//! | `alpha-mp2`, `alpha-qmmm`, `alpha-epr`, `alpha-rism` | `mp2`, `qmmm`, `epr`, `rism` |
//! | `alpha-raman` | `raman`, `vcd_roa` |
//! | `alpha-core-spectroscopy` | `xps` |
//! | `alpha-redox-pka` | `electrochemistry` |
//! | `alpha-free-energy` | `free_energy` |
//! | `alpha-gcmc`, `alpha-reaction-network`, `alpha-enhanced-sampling`, `alpha-active-learning` | empty compatibility aliases; `gcmc`, `networks`, `kmc`, `enhanced_sampling` and `active_learning` are core |
//! | `alpha-mlip`, `mlip-onnx` | `mlip`; `mlip-onnx` adds the `mlip_onnx` adapter |
//! | `alpha-nmr-all` | `nmr_all` |
//!
//! The legacy `experimental-*` flags (e.g. `experimental-riemannian`) are kept as no-op
//! aliases of the corresponding `beta-*` / `alpha-*` flags so existing build scripts keep
//! resolving.
//!
//! # Targets
//!
//! The public surface is mirrored across four targets: Rust (this crate), Python (`crates/python/`),
//! WASM/TypeScript (`crates/wasm/`), and CLI (`crates/cli/`). Changes to public types or functions
//! must be propagated to all targets.
//!
//! # Example
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! // Embed ethanol and report the C-C bond length in Å.
//! let result = sci_form::embed("CCO", 42);
//! assert!(result.error.is_none());
//!
//! let coords = &result.coords;
//! let dx = coords[3] - coords[0];
//! let dy = coords[4] - coords[1];
//! let dz = coords[5] - coords[2];
//! let bond = (dx * dx + dy * dy + dz * dz).sqrt();
//! assert!(bond > 1.0 && bond < 2.0);
//! # Ok(())
//! # }
//! ```

// Scientific/numerical code patterns that are idiomatic in this domain
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub use error::SciFormError;
pub use geometry::{CoordsRef, Geometry, IntoCoordsRef};
/// End-to-end 3D conformer generation (ETKDG), the crate's headline entry point.
///
/// [`conformer::generate_3d_conformer`] takes a [`graph::Molecule`] and a seed and returns an
/// `n × 3` coordinate matrix in Å, using the RDKit ETKDG recipe: distance-bounds matrix →
/// Floyd–Warshall smoothing → random-distance sampling → metric-matrix embedding (3D, or 4D when
/// the molecule has chiral centres) → bounds-force-field minimisation → ETKDG-3D minimisation →
/// planarity and double-bond geometry checks.
pub use sci_form_conformer::conformer;
/// ETKDG internals: dihedral angles, torsion energy terms and their gradients.
///
/// All angles are in **radians** in the range `[-π, π]`; torsion energies are in kcal/mol.
pub use sci_form_conformer::etkdg;
pub use sci_form_core::alignment;
pub use sci_form_core::canonical_smiles;
pub use sci_form_core::clustering;
/// Distance geometry: bounds matrices, chirality, embedding and validation.
///
/// This is the geometric core of ETKDG. It follows the classic distance-geometry pipeline
/// described in Blainey, Todeschini & van Gunsteren, *Chem. Rev.* **2000**, 100, 2557, and
/// mirrors RDKit's `DistGeom` / `DistGeomHelpers` structure:
///
/// 1. [`distgeom::calculate_bounds_matrix`] builds a lower/upper bound matrix from the molecular
///    graph and the UFF-derived reference bond lengths.
/// 2. [`distgeom::smooth_bounds_matrix`] / [`distgeom::triangle_smooth`] close the bounds under
///    the triangle inequality (Floyd–Warshall).
/// 3. [`distgeom::embedding`] samples random distances inside those bounds, builds a metric
///    matrix and diagonalises it into 3D (or 4D) coordinates.
/// 4. [`distgeom::validation`] checks tetrahedral centres, chiral volumes and planarity.
pub use sci_form_core::distgeom;
pub use sci_form_core::error;
pub use sci_form_core::experimental_status;
pub use sci_form_core::fd_gradient;
pub use sci_form_core::geometry;
pub use sci_form_core::units;
pub use sci_form_dynamics::active_learning;
/// Molecular dynamics: velocity-Verlet integrators, thermostats and NEB paths.
///
/// Energies are in kcal/mol, times in femtoseconds (fs), temperatures in kelvin (K), masses in
/// atomic mass units (amu) and forces in kcal/mol/Å.
pub use sci_form_dynamics::dynamics;
pub use sci_form_dynamics::enhanced_sampling;
pub use sci_form_dynamics::enhanced_sampling_multi;
pub use sci_form_ff::charges;
pub use sci_form_ff::charges_eeq;
pub use sci_form_ff::cpm;
#[cfg(feature = "experimental-ani")]
pub use sci_form_qm::ani;
pub use sci_form_qm::cga;
pub use sci_form_qm::cpm_molecular;
pub use sci_form_qm::dipole;
pub use sci_form_qm::dispersion;
pub use sci_form_qm::dos;
pub use sci_form_qm::edl;
pub use sci_form_qm::eht;
#[cfg(feature = "alpha-redox-pka")]
pub use sci_form_qm::electrochemistry;
pub use sci_form_qm::esp;
#[cfg(feature = "alpha-epr")]
pub use sci_form_spectroscopy::epr;
pub use units::{Energy, EnergyUnit, Gradient, Length};
#[doc(hidden)]
pub mod fixture_io;
pub use sci_form_core::graph;
pub use sci_form_core::io;
pub use sci_form_core::method;
pub use sci_form_core::periodic_boundary;
#[cfg(feature = "alpha-free-energy")]
pub use sci_form_dynamics::free_energy;
pub use sci_form_dynamics::gcmc;
pub use sci_form_dynamics::gsm;
pub use sci_form_dynamics::imd;
pub use sci_form_dynamics::kinetics;
pub use sci_form_dynamics::kmc;
pub use sci_form_dynamics::ml;
#[cfg(feature = "alpha-mlip")]
pub use sci_form_dynamics::mlip;
#[cfg(feature = "mlip-onnx")]
pub use sci_form_dynamics::mlip_onnx;
#[cfg(feature = "mlip-safetensors")]
pub use sci_form_dynamics::mlip_safetensors;
pub use sci_form_dynamics::networks;
pub use sci_form_ff::forcefield;
pub use sci_form_ff::optimization;
pub use sci_form_ff::potentials;
pub use sci_form_qm::gpu;
pub use sci_form_qm::hf;
pub use sci_form_qm::kmesh;
pub use sci_form_qm::kpm;
pub use sci_form_qm::materials;
pub use sci_form_qm::mesh;
#[cfg(feature = "alpha-mp2")]
pub use sci_form_qm::mp2;
pub use sci_form_qm::periodic;
pub use sci_form_qm::periodic_linear;
pub use sci_form_qm::pm3;
pub use sci_form_qm::population;
/// Compute GFN2-xTB gradients for a charged molecule (eV/Å).
pub fn compute_xtb_gradient_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<xtb::XtbGradientResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    xtb::gradients::compute_xtb_gradient_charged(elements, positions, charge)
        .map_err(SciFormError::from)
}

#[cfg(feature = "alpha-qmmm")]
pub use sci_form_qm::qmmm;
pub use sci_form_qm::rand_nla;
pub use sci_form_qm::reactivity;
pub use sci_form_spectroscopy::ir;
pub use sci_form_spectroscopy::nmr;
#[cfg(feature = "alpha-nmr-all")]
pub mod nmr_all;
#[cfg(feature = "alpha-raman")]
pub use sci_form_spectroscopy::raman;
pub mod render_bridge;
pub use sci_form_conformer::sdr;
pub use sci_form_conformer::smarts;
pub use sci_form_conformer::smirks;
pub use sci_form_core::rings;
/// SMILES parsing into a molecular graph.
///
/// A recursive-descent parser covering the Daylight SMILES grammar subset used by the crate:
/// aliphatic and aromatic atoms, bracket atoms with isotopes and formal charges, ring-closure
/// numbers, branches, `@`/`@@` tetrahedral stereo, `/`/`\` double-bond stereo, and implicit
/// hydrogen addition.
pub use sci_form_core::smiles;
pub use sci_form_core::stereo;
/// Topology analysis: metal coordination environments from 3D coordinates.
///
/// Given atomic numbers and Cartesian positions (Å), detects metal centres, their ligand
/// spheres, coordination numbers and a geometric guess of the coordination polyhedron
/// (linear, trigonal, tetrahedral, square-planar, trigonal-bipyramidal, octahedral).
pub use sci_form_core::topology;
pub use sci_form_ff::solvation;
pub use sci_form_ff::solvation_alpb;
pub use sci_form_ff::surface;
pub use sci_form_qm::riemannian;
#[cfg(feature = "alpha-rism")]
pub use sci_form_qm::rism;
pub use sci_form_qm::scf;
pub use sci_form_qm::transport;
pub use sci_form_qm::xtb;
pub use sci_form_spectroscopy::spectroscopy;
#[cfg(feature = "alpha-raman")]
pub use sci_form_spectroscopy::vcd_roa;
#[cfg(feature = "alpha-core-spectroscopy")]
pub use sci_form_spectroscopy::xps;

#[cfg(any(
    feature = "alpha-cga",
    feature = "alpha-gsm",
    feature = "alpha-sdr",
    feature = "alpha-edl",
    feature = "alpha-periodic-linear",
    feature = "alpha-kinetics",
    feature = "alpha-render-bridge",
    feature = "alpha-reaction-dynamics"
))]
pub mod alpha;

#[cfg(any(
    feature = "beta-mbh",
    feature = "beta-cpm",
    feature = "beta-randnla",
    feature = "beta-riemannian"
))]
pub mod beta;

// ─── ALPHA modules (feature-gated) ──────────────────────────────────────────

pub use sci_form_dynamics::dynamics_live;

#[cfg(feature = "alpha-dft")]
pub use sci_form_qm::dft;

#[cfg(feature = "alpha-mlff")]
pub mod mlff {
    //! Re-export MLFF types from the ml module.
    pub use crate::ml::inference::*;
    pub use crate::ml::mlff::*;
    pub use crate::ml::symmetry_functions::*;
}

// ─── Internal helpers (not part of the public API) ───────────────────────────

/// Shared input validation (geometry, finiteness, parameter ranges).
pub use sci_form_core::validation;

use serde::{Deserialize, Serialize};

// ─── Public API Types ────────────────────────────────────────────────────────

pub use sci_form_core::ConformerResult;

/// Configuration for conformer generation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConformerConfig {
    /// RNG seed (same seed = reproducible output).
    pub seed: u64,
    /// Number of threads for batch processing (0 = auto-detect).
    pub num_threads: usize,
}

/// One conformer entry in a ranked conformer-search ensemble.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConformerEnsembleMember {
    /// RNG seed used for this embedding attempt.
    pub seed: u64,
    /// Cluster identifier assigned after RMSD clustering.
    pub cluster_id: Option<usize>,
    /// Flat xyz coordinates: [x0, y0, z0, x1, y1, z1, ...].
    pub coords: Vec<f64>,
    /// UFF energy in kcal/mol.
    pub energy_kcal_mol: f64,
}

/// One RMSD-based cluster summary in a conformer-search ensemble.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConformerClusterSummary {
    /// Cluster identifier.
    pub cluster_id: usize,
    /// Seed of the representative (lowest-energy) conformer in this cluster.
    pub representative_seed: u64,
    /// Number of conformers assigned to this cluster.
    pub size: usize,
    /// Seeds of all conformers assigned to this cluster.
    pub member_seeds: Vec<u64>,
}

/// Result of a conformer-search workflow with UFF ranking and RMSD filtering.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConformerSearchResult {
    /// Number of successful embedded conformers before filtering.
    pub generated: usize,
    /// Number of conformers retained after RMSD duplicate filtering.
    pub unique: usize,
    /// Number of rotatable bonds detected in the molecule.
    pub rotatable_bonds: usize,
    /// Ranked conformers (lowest UFF energy first).
    pub conformers: Vec<ConformerEnsembleMember>,
    /// RMSD-based clusters with representative/member mapping.
    pub clusters: Vec<ConformerClusterSummary>,
    /// Non-fatal notes and warnings.
    pub notes: Vec<String>,
}

/// Capability status for one operation on a given element set.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MethodCapability {
    /// Whether the operation is available for the provided element set.
    pub available: bool,
    /// Confidence level for the operation.
    pub confidence: eht::SupportLevel,
    /// Elements that block operation support.
    pub unsupported_elements: Vec<u8>,
    /// Human-readable warnings.
    pub warnings: Vec<String>,
}

/// Explicit computational method exposed by top-level planning APIs.
///
/// The variant names map to the concrete implementations available in the crate; see
/// [`system_method_plan`] for how a method is chosen for a given element set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum ScientificMethod {
    /// ETKDG distance-geometry embedding ([`conformer`]) — geometry only, no energy.
    Embed,
    /// UFF classical force field ([`forcefield::uff`]) — energy and gradients in kcal/mol.
    Uff,
    /// Extended Hückel theory ([`eht`]) — orbital energies in eV, qualitative electronic structure.
    Eht,
    /// PM3 semi-empirical method ([`pm3`]) — total energy and orbital energies in eV, heat of formation in kcal/mol.
    Pm3,
    /// xTB tight binding ([`xtb`]) — GFN2-xTB by default; total energy and orbital energies in eV.
    Xtb,
    /// MMFF94 classical force field ([`forcefield::mmff94`]) — energy in kcal/mol.
    Mmff94,
    /// ANI-2x neural-network potential ([`ani`]) — energy in Hartree; trained TorchANI weights loaded at run time.
    Ani,
    /// HF-3c minimal-basis Hartree–Fock with dispersion and gCP corrections ([`hf`]).
    Hf3c,
}

/// Property domain used when choosing a recommended computational method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum PropertyRequest {
    /// 3D molecular geometry generation.
    Geometry,
    /// Force-field total energy (UFF or MMFF94).
    ForceFieldEnergy,
    /// Molecular orbital energies and the HOMO–LUMO gap.
    Orbitals,
    /// Atomic partial charges (Mulliken / Löwdin).
    Population,
    /// 3D molecular-orbital isosurface grid for visualisation.
    OrbitalGrid,
}

/// Structured metadata for one method on a specific element set.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MethodMetadata {
    /// The method this row describes.
    pub method: ScientificMethod,
    /// Whether the method can run at all for the inspected element set.
    pub available: bool,
    /// Qualitative confidence in the method for this element set.
    pub confidence: eht::SupportLevel,
    /// Numeric confidence in the range `0.0` (unusable) to `1.0` (fully trusted).
    ///
    /// The score is a fixed lookup table, not a calibrated probability: UFF/MMFF94 score 0.95
    /// when supported and 0.75 when experimental, EHT/PM3/xTB score 0.95/0.60, ANI 0.90/0.70
    /// and HF-3c 0.85/0.65.
    pub confidence_score: f64,
    /// Human-readable statements of what the method cannot do here (e.g. unsupported elements).
    pub limitations: Vec<String>,
    /// Human-readable warnings surfaced by the underlying support analysis.
    pub warnings: Vec<String>,
}

/// Recommended method plan for one requested property domain.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PropertyMethodPlan {
    /// The property domain this plan addresses.
    pub property: PropertyRequest,
    /// The recommended method, or `None` when no method supports the element set.
    pub recommended: Option<ScientificMethod>,
    /// The fallback method to use when the recommended one is unavailable, if any.
    pub fallback: Option<ScientificMethod>,
    /// Free-text reasons behind the recommendation.
    pub rationale: Vec<String>,
    /// Per-method metadata rows considered while building the plan.
    pub methods: Vec<MethodMetadata>,
}

/// Full method-planning summary for a molecule element set.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SystemMethodPlan {
    /// Capability summary for the core operations on this element set.
    pub capabilities: SystemCapabilities,
    /// Plan for the [`PropertyRequest::Geometry`] domain.
    pub geometry: PropertyMethodPlan,
    /// Plan for the [`PropertyRequest::ForceFieldEnergy`] domain.
    pub force_field_energy: PropertyMethodPlan,
    /// Plan for the [`PropertyRequest::Orbitals`] domain.
    pub orbitals: PropertyMethodPlan,
    /// Plan for the [`PropertyRequest::Population`] domain.
    pub population: PropertyMethodPlan,
    /// Plan for the [`PropertyRequest::OrbitalGrid`] domain.
    pub orbital_grid: PropertyMethodPlan,
}

/// Capability summary for core operations on a given element set.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SystemCapabilities {
    /// Capability of the ETKDG embedding path (element presence only, always "experimental").
    pub embed: MethodCapability,
    /// Capability of the UFF force field (element coverage of the UFF parameter tables).
    pub uff: MethodCapability,
    /// Capability of the EHT electronic-structure path.
    pub eht: MethodCapability,
    /// Capability of the population analysis path (tracks EHT).
    pub population: MethodCapability,
    /// Capability of the orbital-grid rendering path (tracks EHT).
    pub orbital_grid: MethodCapability,
}

/// Result of an electronic workflow with optional UFF fallback.
///
/// The serde representation is externally tagged with the `mode` key, so the JSON form is
/// `{"mode": "eht", "result": {...}}` or `{"mode": "uff_fallback", ...}`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "mode", rename_all = "snake_case")]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum ElectronicWorkflowResult {
    /// EHT ran successfully and produced a full electronic-structure result.
    Eht {
        /// The EHT solution: orbital energies in eV, MO coefficients, HOMO/LUMO levels and gap in eV.
        result: eht::EhtResult,
    },
    /// EHT was not applicable and the workflow fell back to a UFF force-field energy.
    UffFallback {
        /// UFF total energy in kcal/mol.
        energy_kcal_mol: f64,
        /// Human-readable explanation of why the fallback was taken.
        reason: String,
        /// The EHT support metadata that triggered the fallback.
        support: eht::EhtSupport,
    },
}

/// Execution status for one method inside a multi-method comparison run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum MethodComparisonStatus {
    /// The method ran and produced a payload.
    Success,
    /// The method was not run because it is unavailable or not permitted for this system.
    Unavailable,
    /// The method was run but failed; the message is in [`MethodComparisonEntry::error`].
    Error,
}

/// Compact per-method payload for multi-method comparison.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum MethodComparisonPayload {
    /// Frontier-orbital observables from the EHT method.
    Eht {
        /// HOMO orbital energy in eV.
        homo_energy: f64,
        /// LUMO orbital energy in eV.
        lumo_energy: f64,
        /// HOMO–LUMO gap in eV.
        gap: f64,
        /// EHT capability metadata for the inspected element set.
        support: eht::EhtSupport,
    },
    /// Force-field energy observable.
    Uff {
        /// UFF total energy in kcal/mol.
        energy_kcal_mol: f64,
    },
}

/// One method row in the multi-method comparison workflow.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MethodComparisonEntry {
    /// The method this row describes.
    pub method: ScientificMethod,
    /// Whether the method ran successfully.
    pub status: MethodComparisonStatus,
    /// Whether the method is usable at all for this element set.
    pub available: bool,
    /// Qualitative confidence in the method for this element set.
    pub confidence: eht::SupportLevel,
    /// Numeric confidence in the range `0.0`–`1.0` (see [`MethodMetadata::confidence_score`]).
    pub confidence_score: f64,
    /// Human-readable warnings surfaced by the support analysis.
    pub warnings: Vec<String>,
    /// Human-readable statements of what the method cannot do here.
    pub limitations: Vec<String>,
    /// The method's numeric output, present only when [`Self::status`] is
    /// [`MethodComparisonStatus::Success`].
    pub payload: Option<MethodComparisonPayload>,
    /// Error message when the method failed or was skipped; `None` on success.
    pub error: Option<String>,
}

/// Structured comparison result for multiple methods on the same geometry/system.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MethodComparisonResult {
    /// The method plan that was applied to this system.
    pub plan: SystemMethodPlan,
    /// One row per method that was considered (UFF and EHT).
    pub comparisons: Vec<MethodComparisonEntry>,
}

/// Aromaticity analysis summary from graph-level bond annotations.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AromaticityAnalysis {
    /// Per-atom aromatic flag; `true` when the atom belongs to at least one aromatic bond.
    pub aromatic_atoms: Vec<bool>,
    /// Aromatic bonds as `(atom_i, atom_j)` index pairs.
    pub aromatic_bonds: Vec<(usize, usize)>,
}

/// Graph-level stereocenter analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StereocenterAnalysis {
    /// Atom indices whose stereochemistry was explicitly tagged in the SMILES (`@`/`@@`).
    pub tagged_tetrahedral_centers: Vec<usize>,
    /// Atom indices inferred to be tetrahedral stereocentres: four neighbours, sp³ hybridisation
    /// and at least three distinct neighbour elements.
    pub inferred_tetrahedral_centers: Vec<usize>,
}

/// Combined structural graph feature analysis for UI/API consumers.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GraphFeatureAnalysis {
    /// Aromaticity results.
    pub aromaticity: AromaticityAnalysis,
    /// Stereocentre results.
    pub stereocenters: StereocenterAnalysis,
}

/// Configuration for the high-level GIAO NMR route.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GiaoNmrConfig {
    /// Total molecular charge.
    pub charge: i32,
    /// Spin multiplicity. The current public SCF route supports singlet closed-shell systems only.
    pub multiplicity: u32,
    /// Maximum number of SCF iterations.
    pub max_scf_iterations: usize,
    /// Enable rayon-parallel ERI evaluation when the feature is available.
    pub use_parallel_eri: bool,
    /// Allow the internal hydrogen-like fallback basis for unsupported elements.
    pub allow_basis_fallback: bool,
}

/// One isotope-specific shielding entry returned by the high-level GIAO API.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GiaoNmrEntry {
    /// Index of the nucleus in the input element/position arrays.
    pub atom_index: usize,
    /// Atomic number of the nucleus.
    pub element: u8,
    /// 3×3 chemical-shift tensor in ppm (rows = x, y, z components).
    pub tensor: [[f64; 3]; 3],
    /// Isotropic shielding σ_iso = Tr(σ)/3, in ppm.
    pub isotropic: f64,
    /// Anisotropic shielding in ppm.
    pub anisotropy: f64,
    /// Chemical shift δ = σ_ref − σ, in ppm.
    pub chemical_shift: f64,
}

/// Result of a high-level SCF-backed GIAO NMR calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GiaoNmrResult {
    /// Canonical nucleus label, e.g. `"1H"` or `"13C"`.
    pub nucleus: String,
    /// Atomic number of the requested nucleus.
    pub target_atomic_number: u8,
    /// Electronic-structure method label, always `"RHF/GIAO"` for this route.
    pub method: String,
    /// Basis set label, always `"STO-3G"` for this route.
    pub basis_set: String,
    /// Total molecular charge used in the SCF calculation.
    pub charge: i32,
    /// Spin multiplicity used in the SCF calculation (1 = singlet).
    pub multiplicity: u32,
    /// Whether the SCF reached its convergence threshold.
    pub scf_converged: bool,
    /// Number of SCF iterations performed.
    pub scf_iterations: usize,
    /// Converged SCF total energy in Hartree.
    pub total_energy_hartree: f64,
    /// Number of basis functions in the STO-3G expansion.
    pub n_basis: usize,
    /// Number of nuclei of the requested element found in the system.
    pub n_target_atoms: usize,
    /// Chemical shifts in ppm, in the same order as [`Self::shieldings`].
    pub chemical_shifts: Vec<f64>,
    /// Per-nucleus shielding entries.
    pub shieldings: Vec<GiaoNmrEntry>,
    /// Atomic numbers that fell back to the hydrogen-like minimal basis instead of explicit
    /// STO-3G data.
    pub fallback_elements: Vec<u8>,
    /// Human-readable notes about convergence, basis fallbacks and nucleus caveats.
    pub notes: Vec<String>,
}

impl Default for ConformerConfig {
    fn default() -> Self {
        Self {
            seed: 42,
            num_threads: 0,
        }
    }
}

impl Default for GiaoNmrConfig {
    fn default() -> Self {
        Self {
            charge: 0,
            multiplicity: 1,
            max_scf_iterations: 100,
            use_parallel_eri: false,
            allow_basis_fallback: false,
        }
    }
}

// ─── Public API Functions ────────────────────────────────────────────────────

/// Library version string.
pub fn version() -> String {
    format!("sci-form {}", env!("CARGO_PKG_VERSION"))
}

/// Report EHT capability metadata for a given element list.
pub fn eht_support(elements: &[u8]) -> eht::EhtSupport {
    eht::analyze_eht_support(elements)
}

fn is_uff_element_supported(z: u8) -> bool {
    matches!(
        z,
        1 | 5
            | 6
            | 7
            | 8
            | 9
            | 14
            | 15
            | 16
            | 17
            | 22
            | 23
            | 24
            | 25
            | 26
            | 27
            | 28
            | 29
            | 30
            | 32
            | 33
            | 34
            | 35
            | 42
            | 46
            | 47
            | 50
            | 51
            | 52
            | 53
            | 78
            | 79
    )
}

fn unique_sorted_unsupported(elements: &[u8], pred: impl Fn(u8) -> bool) -> Vec<u8> {
    let mut out: Vec<u8> = elements.iter().copied().filter(|&z| !pred(z)).collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Report operation capability metadata for a given element list.
pub fn system_capabilities(elements: &[u8]) -> SystemCapabilities {
    let eht_support = eht_support(elements);
    let uff_unsupported = unique_sorted_unsupported(elements, is_uff_element_supported);
    let has_elements = !elements.is_empty();
    let valid_elements = elements.iter().all(|&z| (1..=118).contains(&z));

    let embed = MethodCapability {
        available: has_elements && valid_elements,
        confidence: if has_elements && valid_elements {
            eht::SupportLevel::Experimental
        } else {
            eht::SupportLevel::Unsupported
        },
        unsupported_elements: Vec::new(),
        warnings: if has_elements && valid_elements {
            vec![
                "Embed capability is inferred from element presence only; final success still depends on full molecular graph and geometry constraints.".to_string(),
            ]
        } else {
            vec![
                "Embedding requires at least one atom with an atomic number in 1..=118."
                    .to_string(),
            ]
        },
    };

    let uff = if !has_elements {
        MethodCapability {
            available: false,
            confidence: eht::SupportLevel::Unsupported,
            unsupported_elements: Vec::new(),
            warnings: vec!["UFF requires at least one atom.".to_string()],
        }
    } else if uff_unsupported.is_empty() {
        MethodCapability {
            available: true,
            confidence: eht::SupportLevel::Supported,
            unsupported_elements: Vec::new(),
            warnings: Vec::new(),
        }
    } else {
        MethodCapability {
            available: false,
            confidence: eht::SupportLevel::Unsupported,
            unsupported_elements: uff_unsupported.clone(),
            warnings: vec![format!(
                "UFF atom typing is unavailable for elements {:?}.",
                uff_unsupported
            )],
        }
    };

    let eht_available = has_elements && eht_support.unsupported_elements.is_empty();
    let eht = MethodCapability {
        available: eht_available,
        confidence: if has_elements {
            eht_support.level
        } else {
            eht::SupportLevel::Unsupported
        },
        unsupported_elements: eht_support.unsupported_elements.clone(),
        warnings: if has_elements {
            eht_support.warnings.clone()
        } else {
            vec!["EHT requires at least one atom.".to_string()]
        },
    };

    let population = MethodCapability {
        available: eht.available,
        confidence: eht.confidence,
        unsupported_elements: eht.unsupported_elements.clone(),
        warnings: eht.warnings.clone(),
    };

    let orbital_grid = MethodCapability {
        available: eht.available,
        confidence: eht.confidence,
        unsupported_elements: eht.unsupported_elements.clone(),
        warnings: eht.warnings.clone(),
    };

    SystemCapabilities {
        embed,
        uff,
        eht,
        population,
        orbital_grid,
    }
}

fn confidence_score_for_method(method: ScientificMethod, capability: &MethodCapability) -> f64 {
    if !capability.available {
        return 0.0;
    }

    match method {
        ScientificMethod::Embed => 0.8,
        ScientificMethod::Uff | ScientificMethod::Mmff94 => match capability.confidence {
            eht::SupportLevel::Supported => 0.95,
            eht::SupportLevel::Experimental => 0.75,
            eht::SupportLevel::Unsupported => 0.0,
            _ => 0.0,
        },
        ScientificMethod::Eht | ScientificMethod::Pm3 | ScientificMethod::Xtb => {
            match capability.confidence {
                eht::SupportLevel::Supported => 0.95,
                eht::SupportLevel::Experimental => 0.6,
                eht::SupportLevel::Unsupported => 0.0,
                _ => 0.0,
            }
        }
        ScientificMethod::Ani => match capability.confidence {
            eht::SupportLevel::Supported => 0.90,
            eht::SupportLevel::Experimental => 0.7,
            eht::SupportLevel::Unsupported => 0.0,
            _ => 0.0,
        },
        ScientificMethod::Hf3c => match capability.confidence {
            eht::SupportLevel::Supported => 0.85,
            eht::SupportLevel::Experimental => 0.65,
            eht::SupportLevel::Unsupported => 0.0,
            _ => 0.0,
        },
    }
}

fn build_method_metadata(
    method: ScientificMethod,
    capability: &MethodCapability,
    extra_limitations: &[&str],
) -> MethodMetadata {
    let mut limitations: Vec<String> = extra_limitations.iter().map(|s| s.to_string()).collect();

    if !capability.unsupported_elements.is_empty() {
        limitations.push(format!(
            "Unsupported elements for this method: {:?}.",
            capability.unsupported_elements
        ));
    }

    if matches!(method, ScientificMethod::Eht)
        && matches!(capability.confidence, eht::SupportLevel::Experimental)
    {
        limitations.push(
            "Transition-metal EHT parameters remain provisional and should be treated as experimental."
                .to_string(),
        );
    }

    MethodMetadata {
        method,
        available: capability.available,
        confidence: capability.confidence,
        confidence_score: confidence_score_for_method(method, capability),
        limitations,
        warnings: capability.warnings.clone(),
    }
}

fn build_property_plan(
    property: PropertyRequest,
    recommended: Option<ScientificMethod>,
    fallback: Option<ScientificMethod>,
    rationale: Vec<String>,
    methods: Vec<MethodMetadata>,
) -> PropertyMethodPlan {
    PropertyMethodPlan {
        property,
        recommended,
        fallback,
        rationale,
        methods,
    }
}

/// Build a structured method plan with recommendations, fallback paths, and confidence scores.
pub fn system_method_plan(elements: &[u8]) -> SystemMethodPlan {
    let capabilities = system_capabilities(elements);

    let geometry_method = build_method_metadata(
        ScientificMethod::Embed,
        &capabilities.embed,
        &["Geometry generation still depends on graph topology, stereochemistry, and embedding constraints."],
    );
    let geometry = build_property_plan(
        PropertyRequest::Geometry,
        geometry_method.available.then_some(ScientificMethod::Embed),
        None,
        vec!["Embedding is the top-level geometry generation path in sci-form.".to_string()],
        vec![geometry_method],
    );

    let uff_method = build_method_metadata(
        ScientificMethod::Uff,
        &capabilities.uff,
        &["This recommendation applies to force-field energy evaluation, not molecular orbital analysis."],
    );
    let force_field_energy = build_property_plan(
        PropertyRequest::ForceFieldEnergy,
        uff_method.available.then_some(ScientificMethod::Uff),
        None,
        vec![
            "UFF is the top-level force-field energy path when atom typing is available."
                .to_string(),
        ],
        vec![uff_method],
    );

    let eht_method = build_method_metadata(
        ScientificMethod::Eht,
        &capabilities.eht,
        &["EHT is the only current top-level orbital method in sci-form."],
    );
    let orbitals = build_property_plan(
        PropertyRequest::Orbitals,
        eht_method.available.then_some(ScientificMethod::Eht),
        None,
        vec!["Orbital energies and MO coefficients are produced by the EHT workflow.".to_string()],
        vec![eht_method.clone()],
    );

    let population_method = build_method_metadata(
        ScientificMethod::Eht,
        &capabilities.population,
        &["Population analysis is derived from the EHT density and overlap matrices."],
    );
    let population = build_property_plan(
        PropertyRequest::Population,
        population_method.available.then_some(ScientificMethod::Eht),
        None,
        vec!["Population analysis currently requires a successful EHT calculation.".to_string()],
        vec![population_method],
    );

    let orbital_grid_method = build_method_metadata(
        ScientificMethod::Eht,
        &capabilities.orbital_grid,
        &["Orbital-grid rendering currently depends on EHT molecular-orbital coefficients."],
    );
    let orbital_grid = build_property_plan(
        PropertyRequest::OrbitalGrid,
        orbital_grid_method
            .available
            .then_some(ScientificMethod::Eht),
        None,
        vec![
            "Orbital-grid generation currently requires a successful EHT calculation.".to_string(),
        ],
        vec![orbital_grid_method],
    );

    SystemMethodPlan {
        capabilities,
        geometry,
        force_field_energy,
        orbitals,
        population,
        orbital_grid,
    }
}

/// Deprecated alias for [`eht_support`].
#[deprecated(
    since = "0.16.0",
    note = "renamed to `eht_support`; the `get_` prefix is not idiomatic in Rust"
)]
pub fn get_eht_support(elements: &[u8]) -> eht::EhtSupport {
    eht_support(elements)
}

/// Deprecated alias for [`system_capabilities`].
#[deprecated(
    since = "0.16.0",
    note = "renamed to `system_capabilities`; the `get_` prefix is not idiomatic in Rust"
)]
pub fn get_system_capabilities(elements: &[u8]) -> SystemCapabilities {
    system_capabilities(elements)
}

/// Deprecated alias for [`system_method_plan`].
#[deprecated(
    since = "0.16.0",
    note = "renamed to `system_method_plan`; the `get_` prefix is not idiomatic in Rust"
)]
pub fn get_system_method_plan(elements: &[u8]) -> SystemMethodPlan {
    system_method_plan(elements)
}

/// Generate a 3D conformer from a SMILES string.
///
/// # Examples
///
/// ```
/// let result = sci_form::embed("CCO", 42);
/// assert!(result.error.is_none());
/// assert_eq!(result.coords.len(), 3 * result.num_atoms);
/// ```
pub fn embed(smiles: &str, seed: u64) -> ConformerResult {
    #[cfg(not(target_arch = "wasm32"))]
    let start = std::time::Instant::now();

    let mol = match graph::Molecule::from_smiles(smiles) {
        Ok(m) => m,
        Err(e) => {
            return ConformerResult {
                smiles: smiles.to_string(),
                num_atoms: 0,
                coords: vec![],
                elements: vec![],
                bonds: vec![],
                error: Some(e),
                #[cfg(not(target_arch = "wasm32"))]
                time_ms: start.elapsed().as_secs_f64() * 1000.0,
                #[cfg(target_arch = "wasm32")]
                time_ms: 0.0,
            };
        }
    };

    let n = mol.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();
    let bonds: Vec<(usize, usize, String)> = mol
        .graph
        .edge_indices()
        .map(|e| {
            let (a, b) = mol.graph.edge_endpoints(e).unwrap();
            let order = match mol.graph[e].order {
                graph::BondOrder::Single => "SINGLE",
                graph::BondOrder::Double => "DOUBLE",
                graph::BondOrder::Triple => "TRIPLE",
                graph::BondOrder::Aromatic => "AROMATIC",
                graph::BondOrder::Unknown => "UNKNOWN",
                _ => "UNKNOWN",
            };
            (a.index(), b.index(), order.to_string())
        })
        .collect();

    // Try multiple seeds for difficult molecules — if the first seed fails,
    // retry with different seeds before giving up.
    let max_seed_retries = 3u64;
    let mut last_err = String::new();
    for retry in 0..max_seed_retries {
        let current_seed = seed.wrapping_add(retry.wrapping_mul(997));
        match conformer::generate_3d_conformer(&mol, current_seed) {
            Ok(coords) => {
                let mut flat = Vec::with_capacity(n * 3);
                for i in 0..n {
                    flat.push(coords[(i, 0)] as f64);
                    flat.push(coords[(i, 1)] as f64);
                    flat.push(coords[(i, 2)] as f64);
                }
                return ConformerResult {
                    smiles: smiles.to_string(),
                    num_atoms: n,
                    coords: flat,
                    elements,
                    bonds,
                    error: None,
                    #[cfg(not(target_arch = "wasm32"))]
                    time_ms: start.elapsed().as_secs_f64() * 1000.0,
                    #[cfg(target_arch = "wasm32")]
                    time_ms: 0.0,
                };
            }
            Err(e) => {
                last_err = e;
            }
        }
    }
    ConformerResult {
        smiles: smiles.to_string(),
        num_atoms: n,
        coords: vec![],
        elements,
        bonds,
        error: Some(last_err),
        #[cfg(not(target_arch = "wasm32"))]
        time_ms: start.elapsed().as_secs_f64() * 1000.0,
        #[cfg(target_arch = "wasm32")]
        time_ms: 0.0,
    }
}

/// Batch-embed multiple SMILES in parallel.
///
/// Uses rayon thread pool for parallel processing.
/// `config.num_threads = 0` means auto-detect CPU count.
///
/// The requested thread count is clamped to the number of available logical
/// CPUs: asking for more threads than the machine has (e.g. `1 << 20`) used
/// to make the pool creation hang or exhaust the process address space.
/// A pool that still cannot be created is reported as an error instead of
/// panicking.
#[cfg(feature = "parallel")]
pub fn embed_batch(
    smiles_list: &[&str],
    config: &ConformerConfig,
) -> Result<Vec<ConformerResult>, SciFormError> {
    use rayon::prelude::*;

    if config.num_threads > 0 {
        let available = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1);
        let threads = config.num_threads.min(available);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| {
                format!(
                    "failed to create a rayon thread pool with {} threads: {}",
                    threads, e
                )
            })?;
        Ok(pool.install(|| {
            smiles_list
                .par_iter()
                .map(|smi| embed(smi, config.seed))
                .collect()
        }))
    } else {
        Ok(smiles_list
            .par_iter()
            .map(|smi| embed(smi, config.seed))
            .collect())
    }
}

/// Batch-embed multiple SMILES sequentially (no rayon dependency).
#[cfg(not(feature = "parallel"))]
pub fn embed_batch(
    smiles_list: &[&str],
    config: &ConformerConfig,
) -> Result<Vec<ConformerResult>, SciFormError> {
    Ok(smiles_list
        .iter()
        .map(|smi| embed(smi, config.seed))
        .collect())
}

/// Generate multiple conformers for a SMILES and filter by Butina RMSD clustering.
///
/// Generates `n_conformers` embeddings with different seeds, then clusters the
/// successful ones by RMSD and returns only the cluster centroids (diverse set).
///
/// # Arguments
/// - `smiles`: SMILES string
/// - `n_conformers`: number of embedding attempts (different seeds)
/// - `rmsd_cutoff`: RMSD threshold for clustering (Å), typically 1.0
/// - `base_seed`: base seed for reproducibility (seeds = base_seed..base_seed+n_conformers)
pub fn embed_diverse(
    smiles: &str,
    n_conformers: usize,
    rmsd_cutoff: f64,
    base_seed: u64,
) -> Vec<ConformerResult> {
    let all_results: Vec<ConformerResult> = (0..n_conformers as u64)
        .map(|i| embed(smiles, base_seed.wrapping_add(i)))
        .collect();

    let successful: Vec<(usize, &ConformerResult)> = all_results
        .iter()
        .enumerate()
        .filter(|(_, r)| r.error.is_none() && !r.coords.is_empty())
        .collect();

    if successful.is_empty() {
        // Preserve the per-attempt error records so callers can report why
        // nothing was generated instead of receiving a silent empty vector.
        return all_results;
    }
    if successful.len() == 1 {
        return successful.into_iter().map(|(_, r)| r.clone()).collect();
    }

    let coords_vecs: Vec<Vec<f64>> = successful.iter().map(|(_, r)| r.coords.clone()).collect();
    let cluster_result = clustering::butina_cluster(&coords_vecs, rmsd_cutoff);

    cluster_result
        .centroid_indices
        .iter()
        .map(|&ci| {
            let (orig_idx, _) = successful[ci];
            all_results[orig_idx].clone()
        })
        .collect()
}

/// Checked variant of [`embed_diverse`] that validates the Butina cutoff.
///
/// # Errors
///
/// Returns `Err` when `rmsd_cutoff` is not finite and strictly positive.
pub fn embed_diverse_checked(
    smiles: &str,
    n_conformers: usize,
    rmsd_cutoff: f64,
    base_seed: u64,
) -> Result<Vec<ConformerResult>, SciFormError> {
    clustering::validate_rmsd_cutoff(rmsd_cutoff).map_err(SciFormError::validation)?;
    Ok(embed_diverse(smiles, n_conformers, rmsd_cutoff, base_seed))
}

/// Parse a SMILES string and return molecular structure (no 3D generation).
///
/// # Errors
///
/// Returns `Err` with a human-readable message when the SMILES string is
/// syntactically invalid or uses a feature the parser does not support.
///
/// # Examples
///
/// ```
/// let mol = sci_form::parse("c1ccccc1").unwrap();
/// assert_eq!(mol.graph.node_count(), 12); // six carbons + six hydrogens
/// assert!(sci_form::parse("Q").is_err()); // Q is not an element
/// ```
pub fn parse(smiles: &str) -> Result<graph::Molecule, SciFormError> {
    graph::Molecule::from_smiles(smiles).map_err(SciFormError::from)
}

/// Compute Gasteiger-Marsili partial charges from a SMILES string.
///
/// Parses the molecule, extracts bonds and elements, then runs 6 iterations
/// of electronegativity equalization.
///
/// The returned charges are in elementary charge (e) and sum to the total
/// formal charge of the molecule.
///
/// # Errors
///
/// Returns `Err` if the SMILES string cannot be parsed.
///
/// # Examples
///
/// ```
/// let charges = sci_form::compute_charges("CCO").unwrap();
/// assert_eq!(charges.charges.len(), 9); // C2H6O
/// assert!(charges.total_charge.abs() < 1e-6);
/// ```
pub fn compute_charges(smiles: &str) -> Result<charges::gasteiger::ChargeResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let n = mol.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();
    let formal_charges: Vec<i8> = (0..n)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].formal_charge)
        .collect();
    let bonds: Vec<(usize, usize, u8)> = mol
        .graph
        .edge_indices()
        .map(|e| {
            let (a, b) = mol.graph.edge_endpoints(e).unwrap();
            let order = match mol.graph[e].order {
                graph::BondOrder::Single => 1u8,
                graph::BondOrder::Double => 2,
                graph::BondOrder::Triple => 3,
                graph::BondOrder::Aromatic => 4,
                graph::BondOrder::Unknown => 1,
                _ => 1,
            };
            (a.index(), b.index(), order)
        })
        .collect();
    let modes: Vec<charges::gasteiger::GasteigerMode> = (0..n)
        .map(
            |i| match mol.graph[petgraph::graph::NodeIndex::new(i)].hybridization {
                graph::Hybridization::SP => charges::gasteiger::GasteigerMode::Sp,
                graph::Hybridization::SP2 => charges::gasteiger::GasteigerMode::Sp2,
                graph::Hybridization::SP3 => charges::gasteiger::GasteigerMode::Sp3,
                _ => charges::gasteiger::GasteigerMode::Default,
            },
        )
        .collect();
    charges::gasteiger::gasteiger_marsili_charges_full(
        &elements,
        &bonds,
        &formal_charges,
        Some(&modes),
        &charges::gasteiger::GasteigerConfig::default(),
    )
    .map_err(SciFormError::from)
}

/// Compute solvent-accessible surface area from SMILES + 3D coordinates.
///
/// The `coords_flat` parameter is a flat [x0,y0,z0, x1,y1,z1,...] array in Å.
///
/// The result carries the total and per-atom SASA in Å² and the probe radius
/// that was used (Å). A `None` probe radius selects the module default of
/// 1.4 Å (the solvent-accessible convention).
///
/// # Errors
///
/// Returns `Err` when the element list and the coordinate array are
/// inconsistent (mismatched lengths, empty input, non-finite coordinates).
///
/// # Examples
///
/// ```
/// let water = sci_form::embed("O", 42);
/// let sasa = sci_form::compute_sasa(&water.elements, &water.coords, None).unwrap();
/// assert!(sasa.total_sasa > 0.0);
/// ```
pub fn compute_sasa(
    elements: &[u8],
    coords_flat: &[f64],
    probe_radius: Option<f64>,
) -> Result<surface::sasa::SasaResult, SciFormError> {
    validation::validate_flat_geometry(elements, coords_flat)?;
    validation::validate_atomic_numbers(elements)?;
    if let Some(probe) = probe_radius {
        if !probe.is_finite() || probe < 0.0 {
            return Err(SciFormError::from(format!(
                "probe_radius must be finite and >= 0 Å (got {probe})"
            )));
        }
    }
    let positions: Vec<[f64; 3]> = coords_flat
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();

    #[cfg(feature = "parallel")]
    {
        Ok(surface::sasa::compute_sasa_parallel(
            elements,
            &positions,
            probe_radius,
            None,
        ))
    }

    #[cfg(not(feature = "parallel"))]
    {
        Ok(surface::sasa::compute_sasa(
            elements,
            &positions,
            probe_radius,
            None,
        ))
    }
}

/// Compute Mulliken & Löwdin population analysis from atomic elements and positions.
///
/// `positions` is one `[x, y, z]` triple per atom, in Å.
///
/// The result also carries the EHT HOMO/LUMO levels and gap (all in eV), plus
/// coverage warnings when an element has no valence model or EHT basis
/// parameters. Partial charges are in elementary charge (e).
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid or when the EHT solve fails
/// (for example because an element has no EHT valence-orbital parameters).
pub fn compute_population<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<population::PopulationResult, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    let eht_result = eht::solve_eht(elements, &triples, None)?;
    Ok(population::compute_population_with_orbitals(
        elements,
        &triples,
        &eht_result.coefficients,
        &eht_result.energies,
        eht_result.n_electrons,
    ))
}

/// Compute molecular dipole moment (Debye) from atomic elements and positions.
///
/// Uses EHT Mulliken charges; see [`dipole::compute_dipole_from_eht`] for
/// qualitative limitations (e.g. non-quantitative magnitudes on nitro or
/// strongly polarized donor–acceptor groups).
///
/// # Examples
///
/// ```
/// let water = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
/// let dipole = sci_form::compute_dipole(&[8, 1, 1], &water).unwrap();
/// assert!(dipole.magnitude > 0.0);
/// assert_eq!(dipole.unit, "Debye");
/// ```
pub fn compute_dipole(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<dipole::DipoleResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    Ok(dipole::compute_dipole_from_eht(
        elements,
        positions,
        &eht_result.coefficients,
        eht_result.n_electrons,
    ))
}

/// Compute atom-resolved HOMO/LUMO frontier descriptors from EHT.
///
/// Frontier orbital energies and the gap are in eV; per-atom frontier
/// coefficients are dimensionless weights that sum to one over the atoms
/// that carry the frontier orbital.
pub fn compute_frontier_descriptors(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<reactivity::FrontierDescriptors, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    Ok(reactivity::compute_frontier_descriptors(
        elements,
        positions,
        &eht_result,
    ))
}

/// Compute Fukui-function workflows and condensed per-atom descriptors from EHT.
///
/// The condensed per-atom Fukui indices are dimensionless; the frontier
/// orbital energies they are derived from are in eV.
pub fn compute_fukui_descriptors(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<reactivity::FukuiDescriptors, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    Ok(reactivity::compute_fukui_descriptors(
        elements,
        positions,
        &eht_result,
    ))
}

/// Build empirical reactivity rankings using condensed Fukui descriptors and Mulliken charges.
///
/// Ranking scores are dimensionless; the underlying charges are in
/// elementary charge (e) and the frontier energies in eV.
pub fn compute_reactivity_ranking(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<reactivity::ReactivityRanking, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    let fukui = reactivity::compute_fukui_descriptors(elements, positions, &eht_result);
    let pop = population::compute_population(
        elements,
        positions,
        &eht_result.coefficients,
        eht_result.n_electrons,
    );
    Ok(reactivity::rank_reactivity_sites(
        &fukui,
        &pop.mulliken_charges,
    ))
}

/// Build an exploratory UV-Vis-like spectrum from low-cost EHT transitions.
///
/// `sigma` is the Gaussian broadening width in eV, `e_min`/`e_max` bound
/// the scanned transition-energy window in eV and `n_points` is the number of
/// grid points. The returned energies are in eV and the intensities are
/// dimensionless relative oscillator strengths.
///
/// This is an exploratory approximation built on EHT level spacings, not a
/// TDDFT or CIS spectrum.
pub fn compute_uv_vis_spectrum(
    elements: &[u8],
    positions: &[[f64; 3]],
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
) -> Result<reactivity::UvVisSpectrum, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    if !sigma.is_finite() || sigma <= 0.0 {
        return Err(SciFormError::validation(format!(
            "sigma must be finite and > 0 (got {sigma})"
        )));
    }
    if !e_min.is_finite() || !e_max.is_finite() {
        return Err(SciFormError::validation(format!(
            "e_min/e_max must be finite (got {e_min}, {e_max})"
        )));
    }
    if e_max <= e_min {
        return Err(SciFormError::validation(format!(
            "e_max must be greater than e_min (got {e_min}..{e_max})"
        )));
    }
    if n_points < 2 {
        return Err(SciFormError::validation(
            "n_points must be >= 2".to_string(),
        ));
    }
    Ok(reactivity::compute_eht_uv_vis_spectrum(
        elements, positions, sigma, e_min, e_max, n_points,
    )?)
}

/// Compute Wiberg-like and Mayer-like bond orders from EHT.
///
/// The returned bond orders are dimensionless indices in roughly the 0-3
/// range (1 = single, 2 = double, 3 = triple), derived from EHT density
/// matrix elements rather than from a correlated wave function.
///
/// # Examples
///
/// ```
/// let ethanol = sci_form::embed("CCO", 42);
/// let positions: Vec<[f64; 3]> = ethanol
///     .coords
///     .as_chunks::<3>().0.iter()
///     .map(|p| [p[0], p[1], p[2]])
///     .collect();
/// let orders = sci_form::compute_bond_orders(&ethanol.elements, &positions).unwrap();
/// assert_eq!(orders.num_atoms, 9);
/// assert!(!orders.bonds.is_empty());
/// ```
pub fn compute_bond_orders(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<population::BondOrderResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    Ok(population::compute_bond_orders(
        elements,
        positions,
        &eht_result.coefficients,
        eht_result.n_electrons,
    ))
}

/// Compute structured topology analysis for transition-metal coordination environments.
pub fn compute_topology(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> topology::TopologyAnalysisResult {
    topology::analyze_topology(elements, positions)
}

/// Checked topology analysis for external surfaces.
///
/// Unlike [`compute_topology`], this rejects mismatched element/position
/// lengths, empty geometries and non-finite coordinates before analysis.
pub fn compute_topology_checked(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<topology::TopologyAnalysisResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    Ok(topology::analyze_topology(elements, positions))
}

/// Analyze aromaticity and graph-level stereocenters from a SMILES string.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed.
pub fn analyze_graph_features(smiles: &str) -> Result<GraphFeatureAnalysis, SciFormError> {
    use petgraph::visit::EdgeRef;

    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = parse(smiles)?;
    let n_atoms = mol.graph.node_count();
    let mut aromatic_atoms = vec![false; n_atoms];
    let mut aromatic_bonds = Vec::new();

    for edge in mol.graph.edge_references() {
        if matches!(edge.weight().order, graph::BondOrder::Aromatic) {
            let i = edge.source().index();
            let j = edge.target().index();
            aromatic_atoms[i] = true;
            aromatic_atoms[j] = true;
            aromatic_bonds.push((i, j));
        }
    }

    let tagged_tetrahedral_centers = (0..n_atoms)
        .filter(|&i| {
            matches!(
                mol.graph[petgraph::graph::NodeIndex::new(i)].chiral_tag,
                graph::ChiralType::TetrahedralCW | graph::ChiralType::TetrahedralCCW
            )
        })
        .collect();
    // Reuse the CIP-tree detector instead of an element-only neighbour
    // signature: C(F)(Cl)(Cl)Br has three element types but two identical Cl
    // substituents and is not a stereocentre.
    let inferred_tetrahedral_centers = stereo::find_stereocenters(&mol);

    Ok(GraphFeatureAnalysis {
        aromaticity: AromaticityAnalysis {
            aromatic_atoms,
            aromatic_bonds,
        },
        stereocenters: StereocenterAnalysis {
            tagged_tetrahedral_centers,
            inferred_tetrahedral_centers,
        },
    })
}

/// Compute electronic properties with automatic fallback to UFF energy.
///
/// If EHT is unsupported for the element set, this function routes directly to UFF.
/// If EHT is experimental and `allow_experimental_eht` is false, it also routes to UFF.
pub fn compute_eht_or_uff_fallback(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
    allow_experimental_eht: bool,
) -> Result<ElectronicWorkflowResult, SciFormError> {
    let support = eht_support(elements);
    let should_fallback = match support.level {
        eht::SupportLevel::Unsupported => true,
        eht::SupportLevel::Experimental => !allow_experimental_eht,
        eht::SupportLevel::Supported => false,
        _ => true,
    };

    if should_fallback {
        let coords_flat: Vec<f64> = positions.iter().flat_map(|p| p.iter().copied()).collect();
        let energy = compute_uff_energy(smiles, &coords_flat).map_err(|e| {
            format!(
                "EHT is not appropriate for this system (support: {:?}) and UFF fallback failed: {}",
                support.level, e
            )
        })?;
        return Ok(ElectronicWorkflowResult::UffFallback {
            energy_kcal_mol: energy,
            reason: if matches!(support.level, eht::SupportLevel::Unsupported) {
                "EHT unsupported for one or more elements; routed to UFF-only workflow.".to_string()
            } else {
                "EHT confidence is experimental and experimental mode is disabled; routed to UFF-only workflow."
                    .to_string()
            },
            support,
        });
    }

    let result = eht::solve_eht(elements, positions, None)?;
    Ok(ElectronicWorkflowResult::Eht { result })
}

/// Compare multiple supported methods on the same geometry/system.
///
/// This workflow executes available methods independently and returns per-method
/// status, confidence metadata, warnings, limitations, and compact outputs.
pub fn compare_methods(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
    allow_experimental_eht: bool,
) -> MethodComparisonResult {
    let plan = system_method_plan(elements);
    let mut comparisons = Vec::new();

    let coords_flat: Vec<f64> = positions.iter().flat_map(|p| p.iter().copied()).collect();

    {
        let meta = build_method_metadata(
            ScientificMethod::Uff,
            &plan.capabilities.uff,
            &["Comparison uses UFF force-field energy as the UFF observable."],
        );
        if !meta.available {
            comparisons.push(MethodComparisonEntry {
                method: ScientificMethod::Uff,
                status: MethodComparisonStatus::Unavailable,
                available: false,
                confidence: meta.confidence,
                confidence_score: meta.confidence_score,
                warnings: meta.warnings,
                limitations: meta.limitations,
                payload: None,
                error: Some("UFF is unavailable for this element set.".to_string()),
            });
        } else {
            match compute_uff_energy(smiles, &coords_flat) {
                Ok(energy) => comparisons.push(MethodComparisonEntry {
                    method: ScientificMethod::Uff,
                    status: MethodComparisonStatus::Success,
                    available: true,
                    confidence: meta.confidence,
                    confidence_score: meta.confidence_score,
                    warnings: meta.warnings,
                    limitations: meta.limitations,
                    payload: Some(MethodComparisonPayload::Uff {
                        energy_kcal_mol: energy,
                    }),
                    error: None,
                }),
                Err(err) => comparisons.push(MethodComparisonEntry {
                    method: ScientificMethod::Uff,
                    status: MethodComparisonStatus::Error,
                    available: true,
                    confidence: meta.confidence,
                    confidence_score: meta.confidence_score,
                    warnings: meta.warnings,
                    limitations: meta.limitations,
                    payload: None,
                    error: Some(err.to_string()),
                }),
            }
        }
    }

    {
        let meta = build_method_metadata(
            ScientificMethod::Eht,
            &plan.capabilities.eht,
            &["Comparison uses frontier orbital energies and gap as the EHT observable."],
        );

        if !meta.available {
            comparisons.push(MethodComparisonEntry {
                method: ScientificMethod::Eht,
                status: MethodComparisonStatus::Unavailable,
                available: false,
                confidence: meta.confidence,
                confidence_score: meta.confidence_score,
                warnings: meta.warnings,
                limitations: meta.limitations,
                payload: None,
                error: Some("EHT is unavailable for this element set.".to_string()),
            });
        } else if matches!(meta.confidence, eht::SupportLevel::Experimental)
            && !allow_experimental_eht
        {
            comparisons.push(MethodComparisonEntry {
                method: ScientificMethod::Eht,
                status: MethodComparisonStatus::Unavailable,
                available: true,
                confidence: meta.confidence,
                confidence_score: meta.confidence_score,
                warnings: meta.warnings,
                limitations: meta.limitations,
                payload: None,
                error: Some(
                    "EHT confidence is experimental and allow_experimental_eht=false.".to_string(),
                ),
            });
        } else {
            match eht::solve_eht(elements, positions, None) {
                Ok(result) => comparisons.push(MethodComparisonEntry {
                    method: ScientificMethod::Eht,
                    status: MethodComparisonStatus::Success,
                    available: true,
                    confidence: meta.confidence,
                    confidence_score: meta.confidence_score,
                    warnings: meta.warnings,
                    limitations: meta.limitations,
                    payload: Some(MethodComparisonPayload::Eht {
                        homo_energy: result.homo_energy,
                        lumo_energy: result.lumo_energy,
                        gap: result.gap,
                        support: result.support,
                    }),
                    error: None,
                }),
                Err(err) => comparisons.push(MethodComparisonEntry {
                    method: ScientificMethod::Eht,
                    status: MethodComparisonStatus::Error,
                    available: true,
                    confidence: meta.confidence,
                    confidence_score: meta.confidence_score,
                    warnings: meta.warnings,
                    limitations: meta.limitations,
                    payload: None,
                    error: Some(err.to_string()),
                }),
            }
        }
    }

    MethodComparisonResult { plan, comparisons }
}

/// Compute ESP grid from atomic elements, positions and Mulliken charges.
///
/// Invalid `spacing`/`padding` values are rejected with an error; see
/// [`compute_esp_with_config`] for explicit evaluation settings.
pub fn compute_esp(
    elements: &[u8],
    positions: &[[f64; 3]],
    spacing: f64,
    padding: f64,
) -> Result<esp::EspGrid, SciFormError> {
    compute_esp_with_config(
        elements,
        positions,
        esp::EspGridConfig {
            spacing,
            padding,
            min_distance: esp::DEFAULT_ESP_MIN_DISTANCE,
        },
    )
}

/// Compute the ESP grid with explicit evaluation settings
/// (`spacing`, `padding` and the nuclear `min_distance` clamp).
pub fn compute_esp_with_config(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: esp::EspGridConfig,
) -> Result<esp::EspGrid, SciFormError> {
    // Reject invalid geometry/elements and an impossible grid before the EHT
    // population analysis.
    esp::esp::esp_grid_metadata_checked(elements, positions, config)?;
    let pop = compute_population(elements, positions)?;
    let (grid, _report) = gpu::esp_grid_gpu::compute_esp_grid_with_report(
        elements,
        positions,
        &pop.mulliken_charges,
        config,
    );
    Ok(grid)
}

/// Compute DOS/PDOS from EHT orbital energies.
///
/// `sigma` is the Gaussian smearing width in eV, `e_min`/`e_max` bound the
/// energy window in eV and `n_points` is the grid resolution. The result
/// carries the energy grid in eV and the total DOS and per-atom PDOS in
/// states/eV.
///
/// # Errors
///
/// Returns `Err` when `n_points < 2`, when `sigma` is not a positive
/// finite number, when the energy window is not finite or `e_max <= e_min`,
/// or when the EHT solve fails.
pub fn compute_dos(
    elements: &[u8],
    positions: &[[f64; 3]],
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
) -> Result<dos::DosResult, SciFormError> {
    dos::validate_dos_params(sigma, e_min, e_max, n_points)?;
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    let flat: Vec<f64> = positions.iter().flat_map(|p| p.iter().copied()).collect();

    #[cfg(feature = "parallel")]
    {
        dos::compute_pdos_parallel(
            elements,
            &flat,
            &eht_result.energies,
            &eht_result.coefficients,
            eht_result.n_electrons,
            sigma,
            e_min,
            e_max,
            n_points,
        )
        .map_err(SciFormError::from)
    }

    #[cfg(not(feature = "parallel"))]
    {
        dos::compute_pdos(
            elements,
            &flat,
            &eht_result.energies,
            &eht_result.coefficients,
            eht_result.n_electrons,
            sigma,
            e_min,
            e_max,
            n_points,
        )
        .map_err(SciFormError::from)
    }
}

/// Compute RMSD between two coordinate sets after Kabsch alignment.
///
/// # Examples
///
/// ```
/// let a = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
/// let b = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
/// assert!(sci_form::compute_rmsd(&a, &b) < 1e-12);
/// ```
pub fn compute_rmsd(coords: &[f64], reference: &[f64]) -> f64 {
    alignment::compute_rmsd(coords, reference)
}

/// Compute UFF force field energy for a molecule.
///
/// `coords` is a flat `[x0, y0, z0, x1, y1, z1, ...]` array in Å with one
/// triplet per atom. The returned energy is the UFF total energy in kcal/mol.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed, or when `coords`
/// does not have exactly `3 × n_atoms` entries.
///
/// # Examples
///
/// ```
/// let conformer = sci_form::embed("CCO", 42);
/// let energy = sci_form::compute_uff_energy("CCO", &conformer.coords).unwrap();
/// assert!(energy.is_finite());
/// ```
pub fn compute_uff_energy<'a>(
    smiles: &str,
    coords: impl IntoCoordsRef<'a>,
) -> Result<f64, SciFormError> {
    let flat = coords.into_coords_ref().as_flat()?;
    let mol = graph::Molecule::from_smiles(smiles)?;
    validate_force_field_geometry(&mol, &flat)?;
    let n = mol.graph.node_count();
    let ff = forcefield::builder::build_uff_force_field(&mol);
    let mut gradient = vec![0.0f64; n * 3];
    let energy = ff.compute_system_energy_and_gradients(&flat, &mut gradient);
    if !energy.is_finite() {
        return Err(SciFormError::numerical("UFF energy is not finite"));
    }
    Ok(energy)
}

fn validate_force_field_geometry(
    mol: &graph::Molecule,
    coords: &[f64],
) -> Result<(), SciFormError> {
    let elements: Vec<u8> = mol.graph.node_weights().map(|atom| atom.element).collect();
    crate::validation::validate_flat_geometry(&elements, coords).map_err(SciFormError::geometry)
}

/// Compute MMFF94 force field energy for a molecule.
///
/// `smiles`: SMILES string for bond/topology information.
/// `coords`: flat xyz coordinates `[x0,y0,z0, x1,y1,z1, ...]`.
///
/// The energy is the complete MMFF94 energy expression: bond stretching,
/// angle bending, stretch–bend coupling, out-of-plane bending, torsions,
/// buffered 14-7 van der Waals and buffered Coulomb electrostatics with
/// MMFF94 partial charges, evaluated with the published MMFF94 parameter
/// tables.  It matches RDKit's `MMFFGetMoleculeForceField` full energy to
/// better than `1e-8 kcal/mol` on the validation corpus.
///
/// Returns total MMFF94 energy in kcal/mol.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed, when the molecule is
/// empty, when `coords` does not have exactly `3 × n_atoms` finite entries, or
/// when the evaluated energy is not finite.
///
/// # Examples
///
/// ```
/// let conformer = sci_form::embed("CCO", 42);
/// let energy = sci_form::compute_mmff94_energy("CCO", &conformer.coords).unwrap();
/// assert!(energy.is_finite());
/// ```
pub fn compute_mmff94_energy<'a>(
    smiles: &str,
    coords: impl IntoCoordsRef<'a>,
) -> Result<f64, SciFormError> {
    let flat = coords.into_coords_ref().as_flat()?;
    let mol = graph::Molecule::from_smiles(smiles)?;
    validate_force_field_geometry(&mol, &flat)?;
    let terms = forcefield::mmff94::Mmff94Builder::build_typed(
        &mol,
        forcefield::mmff94::Mmff94Variant::Mmff94,
    );
    let (energy, _grad) = forcefield::mmff94::Mmff94Builder::total_energy(&terms, &flat);
    if !energy.is_finite() {
        return Err(SciFormError::numerical("MMFF94 energy is not finite"));
    }
    Ok(energy)
}

/// Per-term-type UFF energy breakdown (kcal/mol) for a molecule.
///
/// Types are `bond`, `angle`, `torsion`, `inversion` and `vdw` (plus any
/// diagnostics term), in first-seen order; the values sum to
/// [`compute_uff_energy`].
pub fn compute_uff_energy_breakdown(
    smiles: &str,
    coords: &[f64],
) -> Result<Vec<(String, f64)>, SciFormError> {
    let mol = graph::Molecule::from_smiles(smiles)?;
    validate_force_field_geometry(&mol, coords)?;
    let ff = forcefield::builder::build_uff_force_field(&mol);
    let terms: Vec<(String, f64)> = ff
        .energy_breakdown_aggregated(coords)
        .into_iter()
        .map(|(kind, energy)| (kind.to_string(), energy))
        .collect();
    if terms.iter().any(|(_, energy)| !energy.is_finite()) {
        return Err(SciFormError::numerical(
            "UFF energy breakdown is not finite",
        ));
    }
    Ok(terms)
}

/// Per-term-type MMFF94 energy breakdown (kcal/mol) for a molecule.
///
/// The values sum to [`compute_mmff94_energy`].
pub fn compute_mmff94_energy_breakdown(
    smiles: &str,
    coords: &[f64],
) -> Result<Vec<(String, f64)>, SciFormError> {
    let mol = graph::Molecule::from_smiles(smiles)?;
    validate_force_field_geometry(&mol, coords)?;
    let terms = forcefield::mmff94::Mmff94Builder::build_typed(
        &mol,
        forcefield::mmff94::Mmff94Variant::Mmff94,
    );
    let breakdown: Vec<(String, f64)> = forcefield::traits::aggregate_breakdown(&terms, coords)
        .into_iter()
        .map(|(kind, energy)| (kind.to_string(), energy))
        .collect();
    if breakdown.iter().any(|(_, energy)| !energy.is_finite()) {
        return Err(SciFormError::numerical(
            "MMFF94 energy breakdown is not finite",
        ));
    }
    Ok(breakdown)
}

/// Compute PM3 semi-empirical energy and orbital information.
///
/// `elements`: atomic numbers. `positions`: Cartesian coordinates in Å, one
/// `[x,y,z]` per atom.
///
/// Main-group elements use Stewart's PM3 parameters and transition metals the
/// PM3(tm) set ([`pm3::pm3_method`] reports which one applies to an element).
/// Closed-shell main-group molecules (all 40 `PM3_MAIN_GROUP` elements,
/// including Br and I) run on the faithful MOPAC-parity solver (validated
/// against MOPAC 23.2.5, validation F42); `PM3(tm)` transition metals and
/// open-shell molecules rejected by that solver use the legacy NDDO path.
/// The `notes` field of the result records which one produced the numbers.
///
/// # Accuracy notes
///
/// - **Geometry sensitivity:** `heat_of_formation` is only physically
///   interpretable at a PM3-optimized minimum (a few hundredths of an Å
///   away from equilibrium can shift ΔHf by tens of kcal/mol).
/// - **Koopmans IP:** `-homo_energy` gives a systematic bias relative to
///   vertical ionization potentials (typical MAE ~0.65 eV for PM3; ~0.8–2.8 eV
///   for xTB/EHT/HF-3c).
/// - **Legacy fallback:** `PM3(tm)` and open-shell fallback results are not
///   validated against MOPAC; see [`pm3::solve_pm3`].
///
/// # Units
///
/// The total, electronic and nuclear-repulsion energies and the orbital
/// energies are in eV, the heat of formation in kcal/mol, and the Mulliken
/// charges in elementary charge (e).
///
/// # Errors
///
/// Returns `Err` when the geometry fails validation (mismatched element and
/// position counts, empty input, non-finite coordinates), when an element has
/// no PM3 parameter set, or when the SCF cycle does not converge.
///
/// # Examples
///
/// ```
/// let water = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
/// let result = sci_form::compute_pm3(&[8, 1, 1], &water).unwrap();
/// assert!(result.total_energy.is_finite());
/// assert!(result.heat_of_formation.is_finite());
/// ```
pub fn compute_pm3<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<pm3::Pm3Result, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    pm3::solve_pm3(elements, &triples).map_err(SciFormError::from)
}

/// Compute PM3 energy gradients.
///
/// Returns dE/dR in eV/Å for each atom, computed by
/// central differences of the PM3 energy (consistent with [`compute_pm3`]).
pub fn compute_pm3_gradient(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<pm3::Pm3GradientResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    pm3::compute_pm3_gradient(elements, positions).map_err(SciFormError::from)
}

/// Compute a GFN1-xTB single point (electrical structure + total energy).
///
/// This is the root-level entry point for the GFN1-xTB method; the
/// implementation lives in [`xtb::gfn1`].
///
/// # Units
///
/// Every energy (orbital energies, HOMO/LUMO levels, gap, electronic,
/// repulsive, dispersion and total energies) is in eV; Mulliken charges are in
/// elementary charge (e).
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, when an element has no GFN1
/// parameter set, or when the SCC cycle does not converge.
///
/// # Examples
///
/// ```
/// let water = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
/// let result = sci_form::compute_gfn1(&[8, 1, 1], &water).unwrap();
/// assert!(result.total_energy.is_finite());
/// ```
pub fn compute_gfn1(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<xtb::Gfn1Result, SciFormError> {
    xtb::gfn1::solve_gfn1(elements, positions).map_err(SciFormError::from)
}

/// Compute a GFN1-xTB single point with an explicit total molecular charge.
pub fn compute_gfn1_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<xtb::Gfn1Result, SciFormError> {
    xtb::gfn1::solve_gfn1_charged(elements, positions, charge).map_err(SciFormError::from)
}

/// Compute a GFN2-xTB single point (electrical structure + total energy).
///
/// This is the root-level entry point for the GFN2-xTB method; the
/// implementation lives in [`xtb::gfn2`].
///
/// # Units
///
/// Every energy (orbital energies, HOMO/LUMO levels, gap, electronic,
/// repulsive, dispersion and total energies) is in eV; Mulliken charges are in
/// elementary charge (e).
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, when an element has no GFN2
/// parameter set, or when the SCC cycle does not converge.
///
/// # Examples
///
/// ```
/// let water = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
/// let result = sci_form::compute_gfn2(&[8, 1, 1], &water).unwrap();
/// assert!(result.total_energy.is_finite());
/// ```
pub fn compute_gfn2(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<xtb::Gfn2Result, SciFormError> {
    xtb::gfn2::solve_gfn2(elements, positions).map_err(SciFormError::from)
}

/// Compute a GFN2-xTB single point with an explicit total molecular charge.
pub fn compute_gfn2_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<xtb::Gfn2Result, SciFormError> {
    xtb::gfn2::solve_gfn2_charged(elements, positions, charge).map_err(SciFormError::from)
}

/// Compute a generic xTB single point (electrical structure + total energy).
///
/// This is a convenience wrapper that runs **GFN2-xTB** internally (the most reliable of the
/// GFN family for SCC convergence and energetics) and re-packages the result into the common
/// [`xtb::XtbResult`] type. Its numbers are identical to [`compute_gfn2`]; it is **not**
/// GFN0 (the faithful GFN0 lives in [`xtb::solve_gfn0`]). Use [`compute_gfn1`] or [`compute_gfn2`] directly when the specific
/// GFN parameterisation matters.
///
/// # Units
///
/// Every energy (orbital energies, HOMO/LUMO levels, gap, electronic, repulsive and total
/// energies) is in eV; Mulliken charges are in elementary charge (e).
///
/// # Errors
///
/// Returns `Err` when the geometry fails validation (mismatched element/position counts, empty
/// input, non-finite coordinates) or when the GFN2-xTB SCC cycle fails to converge.
///
/// # Examples
///
/// ```
/// let water = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
/// let result = sci_form::compute_xtb(&[8, 1, 1], &water).unwrap();
/// assert!(result.total_energy.is_finite());
/// assert!(result.gap >= 0.0);
/// ```
pub fn compute_xtb<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<xtb::XtbResult, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    xtb::solve_xtb(elements, &triples).map_err(SciFormError::from)
}

/// Compute analytic GFN1-xTB nuclear gradients (eV/Å).
pub fn compute_gfn1_gradient(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<xtb::gradients::XtbGradientResult, SciFormError> {
    sci_form_qm::compute_gfn1_gradient(elements, positions)
}

/// Compute analytic GFN1-xTB nuclear gradients for a charged molecule (eV/Å).
pub fn compute_gfn1_gradient_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<xtb::gradients::XtbGradientResult, SciFormError> {
    xtb::gfn1::compute_gfn1_gradient_charged(elements, positions, charge)
        .map_err(SciFormError::from)
}

/// Compute xTB (GFN2) energy gradients.
///
/// Returns dE/dR in eV/Å for each atom from the analytic fixed-density
/// gradient of the GFN2-xTB energy (consistent with [`compute_xtb`]).
pub fn compute_xtb_gradient(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<xtb::XtbGradientResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    xtb::compute_xtb_gradient(elements, positions).map_err(SciFormError::from)
}

#[cfg(feature = "alpha-qmmm")]
/// Compute a mechanical-embedding QM/MM energy.
///
/// The QM region is evaluated with UHF/STO-3G or GFN2-xTB, its Mulliken
/// charges are coupled to the MM point charges, and the MM-MM point-charge
/// term is added. Energies are in kcal/mol.
///
/// # Errors
///
/// Returns `Err` when the QM/MM system is inconsistent, the QM SCF fails, or a
/// charged region is requested with the neutral-only xTB backend.
pub fn compute_qmmm_energy(
    system: &qmmm::QmMmSystem,
    config: &qmmm::QmMmConfig,
) -> Result<qmmm::QmMmResult, SciFormError> {
    qmmm::compute_qmmm_energy(system, config)
}

// ─── Spectroscopy API (Track D) ─────────────────────────────────────────────

/// Compute an sTDA UV-Vis spectrum with proper oscillator strengths.
///
/// Uses EHT/xTB molecular orbital transitions with transition dipole moment
/// evaluation and configurable broadening (Gaussian or Lorentzian).
///
/// `sigma` is the broadening width in eV, `e_min`/`e_max` bound the
/// scanned energy window in eV and `n_points` is the grid resolution.
/// The returned transition energies are in eV and the oscillator strengths
/// are dimensionless.
pub fn compute_stda_uvvis(
    elements: &[u8],
    positions: &[[f64; 3]],
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
    broadening: reactivity::BroadeningType,
) -> Result<reactivity::StdaUvVisSpectrum, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    reactivity::compute_stda_uvvis_spectrum(
        elements, positions, sigma, e_min, e_max, n_points, broadening,
    )
    .map_err(SciFormError::from)
}

/// Fluorescence spectrum from the same sTDA singlets as UV-Vis absorption.
///
/// Selects the emitting state by Kasha's rule, builds the spontaneous-emission
/// lineshape, and reports the Einstein A radiative rate. A Stokes shift is
/// applied only when `config.stokes_ev` is set; this path does not optimize S1.
pub fn compute_fluorescence(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: spectroscopy::FluorescenceConfig,
) -> Result<spectroscopy::FluorescenceSpectrum, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    spectroscopy::compute_fluorescence_spectrum(elements, positions, &config)
        .map_err(SciFormError::from)
}

/// Perform vibrational analysis via numerical Hessian.
///
/// Computes vibrational frequencies (cm⁻¹), normal modes, IR intensities,
/// and zero-point vibrational energy from a semiempirical Hessian.
///
/// `method`: "eht", "pm3", "xtb", or "uff"
pub fn compute_vibrational_analysis(
    elements: &[u8],
    positions: &[[f64; 3]],
    method: &str,
    step_size: Option<f64>,
) -> Result<ir::VibrationalAnalysis, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    let hessian_method: ir::HessianMethod =
        match method.to_ascii_lowercase().as_str() {
            "uff" => return Err(SciFormError::validation(
                "UFF vibrational analysis requires SMILES; use compute_vibrational_analysis_uff",
            )),
            other => other.parse()?,
        };
    ir::compute_vibrational_analysis(elements, positions, hessian_method, step_size)
        .map_err(SciFormError::from)
}

/// Perform vibrational analysis using UFF analytical Hessian.
///
/// Uses gradient-difference method (O(6N) gradient evaluations) instead of
/// the standard O(9N²) energy evaluations, leveraging UFF's analytical gradients.
pub fn compute_vibrational_analysis_uff(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
    step_size: Option<f64>,
) -> Result<ir::VibrationalAnalysis, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    ir::vibrations::compute_vibrational_analysis_uff(smiles, elements, positions, step_size)
        .map_err(SciFormError::from)
}

/// Generate a Lorentzian-broadened IR spectrum from vibrational analysis.
///
/// `gamma`: line width in cm⁻¹ (typically 10–30)
/// `wn_min`, `wn_max`: wavenumber range in cm⁻¹
/// `n_points`: grid resolution
pub fn compute_ir_spectrum(
    analysis: &ir::VibrationalAnalysis,
    gamma: f64,
    wn_min: f64,
    wn_max: f64,
    n_points: usize,
) -> ir::IrSpectrum {
    ir::compute_ir_spectrum(analysis, gamma, wn_min, wn_max, n_points)
}

#[cfg(feature = "alpha-raman")]
/// Compute a Raman stick spectrum from the UFF normal modes.
///
/// The polarizability is the uncoupled HF/STO-3G sum-over-states tensor;
/// Raman activities are finite differences along each normalized normal mode.
/// Frequencies are cm⁻¹, polarizabilities Å³ and relative activities are
/// dimensionless. VCD and ROA are not implemented in this prototype.
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, the UHF SCF does not converge,
/// or the finite-difference step is invalid.
pub fn compute_raman_spectrum(
    smiles: &str,
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &raman::RamanConfig,
) -> Result<raman::RamanSpectrum, SciFormError> {
    raman::compute_raman_spectrum(smiles, elements, positions_angstrom, config)
}

#[cfg(feature = "alpha-epr")]
/// Compute isotropic EPR hyperfine coupling from the UHF spin density.
///
/// The result contains one entry per selected nucleus. Spin density is in
/// electrons/Bohr³ and the coupling in MHz. Only the Fermi-contact term is
/// implemented; the anisotropic tensor and g-tensor are documented follow-ups.
///
/// # Errors
///
/// Returns `Err` when the geometry or charge/multiplicity is invalid, when the
/// UHF SCF fails, or when no selected nucleus has a known g-factor.
pub fn compute_epr_hyperfine(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &epr::EprConfig,
) -> Result<epr::EprHyperfineResult, SciFormError> {
    epr::compute_epr_hyperfine(elements, positions_angstrom, config)
}

#[cfg(feature = "alpha-core-spectroscopy")]
/// Compute Koopmans core-level XPS binding energies.
///
/// Binding energies are in eV and use `E_b = -ε` from the UHF/STO-3G core-like
/// s orbital. This is a screening estimate, not a ΔSCF core-hole calculation.
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, the SCF fails, or no selected
/// atom has a core-like s orbital.
pub fn compute_xps_binding_energies(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &xps::XpsConfig,
) -> Result<xps::XpsResult, SciFormError> {
    xps::compute_xps_binding_energies(elements, positions_angstrom, config)
}

#[cfg(feature = "alpha-raman")]
/// Compute VCD rotational strengths with a nuclear charge-current screening model.
///
/// Frequencies are cm⁻¹; rotational strengths are relative screening units.
/// The magnetic response is approximate and documented in the algorithm page.
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, the vibrational analysis fails,
/// or the charge count does not match the atoms.
pub fn compute_vcd_spectrum(
    smiles: &str,
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &vcd_roa::VcdRoaConfig,
) -> Result<vcd_roa::VcdSpectrum, SciFormError> {
    vcd_roa::compute_vcd_spectrum(smiles, elements, positions_angstrom, config)
}

#[cfg(feature = "alpha-raman")]
/// Compute ROA screening intensities from Raman activities and the VCD magnetic term.
///
/// Relative signs and trends are meaningful; absolute cross-sections are not.
///
/// # Errors
///
/// Returns `Err` under the same conditions as [`compute_vcd_spectrum`] or when
/// the Raman calculation fails.
pub fn compute_roa_spectrum(
    smiles: &str,
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &vcd_roa::VcdRoaConfig,
) -> Result<vcd_roa::RoaSpectrum, SciFormError> {
    vcd_roa::compute_roa_spectrum(smiles, elements, positions_angstrom, config)
}

/// Predict representative NMR chemical shifts from SMILES.
///
/// The shifts are in ppm and come from an empirical, topology-based
/// increment scheme (not from a GIAO calculation) - use
/// [`compute_giao_nmr`] for a quantum-chemical estimate.
///
/// # Errors
///
/// Returns `Err` if the SMILES string cannot be parsed.
pub fn predict_nmr_shifts(smiles: &str) -> Result<nmr::NmrShiftResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let result = nmr::predict_chemical_shifts(&mol);
    validate_nmr_shift_result(&result, mol.graph.node_count())?;
    Ok(result)
}

/// Predict NMR chemical shifts for a stated solvent, pH and geometry.
///
/// See [`nmr::ShiftConditions`]. Its default gives the shifts of
/// [`predict_nmr_shifts`].
///
/// # Errors
///
/// Returns `Err` if the SMILES string cannot be parsed, or for a non-finite pH
/// or pKa, an atom index out of range, or positions that do not match the
/// atoms.
pub fn predict_nmr_shifts_with_conditions(
    smiles: &str,
    conditions: &nmr::ShiftConditions,
) -> Result<nmr::NmrShiftResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let result = nmr::predict_chemical_shifts_with_conditions(&mol, conditions)?;
    validate_nmr_shift_result(&result, mol.graph.node_count())?;
    Ok(result)
}

/// Predict NMR chemical shifts using an external HOSE database.
///
/// The caller supplies a [`nmr::HoseDatabase`] loaded from an NMRShiftDB2,
/// SDBS or equivalent export; matching environments of any nucleus override
/// the built-in additivity values.  The database data is not bundled.
///
/// # Errors
///
/// Returns `Err` if the SMILES string cannot be parsed.
pub fn predict_nmr_shifts_with_hose_database(
    smiles: &str,
    database: &nmr::HoseDatabase,
) -> Result<nmr::NmrShiftResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let result = nmr::predict_chemical_shifts_with_hose_database(&mol, database);
    validate_nmr_shift_result(&result, mol.graph.node_count())?;
    Ok(result)
}

/// Predict chemical shifts for a specific NMR nucleus from SMILES.
///
/// `nucleus` accepts the labels listed by [`nmr::NmrNucleus::supported_labels`]
/// (for example `"1H"`, `"13C"`, `"35Cl"`, `"195Pt"`), in either mass-number
/// order and case-insensitively.
///
/// # Errors
///
/// Returns `Err` for an empty or malformed SMILES, or for a nucleus label that
/// is not supported. A valid nucleus with no matching atom in the molecule
/// returns an empty vector.
pub fn predict_nmr_shifts_for_nucleus(
    smiles: &str,
    nucleus: &str,
) -> Result<Vec<nmr::ChemicalShift>, SciFormError> {
    if smiles.is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let nucleus = parse_nmr_nucleus(nucleus)?;
    let shifts = nmr::predict_chemical_shifts_for_nucleus(&mol, nucleus);
    validate_chemical_shifts(&shifts, mol.graph.node_count())?;
    Ok(shifts)
}

/// Predict J-coupling constants for a molecule.
///
/// If positions are provided, uses the Karplus equation for 3D-dependent ³J
/// values. Otherwise uses topological free-rotation estimates. Passing an
/// empty positions slice is the documented topology-only mode.
///
/// # Errors
///
/// Returns `Err` for an empty or malformed SMILES, or when a non-empty
/// positions slice does not contain exactly one finite `[x, y, z]` per atom.
pub fn predict_nmr_couplings(
    smiles: &str,
    positions: &[[f64; 3]],
) -> Result<Vec<nmr::JCoupling>, SciFormError> {
    if smiles.is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    if !positions.is_empty() {
        let elements: Vec<u8> = (0..mol.graph.node_count())
            .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
            .collect();
        validation::validate_molecular_geometry(&elements, positions)?;
    }
    Ok(nmr::predict_j_couplings(&mol, positions))
}

fn validate_nmr_shift_result(
    result: &nmr::NmrShiftResult,
    atom_count: usize,
) -> Result<(), SciFormError> {
    for shifts in [
        &result.h_shifts,
        &result.c_shifts,
        &result.f_shifts,
        &result.p_shifts,
        &result.n_shifts,
        &result.b_shifts,
        &result.si_shifts,
        &result.se_shifts,
        &result.o_shifts,
        &result.s_shifts,
    ] {
        validate_chemical_shifts(shifts, atom_count)?;
    }
    for series in &result.other_shifts {
        validate_chemical_shifts(&series.shifts, atom_count)?;
    }
    Ok(())
}

fn validate_chemical_shifts(
    shifts: &[nmr::ChemicalShift],
    atom_count: usize,
) -> Result<(), SciFormError> {
    for shift in shifts {
        if shift.atom_index >= atom_count {
            return Err(SciFormError::numerical(format!(
                "NMR shift references atom {} outside the {atom_count}-atom molecule",
                shift.atom_index
            )));
        }
        if !shift.shift_ppm.is_finite()
            || !shift.confidence.is_finite()
            || !(0.0..=1.0).contains(&shift.confidence)
        {
            return Err(SciFormError::numerical(
                "NMR shift contains a non-finite value or invalid confidence",
            ));
        }
    }
    Ok(())
}

fn parse_nmr_nucleus(nucleus: &str) -> Result<nmr::NmrNucleus, SciFormError> {
    nmr::NmrNucleus::parse(nucleus).map_err(SciFormError::from)
}

struct GiaoNmrPreflight {
    nucleus: nmr::NmrNucleus,
    system: scf::types::MolecularSystem,
    basis: scf::basis::BasisSet,
    fallback_elements: Vec<u8>,
}

const EXPLICIT_GIAO_STO3G_ELEMENTS: &[u8] =
    &[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 35, 53];

fn has_explicit_giao_sto3g_support(z: u8) -> bool {
    EXPLICIT_GIAO_STO3G_ELEMENTS.contains(&z)
}

fn format_element_label(z: u8) -> String {
    nmr::NmrNucleus::default_for_element(z)
        .map(|nucleus| format!("{}({})", nucleus.element_symbol(), z))
        .unwrap_or_else(|| format!("Z{}", z))
}

fn format_element_set(elements: &[u8]) -> String {
    let mut unique = elements.to_vec();
    unique.sort_unstable();
    unique.dedup();
    unique
        .into_iter()
        .map(format_element_label)
        .collect::<Vec<_>>()
        .join(", ")
}

fn preflight_giao_nmr(
    elements: &[u8],
    positions: &[[f64; 3]],
    nucleus: &str,
    config: &GiaoNmrConfig,
) -> Result<GiaoNmrPreflight, SciFormError> {
    if elements.is_empty() {
        return Err(SciFormError::validation(
            "GIAO NMR requires at least one atom.",
        ));
    }
    validation::validate_molecular_geometry(elements, positions)?;
    if config.max_scf_iterations == 0 {
        return Err(SciFormError::validation(
            "GIAO NMR requires max_scf_iterations > 0.",
        ));
    }
    if config.multiplicity != 1 {
        return Err(SciFormError::validation(format!(
            "The public GIAO NMR API currently supports singlet closed-shell systems only; got multiplicity {}.",
            config.multiplicity
        )));
    }

    let parsed_nucleus = parse_nmr_nucleus(nucleus)?;
    if !elements
        .iter()
        .any(|&z| z == parsed_nucleus.atomic_number())
    {
        return Err(SciFormError::validation(format!(
            "Requested nucleus {} is not present in the provided element list.",
            parsed_nucleus.canonical()
        )));
    }

    let system = scf::types::MolecularSystem::try_from_angstrom(
        elements,
        positions,
        config.charge,
        config.multiplicity,
    )
    .map_err(SciFormError::from)?;
    if !system.n_electrons().is_multiple_of(2) {
        return Err(SciFormError::validation(format!(
            "The public GIAO NMR API currently supports even-electron closed-shell systems only; got {} electrons.",
            system.n_electrons()
        )));
    }

    let fallback_elements: Vec<u8> = elements
        .iter()
        .copied()
        .filter(|&z| !has_explicit_giao_sto3g_support(z))
        .collect();

    if !config.allow_basis_fallback && !fallback_elements.is_empty() {
        return Err(SciFormError::validation(format!(
            "The public GIAO NMR SCF route only has explicit STO-3G basis data for {}. This system includes fallback-only elements: {}. Re-run with GiaoNmrConfig.allow_basis_fallback=true for a screening-only attempt.",
            format_element_set(EXPLICIT_GIAO_STO3G_ELEMENTS),
            format_element_set(&fallback_elements)
        )));
    }

    let basis = scf::basis::BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let n_occupied = system.n_electrons() / 2;
    if n_occupied > basis.n_basis {
        return Err(SciFormError::validation(format!(
            "GIAO NMR preflight failed for {}: STO-3G supplies {} basis functions for {} occupied orbitals. This usually means one or more elements only have the hydrogen-like fallback basis in the current SCF path.",
            parsed_nucleus.canonical(),
            basis.n_basis,
            n_occupied
        )));
    }

    Ok(GiaoNmrPreflight {
        nucleus: parsed_nucleus,
        system,
        basis,
        fallback_elements,
    })
}

/// Compute isotope-specific GIAO NMR shieldings using the public SCF route.
pub fn compute_giao_nmr(
    elements: &[u8],
    positions: &[[f64; 3]],
    nucleus: &str,
) -> Result<GiaoNmrResult, SciFormError> {
    compute_giao_nmr_configured(elements, positions, nucleus, &GiaoNmrConfig::default())
}

/// Compute isotope-specific GIAO NMR shieldings using the public SCF route and explicit settings.
pub fn compute_giao_nmr_configured(
    elements: &[u8],
    positions: &[[f64; 3]],
    nucleus: &str,
    config: &GiaoNmrConfig,
) -> Result<GiaoNmrResult, SciFormError> {
    let request = preflight_giao_nmr(elements, positions, nucleus, config)?;

    let scf_config = scf::scf_loop::ScfConfig {
        max_iterations: config.max_scf_iterations,
        use_parallel_eri: config.use_parallel_eri,
        parallel_threshold: if config.use_parallel_eri { 0 } else { 20 },
        ..scf::scf_loop::ScfConfig::default()
    };

    let scf = scf::scf_loop::run_scf(&request.system, &scf_config);
    let shieldings = spectroscopy::compute_nmr_shieldings_for_nucleus(
        request.nucleus,
        &request.system.atomic_numbers,
        &request.system.positions_bohr,
        &spectroscopy::ScfInput::from(&scf),
        &request.basis.function_to_atom,
    );
    if shieldings.is_empty() {
        return Err(SciFormError::validation(format!(
            "Requested nucleus {} is not present in the provided element list.",
            request.nucleus.canonical()
        )));
    }

    let entries: Vec<GiaoNmrEntry> = shieldings
        .iter()
        .map(|entry| GiaoNmrEntry {
            atom_index: entry.atom_index,
            element: entry.element,
            tensor: entry.tensor,
            isotropic: entry.isotropic,
            anisotropy: entry.anisotropy,
            chemical_shift: entry.chemical_shift,
        })
        .collect();

    let mut notes = vec![format!(
        "GIAO NMR for {} via the public SCF route (RHF/STO-3G).",
        request.nucleus.unicode_label()
    )];
    if scf.converged {
        notes.push(format!(
            "SCF converged in {} iterations with total energy {:.6} Hartree.",
            scf.scf_iterations, scf.total_energy
        ));
    } else {
        notes.push(format!(
            "SCF did not reach the requested threshold after {} iterations; treat the returned shieldings as screening-level only.",
            scf.scf_iterations
        ));
    }
    if request.fallback_elements.is_empty() {
        notes.push(
            "All elements in this system use explicit STO-3G basis data in the current SCF path."
                .to_string(),
        );
    } else {
        notes.push(format!(
            "Fallback basis enabled for {}. Heavy-element shieldings are qualitative in this mode.",
            format_element_set(&request.fallback_elements)
        ));
    }
    if request.nucleus.is_quadrupolar() {
        notes.push(
            "Quadrupolar nucleus selected: this API returns isotropic shieldings and chemical shifts only; relaxation-driven broadening still needs experimental lineshape modeling.".to_string(),
        );
    }
    if !request.nucleus.is_primary_target() {
        notes.push(
            "Non-1H/13C nuclei remain sensitive to the reference shielding and basis choice; benchmark the target family before quantitative use.".to_string(),
        );
    }

    Ok(GiaoNmrResult {
        nucleus: request.nucleus.canonical().to_string(),
        target_atomic_number: request.nucleus.atomic_number(),
        method: "RHF/GIAO".to_string(),
        basis_set: "STO-3G".to_string(),
        charge: config.charge,
        multiplicity: config.multiplicity,
        scf_converged: scf.converged,
        scf_iterations: scf.scf_iterations,
        total_energy_hartree: scf.total_energy,
        n_basis: scf.n_basis,
        n_target_atoms: entries.len(),
        chemical_shifts: entries.iter().map(|entry| entry.chemical_shift).collect(),
        shieldings: entries,
        fallback_elements: request.fallback_elements,
        notes,
    })
}

/// Generate a complete NMR spectrum from SMILES.
///
/// `nucleus`: any supported nucleus alias, for example "1H", "13C", "35Cl", or "195Pt"
/// `gamma`: Lorentzian line width in ppm
/// `ppm_min`, `ppm_max`: spectral window
/// `n_points`: grid resolution
pub fn compute_nmr_spectrum(
    smiles: &str,
    nucleus: &str,
    gamma: f64,
    ppm_min: f64,
    ppm_max: f64,
    n_points: usize,
) -> Result<nmr::NmrSpectrum, SciFormError> {
    compute_nmr_spectrum_with_coords(smiles, &[], nucleus, gamma, ppm_min, ppm_max, n_points)
}

/// Generate a complete NMR spectrum from SMILES and optional 3D coordinates.
/// When coordinates are provided, vicinal ³J couplings use the Karplus equation.
pub fn compute_nmr_spectrum_with_coords(
    smiles: &str,
    positions: &[[f64; 3]],
    nucleus: &str,
    gamma: f64,
    ppm_min: f64,
    ppm_max: f64,
    n_points: usize,
) -> Result<nmr::NmrSpectrum, SciFormError> {
    nmr::spectrum::validate_nmr_spectrum_params(gamma, ppm_min, ppm_max, n_points)?;
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    if !positions.is_empty() {
        let elements: Vec<u8> = (0..mol.graph.node_count())
            .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
            .collect();
        validation::validate_molecular_geometry(&elements, positions)?;
    }
    let couplings = nmr::predict_j_couplings(&mol, positions);
    let nuc = parse_nmr_nucleus(nucleus)?;
    let shifts = nmr::predict_chemical_shifts_for_nucleus(&mol, nuc);
    Ok(nmr::spectrum::compute_nmr_spectrum_for_shifts(
        &shifts, &couplings, nuc, gamma, ppm_min, ppm_max, n_points,
    ))
}

/// Generate HOSE codes for all atoms in a molecule.
///
/// HOSE (homotopic environment for each atom) codes are the canonical
/// strings used by the nmrdb/ACD shift-prediction machinery to identify
/// chemically equivalent environments. `max_radius` is the maximum number
/// of bonds explored around each atom.
///
/// # Errors
///
/// Returns `Err` if the SMILES string cannot be parsed.
pub fn compute_hose_codes(
    smiles: &str,
    max_radius: usize,
) -> Result<Vec<nmr::HoseCode>, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    if max_radius == 0 {
        return Err(SciFormError::validation("max_radius must be >= 1"));
    }
    if max_radius > 100 {
        return Err(SciFormError::validation(
            "max_radius must be <= 100".to_string(),
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    Ok(nmr::hose::generate_hose_codes(&mol, max_radius))
}

/// Compute orbital isosurface mesh for visualization.
///
/// Works with all implemented electronic-structure methods: EHT, PM3, xTB, HF-3c.
///
/// - `elements`: atomic numbers
/// - `positions`: Cartesian coordinates `[x,y,z]` in Å
/// - `method`: "eht", "pm3", "xtb", or "hf3c"
/// - `mo_index`: which molecular orbital to visualize
/// - `spacing`: grid spacing in Å (0.2 typical)
/// - `padding`: padding around molecule in Å (3.0 typical)
/// - `isovalue`: isosurface threshold (0.02 typical)
pub fn compute_orbital_mesh(
    elements: &[u8],
    positions: &[[f64; 3]],
    method: &str,
    mo_index: usize,
    spacing: f64,
    padding: f64,
    isovalue: f32,
) -> Result<mesh::OrbitalMeshResult, SciFormError> {
    let m: mesh::MeshMethod = method.parse()?;
    mesh::compute_orbital_mesh(elements, positions, m, mo_index, spacing, padding, isovalue)
        .map_err(SciFormError::from)
}

/// Compute molecular descriptors for ML property prediction.
///
/// `elements`: atomic numbers.
/// `bonds`: (atom_i, atom_j, bond_order) list.
/// `charges`: partial charges (or empty slice for default).
/// `aromatic_atoms`: aromatic flags per atom (or empty slice).
pub fn compute_ml_descriptors(
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
    charges: &[f64],
    aromatic_atoms: &[bool],
) -> ml::MolecularDescriptors {
    ml::compute_descriptors(elements, bonds, charges, aromatic_atoms)
}

/// Predict molecular properties using ML proxy models.
///
/// Returns LogP, molar refractivity, solubility, Lipinski flags,
/// and druglikeness score from molecular descriptors.
pub fn predict_ml_properties(desc: &ml::MolecularDescriptors) -> ml::MlPropertyResult {
    ml::predict_properties(desc)
}

/// Predict molecular properties using ensemble ML models.
///
/// Returns consensus LogP (with uncertainty), TPSA, pKa estimates,
/// Veber bioavailability rules, BBB permeability, and confidence score.
pub fn predict_ensemble(
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
    charges: &[f64],
    aromatic_atoms: &[bool],
) -> ml::EnsembleResult {
    let desc = ml::compute_descriptors(elements, bonds, charges, aromatic_atoms);
    ml::predict_ensemble(&desc, elements, bonds)
}

/// Compute Topological Polar Surface Area (TPSA) in Å².
///
/// This is the Ertl fragment-contribution TPSA: polar fragments contribute
/// fixed area increments, so the result is a topological quantity and does
/// not depend on a 3D geometry.
pub fn compute_tpsa(elements: &[u8], bonds: &[(usize, usize, u8)]) -> f64 {
    ml::compute_tpsa(elements, bonds)
}

/// Compute TPSA with element/bond validation.
///
/// # Errors
///
/// Returns `Err` for an empty element list, atomic numbers outside `1..=118`,
/// out-of-range/self bonds, or bond orders outside `1..=4`.
pub fn compute_tpsa_checked(
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
) -> Result<f64, SciFormError> {
    ml::try_compute_tpsa(elements, bonds).map_err(SciFormError::validation)
}

/// Compute the Topological Polar Surface Area (TPSA) in Å², from a SMILES.
///
/// The bond list is derived from the molecular graph, so no 3D geometry is
/// needed.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed.
pub fn compute_tpsa_from_smiles(smiles: &str) -> Result<f64, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let (elements, bonds, _) = elements_and_bonds(smiles)?;
    ml::try_compute_tpsa(&elements, &bonds).map_err(SciFormError::validation)
}

/// The elements and the bond list of a molecule, derived from its graph.
///
/// The bond order is encoded as 1 = single, 2 = double, 3 = triple and
/// 4 = aromatic.
type ElementsAndBonds = (Vec<u8>, Vec<(usize, usize, u8)>, Vec<bool>);

fn elements_and_bonds(smiles: &str) -> Result<ElementsAndBonds, SciFormError> {
    let mol = graph::Molecule::from_smiles(smiles)?;
    let n = mol.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[graph::NodeIndex::new(i)].element)
        .collect();
    let bonds: Vec<(usize, usize, u8)> = mol
        .graph
        .edge_indices()
        .map(|e| {
            let (a, b) = mol.graph.edge_endpoints(e).expect("edge endpoints exist");
            let order = match mol.graph[e].order {
                graph::BondOrder::Single => 1u8,
                graph::BondOrder::Double => 2,
                graph::BondOrder::Triple => 3,
                graph::BondOrder::Aromatic => 4,
                graph::BondOrder::Unknown => 1,
                _ => 1,
            };
            (a.index(), b.index(), order)
        })
        .collect();
    let aromatic_atoms: Vec<bool> = (0..n)
        .map(|i| {
            mol.graph
                .edges(graph::NodeIndex::new(i))
                .any(|edge| matches!(edge.weight().order, graph::BondOrder::Aromatic))
        })
        .collect();
    Ok((elements, bonds, aromatic_atoms))
}

/// Predict molecular properties using ensemble ML models, from a SMILES.
///
/// The bond list is derived from the molecular graph.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed.
pub fn predict_ensemble_from_smiles(smiles: &str) -> Result<ml::EnsembleResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let (elements, bonds, aromatic_atoms) = elements_and_bonds(smiles)?;
    ml::predict_ensemble_checked(&elements, &bonds, &[], &aromatic_atoms)
}

/// Run molecular dynamics at constant energy with velocity Verlet and UFF.
///
/// `coords` is a flat `[x0,y0,z0, x1,y1,z1, ...]` array in Å, `n_steps` is
/// the number of integration steps and `dt_fs` the timestep in femtoseconds.
/// The molecule starts at rest, so `seed` has no effect.
///
/// The trajectory stores positions in Å, times in fs, velocities in Å/fs,
/// kinetic and potential energies in kcal/mol and temperatures in K.
///
/// # Errors
///
/// Returns `Err` if the SMILES cannot be parsed, the coordinate array does
/// not match the atom count, or the UFF force field cannot be built for the
/// molecule.
pub fn compute_md_trajectory(
    smiles: &str,
    coords: &[f64],
    n_steps: usize,
    dt_fs: f64,
    seed: u64,
) -> Result<dynamics::MdTrajectory, SciFormError> {
    dynamics::simulate_velocity_verlet_uff(smiles, coords, n_steps, dt_fs, seed, None)
        .map_err(SciFormError::from)
}

/// Run molecular dynamics at constant temperature with velocity Verlet and UFF.
///
/// In addition to the arguments of [`compute_md_trajectory`], `target_temp_k`
/// is the temperature in K and `thermostat_tau_fs` the coupling time in fs.
/// `seed` sets the initial Maxwell-Boltzmann velocities and the thermostat.
///
/// The thermostat is stochastic velocity rescaling, which samples the canonical
/// ensemble. The instantaneous temperature of a molecule with `f` degrees of
/// freedom has a standard deviation of `T·√(2/f)`.
pub fn compute_md_trajectory_nvt(
    smiles: &str,
    coords: &[f64],
    n_steps: usize,
    dt_fs: f64,
    seed: u64,
    target_temp_k: f64,
    thermostat_tau_fs: f64,
) -> Result<dynamics::MdTrajectory, SciFormError> {
    dynamics::simulate_velocity_verlet_uff(
        smiles,
        coords,
        n_steps,
        dt_fs,
        seed,
        Some((target_temp_k, thermostat_tau_fs)),
    )
    .map_err(SciFormError::from)
}

/// Run molecular dynamics with UFF and the settings of [`dynamics::MdOptions`].
///
/// Besides those of [`compute_md_trajectory`] and [`compute_md_trajectory_nvt`],
/// `constrain_hydrogens` keeps the bonds to hydrogen at their length in `coords`.
/// Without their vibration the time step can go from 0.5 to 2 fs.
///
/// # Errors
///
/// Those of [`compute_md_trajectory`], and rigid bonds that cannot be satisfied
/// because `dt_fs` is too large.
pub fn compute_md_trajectory_with_options(
    smiles: &str,
    coords: &[f64],
    options: &dynamics::MdOptions,
) -> Result<dynamics::MdTrajectory, SciFormError> {
    dynamics::simulate_uff(smiles, coords, options).map_err(SciFormError::from)
}

/// Run well-tempered metadynamics on a UFF molecule.
///
/// The collective variable, Gaussian height and width, bias factor,
/// temperature, time step and number of steps are configured in
/// [`enhanced_sampling::MetaDynamicsConfig`]. Coordinates are Å, energies
/// kcal/mol, distances Å and angular CVs radians.
///
/// # Errors
///
/// Returns `Err` when the SMILES cannot be parsed, the coordinate length does
/// not match the molecule, or the metadynamics configuration is invalid.
pub fn run_uff_metadynamics(
    smiles: &str,
    coords: &[f64],
    config: &enhanced_sampling::MetaDynamicsConfig,
) -> Result<enhanced_sampling::MetaDynamicsResult, SciFormError> {
    enhanced_sampling::run_uff_metadynamics(smiles, coords, config)
}

/// Run OPES-style enhanced sampling on a UFF molecule.
///
/// The bias is a Gaussian kernel-density estimate of the visited CV values and
/// the result includes both the bias-derived and histogram-reweighted surfaces.
///
/// # Errors
///
/// Returns `Err` when the SMILES, coordinates or OPES configuration is invalid.
pub fn run_uff_opes(
    smiles: &str,
    coords: &[f64],
    config: &enhanced_sampling::OpesConfig,
) -> Result<enhanced_sampling::OpesResult, SciFormError> {
    enhanced_sampling::run_uff_opes(smiles, coords, config)
}

/// Discover a reaction network from explicit rules.
///
/// The engine canonicalises species, applies unimolecular and bimolecular
/// rules in BFS order, deduplicates species/edges and respects `max_depth` and
/// `max_species`.
///
/// # Errors
///
/// Returns `Err` when the initial species, rules or limits are invalid, or when
/// a rule product is not a valid SMILES.
pub fn discover_reaction_network(
    config: &networks::NetworkDiscoveryConfig,
) -> Result<networks::ReactionNetwork, SciFormError> {
    networks::discover_reaction_network(config)
}

/// Discover a reaction network from serialisable template rules.
///
/// This is the JSON-friendly entry point used by the CLI and WASM bindings.
///
/// # Errors
///
/// Returns `Err` when the template configuration or a product SMILES is invalid.
pub fn discover_template_network(
    config: &networks::TemplateNetworkConfig,
) -> Result<networks::ReactionNetwork, SciFormError> {
    config.discover()
}

/// Refine a reaction barrier with the existing GSM backend.
///
/// The reactant and product geometries must have the same atom count. The
/// barrier is returned in eV and kcal/mol.
///
/// # Errors
///
/// Returns `Err` when the geometries are mismatched or GSM produces a
/// non-finite activation energy.
pub fn refine_barrier_with_gsm(
    smiles: &str,
    reactant_coords: &[f64],
    product_coords: &[f64],
    method: &str,
    config: &gsm::GsmConfig,
) -> Result<networks::BarrierRefinementResult, SciFormError> {
    networks::refine_barrier_with_gsm(smiles, reactant_coords, product_coords, method, config)
}

/// Run a Gillespie kinetic Monte Carlo simulation on an elementary-step network.
///
/// Rates come from the existing HTST evaluator. Counts are integers, time is in
/// seconds and the output includes every accepted event plus sampled frames.
///
/// # Errors
///
/// Returns `Err` when the network is invalid or an HTST rate cannot be evaluated.
pub fn run_kinetic_monte_carlo(config: &kmc::KmcConfig) -> Result<kmc::KmcResult, SciFormError> {
    kmc::run_kinetic_monte_carlo(config)
}

/// Build a simplified NEB path between two geometries.
///
/// `start_coords` and `end_coords` are flat `[x,y,z,...]` arrays in Å,
/// `n_images` is the number of images between the two endpoints (including
/// them), `n_iter` the number of relaxation iterations per image,
/// `spring_k` the harmonic spring constant in kcal/mol/Å² and `step_size`
/// the gradient step in Å.
///
/// The returned path energies are in kcal/mol relative to the start image.
pub fn compute_simplified_neb_path(
    smiles: &str,
    start_coords: &[f64],
    end_coords: &[f64],
    n_images: usize,
    n_iter: usize,
    spring_k: f64,
    step_size: f64,
) -> Result<dynamics::NebPathResult, SciFormError> {
    dynamics::compute_simplified_neb_path(
        smiles,
        start_coords,
        end_coords,
        n_images,
        n_iter,
        spring_k,
        step_size,
    )
    .map_err(SciFormError::from)
}

/// Build a simplified NEB path using a configurable energy backend.
///
/// `method`: one of `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
pub fn compute_simplified_neb_path_configurable(
    smiles: &str,
    start_coords: &[f64],
    end_coords: &[f64],
    n_images: usize,
    n_iter: usize,
    spring_k: f64,
    step_size: f64,
    method: &str,
) -> Result<dynamics::NebPathResult, SciFormError> {
    dynamics::compute_simplified_neb_path_configurable(
        smiles,
        start_coords,
        end_coords,
        n_images,
        n_iter,
        spring_k,
        step_size,
        method,
    )
    .map_err(SciFormError::from)
}

/// Compute single-point energy (kcal/mol) with any NEB-capable backend.
///
/// `method`: one of `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
///
/// # Errors
///
/// Returns `Err` when the method name is not recognised, when the SMILES
/// string cannot be parsed, when the coordinate array does not match the atom
/// count, or when the selected backend fails.
pub fn neb_backend_energy_kcal(
    method: &str,
    smiles: &str,
    coords: &[f64],
) -> Result<f64, SciFormError> {
    dynamics::neb_backend_energy_kcal(method, smiles, coords).map_err(SciFormError::from)
}

/// Compute energy (kcal/mol) and gradient (kcal/mol/Å) with any NEB-capable backend.
///
/// Returns `(energy, gradient_flat)`.
pub fn neb_backend_energy_and_gradient(
    method: &str,
    smiles: &str,
    coords: &[f64],
) -> Result<(f64, Vec<f64>), SciFormError> {
    dynamics::neb_backend_energy_and_gradient(method, smiles, coords).map_err(SciFormError::from)
}

/// Compute a full reaction dynamics path: embed reactant + product fragments,
/// build oriented complexes, run NEB for the reactive zone, and generate
/// approach/departure frames — all with energies computed in Rust.
///
/// See [`dynamics::ReactionDynamicsConfig`] for tuning parameters.
pub fn compute_reaction_dynamics(
    reactant_smiles: &[&str],
    product_smiles: &[&str],
    method: &str,
    config: &dynamics::ReactionDynamicsConfig,
) -> Result<dynamics::ReactionDynamicsResult, SciFormError> {
    dynamics::compute_reaction_dynamics(reactant_smiles, product_smiles, method, config)
        .map_err(SciFormError::from)
}

fn coords_flat_to_matrix_f32(coords: &[f64], n_atoms: usize) -> nalgebra::DMatrix<f32> {
    let mut m = nalgebra::DMatrix::<f32>::zeros(n_atoms, 3);
    for i in 0..n_atoms {
        m[(i, 0)] = coords[3 * i] as f32;
        m[(i, 1)] = coords[3 * i + 1] as f32;
        m[(i, 2)] = coords[3 * i + 2] as f32;
    }
    m
}

fn coords_matrix_f32_to_flat(m: &nalgebra::DMatrix<f32>) -> Vec<f64> {
    let mut out = Vec::with_capacity(m.nrows() * 3);
    for i in 0..m.nrows() {
        out.push(m[(i, 0)] as f64);
        out.push(m[(i, 1)] as f64);
        out.push(m[(i, 2)] as f64);
    }
    out
}

/// Search conformers by sampling multiple embeddings, optimizing torsions, and ranking with UFF.
///
/// This workflow:
/// 1. Generates up to `n_samples` conformers with different seeds.
/// 2. Applies Monte Carlo torsion sampling plus a greedy rotatable-bond refinement pass.
/// 3. Scores each conformer with UFF energy (kcal/mol).
/// 4. Filters near-duplicates using RMSD thresholding.
/// 5. Builds explicit RMSD clusters and returns representative/member mapping.
pub fn search_conformers_with_uff(
    smiles: &str,
    n_samples: usize,
    seed: u64,
    rmsd_threshold: f64,
) -> Result<ConformerSearchResult, SciFormError> {
    if n_samples == 0 {
        return Err(SciFormError::validation("n_samples must be > 0"));
    }
    if !rmsd_threshold.is_finite() || rmsd_threshold <= 0.0 {
        return Err(SciFormError::validation(
            "rmsd_threshold must be finite and > 0",
        ));
    }

    let mol = graph::Molecule::from_smiles(smiles)?;
    let n_atoms = mol.graph.node_count();
    let bounds = distgeom::smooth_bounds_matrix(distgeom::calculate_bounds_matrix(&mol));

    let mut generated = Vec::new();
    let mut notes = Vec::new();
    let mut rotatable_bonds = 0usize;

    for i in 0..n_samples {
        let sample_seed = seed.wrapping_add(i as u64);
        let conf = embed(smiles, sample_seed);

        if conf.error.is_some() || conf.coords.len() != n_atoms * 3 {
            continue;
        }

        let mut coords = coords_flat_to_matrix_f32(&conf.coords, n_atoms);
        let rot_mc = forcefield::optimize_torsions_monte_carlo_bounds(
            &mut coords,
            &mol,
            &bounds,
            sample_seed ^ 0x9E37_79B9_7F4A_7C15,
            64,
            0.4,
        );
        let rot_greedy = forcefield::optimize_torsions_bounds(&mut coords, &mol, &bounds, 2);
        let rot = rot_mc.max(rot_greedy);
        rotatable_bonds = rot;
        let coords_flat = coords_matrix_f32_to_flat(&coords);

        match compute_uff_energy(smiles, &coords_flat) {
            Ok(energy_kcal_mol) => generated.push(ConformerEnsembleMember {
                seed: sample_seed,
                cluster_id: None,
                coords: coords_flat,
                energy_kcal_mol,
            }),
            Err(_) => continue,
        }
    }

    if generated.is_empty() {
        return Err(SciFormError::numerical(
            "failed to generate any valid conformers",
        ));
    }

    generated.sort_by(|a, b| {
        a.energy_kcal_mol
            .partial_cmp(&b.energy_kcal_mol)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let generated_count = generated.len();

    let mut unique = Vec::new();
    let mut cluster_members: Vec<Vec<u64>> = Vec::new();
    for candidate in generated {
        let existing_cluster = unique.iter().position(|u: &ConformerEnsembleMember| {
            compute_rmsd(&candidate.coords, &u.coords) < rmsd_threshold
        });

        if let Some(cluster_id) = existing_cluster {
            cluster_members[cluster_id].push(candidate.seed);
        } else {
            unique.push(candidate.clone());
            cluster_members.push(vec![candidate.seed]);
        }
    }

    for (cluster_id, member) in unique.iter_mut().enumerate() {
        member.cluster_id = Some(cluster_id);
    }

    let clusters: Vec<ConformerClusterSummary> = unique
        .iter()
        .enumerate()
        .map(|(cluster_id, representative)| ConformerClusterSummary {
            cluster_id,
            representative_seed: representative.seed,
            size: cluster_members[cluster_id].len(),
            member_seeds: cluster_members[cluster_id].clone(),
        })
        .collect();

    notes.push(
        "Conformers are preconditioned with Monte Carlo torsion sampling + greedy torsion refinement, ranked by UFF energy, deduplicated by Kabsch-aligned RMSD threshold, and summarized as explicit RMSD clusters."
            .to_string(),
    );

    Ok(ConformerSearchResult {
        generated: generated_count,
        unique: unique.len(),
        rotatable_bonds,
        conformers: unique,
        clusters,
        notes,
    })
}

/// Compute UFF energy and apply an aromaticity-informed heuristic correction.
pub fn compute_uff_energy_with_aromatic_heuristics(
    smiles: &str,
    coords: &[f64],
) -> Result<reactivity::UffHeuristicEnergy, SciFormError> {
    let mol = graph::Molecule::from_smiles(smiles)?;
    validate_force_field_geometry(&mol, coords)?;
    let n = mol.graph.node_count();
    let ff = forcefield::builder::build_uff_force_field(&mol);
    let mut gradient = vec![0.0f64; n * 3];
    let raw = ff.compute_system_energy_and_gradients(coords, &mut gradient);
    if !raw.is_finite() {
        return Err(SciFormError::numerical("UFF energy is not finite"));
    }
    Ok(reactivity::apply_aromatic_uff_correction(&mol, raw))
}

/// Estimate acidic/basic pKa sites with the Hammett and Taft equation of each class of site.
///
/// The returned pKa values are in pKa units (dimensionless, the negative log
/// of the acid dissociation constant) and are heuristic estimates, not
/// measured or computed values.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed or when the
/// Gasteiger charge calculation fails.
pub fn compute_empirical_pka(smiles: &str) -> Result<reactivity::EmpiricalPkaResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let charges = compute_charges(smiles)?;
    Ok(reactivity::estimate_empirical_pka(&mol, &charges.charges))
}

#[cfg(feature = "alpha-redox-pka")]
/// Compute a solution pKa from an explicit acid/conjugate-base pair.
///
/// The workflow embeds both states, evaluates their conformers with the
/// configured electronic method and ALPB solvation, and applies the cycle
/// `HA -> A- + H+`. The returned pKa is dimensionless; energies are in
/// kcal/mol. The caller must supply the conjugate base because automatic
/// protonation-site enumeration is a separate problem.
///
/// # Errors
///
/// Returns `Err` when either SMILES cannot be parsed, when a state has no
/// evaluable conformer, or when the configuration is invalid.
pub fn compute_pka(
    acid_smiles: &str,
    base_smiles: &str,
    reference: Option<&electrochemistry::PkaReference>,
    config: &electrochemistry::ElectrochemistryConfig,
) -> Result<electrochemistry::PkaResult, SciFormError> {
    electrochemistry::compute_pka(acid_smiles, base_smiles, reference, config)
}

#[cfg(feature = "alpha-redox-pka")]
/// Compute the pKa of a carboxylic acid, phenol, ammonium, pyridinium or anilinium in water.
///
/// The GFN2-xTB and ALPB cycle of [`compute_pka`] plus one line per class of acid fitted to
/// measured values. See [`electrochemistry::compute_calibrated_pka`].
///
/// # Errors
///
/// Returns `Err` when the SMILES are not an acid and its conjugate base, when
/// the group that ionises has no calibration, or when a state cannot be evaluated.
pub fn compute_calibrated_pka(
    acid_smiles: &str,
    base_smiles: &str,
) -> Result<electrochemistry::CalibratedPkaResult, SciFormError> {
    electrochemistry::compute_calibrated_pka(acid_smiles, base_smiles)
}

#[cfg(feature = "alpha-redox-pka")]
/// Compute a redox potential from an explicit oxidised/reduced pair.
///
/// The reaction is `Ox + n e- -> Red`; the returned potential is in volt
/// relative to the reference electrode configured in
/// [`electrochemistry::ElectrochemistryConfig`] (SHE by default).
///
/// # Errors
///
/// Returns `Err` when either SMILES cannot be parsed, when `n_electrons` is
/// outside `1..=4`, or when the configuration is invalid.
pub fn compute_redox_potential(
    oxidized_smiles: &str,
    reduced_smiles: &str,
    n_electrons: u32,
    reference: Option<&electrochemistry::RedoxReference>,
    config: &electrochemistry::ElectrochemistryConfig,
) -> Result<electrochemistry::RedoxResult, SciFormError> {
    electrochemistry::compute_redox_potential(
        oxidized_smiles,
        reduced_smiles,
        n_electrons,
        reference,
        config,
    )
}

/// Create a periodic unit cell from lattice parameters (a, b, c in Å; α, β, γ in degrees).
///
/// # Unchecked contract
///
/// This constructor does **not** validate the parameters. It mirrors
/// [`materials::UnitCell::from_parameters`] and returns a degenerate cell when
/// a length is non-positive, an angle is outside `(0°, 180°)`, or the angles
/// produce a non-positive volume. Use [`create_unit_cell_checked`] for
/// untrusted input; the Python, WASM and CLI wrappers already validate.
pub fn create_unit_cell(
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
) -> materials::UnitCell {
    materials::UnitCell::from_parameters(&materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    })
}

/// Checked variant of [`create_unit_cell`].
///
/// # Errors
///
/// Rejects non-positive or non-finite lengths, angles outside `(0°, 180°)`,
/// and angle combinations whose volume factor is not positive.
pub fn create_unit_cell_checked(
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
) -> Result<materials::UnitCell, SciFormError> {
    let parameters = materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    parameters.validate().map_err(SciFormError::validation)?;
    Ok(materials::UnitCell::from_parameters(&parameters))
}

/// Assemble a framework crystal structure from node/linker SBUs on a topology.
///
/// Returns the assembled crystal structure as a JSON-serializable `CrystalStructure`.
pub fn assemble_framework(
    node: &materials::Sbu,
    linker: &materials::Sbu,
    topology: &materials::Topology,
    cell: &materials::UnitCell,
) -> materials::CrystalStructure {
    materials::assemble_framework(node, linker, topology, cell)
}

/// Compute a GCMC adsorption isotherm on a rigid periodic framework.
///
/// Pressures are in bar, temperature in K and loading in molecules per unit
/// cell. The first implementation is Lennard-Jones only; framework charges and
/// Ewald sums are documented follow-ups.
///
/// # Errors
///
/// Returns `Err` when the framework, guest model or configuration is invalid.
pub fn compute_gcmc_isotherm(
    framework: &gcmc::GcmcFramework,
    guest: &gcmc::GuestModel,
    config: &gcmc::GcmcConfig,
) -> Result<gcmc::AdsorptionIsotherm, SciFormError> {
    gcmc::compute_gcmc_isotherm(framework, guest, config)
}

/// Assemble a framework with one linker SBU per inequivalent edge type.
///
/// Edge `i` uses `linkers[topology.edge_types[i]]`; when the slice is shorter
/// than the type index, the last linker is reused. This is what allows the
/// data-driven RCSR nets (`afw`, `xah`, `tfy`, …) to combine different
/// linkers in the same framework.
pub fn assemble_framework_with_linkers(
    node: &materials::Sbu,
    linkers: &[materials::Sbu],
    topology: &materials::Topology,
    cell: &materials::UnitCell,
) -> materials::CrystalStructure {
    materials::assemble_framework_with_linkers(node, linkers, topology, cell)
}

/// Checked variant of [`assemble_framework_with_linkers`].
///
/// Rejects SBUs with mismatched element/position arrays, invalid atomic
/// numbers, non-finite positions, non-finite topology nodes and a singular cell
/// before assembly.
pub fn assemble_framework_with_linkers_checked(
    node: &materials::Sbu,
    linkers: &[materials::Sbu],
    topology: &materials::Topology,
    cell: &materials::UnitCell,
) -> Result<materials::CrystalStructure, SciFormError> {
    materials::assemble_framework_with_linkers_checked(node, linkers, topology, cell)
        .map_err(SciFormError::from)
}

// ─── CIF Import/Export ────────────────────────────────────────────────────────

/// Parse a CIF (Crystallographic Information File) string into a crystal structure.
///
/// Returns cell parameters, space group info, and atom site positions.
///
/// # Errors
///
/// Returns `Err` when the CIF text cannot be parsed, when the cell parameters
/// are missing or inconsistent, or when the atom-site loop is malformed.
pub fn parse_cif(input: &str) -> Result<materials::CifStructure, SciFormError> {
    materials::cif::parse_cif(input).map_err(SciFormError::from)
}

/// Parse a CIF string and generate every atom of the unit cell from its symmetry.
///
/// [`parse_cif`] returns the sites as listed, usually only the symmetry-independent ones.
/// The operations are those listed in the file; without them, those of the space group
/// if its symbol names one setting without ambiguity.
///
/// # Errors
///
/// Those of [`parse_cif`], and also when the symmetry is missing, ambiguous, malformed
/// or incompatible with the cell.
pub fn parse_cif_expanded(input: &str) -> Result<materials::CifStructure, SciFormError> {
    materials::cif::parse_cif_expanded(input).map_err(SciFormError::from)
}

/// Write a crystal structure to CIF format string.
///
/// # Unchecked contract
///
/// This writer does not validate the structure. Call
/// [`materials::CifStructure::validate`] first (or use
/// [`write_cif_checked`]) for untrusted input; the CLI/Python/WASM wrappers
/// already do so. Invalid labels, occupancies or coordinates are serialized
/// verbatim by this low-level function.
pub fn write_cif(structure: &materials::CifStructure) -> String {
    materials::cif::write_cif(structure)
}

/// Checked variant of [`write_cif`].
///
/// # Errors
///
/// Rejects an empty data block, invalid cell parameters, empty/duplicate atom
/// labels, symbol/atomic-number mismatches, non-finite/out-of-range fractional
/// coordinates, and occupancies outside `(0, 1]`.
pub fn write_cif_checked(structure: &materials::CifStructure) -> Result<String, SciFormError> {
    structure.validate().map_err(SciFormError::validation)?;
    Ok(materials::cif::write_cif(structure))
}

// ─── UHF / ROHF — Open-Shell SCF ──────────────────────────────────────────────

/// Run an Unrestricted Hartree-Fock (UHF) calculation for open-shell systems.
///
/// `elements`: atomic numbers.
/// `positions`: Cartesian coordinates in Å, one `[x,y,z]` per atom.
/// `charge`: total molecular charge (0 = neutral).
/// `multiplicity`: spin multiplicity (1 = singlet, 2 = doublet, 3 = triplet, …).
///
/// Returns separate alpha/beta orbitals, <S²> expectation, spin contamination.
pub fn compute_uhf(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    multiplicity: u32,
) -> Result<scf::uhf::UhfResult, SciFormError> {
    let system =
        scf::types::MolecularSystem::try_from_angstrom(elements, positions, charge, multiplicity)?;
    scf::uhf::run_uhf_parallel(&system).map_err(SciFormError::from)
}

/// Run a Restricted Open-shell Hartree-Fock (ROHF) calculation.
///
/// Uses canonical ROHF projection: same spatial orbitals for both spins,
/// eliminating spin contamination. Suited for clean-spin-state calculations.
///
/// `elements`: atomic numbers.
/// `positions`: Cartesian coordinates in Å, one `[x,y,z]` per atom.
/// `charge`: total molecular charge.
/// `multiplicity`: spin multiplicity.
pub fn compute_rohf(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    multiplicity: u32,
) -> Result<scf::uhf::UhfResult, SciFormError> {
    let system =
        scf::types::MolecularSystem::try_from_angstrom(elements, positions, charge, multiplicity)?;
    scf::uhf::run_rohf(&system).map_err(SciFormError::from)
}

/// Run UHF/ROHF with full configuration control.
pub fn compute_uhf_configured(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    multiplicity: u32,
    config: &scf::uhf::UhfConfig,
) -> Result<scf::uhf::UhfResult, SciFormError> {
    let system =
        scf::types::MolecularSystem::try_from_angstrom(elements, positions, charge, multiplicity)?;
    scf::uhf::run_uhf(&system, config).map_err(SciFormError::from)
}

/// Run a complete HF-3c calculation (Hartree-Fock with D3, gCP, SRB corrections).
///
/// `elements`: atomic numbers.
/// `positions`: Cartesian coordinates in Å, one `[x,y,z]` per atom.
/// `config`: calculation parameters (or use `HfConfig::default()`).
///
/// Returns orbital energies, total energy, correction energies, and optional CIS states.
pub fn compute_hf3c(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &hf::HfConfig,
) -> Result<hf::Hf3cResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    config.validate()?;
    hf::solve_hf3c(elements, positions, config).map_err(SciFormError::from)
}

#[cfg(feature = "alpha-mlip")]
/// Evaluate a user-supplied MLIP model through the documented contract.
///
/// The model manifest declares element coverage, cutoff, licence and stress
/// support. Positions are Å, energy kcal/mol and forces kcal/mol/Å.
///
/// # Errors
///
/// Returns `Err` when the geometry, manifest or model output is invalid, or
/// when the model does not cover an element in the system.
pub fn evaluate_mlip(
    model: &dyn mlip::MlipModel,
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    cell: Option<&[[f64; 3]; 3]>,
) -> Result<mlip::MlipResult, SciFormError> {
    let manifest = model.manifest();
    manifest.validate()?;
    validation::validate_molecular_geometry(elements, positions_angstrom)?;
    validation::validate_atomic_numbers(elements)?;
    if !manifest.covers(elements) {
        let missing: Vec<u8> = elements
            .iter()
            .copied()
            .filter(|z| !manifest.elements.contains(z))
            .collect();
        return Err(SciFormError::unsupported(format!(
            "model '{}' does not cover element(s) {missing:?}",
            manifest.name
        )));
    }
    let result = model.evaluate(elements, positions_angstrom, cell)?;
    if !result.energy_kcal_mol.is_finite() {
        return Err(SciFormError::numerical("MLIP energy is not finite"));
    }
    if result.forces_kcal_mol_per_angstrom.len() != elements.len()
        || result
            .forces_kcal_mol_per_angstrom
            .iter()
            .any(|force| force.iter().any(|value| !value.is_finite()))
    {
        return Err(SciFormError::numerical(
            "MLIP forces must contain one finite vector per atom",
        ));
    }
    if let Some(stress) = result.stress_kcal_mol_per_angstrom3 {
        if stress
            .iter()
            .any(|row| row.iter().any(|value| !value.is_finite()))
        {
            return Err(SciFormError::numerical("MLIP stress is not finite"));
        }
    } else if manifest.supports_stress {
        return Err(SciFormError::numerical(
            "MLIP manifest declares stress but the model returned none",
        ));
    }
    Ok(result)
}

/// Run two-dimensional OPES with self-consistent kernel weights.
///
/// The two collective variables, grids and kernel widths are configured in
/// [`enhanced_sampling_multi::MultiOpesConfig`]. The result includes the
/// bias-derived and reweighted 2D surfaces.
///
/// # Errors
///
/// Returns `Err` when the coordinates, masses or configuration are invalid.
pub fn run_multi_opes<P: enhanced_sampling::Potential>(
    potential: &P,
    initial_coords: &[f64],
    masses_amu: &[f64],
    config: &enhanced_sampling_multi::MultiOpesConfig,
) -> Result<enhanced_sampling_multi::MultiOpesResult, SciFormError> {
    enhanced_sampling_multi::run_multi_opes(potential, initial_coords, masses_amu, config)
}

#[cfg(feature = "alpha-mp2")]
/// Compute the conventional closed-shell MP2 correlation energy.
///
/// The implementation uses RHF/STO-3G orbitals and a four-index AO→MO
/// transform. Energies are in Hartree and kcal/mol. The RI approximation and
/// local PNO correlation are follow-ups.
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, the SCF fails, or no virtual
/// orbital is available.
pub fn compute_mp2_energy(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
) -> Result<mp2::Mp2Result, SciFormError> {
    mp2::compute_mp2_energy(elements, positions_angstrom)
}

#[cfg(feature = "experimental-ani")]
/// ANI-2x energy and forces with a trained model.
///
/// The model is TorchANI's ANI-2x (Devereux et al., *J. Chem. Theory
/// Comput.* 2020, 16, 4192), converted from `aiqm/ani-model-zoo` (MIT). Load
/// it with [`ani::AniModel::from_path`] or [`ani::AniModel::from_bytes`]; the
/// file is published at [`ani::official::WEIGHTS_RELEASE`]. The result's
/// `model` field names the model and its attribution.
///
/// `elements`: atomic numbers (ANI-2x covers H, C, N, O, S, F, Cl).
/// `positions`: Cartesian coordinates in Å. Energy in Hartree (self-atomic
/// energies included), forces in Hartree/Å.
///
/// # Errors
///
/// Returns `Err` when the geometry fails validation, an element is not
/// covered by the model, or two atoms coincide.
pub fn compute_ani(
    elements: &[u8],
    positions: &[[f64; 3]],
    model: &ani::AniModel,
) -> Result<ani::AniResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    model
        .compute(elements, positions, &ani::AniConfig::default())
        .map_err(SciFormError::from)
}

/// Compute ESP grid and return full result with values, origin, spacing and dimensions.
///
/// This is a convenience alias for `compute_esp()` returning the `EspGrid` struct.
pub fn compute_esp_grid(
    elements: &[u8],
    positions: &[[f64; 3]],
    spacing: f64,
    padding: f64,
) -> Result<esp::EspGrid, SciFormError> {
    compute_esp(elements, positions, spacing, padding)
}

// ─── Canonical SMILES API ─────────────────────────────────────────────────────

/// Generate a canonical SMILES string from an input SMILES.
///
/// Produces a deterministic SMILES representation regardless of
/// input atom ordering (e.g., "CCO" and "OCC" produce the same output).
/// Stereochemistry and isotopes are kept.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed.
pub fn to_canonical_smiles(smiles: &str) -> Result<String, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let (mol, isotopes) = graph::Molecule::from_smiles_all_isotopes(smiles)?;
    Ok(canonical_smiles::to_canonical_smiles_all_with_isotopes(
        &mol, &isotopes,
    ))
}

// ─── Stereochemistry API ─────────────────────────────────────────────────────

/// Analyze stereochemistry: detect chiral centers (R/S) and E/Z double bonds.
///
/// `coords` is a flat `[x0, y0, z0, x1, y1, z1, ...]` array in Å. When the
/// coordinates are empty the analysis is graph-based only and the 3D
/// configuration of double bonds cannot be assigned.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed.
pub fn analyze_stereo(
    smiles: &str,
    coords: &[f64],
) -> Result<stereo::StereoAnalysis, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let n = mol.graph.node_count();
    if !coords.is_empty() {
        let elements: Vec<u8> = (0..n)
            .map(|i| mol.graph[graph::NodeIndex::new(i)].element)
            .collect();
        crate::validation::validate_flat_geometry(&elements, coords)
            .map_err(SciFormError::geometry)?;
    }
    let positions: Vec<[f64; 3]> = coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    Ok(stereo::analyze_stereo(&mol, &positions))
}

// ─── Solvation API ───────────────────────────────────────────────────────────

/// Compute non-polar solvation energy from SASA and atomic solvation parameters.
///
/// The returned energy is in kcal/mol and is a sum of `gamma_i * SASA_i` terms
/// with atomic surface tensions `gamma_i` in kcal/(mol·Å²).
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid (mismatched lengths, empty
/// system, non-finite coordinates) or when the probe radius is negative or
/// non-finite.
pub fn compute_nonpolar_solvation(
    elements: &[u8],
    positions: &[[f64; 3]],
    probe_radius: Option<f64>,
) -> Result<solvation::NonPolarSolvation, SciFormError> {
    validation::validate_atomic_numbers(elements)?;
    solvation::compute_nonpolar_solvation(elements, positions, probe_radius)
        .map_err(SciFormError::from)
}

/// Compute Generalized Born (Still-HCT) electrostatic + non-polar solvation.
///
/// The non-polar term is `surface_tension · SASA` with the shared
/// surface area ([`surface::sasa`]). For the ALPB-corrected
/// variant (xTB-compatible) use [`compute_alpb_solvation`].
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, when the charge vector does
/// not have one finite charge per atom, when a dielectric constant is
/// non-finite or below 1.0, or when the probe radius is negative or
/// non-finite.
pub fn compute_gb_solvation(
    elements: &[u8],
    positions: &[[f64; 3]],
    charges: &[f64],
    solvent_dielectric: Option<f64>,
    solute_dielectric: Option<f64>,
    probe_radius: Option<f64>,
) -> Result<solvation::GbSolvation, SciFormError> {
    solvation::compute_gb_solvation(
        elements,
        positions,
        charges,
        solvent_dielectric,
        solute_dielectric,
        probe_radius,
    )
    .map_err(SciFormError::from)
}

#[cfg(feature = "alpha-rism")]
/// Solve the 3D-RISM Ornstein–Zernike equations on a periodic grid.
///
/// `solute_beta_potential` and `solvent_susceptibility_k` are row-major
/// `nx × ny × nz` arrays. The result contains `g(r)`, `h(r)`, `c(r)`, the
/// residual and convergence status. The susceptibility is caller-supplied; no
/// solvent force field is bundled.
///
/// # Errors
///
/// Returns `Err` when the grid, configuration or OZ denominator is invalid.
pub fn solve_3d_rism(
    solute_beta_potential: &[f64],
    solvent_susceptibility_k: &[f64],
    config: &rism::RismConfig,
) -> Result<rism::RismResult, SciFormError> {
    rism::solve_3d_rism(solute_beta_potential, solvent_susceptibility_k, config)
}

/// Compute ALPB (Analytical Linearized Poisson-Boltzmann) solvation energy.
///
/// ALPB extends the same Generalized Born electrostatics with the Klamt
/// correction `(ε-1)/(ε + A·x)` and the shared SASA non-polar term. Use it
/// instead of [`compute_gb_solvation`] when matching xTB/ALPB references.
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid, when the charge vector does
/// not have one finite charge per atom, when the solvent dielectric constant
/// is non-finite or below 1.0, when the probe radius is negative or
/// non-finite, or when the surface tension is not finite.
pub fn compute_alpb_solvation(
    elements: &[u8],
    positions: &[[f64; 3]],
    charges: &[f64],
    config: solvation_alpb::AlpbConfig,
) -> Result<solvation_alpb::AlpbResult, SciFormError> {
    solvation_alpb::compute_alpb_solvation(elements, positions, charges, &config)
        .map_err(SciFormError::from)
}

// ─── Clustering API ──────────────────────────────────────────────────────────

/// Cluster conformers using Butina (Taylor-Butina) algorithm based on RMSD.
pub fn butina_cluster(conformers: &[Vec<f64>], rmsd_cutoff: f64) -> clustering::ClusterResult {
    clustering::butina_cluster(conformers, rmsd_cutoff)
}

/// Compute all-pairs RMSD matrix for a set of conformers.
pub fn compute_rmsd_matrix(conformers: &[Vec<f64>]) -> Vec<Vec<f64>> {
    clustering::compute_rmsd_matrix(conformers)
}

// ─── Rings & Fingerprints API ────────────────────────────────────────────────

/// Compute the Smallest Set of Smallest Rings (SSSR).
///
/// The returned rings are lists of 0-based atom indices; no units are involved.
///
/// # Errors
///
/// Returns `Err` when the SMILES string cannot be parsed.
pub fn compute_sssr(smiles: &str) -> Result<rings::sssr::SssrResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    Ok(rings::sssr::compute_sssr(&mol))
}

/// Compute Extended-Connectivity Fingerprint (ECFP/Morgan).
pub fn compute_ecfp(
    smiles: &str,
    radius: usize,
    n_bits: usize,
) -> Result<rings::ecfp::ECFPFingerprint, SciFormError> {
    sci_form_core::compute_ecfp(smiles, radius, n_bits)
}

/// Compute ECFP fingerprints for a batch of SMILES (parallelized with rayon when enabled).
pub fn compute_ecfp_batch(
    smiles_list: &[&str],
    radius: usize,
    n_bits: usize,
) -> Result<Vec<rings::ecfp::ECFPFingerprint>, SciFormError> {
    sci_form_core::compute_ecfp_batch(smiles_list, radius, n_bits)
}

/// Compute Tanimoto similarity between two ECFP fingerprints.
///
/// The Tanimoto (Jaccard) coefficient of two bit vectors is
/// `|A ∩ B| / |A ∪ B|`; the returned similarity is dimensionless and lies in
/// `[0, 1]`, with `1.0` meaning identical fingerprints.
/// Fingerprints with different widths or radii are not comparable; use
/// [`rings::ecfp::try_compute_tanimoto`] to reject them explicitly. This
/// legacy entry point keeps the raw Jaccard value for compatibility.
pub fn compute_tanimoto(
    fp1: &rings::ecfp::ECFPFingerprint,
    fp2: &rings::ecfp::ECFPFingerprint,
) -> f64 {
    rings::ecfp::compute_tanimoto(fp1, fp2)
}

// ─── Charges configured API ─────────────────────────────────────────────────

/// Compute Gasteiger-Marsili charges with configurable parameters.
pub fn compute_charges_configured(
    smiles: &str,
    config: &charges::gasteiger::GasteigerConfig,
) -> Result<charges::gasteiger::ChargeResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let n = mol.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();
    let bonds: Vec<(usize, usize, u8)> = mol
        .graph
        .edge_indices()
        .map(|e| {
            let (a, b) = mol.graph.edge_endpoints(e).unwrap();
            let order = match mol.graph[e].order {
                graph::BondOrder::Single => 1u8,
                graph::BondOrder::Double => 2,
                graph::BondOrder::Triple => 3,
                graph::BondOrder::Aromatic => 4,
                graph::BondOrder::Unknown => 1,
                _ => 1,
            };
            (a.index(), b.index(), order)
        })
        .collect();
    let formal_charges: Vec<i8> = (0..n)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].formal_charge)
        .collect();
    let modes: Vec<charges::gasteiger::GasteigerMode> = (0..n)
        .map(
            |i| match mol.graph[petgraph::graph::NodeIndex::new(i)].hybridization {
                graph::Hybridization::SP => charges::gasteiger::GasteigerMode::Sp,
                graph::Hybridization::SP2 => charges::gasteiger::GasteigerMode::Sp2,
                graph::Hybridization::SP3 => charges::gasteiger::GasteigerMode::Sp3,
                _ => charges::gasteiger::GasteigerMode::Default,
            },
        )
        .collect();
    charges::gasteiger::gasteiger_marsili_charges_full(
        &elements,
        &bonds,
        &formal_charges,
        Some(&modes),
        config,
    )
    .map_err(SciFormError::from)
}

// ─── NMR Enhanced API ────────────────────────────────────────────────────────

/// Predict J-couplings averaged over a conformer ensemble using Boltzmann weighting.
pub fn compute_ensemble_j_couplings(
    smiles: &str,
    conformer_coords: &[Vec<f64>],
    energies_kcal: &[f64],
    temperature_k: f64,
) -> Result<Vec<nmr::JCoupling>, SciFormError> {
    if conformer_coords.is_empty() {
        return Err(SciFormError::validation(
            "at least one conformer is required",
        ));
    }
    if conformer_coords.len() != energies_kcal.len() {
        return Err(SciFormError::validation(
            "conformer_coords and energies_kcal must have the same length",
        ));
    }
    if !temperature_k.is_finite() || temperature_k <= 0.0 {
        return Err(SciFormError::validation(
            "temperature_k must be finite and > 0",
        ));
    }
    if energies_kcal.iter().any(|energy| !energy.is_finite()) {
        return Err(SciFormError::validation(
            "conformer energies must be finite",
        ));
    }
    let mol = graph::Molecule::from_smiles(smiles)?;
    let expected = mol.graph.node_count() * 3;
    for (index, coords) in conformer_coords.iter().enumerate() {
        if coords.len() != expected {
            return Err(SciFormError::validation(format!(
                "conformer {index} has {} coordinates; expected {expected} for {} atoms",
                coords.len(),
                mol.graph.node_count()
            )));
        }
        if coords.iter().any(|value| !value.is_finite()) {
            return Err(SciFormError::validation(format!(
                "conformer {index} contains non-finite coordinates"
            )));
        }
    }
    let positions: Vec<Vec<[f64; 3]>> = conformer_coords
        .iter()
        .map(|c| c.chunks(3).map(|p| [p[0], p[1], p[2]]).collect())
        .collect();
    Ok(nmr::coupling::ensemble_averaged_j_couplings(
        &mol,
        &positions,
        energies_kcal,
        temperature_k,
    ))
}

// ─── IR Enhanced API ─────────────────────────────────────────────────────────

/// Compute IR spectrum with configurable broadening type.
///
/// # Errors
///
/// Returns `Err` when the line shape is not one of `gaussian` or
/// `lorentzian`. It used to fall back to the Lorentzian shape, so a typo
/// such as `gauassian` silently changed the spectrum.
pub fn compute_ir_spectrum_broadened(
    analysis: &ir::VibrationalAnalysis,
    gamma: f64,
    wn_min: f64,
    wn_max: f64,
    n_points: usize,
    broadening: &str,
) -> Result<ir::IrSpectrum, SciFormError> {
    let bt: ir::BroadeningType = broadening.parse()?;
    ir::validate_ir_spectrum_params(gamma, wn_min, wn_max, n_points).map_err(SciFormError::from)?;
    Ok(ir::vibrations::compute_ir_spectrum_with_broadening(
        analysis, gamma, wn_min, wn_max, n_points, bt,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cisplatin_style_support_metadata() {
        let smiles = "[Pt](Cl)(Cl)([NH3])[NH3]";
        let mol = parse(smiles).expect("Cisplatin-style example should parse");
        let elements: Vec<u8> = (0..mol.graph.node_count())
            .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
            .collect();

        let caps = system_capabilities(&elements);
        assert!(caps.eht.available);
        assert!(matches!(
            caps.eht.confidence,
            eht::SupportLevel::Experimental
        ));
    }

    #[test]
    fn deprecated_get_aliases_match_their_canonical_functions() {
        let elements = [6u8, 1, 1, 1, 1, 26, 17, 17, 17];
        #[allow(deprecated)]
        {
            assert_eq!(
                serde_json::to_value(get_eht_support(&elements)).unwrap(),
                serde_json::to_value(eht_support(&elements)).unwrap()
            );
            assert_eq!(
                serde_json::to_value(get_system_capabilities(&elements)).unwrap(),
                serde_json::to_value(system_capabilities(&elements)).unwrap()
            );
            assert_eq!(
                serde_json::to_value(get_system_method_plan(&elements)).unwrap(),
                serde_json::to_value(system_method_plan(&elements)).unwrap()
            );
        }
        for elements in [vec![], vec![0], vec![119]] {
            #[allow(deprecated)]
            {
                assert_eq!(
                    serde_json::to_value(get_eht_support(&elements)).unwrap(),
                    serde_json::to_value(eht_support(&elements)).unwrap()
                );
                assert_eq!(
                    serde_json::to_value(get_system_capabilities(&elements)).unwrap(),
                    serde_json::to_value(system_capabilities(&elements)).unwrap()
                );
                assert_eq!(
                    serde_json::to_value(get_system_method_plan(&elements)).unwrap(),
                    serde_json::to_value(system_method_plan(&elements)).unwrap()
                );
            }
        }
    }

    #[test]
    fn test_pt_system_routes_to_uff_when_experimental_disabled() {
        let smiles = "[Pt](Cl)(Cl)([NH3])[NH3]";
        let mol = parse(smiles).expect("Pt example should parse");
        let n = mol.graph.node_count();
        let elements: Vec<u8> = (0..n)
            .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
            .collect();
        let positions = vec![[0.0, 0.0, 0.0]; n];

        let result = compute_eht_or_uff_fallback(smiles, &elements, &positions, false)
            .expect("Fallback workflow should return a result");

        assert!(matches!(
            result,
            ElectronicWorkflowResult::UffFallback { .. }
        ));
    }

    #[test]
    fn test_method_plan_prefers_supported_workflows_for_organic_systems() {
        let plan = system_method_plan(&[6, 1, 1, 1, 1]);

        assert_eq!(plan.geometry.recommended, Some(ScientificMethod::Embed));
        assert_eq!(
            plan.force_field_energy.recommended,
            Some(ScientificMethod::Uff)
        );
        assert_eq!(plan.orbitals.recommended, Some(ScientificMethod::Eht));
        assert_eq!(plan.population.recommended, Some(ScientificMethod::Eht));
        assert_eq!(plan.orbital_grid.recommended, Some(ScientificMethod::Eht));
        assert!(plan.orbitals.methods[0].confidence_score > 0.9);
    }

    #[test]
    fn test_method_plan_marks_metal_orbital_workflow_experimental() {
        let plan = system_method_plan(&[78, 17, 17, 7, 7]);

        assert_eq!(plan.orbitals.recommended, Some(ScientificMethod::Eht));
        assert_eq!(
            plan.force_field_energy.recommended,
            Some(ScientificMethod::Uff)
        );
        assert!(matches!(
            plan.orbitals.methods[0].confidence,
            eht::SupportLevel::Experimental
        ));
        assert!(plan.orbitals.methods[0].confidence_score < 0.9);
        assert!(!plan.orbitals.methods[0].warnings.is_empty());
    }

    #[test]
    fn test_method_plan_reports_unavailable_workflows_for_unsupported_elements() {
        let plan = system_method_plan(&[104]);

        assert_eq!(plan.force_field_energy.recommended, None);
        assert_eq!(plan.orbitals.recommended, None);
        assert_eq!(plan.population.recommended, None);
        assert_eq!(plan.orbital_grid.recommended, None);
        assert!(!plan.orbitals.methods[0].limitations.is_empty());
    }

    #[test]
    fn test_compare_methods_supported_system_returns_success_rows() {
        let result = compare_methods("CC", &[6, 6], &[[0.0, 0.0, 0.0], [1.54, 0.0, 0.0]], true);
        assert_eq!(result.comparisons.len(), 2);
        assert!(result
            .comparisons
            .iter()
            .any(|entry| matches!(entry.method, ScientificMethod::Uff) && entry.available));
        assert!(result.comparisons.iter().any(|entry| matches!(
            entry.method,
            ScientificMethod::Eht
        ) && matches!(
            entry.status,
            MethodComparisonStatus::Success
        )));
    }

    #[test]
    fn test_compare_methods_blocks_experimental_eht_when_disabled() {
        let result = compare_methods("[O]", &[78], &[[0.0, 0.0, 0.0]], false);
        let eht_row = result
            .comparisons
            .iter()
            .find(|entry| matches!(entry.method, ScientificMethod::Eht))
            .expect("EHT row must exist");
        assert!(matches!(
            eht_row.status,
            MethodComparisonStatus::Unavailable
        ));
    }

    #[test]
    fn test_compare_methods_reports_unavailable_for_unsupported_elements() {
        let result = compare_methods("[O]", &[104], &[[0.0, 0.0, 0.0]], true);
        assert!(result
            .comparisons
            .iter()
            .all(|entry| matches!(entry.status, MethodComparisonStatus::Unavailable)));
    }

    #[test]
    fn test_compute_fukui_descriptors_returns_atomwise_output() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = compute_fukui_descriptors(&elements, &positions).unwrap();
        assert_eq!(result.num_atoms, 3);
        assert_eq!(result.condensed.len(), 3);
    }

    #[test]
    fn test_compute_uv_vis_spectrum_returns_requested_grid_size() {
        let elements = [6u8, 6, 1, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [1.34, 0.0, 0.0],
            [-0.6, 0.92, 0.0],
            [-0.6, -0.92, 0.0],
            [1.94, 0.92, 0.0],
            [1.94, -0.92, 0.0],
        ];
        let spectrum = compute_uv_vis_spectrum(&elements, &positions, 0.2, 0.5, 8.0, 256).unwrap();
        assert_eq!(spectrum.energies_ev.len(), 256);
        assert_eq!(spectrum.intensities.len(), 256);
    }

    #[test]
    fn test_analyze_graph_features_reports_benzene_aromaticity() {
        let analysis = analyze_graph_features("c1ccccc1").unwrap();
        assert_eq!(analysis.aromaticity.aromatic_atoms.len(), 12);
        assert_eq!(
            analysis
                .aromaticity
                .aromatic_atoms
                .iter()
                .filter(|v| **v)
                .count(),
            6
        );
        assert_eq!(analysis.aromaticity.aromatic_bonds.len(), 6);
    }

    #[test]
    fn test_analyze_stereo_validates_the_coordinate_slice() {
        let smiles = "C[C@H](F)Cl";
        let conf = embed(smiles, 42);
        assert!(conf.error.is_none());
        let result = analyze_stereo(smiles, &conf.coords).unwrap();
        assert_eq!(result.n_stereocenters, 1);
        assert_eq!(result.stereocenters[0].configuration.as_deref(), Some("R"));

        let mirror = "C[C@@H](F)Cl";
        let other = analyze_stereo(mirror, &embed(mirror, 42).coords).unwrap();
        assert_eq!(other.stereocenters[0].configuration.as_deref(), Some("S"));

        let topology = analyze_stereo(smiles, &[]).unwrap();
        assert_eq!(topology.stereocenters[0].configuration, None);

        assert!(analyze_stereo(smiles, &conf.coords[..conf.coords.len() - 1]).is_err());
        let mut extra = conf.coords.clone();
        extra.push(0.0);
        assert!(analyze_stereo(smiles, &extra).is_err());
        let mut broken = conf.coords.clone();
        broken[0] = f64::NAN;
        assert!(analyze_stereo(smiles, &broken).is_err());
        assert!(analyze_stereo("", &[]).is_err());
    }

    #[test]
    fn test_analyze_graph_features_uses_cip_substituent_trees() {
        let duplicate = analyze_graph_features("C(F)(Cl)(Cl)Br").unwrap();
        assert!(
            duplicate
                .stereocenters
                .inferred_tetrahedral_centers
                .is_empty(),
            "two identical Cl substituents are not a stereocentre"
        );

        let distinct = analyze_graph_features("C(F)(Cl)(Br)I").unwrap();
        assert_eq!(distinct.stereocenters.inferred_tetrahedral_centers, vec![0]);

        let tagged = analyze_graph_features("C[C@H](O)F").unwrap();
        assert_eq!(tagged.stereocenters.tagged_tetrahedral_centers, vec![1]);
        assert_eq!(tagged.stereocenters.inferred_tetrahedral_centers, vec![1]);

        assert!(analyze_graph_features("").is_err());
    }

    #[test]
    fn test_compute_empirical_pka_finds_acidic_site_for_acetic_acid() {
        let result = compute_empirical_pka("CC(=O)O").unwrap();
        assert!(!result.acidic_sites.is_empty());
        assert!(compute_empirical_pka("   ").is_err());
    }

    #[test]
    fn test_compute_uff_energy_with_aromatic_heuristics_applies_correction() {
        let conf = embed("c1ccccc1", 42);
        assert!(conf.error.is_none());

        let result = compute_uff_energy_with_aromatic_heuristics("c1ccccc1", &conf.coords).unwrap();
        assert!(result.aromatic_bond_count >= 6);
        assert!(result.corrected_energy_kcal_mol <= result.raw_energy_kcal_mol);

        let mut bad = conf.coords.clone();
        bad[0] = f64::NAN;
        assert!(compute_uff_energy_with_aromatic_heuristics("c1ccccc1", &bad).is_err());
        assert!(compute_uff_energy("c1ccccc1", &bad).is_err());
        assert!(compute_uff_energy_breakdown("c1ccccc1", &bad).is_err());
        assert!(compute_uff_energy_with_aromatic_heuristics("", &[]).is_err());
        assert!(compute_uff_energy("", &[] as &[f64]).is_err());
        assert!(compute_uff_energy_breakdown("", &[]).is_err());
    }

    #[test]
    fn test_uff_energy_breakdown_sums_to_total() {
        let conf = embed("CCO", 42);
        assert!(conf.error.is_none());
        let breakdown = compute_uff_energy_breakdown("CCO", &conf.coords).unwrap();
        let total = compute_uff_energy("CCO", &conf.coords).unwrap();
        let sum: f64 = breakdown.iter().map(|(_, e)| e).sum();
        assert!(
            (sum - total).abs() < 1e-9,
            "breakdown {sum} vs total {total}: {breakdown:?}"
        );
        let kinds: Vec<&str> = breakdown.iter().map(|(k, _)| k.as_str()).collect();
        for expected in ["bond", "angle", "torsion", "vdw"] {
            assert!(kinds.contains(&expected), "missing {expected}: {kinds:?}");
        }
    }

    #[test]
    fn test_mmff94_energy_breakdown_sums_to_total() {
        let conf = embed("CCO", 42);
        assert!(conf.error.is_none());
        let breakdown = compute_mmff94_energy_breakdown("CCO", &conf.coords).unwrap();
        let total = compute_mmff94_energy("CCO", &conf.coords).unwrap();
        let sum: f64 = breakdown.iter().map(|(_, e)| e).sum();
        assert!(
            (sum - total).abs() < 1e-9,
            "breakdown {sum} vs total {total}: {breakdown:?}"
        );
        assert!(!breakdown.is_empty());
        assert!(
            (total - 2.3253890756250906).abs() < 1e-9,
            "unexpected MMFF94 total: {total}"
        );

        let mut bad = conf.coords.clone();
        bad[0] = f64::NAN;
        assert!(compute_mmff94_energy("CCO", &bad).is_err());
        assert!(compute_mmff94_energy_breakdown("CCO", &bad).is_err());
        assert!(compute_mmff94_energy("", &[] as &[f64]).is_err());
        assert!(compute_mmff94_energy_breakdown("", &[]).is_err());
    }

    #[test]
    fn test_compute_topology_checked_contract() {
        let elements = [78u8, 17, 17, 7, 7, 1, 1, 1, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [2.32, 0.0, 0.0],
            [-2.32, 0.0, 0.0],
            [0.0, 2.05, 0.0],
            [0.0, -2.05, 0.0],
            [0.90, 2.65, 0.0],
            [-0.90, 2.65, 0.0],
            [0.00, 2.05, 0.95],
            [0.90, -2.65, 0.0],
            [-0.90, -2.65, 0.0],
            [0.00, -2.05, -0.95],
        ];
        let result = compute_topology_checked(&elements, &positions).unwrap();
        assert_eq!(result.metal_centers.len(), 1);
        assert_eq!(result.metal_centers[0].element, 78);
        assert_eq!(result.metal_centers[0].coordination_number, 4);
        assert_eq!(
            result.metal_centers[0].geometry,
            topology::CoordinationGeometryGuess::SquarePlanar
        );

        assert!(compute_topology_checked(&[78], &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]).is_err());
        assert!(compute_topology_checked(&[78], &[[f64::NAN, 0.0, 0.0]]).is_err());
        assert!(compute_topology_checked(&[], &[]).is_err());
        assert!(compute_topology_checked(&[0], &[[0.0, 0.0, 0.0]]).is_err());
        assert!(compute_topology_checked(&[119], &[[0.0, 0.0, 0.0]]).is_err());
    }

    #[test]
    fn test_compute_ecfp_batch_contract() {
        let fps = compute_ecfp_batch(&["CCO", "c1ccccc1"], 2, 1024).unwrap();
        assert_eq!(fps.len(), 2);
        assert_eq!(fps[0].n_bits, 1024);
        assert_eq!(fps[1].n_bits, 1024);
        let single = compute_ecfp("CCO", 2, 1024).unwrap();
        assert_eq!(fps[0].on_bits, single.on_bits);
        assert_eq!(fps[0].raw_features, single.raw_features);
        let again = compute_ecfp_batch(&["CCO", "c1ccccc1"], 2, 1024).unwrap();
        assert_eq!(fps[0].on_bits, again[0].on_bits);
        assert_eq!(fps[1].on_bits, again[1].on_bits);
        assert_eq!(fps[0].raw_features, again[0].raw_features);

        let empty = compute_ecfp_batch(&[], 2, 1024).unwrap();
        assert!(empty.is_empty());
        assert!(compute_ecfp_batch(&["CCO"], 2, 0).is_err());
        assert!(compute_ecfp_batch(&["CCO"], 2, 63).is_err());
        assert_eq!(compute_ecfp_batch(&["CCO"], 2, 64).unwrap()[0].n_bits, 64);
        assert!(compute_ecfp_batch(&["not_a_smiles"], 2, 1024).is_err());
    }

    #[test]
    fn test_compute_bond_orders_contract_and_limits() {
        let h2 = compute_bond_orders(&[1, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]]).unwrap();
        assert_eq!(h2.num_atoms, 2);
        assert_eq!(h2.bonds.len(), 1);
        let bond = &h2.bonds[0];
        eprintln!(
            "H2: d={:.6} A, Wiberg={:.6}, Mayer={:.6}",
            bond.distance, bond.wiberg, bond.mayer
        );
        assert!((bond.distance - 0.74).abs() < 1e-12);
        assert!(bond.wiberg > 0.5 && bond.mayer > 0.5);
        assert_eq!(h2.wiberg_valence.len(), 2);
        assert!((h2.wiberg_valence[0] - bond.wiberg).abs() < 1e-12);
        assert!((h2.wiberg_valence[1] - bond.wiberg).abs() < 1e-12);

        let single = compute_bond_orders(&[8], &[[0.0, 0.0, 0.0]]).unwrap();
        assert!(single.bonds.is_empty());
        assert_eq!(single.wiberg_valence, vec![0.0]);

        assert!(compute_bond_orders(&[1, 1], &[[0.0, 0.0, 0.0]]).is_err());
        assert!(compute_bond_orders(&[1], &[[f64::NAN, 0.0, 0.0]]).is_err());
        assert!(compute_bond_orders(&[0], &[[0.0, 0.0, 0.0]]).is_err());
        assert!(compute_bond_orders(&[119], &[[0.0, 0.0, 0.0]]).is_err());
    }

    #[cfg(feature = "experimental-ani")]
    fn toy_ani_model() -> ani::AniModel {
        ani::AniModel::from_path(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/ani_toy.safetensors"
        )))
        .unwrap()
    }

    #[cfg(feature = "experimental-ani")]
    #[test]
    fn test_compute_ani_validates_the_contract() {
        let model = toy_ani_model();
        assert!(!model.verified());
        let water = [
            [0.0, 0.0, 0.117],
            [0.0, 0.757, -0.469],
            [0.0, -0.757, -0.469],
        ];
        let result = compute_ani(&[8, 1, 1], &water, &model).unwrap();
        assert!(result.energy.is_finite());
        assert_eq!(result.forces.len(), 3);
        let sum: f64 = result.atomic_energies.iter().sum();
        assert!((result.energy - sum).abs() < 1e-9 * result.energy.abs().max(1.0));
        assert!(!result.verified);
        assert!(result.model.contains("not an official"));
        assert!(compute_ani(&[2], &[[0.0, 0.0, 0.0]], &model).is_err());
        assert!(compute_ani(&[26, 8], &[[0.0; 3], [2.0, 0.0, 0.0]], &model).is_err());
        assert!(compute_ani(&[8, 1], &water, &model)
            .unwrap_err()
            .is_geometry());
    }

    #[test]
    fn test_search_conformers_with_uff_returns_ranked_unique_ensemble() {
        let result = search_conformers_with_uff("CCCC", 10, 42, 0.2).unwrap();
        assert!(result.generated >= 1);
        assert!(result.unique >= 1);
        assert_eq!(result.unique, result.conformers.len());
        assert_eq!(result.unique, result.clusters.len());
        assert!(result.rotatable_bonds >= 1);

        let mut total_members = 0usize;
        for (i, cluster) in result.clusters.iter().enumerate() {
            assert_eq!(cluster.cluster_id, i);
            assert!(cluster.size >= 1);
            total_members += cluster.size;
            assert_eq!(result.conformers[i].cluster_id, Some(i));
            assert_eq!(result.conformers[i].seed, cluster.representative_seed);
        }
        assert_eq!(total_members, result.generated);

        for i in 1..result.conformers.len() {
            assert!(
                result.conformers[i - 1].energy_kcal_mol <= result.conformers[i].energy_kcal_mol
            );
        }
    }

    #[test]
    fn test_search_conformers_with_uff_rejects_invalid_controls() {
        for threshold in [0.0, -0.1, f64::NAN, f64::INFINITY] {
            assert!(
                search_conformers_with_uff("CCCC", 2, 42, threshold).is_err(),
                "threshold={threshold}"
            );
        }
        assert!(search_conformers_with_uff("CCCC", 0, 42, 0.5).is_err());
        assert!(search_conformers_with_uff("not_a_smiles", 2, 42, 0.5).is_err());
    }

    #[test]
    fn test_search_conformers_with_uff_large_rmsd_threshold_collapses_duplicates() {
        let result = search_conformers_with_uff("CCCC", 8, 123, 10.0).unwrap();
        assert_eq!(result.unique, 1);
        assert_eq!(result.clusters.len(), 1);
        assert_eq!(result.clusters[0].size, result.generated);
    }

    #[test]
    fn test_compute_md_trajectory_velocity_verlet_runs() {
        let conf = embed("CC", 42);
        assert!(conf.error.is_none());

        let trj = compute_md_trajectory("CC", &conf.coords, 10, 0.25, 7).unwrap();
        assert_eq!(trj.frames.len(), 11);
        assert!(trj
            .frames
            .iter()
            .all(|f| f.coords.iter().all(|v| v.is_finite())));
    }

    #[test]
    fn test_compute_md_trajectory_nvt_runs() {
        let conf = embed("CCO", 42);
        assert!(conf.error.is_none());

        let trj =
            compute_md_trajectory_nvt("CCO", &conf.coords, 12, 0.25, 17, 300.0, 10.0).unwrap();
        assert_eq!(trj.frames.len(), 13);
        assert!(trj.frames.iter().all(|f| f.temperature_k.is_finite()));
    }

    #[test]
    fn test_uv_vis_spectrum_validates_parameters_and_grid() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239987, 0.927297, 0.0],
        ];
        let ok = compute_uv_vis_spectrum(&elements, &positions, 0.25, 0.5, 8.0, 600).unwrap();
        assert_eq!(ok.energies_ev.len(), 600);
        assert_eq!(ok.intensities.len(), 600);
        assert!((ok.energies_ev[0] - 0.5).abs() < 1e-12);
        assert!((ok.energies_ev[599] - 8.0).abs() < 1e-12);
        assert!((ok.sigma - 0.25).abs() < 1e-15);
        assert!(ok.intensities.iter().all(|value| value.is_finite()));
        assert!(!ok.peaks.is_empty() && ok.peaks.len() <= 24);

        for (sigma, e_min, e_max, n_points) in [
            (0.0, 0.5, 8.0, 600),
            (-0.25, 0.5, 8.0, 600),
            (f64::NAN, 0.5, 8.0, 600),
            (0.25, 2.0, 1.0, 600),
            (0.25, f64::NAN, 8.0, 600),
            (0.25, 0.5, f64::NAN, 600),
            (0.25, 0.5, 8.0, 1),
        ] {
            assert!(
                compute_uv_vis_spectrum(&elements, &positions, sigma, e_min, e_max, n_points)
                    .is_err(),
                "sigma={sigma}, window={e_min}..{e_max}, n_points={n_points}"
            );
        }
    }

    #[test]
    fn test_kpm_dos_checked_validates_and_returns_a_finite_spectrum() {
        let h = nalgebra::DMatrix::from_row_slice(2, 2, &[-1.0, -0.2, -0.2, -0.6]);
        let config = kpm::KpmConfig {
            order: 50,
            n_vectors: 0,
            seed: 42,
            temperature: 0.0,
        };
        let result = kpm::compute_kpm_dos_checked(&h, &config, -3.0, 1.0, 100).unwrap();
        assert_eq!(result.energies.len(), 100);
        assert_eq!(result.total_dos.len(), 100);
        assert!(result.total_dos.iter().all(|v| v.is_finite()));
        assert!(result.total_dos.iter().sum::<f64>() > 0.0);

        for (order, n_points, lo, hi, temperature) in [
            (0, 100, -3.0, 1.0, 0.0),
            (50, 1, -3.0, 1.0, 0.0),
            (50, 100, 1.0, -3.0, 0.0),
            (50, 100, -3.0, f64::NAN, 0.0),
            (50, 100, -3.0, 1.0, -1.0),
            (50, 100, -3.0, 1.0, f64::NAN),
        ] {
            let config = kpm::KpmConfig {
                order,
                n_vectors: 0,
                seed: 42,
                temperature,
            };
            assert!(
                kpm::compute_kpm_dos_checked(&h, &config, lo, hi, n_points).is_err(),
                "order={order}, n_points={n_points}, lo={lo}, hi={hi}, T={temperature}"
            );
        }
        let bad_h = nalgebra::DMatrix::from_row_slice(2, 2, &[f64::NAN, 0.0, 0.0, 0.0]);
        assert!(kpm::compute_kpm_dos_checked(&bad_h, &config, -3.0, 1.0, 100).is_err());
    }

    #[test]
    fn test_reaction_atom_mapping_uses_labelled_graph_isomorphism() {
        let r = embed("CCO", 42);
        let p = embed("OCC", 42);
        let r_mol = graph::Molecule::from_smiles_all("CCO").unwrap();
        let p_mol = graph::Molecule::from_smiles_all("OCC").unwrap();
        let mapping = dynamics::map_atoms_isomorphic(&r_mol, &p_mol, &r.coords, &p.coords).unwrap();
        let mut seen = vec![false; mapping.len()];
        for (i, &j) in mapping.iter().enumerate() {
            assert_eq!(r.elements[i], p.elements[j]);
            assert!(!seen[j], "mapping is not a permutation: {mapping:?}");
            seen[j] = true;
        }
        assert!(seen.iter().all(|&used| used));
        let oxygen = r.elements.iter().position(|&z| z == 8).unwrap();
        assert_eq!(p.elements[mapping[oxygen]], 8);

        let keto = embed("CC=O", 42);
        let enol = embed("C=C-O", 42);
        let keto_mol = graph::Molecule::from_smiles_all("CC=O").unwrap();
        let enol_mol = graph::Molecule::from_smiles_all("C=C-O").unwrap();
        let error =
            dynamics::map_atoms_isomorphic(&keto_mol, &enol_mol, &keto.coords, &enol.coords)
                .expect_err("keto/enol changes connectivity and must not be treated as isomorphic");
        assert!(error.contains("not isomorphic"), "{error}");
    }

    #[test]
    fn test_reaction_dynamics_contract_and_limits() {
        let config = dynamics::ReactionDynamicsConfig {
            n_neb_images: 4,
            neb_iterations: 2,
            n_approach_frames: 2,
            n_departure_frames: 2,
            ..dynamics::ReactionDynamicsConfig::default()
        };
        let result = compute_reaction_dynamics(&["CC"], &["CC"], "uff", &config).unwrap();
        assert_eq!(result.n_atoms, 8);
        assert_eq!(result.elements, vec![6, 6, 1, 1, 1, 1, 1, 1]);
        assert_eq!(result.frames.len(), 8);
        assert_eq!(result.frames[0].phase, "approach");
        assert!(result.frames.iter().any(|f| f.phase == "reaction"));
        assert_eq!(result.frames.last().unwrap().phase, "departure");
        assert!(result.frames.iter().all(|f| f.energy_kcal_mol.is_finite()));
        assert!(result.ts_frame_index < result.frames.len());
        assert!(result.activation_energy_kcal_mol.is_finite());
        assert!(result.reaction_energy_kcal_mol.is_finite());

        let reordered = compute_reaction_dynamics(&["CCO"], &["OCC"], "uff", &config).unwrap();
        assert!(
            reordered.activation_energy_kcal_mol.abs() < 5.0,
            "CCO/OCC atom-order change must not create a spurious barrier: {}",
            reordered.activation_energy_kcal_mol
        );
        assert!(reordered
            .frames
            .iter()
            .all(|f| f.energy_kcal_mol.is_finite()));
        let tautomer = compute_reaction_dynamics(&["CC=O"], &["C=C-O"], "uff", &config)
            .expect_err("keto/enol changes bonding topology and must be rejected");
        assert!(tautomer.contains("not isomorphic"), "{tautomer}");

        let multi = compute_reaction_dynamics(&["CC", "O"], &["CCO"], "uff", &config)
            .unwrap_err()
            .to_string();
        assert!(multi.contains("one molecule per side"), "{multi}");
        for far in [0.0, -1.0, f64::NAN] {
            let bad = dynamics::ReactionDynamicsConfig {
                far_distance: far,
                ..config.clone()
            };
            assert!(compute_reaction_dynamics(&["CC"], &["CC"], "uff", &bad).is_err());
        }
        for reactive in [0.0, -1.0, f64::NAN] {
            let bad = dynamics::ReactionDynamicsConfig {
                reactive_distance: reactive,
                ..config.clone()
            };
            assert!(compute_reaction_dynamics(&["CC"], &["CC"], "uff", &bad).is_err());
        }
        assert!(compute_reaction_dynamics(&["CC"], &["CC"], "foo", &config).is_err());
    }

    #[test]
    fn test_multi_backend_md_validates_elements_and_controls() {
        let conf = embed("CC", 42);
        assert!(conf.error.is_none());
        let trajectory = dynamics::simulate_velocity_verlet(
            "CC",
            &conf.coords,
            &conf.elements,
            5,
            0.25,
            7,
            Some((300.0, 100.0)),
            dynamics::MdBackend::Uff,
        )
        .unwrap();
        assert_eq!(trajectory.frames.len(), 6);
        assert!(trajectory.energy_drift_percent.is_none());
        assert!(trajectory
            .frames
            .iter()
            .all(|f| f.temperature_k.is_finite()));

        for (elements, dt, thermostat) in [
            (&[6u8][..], 0.25, None),
            (&conf.elements[..], 0.0, None),
            (&conf.elements[..], f64::NAN, None),
            (&conf.elements[..], 0.25, Some((0.0, 100.0))),
            (&conf.elements[..], 0.25, Some((300.0, 0.0))),
        ] {
            assert!(
                dynamics::simulate_velocity_verlet(
                    "CC",
                    &conf.coords,
                    elements,
                    5,
                    dt,
                    7,
                    thermostat,
                    dynamics::MdBackend::Uff,
                )
                .is_err(),
                "elements={elements:?}, dt={dt}, thermostat={thermostat:?}"
            );
        }

        let mut bad = conf.coords.clone();
        bad[1] = f64::NAN;
        assert!(dynamics::simulate_velocity_verlet(
            "CC",
            &bad,
            &conf.elements,
            5,
            0.25,
            7,
            None,
            dynamics::MdBackend::Uff,
        )
        .is_err());
    }

    #[test]
    fn test_md_trajectory_frame_times_and_nvt_thermostat() {
        let conf = embed("CC", 42);
        assert!(conf.error.is_none());
        let trj = compute_md_trajectory("CC", &conf.coords, 100, 0.25, 7).unwrap();
        assert_eq!(trj.frames.len(), 101);
        assert_eq!(trj.frames.last().unwrap().step, 100);
        assert!((trj.frames.last().unwrap().time_fs - 25.0).abs() < 1e-12);
        let drift = trj.energy_drift_percent.unwrap();
        assert!(drift.is_finite(), "energy drift = {drift}");

        let conf = embed("CCO", 42);
        assert!(conf.error.is_none());
        let nvt =
            compute_md_trajectory_nvt("CCO", &conf.coords, 500, 0.25, 17, 300.0, 10.0).unwrap();
        assert_eq!(nvt.frames.len(), 501);
        assert!(nvt.energy_drift_percent.is_none());
        let tail: Vec<f64> = nvt.frames[450..]
            .iter()
            .map(|frame| frame.temperature_k)
            .collect();
        let mean = tail.iter().sum::<f64>() / tail.len() as f64;
        eprintln!("NVT tail temperature = {mean:.2} K");
        assert!(
            (240.0..=360.0).contains(&mean),
            "NVT thermostat settled at {mean} K"
        );
    }

    #[test]
    fn test_md_trajectory_rejects_invalid_controls() {
        let conf = embed("CC", 42);
        assert!(conf.error.is_none());
        for dt in [0.0, -0.5, f64::NAN, f64::INFINITY] {
            assert!(
                compute_md_trajectory("CC", &conf.coords, 5, dt, 7).is_err(),
                "dt={dt}"
            );
        }
        assert!(compute_md_trajectory("CC", &conf.coords, 0, 0.25, 7).is_err());
        let mut bad = conf.coords.clone();
        bad[0] = f64::NAN;
        assert!(compute_md_trajectory("CC", &bad, 5, 0.25, 7).is_err());
        for (temp, tau) in [
            (0.0, 10.0),
            (-300.0, 10.0),
            (f64::NAN, 10.0),
            (300.0, 0.0),
            (300.0, -10.0),
            (300.0, f64::NAN),
        ] {
            assert!(
                compute_md_trajectory_nvt("CC", &conf.coords, 5, 0.25, 7, temp, tau).is_err(),
                "temp={temp}, tau={tau}"
            );
        }
    }

    #[test]
    fn test_embed_uses_full_64_bit_seed() {
        let low = embed("CCO", 42);
        assert!(low.error.is_none());
        let high = embed("CCO", (1u64 << 40) + 42);
        assert!(high.error.is_none());
        assert_ne!(
            low.coords, high.coords,
            "seeds differing only above 32 bits must not alias"
        );
        let high_again = embed("CCO", (1u64 << 40) + 42);
        assert_eq!(high.coords, high_again.coords, "seed must be deterministic");
    }

    #[test]
    fn test_compute_simplified_neb_path_runs() {
        let c1 = embed("CC", 42);
        let c2 = embed("CC", 43);
        assert!(c1.error.is_none());
        assert!(c2.error.is_none());

        let path =
            compute_simplified_neb_path("CC", &c1.coords, &c2.coords, 6, 20, 0.01, 1e-5).unwrap();
        assert_eq!(path.images.len(), 6);
        assert!(path
            .images
            .iter()
            .all(|img| img.potential_energy_kcal_mol.is_finite()));
    }

    #[test]
    fn test_compute_hf3c_water() {
        let conf = embed("O", 42);
        assert!(conf.error.is_none());
        let pos: Vec<[f64; 3]> = conf.coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();

        let result = compute_hf3c(&conf.elements, &pos, &hf::HfConfig::default());
        assert!(result.is_ok(), "HF-3c should succeed for water");
        let r = result.unwrap();
        assert!(r.energy.is_finite());
        assert!(!r.orbital_energies.is_empty());
    }

    #[test]
    fn test_compute_hf3c_rejects_invalid_elements_and_config() {
        let origin = [[0.0, 0.0, 0.0]];
        let zero = compute_hf3c(&[0], &origin, &hf::HfConfig::default()).unwrap_err();
        assert!(zero.is_validation(), "{zero}");
        let above = compute_hf3c(&[119], &origin, &hf::HfConfig::default()).unwrap_err();
        assert!(above.is_validation(), "{above}");
        let helium = compute_hf3c(&[2], &origin, &hf::HfConfig::default()).unwrap_err();
        assert!(helium.is_unsupported(), "{helium}");

        let error = compute_hf3c(
            &[1, 1],
            &[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]],
            &hf::HfConfig {
                max_scf_iter: 0,
                ..hf::HfConfig::default()
            },
        )
        .unwrap_err();
        assert!(error.is_validation(), "{error}");
        assert!(error.message().contains("max_scf_iter"), "{error}");
    }

    #[test]
    fn test_create_unit_cell_checked_and_unchecked_contract() {
        let cell = create_unit_cell_checked(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        assert!((cell.volume() - 125.0).abs() < 1e-12);
        assert!((cell.lattice[0][0] - 5.0).abs() < 1e-12);
        assert!((cell.lattice[1][1] - 5.0).abs() < 1e-12);
        assert!((cell.lattice[2][2] - 5.0).abs() < 1e-12);

        for (a, b, c, alpha, beta, gamma) in [
            (0.0, 5.0, 5.0, 90.0, 90.0, 90.0),
            (-5.0, 5.0, 5.0, 90.0, 90.0, 90.0),
            (f64::NAN, 5.0, 5.0, 90.0, 90.0, 90.0),
            (5.0, 5.0, 5.0, 0.0, 90.0, 90.0),
            (5.0, 5.0, 5.0, 180.0, 90.0, 90.0),
            (5.0, 5.0, 5.0, 179.0, 179.0, 179.0),
        ] {
            let error = create_unit_cell_checked(a, b, c, alpha, beta, gamma)
                .expect_err("invalid cell parameters must be rejected");
            assert!(error.is_validation(), "{error}");
        }

        // The historical unchecked constructor keeps its documented
        // precondition: it returns a degenerate cell instead of an error.
        let degenerate = create_unit_cell(0.0, 5.0, 5.0, 90.0, 90.0, 90.0);
        assert!(!degenerate.volume().is_finite() || degenerate.volume() == 0.0);
    }

    #[test]
    fn test_write_cif_checked_and_unchecked_contract() {
        let parameters = materials::CellParameters {
            a: 5.0,
            b: 5.0,
            c: 5.0,
            alpha: 90.0,
            beta: 90.0,
            gamma: 90.0,
        };
        let structure = materials::CifStructure {
            data_block: "test".to_string(),
            cell: materials::UnitCell::from_parameters(&parameters),
            cell_params: parameters,
            space_group_hm: Some("P 1".to_string()),
            space_group_number: Some(1),
            atom_sites: vec![materials::CifAtomSite {
                label: "Na1".to_string(),
                type_symbol: "Na".to_string(),
                atomic_number: 11,
                frac_x: 0.0,
                frac_y: 0.0,
                frac_z: 0.0,
                occupancy: 1.0,
            }],
        };
        let text = write_cif_checked(&structure).unwrap();
        assert!(text.contains("data_test"));
        assert!(text.contains("Na1"));
        let roundtrip = parse_cif(&text).unwrap();
        assert_eq!(roundtrip.data_block, "test");
        assert_eq!(roundtrip.atom_sites.len(), 1);
        assert_eq!(roundtrip.atom_sites[0].type_symbol, "Na");

        let mut empty = structure.clone();
        empty.atom_sites.clear();
        assert!(write_cif_checked(&empty).unwrap_err().is_validation());
        let mut empty_label = structure.clone();
        empty_label.atom_sites[0].label.clear();
        assert!(write_cif_checked(&empty_label).unwrap_err().is_validation());
        let mut duplicate = structure.clone();
        duplicate.atom_sites.push(structure.atom_sites[0].clone());
        assert!(write_cif_checked(&duplicate).unwrap_err().is_validation());
        let mut bad_symbol = structure.clone();
        bad_symbol.atom_sites[0].type_symbol = "Cl".to_string();
        assert!(write_cif_checked(&bad_symbol).unwrap_err().is_validation());
        let mut bad_block = structure.clone();
        bad_block.data_block.clear();
        assert!(write_cif_checked(&bad_block).unwrap_err().is_validation());
        let mut bad_occupancy = structure.clone();
        bad_occupancy.atom_sites[0].occupancy = 0.0;
        assert!(write_cif_checked(&bad_occupancy)
            .unwrap_err()
            .is_validation());
        let mut bad_geometry = structure.clone();
        bad_geometry.atom_sites[0].frac_x = f64::NAN;
        assert!(write_cif_checked(&bad_geometry)
            .unwrap_err()
            .is_validation());

        // The unchecked writer still serializes the structure verbatim.
        assert!(write_cif(&empty).contains("data_test"));
    }

    fn semiempirical_water_fixture() -> ([u8; 3], [[f64; 3]; 3]) {
        (
            [8, 1, 1],
            [
                [0.0, 0.0, 0.1173],
                [0.0, 0.7572, -0.4692],
                [0.0, -0.7572, -0.4692],
            ],
        )
    }

    #[test]
    fn test_compute_pm3_single_point() {
        let (elements, positions) = semiempirical_water_fixture();
        let result = compute_pm3(&elements, &positions).unwrap();
        assert!((result.total_energy + 324.8987548272898).abs() < 1e-9);
        assert!((result.heat_of_formation + 53.234594942110505).abs() < 1e-9);
        assert!((result.gap - 16.410434936900526).abs() < 1e-9);
        assert_eq!(result.scf_iterations, 11);
        assert!(result.converged);
        for (elements, positions) in [
            (Vec::<u8>::new(), Vec::<[f64; 3]>::new()),
            (vec![8u8, 1, 1], vec![[0.0, 0.0, 0.0]]),
            (
                vec![8u8, 1, 1],
                vec![[f64::NAN, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
            ),
        ] {
            assert!(compute_pm3(&elements, &positions).is_err());
        }
        for elements in [[0u8, 1, 1], [119u8, 1, 1]] {
            assert!(compute_pm3(&elements, &positions).is_err());
        }
    }

    #[test]
    fn test_compute_xtb_matches_gfn2() {
        let (elements, positions) = semiempirical_water_fixture();
        let xtb = compute_xtb(&elements, &positions).unwrap();
        let gfn2 = compute_gfn2(&elements, &positions).unwrap();
        assert_eq!(xtb.total_energy, gfn2.total_energy);
        assert_eq!(xtb.gap, gfn2.gap);
        assert_eq!(xtb.n_electrons, gfn2.n_electrons);
        assert_eq!(xtb.mulliken_charges, gfn2.mulliken_charges);
        assert!((xtb.total_energy + 137.971817284).abs() < 1e-9);
        assert!((xtb.gap - 14.629680908823435).abs() < 1e-9);
        assert!(xtb.converged);
        for (elements, positions) in [
            (Vec::<u8>::new(), Vec::<[f64; 3]>::new()),
            (vec![8u8, 1, 1], vec![[0.0, 0.0, 0.0]]),
            (
                vec![8u8, 1, 1],
                vec![[f64::NAN, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
            ),
        ] {
            assert!(compute_xtb(&elements, &positions).is_err());
        }
    }

    #[test]
    fn test_compute_gfn1_single_point() {
        let (elements, positions) = semiempirical_water_fixture();
        let result = compute_gfn1(&elements, &positions).unwrap();
        assert!((result.total_energy + 156.972706923124).abs() < 1e-9);
        assert!((result.gap - 9.327077942502).abs() < 1e-9);
        assert!(result.dispersion_energy.is_finite());
        assert!(result.converged);
        for (elements, positions) in [
            (Vec::<u8>::new(), Vec::<[f64; 3]>::new()),
            (vec![8u8, 1, 1], vec![[0.0, 0.0, 0.0]]),
            (
                vec![8u8, 1, 1],
                vec![[f64::NAN, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
            ),
        ] {
            assert!(compute_gfn1(&elements, &positions).is_err());
        }
    }

    #[test]
    fn test_compute_gfn2_single_point() {
        let (elements, positions) = semiempirical_water_fixture();
        let result = compute_gfn2(&elements, &positions).unwrap();
        assert!((result.total_energy + 137.971817284).abs() < 1e-9);
        assert!((result.gap - 14.629680908823435).abs() < 1e-9);
        assert_eq!(result.scc_iterations, 12);
        assert!(result.converged);
        for (elements, positions) in [
            (Vec::<u8>::new(), Vec::<[f64; 3]>::new()),
            (vec![8u8, 1, 1], vec![[0.0, 0.0, 0.0]]),
            (
                vec![8u8, 1, 1],
                vec![[f64::NAN, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
            ),
        ] {
            assert!(compute_gfn2(&elements, &positions).is_err());
        }
    }

    #[test]
    fn test_compute_pm3_gradient_water_and_validation() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let result = compute_pm3_gradient(&elements, &positions).unwrap();
        assert!(result.energy.is_finite());
        assert!(result.heat_of_formation.is_finite());
        assert_eq!(result.gradients.len(), 3);
        assert!(result
            .gradients
            .iter()
            .flatten()
            .all(|value| value.is_finite()));
        for dimension in 0..3 {
            let net: f64 = result.gradients.iter().map(|g| g[dimension]).sum();
            assert!(net.abs() < 1e-3, "net gradient {net}");
        }

        let origin = [[0.0, 0.0, 0.0]];
        assert!(compute_pm3_gradient(&[0], &origin)
            .unwrap_err()
            .is_validation());
        assert!(compute_pm3_gradient(&[119], &origin)
            .unwrap_err()
            .is_validation());
    }

    #[test]
    fn test_compute_xtb_gradient_water_and_validation() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let result = compute_xtb_gradient(&elements, &positions).unwrap();
        assert!((result.energy + 137.971817284).abs() < 1e-8);
        assert_eq!(result.gradients.len(), 3);
        assert!(result
            .gradients
            .iter()
            .flatten()
            .all(|value| value.is_finite()));
        for dimension in 0..3 {
            let net: f64 = result.gradients.iter().map(|g| g[dimension]).sum();
            assert!(net.abs() < 1e-3, "net gradient {net}");
        }

        let origin = [[0.0, 0.0, 0.0]];
        assert!(compute_xtb_gradient(&[0], &origin)
            .unwrap_err()
            .is_validation());
        assert!(compute_xtb_gradient(&[119], &origin)
            .unwrap_err()
            .is_validation());
        assert!(compute_xtb_gradient(&[2], &origin)
            .unwrap_err()
            .is_unsupported());

        assert!(compute_xtb_gradient_charged(&[0], &origin, 1)
            .unwrap_err()
            .is_validation());
        assert!(compute_xtb_gradient_charged(&[119], &origin, 1)
            .unwrap_err()
            .is_validation());
        assert!(compute_xtb_gradient_charged(&[8, 1], &origin, -1)
            .unwrap_err()
            .is_geometry());
        assert!(
            compute_xtb_gradient_charged(&[6], &[[f64::NAN, 0.0, 0.0]], 0)
                .unwrap_err()
                .is_geometry()
        );
    }

    #[test]
    fn test_predict_ensemble_from_smiles_values_and_empty() {
        let result = predict_ensemble_from_smiles("CCO").unwrap();
        assert!((result.logp + 0.5850213822006243).abs() < 1e-12);
        assert!((result.logp_std - 0.9045703967460684).abs() < 1e-12);
        assert!((result.log_solubility - 0.3749356707863932).abs() < 1e-12);
        assert!((result.tpsa - 20.23).abs() < 1e-12);
        assert!((result.pka_acidic.unwrap() - 13.371400000000001).abs() < 1e-12);
        assert_eq!(result.pka_basic, None);
        assert!(result.bbb_permeable);
        assert!((result.bbb_score - 0.8).abs() < 1e-12);
        assert!((result.confidence - 0.6834003611388759).abs() < 1e-12);
        assert!(result.veber.passes);

        assert!(predict_ensemble_from_smiles("").unwrap_err().is_parse());
        assert!(predict_ensemble_from_smiles("   ").unwrap_err().is_parse());
        assert!(predict_ensemble_from_smiles("Q").unwrap_err().is_parse());
    }

    #[test]
    fn test_predict_nmr_shifts_values_and_empty() {
        let result = predict_nmr_shifts("CCO").unwrap();
        assert_eq!(result.h_shifts.len(), 6);
        assert_eq!(result.c_shifts.len(), 2);
        assert!((result.h_shifts[0].shift_ppm - 1.11).abs() < 1e-9);
        assert_eq!(result.h_shifts[0].environment, "sp3_methyl");
        assert_eq!(result.h_shifts[0].confidence, 0.75);
        assert!((result.h_shifts[3].shift_ppm - 3.57).abs() < 1e-9);
        assert_eq!(result.h_shifts[5].shift_ppm, 2.5);
        assert!((result.c_shifts[0].shift_ppm - 16.9).abs() < 1e-9);
        assert!((result.c_shifts[1].shift_ppm - 55.8).abs() < 1e-9);
        assert!(result.other_shifts.iter().all(|series| series
            .shifts
            .iter()
            .all(|shift| shift.shift_ppm.is_finite())));

        assert!(predict_nmr_shifts("").unwrap_err().is_parse());
        assert!(predict_nmr_shifts("   ").unwrap_err().is_parse());
        assert!(predict_nmr_shifts("Q").unwrap_err().is_parse());
    }

    #[test]
    fn test_to_canonical_smiles_preserves_fragments_and_rejects_empty() {
        assert_eq!(to_canonical_smiles("OCC").unwrap(), "CCO");
        assert_eq!(to_canonical_smiles("[Na+].[Cl-]").unwrap(), "[Cl-].[Na+]");
        assert_eq!(to_canonical_smiles("[Cl-].[Na+]").unwrap(), "[Cl-].[Na+]");
        assert_eq!(to_canonical_smiles("[13CH4]").unwrap(), "[13CH4]");
        assert_eq!(to_canonical_smiles("[2H]O[2H]").unwrap(), "[2H]O[2H]");
        assert!(to_canonical_smiles("").unwrap_err().is_parse());
        assert!(to_canonical_smiles("   ").unwrap_err().is_parse());
    }

    #[test]
    fn test_compute_esp_grid_water() {
        let conf = embed("O", 42);
        assert!(conf.error.is_none());
        let pos: Vec<[f64; 3]> = conf.coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();

        let result = compute_esp_grid(&conf.elements, &pos, 0.5, 3.0);
        assert!(result.is_ok(), "ESP grid should succeed for water");
        let g = result.unwrap();
        assert!(!g.values.is_empty());
        assert!(g.spacing > 0.0);
        assert!(g.dims[0] > 0 && g.dims[1] > 0 && g.dims[2] > 0);
    }
    #[test]
    fn test_compute_esp_with_config_applies_min_distance_and_validates() {
        let positions = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let elements = [8u8, 1];
        let base = esp::EspGridConfig {
            spacing: 0.1,
            padding: 0.0,
            min_distance: 0.05,
        };
        let close = compute_esp_with_config(&elements, &positions, base).unwrap();
        let far = compute_esp_with_config(
            &elements,
            &positions,
            esp::EspGridConfig {
                min_distance: 0.5,
                ..base
            },
        )
        .unwrap();
        assert_eq!(close.dims, far.dims);
        let difference = close
            .values
            .iter()
            .zip(far.values.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        assert!(difference > 0.1, "min_distance did not change the grid");

        for config in [
            esp::EspGridConfig {
                spacing: 0.0,
                ..base
            },
            esp::EspGridConfig {
                padding: -1.0,
                ..base
            },
            esp::EspGridConfig {
                min_distance: 0.0,
                ..base
            },
            esp::EspGridConfig {
                min_distance: f64::NAN,
                ..base
            },
        ] {
            assert!(compute_esp_with_config(&elements, &positions, config).is_err());
        }
        assert!(compute_esp_with_config(&elements, &[], base).is_err());
    }

    #[test]
    fn test_giao_nmr_rejects_impossible_charge_and_multiplicity() {
        let positions = [[0.0, 0.0, 0.0]];
        for config in [
            GiaoNmrConfig {
                charge: 10,
                ..Default::default()
            },
            GiaoNmrConfig {
                multiplicity: 0,
                ..Default::default()
            },
            GiaoNmrConfig {
                max_scf_iterations: 0,
                ..Default::default()
            },
        ] {
            assert!(
                compute_giao_nmr_configured(&[8], &positions, "17O", &config).is_err(),
                "invalid GIAO config was accepted: {config:?}"
            );
        }
    }

    #[test]
    fn test_compute_hose_codes_contract() {
        let codes = compute_hose_codes("CCO", 2).unwrap();
        assert_eq!(codes.len(), 9);
        assert_eq!(codes[0].atom_index, 0);
        assert_eq!(codes[0].element, 6);
        assert_eq!(codes[0].spheres, vec!["C", "C,H,H,H", "H,H,O"]);
        assert_eq!(codes[0].full_code, "C/C,H,H,H/H,H,O");

        assert!(compute_hose_codes("", 2).is_err());
        assert!(compute_hose_codes("CCO", 0).is_err());
        assert!(compute_hose_codes("CCO", 101).is_err());
    }

    #[test]
    fn embed_diverse_preserves_errors_for_invalid_smiles() {
        let results = embed_diverse("not_a_smiles", 3, 1.0, 42);
        assert_eq!(results.len(), 3);
        assert!(results.iter().all(|result| result.error.is_some()));
    }

    #[test]
    fn embed_diverse_is_deterministic_for_a_base_seed() {
        let first = embed_diverse("CCO", 4, 1.0, 42);
        let second = embed_diverse("CCO", 4, 1.0, 42);
        let other = embed_diverse("CCO", 4, 1.0, 7);
        let coords = |results: &[ConformerResult]| {
            results
                .iter()
                .map(|result| result.coords.clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(coords(&first), coords(&second));
        assert_ne!(coords(&first), coords(&other));
        assert!(first.len() <= 4);
        assert!(first.iter().all(|result| result.error.is_none()));
    }

    #[test]
    fn embed_diverse_zero_attempts_is_empty() {
        assert!(embed_diverse("CCO", 0, 1.0, 42).is_empty());
    }
    #[test]
    fn ensemble_j_couplings_validate_their_inputs() {
        let coords = embed("CCO", 42).coords;
        assert!(compute_ensemble_j_couplings("CCO", &[], &[0.0], 298.15).is_err());
        assert!(compute_ensemble_j_couplings(
            "CCO",
            std::slice::from_ref(&coords),
            &[0.0, 1.0],
            298.15
        )
        .is_err());
        assert!(compute_ensemble_j_couplings("CCO", &[vec![0.0, 0.0]], &[0.0], 298.15).is_err());
        assert!(
            compute_ensemble_j_couplings("CCO", std::slice::from_ref(&coords), &[0.0], 0.0)
                .is_err()
        );
        assert!(compute_ensemble_j_couplings(
            "CCO",
            std::slice::from_ref(&coords),
            &[f64::NAN],
            298.15
        )
        .is_err());
        for broken in [
            coords[..coords.len() - 3].to_vec(),
            [coords.clone(), vec![1.0, 2.0, 3.0]].concat(),
            {
                let mut value = coords.clone();
                value[1] = f64::NAN;
                value
            },
        ] {
            assert!(
                compute_ensemble_j_couplings("CCO", &[broken], &[0.0], 298.15).is_err(),
                "mismatched or non-finite conformer must be rejected"
            );
        }
        let couplings = compute_ensemble_j_couplings("CCO", &[coords], &[0.0], 298.15).unwrap();
        assert!(!couplings.is_empty());
    }
    #[test]
    fn rohf_energy_is_recomputed_from_the_projected_density() {
        let elements = [6u8, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [1.09, 0.0, 0.0],
            [-0.36, 1.03, 0.0],
            [-0.36, -0.52, 0.89],
        ];
        let uhf = compute_uhf(&elements, &positions, 0, 2).unwrap();
        let rohf = compute_rohf(&elements, &positions, 0, 2).unwrap();
        assert!((uhf.total_energy - (uhf.electronic_energy + uhf.nuclear_repulsion)).abs() < 1e-10);
        assert!(
            (rohf.total_energy - (rohf.electronic_energy + rohf.nuclear_repulsion)).abs() < 1e-10
        );
        assert!((rohf.s2_expectation - 0.75).abs() < 1e-8);
        assert!(rohf.total_energy >= uhf.total_energy - 1e-8);
        assert!((rohf.total_energy - uhf.total_energy).abs() > 1e-6);

        // The ROHF frontier must use the SOMO, not the beta "LUMO" (which is
        // the same spatial orbital and previously collapsed the gap to zero).
        let lumo = rohf.lumo_energy.expect("ROHF must have a virtual orbital");
        assert!(lumo > rohf.homo_energy);
        assert!(rohf.gap_ev > 1.0, "ROHF gap = {}", rohf.gap_ev);
        assert!(
            (rohf.gap_ev - (lumo - rohf.homo_energy) * crate::scf::constants::HARTREE_TO_EV).abs()
                < 1e-9
        );

        // A high-spin multiplicity whose alpha count exceeds the spatial
        // basis must be a validation error, not a matrix panic.
        for multiplicity in [10u32, 20] {
            let error = compute_rohf(&elements, &positions, 0, multiplicity).unwrap_err();
            assert!(error.is_validation(), "{error}");
            assert!(compute_uhf(&elements, &positions, 0, multiplicity).is_err());
        }
    }
}
