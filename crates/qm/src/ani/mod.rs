//! ANI machine-learning potentials with trained TorchANI ANI-2x weights.
//!
//! sci-form evaluates the **ANI-2x** network of Devereux, Smith, Huddleston,
//! Barros, Zubatyuk, Isayev and Roitberg (*J. Chem. Theory Comput.* 2020, 16,
//! 4192–4202, doi:10.1021/acs.jctc.0c00121), whose trained weights come from
//! TorchANI's `aiqm/ani-model-zoo` (MIT licence, © 2020 AIQM). The weights
//! are not bundled: load the converted file with [`AniModel`] (see
//! [`official`] for where it is published and its pinned checksum), then call
//! [`AniModel::compute`]. Results match TorchANI 2.16 `ANI2x()` to about
//! 1e-12 Hartree and carry the model's provenance in [`AniResult::model`].
//!
//! Covers H, C, N, O, S, F and Cl in neutral, closed-shell organic molecules
//! (ωB97X/6-31G(d) reference level); no periodic boundary conditions.
//! [`ani_tm`] provides only experimental transition-metal descriptors: no
//! trained ANI-TM weights exist.

pub mod aev_params;
pub mod ani_tm;
pub mod cutoff;
pub mod engine;
pub mod model;
pub mod neighbor;
pub mod nn;

pub use ani_tm::{compute_aevs_tm, is_ani_tm_supported};
pub use engine::{AniConfig, AniResult};
pub use model::{official, AevConstants, AniModel};
