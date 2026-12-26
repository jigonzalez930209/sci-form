//! Velocity-Verlet integrator shared by the molecular-dynamics entry points.
//!
//! - Constant temperature: stochastic velocity rescaling (Bussi, Donadio, Parrinello,
//!   J. Chem. Phys. 126, 014101 (2007)). Its parameters are those of the Berendsen
//!   thermostat, but it samples the canonical ensemble.
//! - Rigid bonds: RATTLE (Andersen, J. Comput. Phys. 52, 24 (1983)).

use rand::rngs::StdRng;
use rand::SeedableRng;

use crate::dynamics::{
    kinetic_energy_and_temperature, sample_standard_normal, thermal_velocities, MdFrame,
};
use crate::dynamics_live::state::{AMU_ANGFS2_TO_KCAL_MOL, R_GAS_KCAL_MOLK};

/// Settings of [`crate::dynamics::simulate_uff`].
#[derive(Debug, Clone)]
pub struct MdOptions {
    /// Number of integration steps.
    pub n_steps: usize,
    /// Time step (fs). About 0.5 with every bond free, up to 2 with rigid X–H bonds.
    pub dt_fs: f64,
    /// Seed of the initial velocities and of the thermostat.
    pub seed: u64,
    /// Temperature (K) and coupling time (fs) of the thermostat. `None` keeps the
    /// energy constant and starts at rest.
    pub target_temp_and_tau: Option<(f64, f64)>,
    /// Keep every bond to hydrogen at its length in the input geometry.
    pub constrain_hydrogens: bool,
}

impl Default for MdOptions {
    fn default() -> Self {
        Self {
            n_steps: 100,
            dt_fs: 0.5,
            seed: 42,
            target_temp_and_tau: None,
            constrain_hydrogens: false,
        }
    }
}

/// Check the numbers shared by every entry point.
pub(crate) fn validate(
    n_steps: usize,
    dt_fs: f64,
    target_temp_and_tau: Option<(f64, f64)>,
) -> Result<(), String> {
    if n_steps == 0 {
        return Err("n_steps must be > 0".to_string());
    }
    let positive = |name: &str, value: f64| {
        if value.is_finite() && value > 0.0 {
            Ok(())
        } else {
            Err(format!("{name} must be finite and > 0 (got {value})"))
        }
    };
    positive("dt_fs", dt_fs)?;
    if let Some((target_temp_k, tau_fs)) = target_temp_and_tau {
        positive("target_temp_k", target_temp_k)?;
        positive("thermostat_tau_fs", tau_fs)?;
    }
    Ok(())
}

/// Two atoms at a fixed distance.
#[derive(Debug, Clone, Copy)]
struct RigidBond {
    atoms: [usize; 2],
    length: f64,
}

/// Rigid bonds of a molecule, solved one after another until all are satisfied.
#[derive(Debug, Default)]
pub(crate) struct RigidBonds {
    bonds: Vec<RigidBond>,
}

impl RigidBonds {
    const TOLERANCE: f64 = 1e-10;
    const MAX_SWEEPS: usize = 1000;

    /// The bonds keep the lengths they have in `x`.
    pub(crate) fn new(pairs: impl Iterator<Item = [usize; 2]>, x: &[f64]) -> Result<Self, String> {
        let bonds = pairs
            .map(|atoms| {
                let length = norm_squared(between(x, atoms)).sqrt();
                if length > 1e-3 {
                    Ok(RigidBond { atoms, length })
                } else {
                    Err(format!(
                        "atoms {} and {} are bonded and at the same point",
                        atoms[0], atoms[1]
                    ))
                }
            })
            .collect::<Result<_, _>>()?;
        Ok(Self { bonds })
    }

    /// Move `x` back to the bond lengths along the bonds of `previous`, and give the
    /// velocities the same correction.
    fn fix_positions(
        &self,
        x: &mut [f64],
        previous: &[f64],
        v: &mut [f64],
        masses: &[f64],
        dt: f64,
    ) -> Result<(), String> {
        self.sweep(|bond| {
            let current = between(x, bond.atoms);
            let error = norm_squared(current) - bond.length * bond.length;
            if error.abs() <= 2.0 * Self::TOLERANCE * bond.length * bond.length {
                return true;
            }
            let direction = between(previous, bond.atoms);
            let projection: f64 = (0..3).map(|k| current[k] * direction[k]).sum();
            let inverse_mass = bond.atoms.map(|atom| 1.0 / masses[atom]);
            let g = error / (2.0 * projection * (inverse_mass[0] + inverse_mass[1]));
            for k in 0..3 {
                for (side, sign) in [(0, 1.0), (1, -1.0)] {
                    let shift = sign * g * inverse_mass[side] * direction[k];
                    x[3 * bond.atoms[side] + k] += shift;
                    v[3 * bond.atoms[side] + k] += shift / dt;
                }
            }
            false
        })
    }

    /// Remove from `v` the relative velocity along each rigid bond.
    fn fix_velocities(&self, x: &[f64], v: &mut [f64], masses: &[f64]) -> Result<(), String> {
        self.sweep(|bond| {
            let direction = between(x, bond.atoms);
            let relative = between(v, bond.atoms);
            let stretch: f64 = (0..3).map(|k| relative[k] * direction[k]).sum();
            // Å/fs along the bond; thermal velocities are around 1e-2
            if stretch.abs() <= Self::TOLERANCE * bond.length {
                return true;
            }
            let inverse_mass = bond.atoms.map(|atom| 1.0 / masses[atom]);
            let g = stretch / (norm_squared(direction) * (inverse_mass[0] + inverse_mass[1]));
            for k in 0..3 {
                for (side, sign) in [(0, 1.0), (1, -1.0)] {
                    v[3 * bond.atoms[side] + k] += sign * g * inverse_mass[side] * direction[k];
                }
            }
            false
        })
    }

    /// Apply `correct` to every bond until it reports all of them satisfied.
    fn sweep(&self, mut correct: impl FnMut(&RigidBond) -> bool) -> Result<(), String> {
        for _ in 0..Self::MAX_SWEEPS {
            let mut satisfied = true;
            for bond in &self.bonds {
                satisfied &= correct(bond);
            }
            if satisfied {
                return Ok(());
            }
        }
        Err("the rigid bonds did not converge; use a smaller dt_fs".to_string())
    }
}

fn between(x: &[f64], [i, j]: [usize; 2]) -> [f64; 3] {
    std::array::from_fn(|k| x[3 * j + k] - x[3 * i + k])
}

fn norm_squared(v: [f64; 3]) -> f64 {
    v.iter().map(|c| c * c).sum()
}

/// Factor for the velocities that takes the kinetic energy `ke` one step along the
/// stochastic dynamics whose stationary distribution is canonical.
fn stochastic_rescaling(
    rng: &mut StdRng,
    ke: f64,
    dof: usize,
    target_temp_k: f64,
    decay: f64,
) -> f64 {
    if dof == 0 || ke <= 0.0 {
        return 1.0;
    }
    let per_dof = 0.5 * R_GAS_KCAL_MOLK * target_temp_k;
    let first = sample_standard_normal(rng);
    let others: f64 = (1..dof).map(|_| sample_standard_normal(rng).powi(2)).sum();
    // The new kinetic energy is a sum of squares, so it cannot be negative.
    let along = (decay * ke).sqrt() + first * ((1.0 - decay) * per_dof).sqrt();
    let new = along * along + (1.0 - decay) * per_dof * others;
    (new / ke).sqrt().copysign(along)
}

/// Integrate from `x` and return every frame, the first one included.
///
/// `forces` writes the gradient (kcal/mol/Å) and returns the energy (kcal/mol).
pub(crate) fn integrate(
    mut x: Vec<f64>,
    masses: &[f64],
    options: &MdOptions,
    rigid: &RigidBonds,
    mut forces: impl FnMut(&[f64], &mut [f64]) -> Result<f64, String>,
) -> Result<Vec<MdFrame>, String> {
    let dt = options.dt_fs;
    let mut gradient = vec![0.0; x.len()];
    let mut potential = forces(&x, &mut gradient)?;
    if !potential.is_finite() {
        return Err("initial MD energy is not finite".to_string());
    }

    let mut rng = StdRng::seed_from_u64(options.seed);
    let mut v = vec![0.0; x.len()];
    let mut dof = (3 * masses.len()).saturating_sub(6).max(1);
    if let Some((target_temp_k, _)) = options.target_temp_and_tau {
        (v, dof) = thermal_velocities(&mut rng, &x, masses, target_temp_k);
        rigid.fix_velocities(&x, &mut v, masses)?;
    }
    dof = dof.saturating_sub(rigid.bonds.len());

    let frame = |step: usize, x: &[f64], v: &[f64], potential: f64| {
        let (ke, temperature_k) = kinetic_energy_and_temperature(v, masses, dof);
        MdFrame {
            step,
            time_fs: step as f64 * dt,
            coords: x.to_vec(),
            potential_energy_kcal_mol: potential,
            kinetic_energy_kcal_mol: ke,
            temperature_k,
        }
    };
    let kick = |v: &mut [f64], gradient: &[f64]| {
        for (i, (v, g)) in v.iter_mut().zip(gradient).enumerate() {
            *v -= 0.5 * dt * g / (masses[i / 3] * AMU_ANGFS2_TO_KCAL_MOL);
        }
    };

    let mut frames = Vec::with_capacity(options.n_steps + 1);
    frames.push(frame(0, &x, &v, potential));
    for step in 1..=options.n_steps {
        kick(&mut v, &gradient);
        let previous = x.clone();
        for (x, v) in x.iter_mut().zip(&v) {
            *x += v * dt;
        }
        rigid.fix_positions(&mut x, &previous, &mut v, masses, dt)?;
        potential = forces(&x, &mut gradient)?;
        kick(&mut v, &gradient);
        rigid.fix_velocities(&x, &mut v, masses)?;

        if let Some((target_temp_k, tau_fs)) = options.target_temp_and_tau {
            let (ke, _) = kinetic_energy_and_temperature(&v, masses, dof);
            let decay = (-dt / tau_fs).exp();
            let scale = stochastic_rescaling(&mut rng, ke, dof, target_temp_k, decay);
            v.iter_mut().for_each(|v| *v *= scale);
        }

        let new = frame(step, &x, &v, potential);
        if !potential.is_finite()
            || !new.kinetic_energy_kcal_mol.is_finite()
            || !x.iter().all(|v| v.is_finite())
        {
            return Err(format!(
                "MD diverged at step {step} (non-finite coordinates/energy)"
            ));
        }
        frames.push(new);
    }
    Ok(frames)
}

/// Relative change of the total energy between the first and the last frame, in percent.
pub(crate) fn energy_drift_percent(frames: &[MdFrame]) -> Option<f64> {
    let total = |f: &MdFrame| f.potential_energy_kcal_mol + f.kinetic_energy_kcal_mol;
    let first = total(frames.first()?);
    let last = total(frames.last()?);
    (first.abs() > 1e-10).then(|| (last - first) / first.abs() * 100.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mean_and_variance(values: &[f64]) -> (f64, f64) {
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        (
            mean,
            values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n,
        )
    }

    /// A triangle of atoms joined by springs has three vibrations. Each has kT/2 of
    /// kinetic and of potential energy, with variance (kT)²/2.
    #[test]
    fn the_thermostat_samples_the_canonical_ensemble() {
        let options = MdOptions {
            n_steps: 400_000,
            dt_fs: 1.0,
            seed: 3,
            target_temp_and_tau: Some((300.0, 20.0)),
            constrain_hydrogens: false,
        };
        let x = vec![0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.75, 1.3, 0.0];
        let lengths =
            [[0, 1], [1, 2], [0, 2]].map(|pair| (pair, norm_squared(between(&x, pair)).sqrt()));
        let frames = integrate(
            x,
            &[12.0, 14.0, 16.0],
            &options,
            &RigidBonds::default(),
            |x, g| {
                g.fill(0.0);
                let mut energy = 0.0;
                for (k, (pair, length)) in lengths.iter().enumerate() {
                    let stiffness = 400.0 + 200.0 * k as f64;
                    let d = between(x, *pair);
                    let r = norm_squared(d).sqrt();
                    energy += 0.5 * stiffness * (r - length).powi(2);
                    for axis in 0..3 {
                        let pull = stiffness * (r - length) * d[axis] / r;
                        g[3 * pair[1] + axis] += pull;
                        g[3 * pair[0] + axis] -= pull;
                    }
                }
                Ok(energy)
            },
        )
        .unwrap();
        let kt = R_GAS_KCAL_MOLK * 300.0;
        for energies in [
            frames
                .iter()
                .map(|f| f.kinetic_energy_kcal_mol / kt)
                .collect::<Vec<_>>(),
            frames
                .iter()
                .map(|f| f.potential_energy_kcal_mol / kt)
                .collect(),
        ] {
            let (mean, variance) = mean_and_variance(&energies);
            assert!((mean - 1.5).abs() < 0.05, "mean {mean}");
            assert!((variance - 1.5).abs() < 0.12, "variance {variance}");
        }
    }

    #[test]
    fn rescaling_keeps_the_kinetic_energy_when_there_is_no_coupling() {
        let mut rng = StdRng::seed_from_u64(1);
        assert_eq!(stochastic_rescaling(&mut rng, 2.0, 5, 300.0, 1.0), 1.0);
        assert_eq!(stochastic_rescaling(&mut rng, 0.0, 5, 300.0, 0.5), 1.0);
        assert_eq!(stochastic_rescaling(&mut rng, 2.0, 0, 300.0, 0.5), 1.0);
    }

    fn ethanol(options: &MdOptions) -> (Vec<f64>, Vec<MdFrame>) {
        let coords = crate::embed("CCO", 42).coords;
        let trajectory = crate::dynamics::simulate_uff("CCO", &coords, options).unwrap();
        (coords, trajectory.frames)
    }

    #[test]
    fn rigid_bonds_keep_their_length() {
        // Start from a warm frame, so that the bonds are pulled in every direction.
        let warm = MdOptions {
            n_steps: 1000,
            dt_fs: 2.0,
            target_temp_and_tau: Some((300.0, 50.0)),
            constrain_hydrogens: true,
            ..MdOptions::default()
        };
        let (start, frames) = ethanol(&warm);
        let hydrogens = [[0, 3], [0, 4], [0, 5], [1, 6], [1, 7], [2, 8]];
        for frame in &frames {
            for bond in hydrogens {
                let length = |x: &[f64]| norm_squared(between(x, bond)).sqrt();
                assert!((length(&frame.coords) - length(&start)).abs() < 1e-8);
            }
        }
        // 27 coordinates, 6 rigid motions, 6 rigid bonds
        let temperatures: Vec<f64> = frames.iter().map(|f| f.temperature_k).collect();
        let first = &frames[0];
        assert!(
            (first.kinetic_energy_kcal_mol - 7.5 * R_GAS_KCAL_MOLK * first.temperature_k).abs()
                < 1e-9
        );
        let (mean, _) = mean_and_variance(&temperatures);
        assert!((mean - 300.0).abs() < 40.0, "mean temperature {mean}");
    }

    #[test]
    fn rigid_hydrogens_allow_a_longer_step() {
        // Noise of the total energy in 4 ps from 300 K. The coupling time is so long
        // that the thermostat only sets the initial velocities.
        let noise = |dt_fs: f64, constrain_hydrogens: bool| {
            let (_, frames) = ethanol(&MdOptions {
                n_steps: (4000.0 / dt_fs) as usize,
                dt_fs,
                target_temp_and_tau: Some((300.0, 1e30)),
                constrain_hydrogens,
                ..MdOptions::default()
            });
            let total: Vec<f64> = frames
                .iter()
                .map(|f| f.potential_energy_kcal_mol + f.kinetic_energy_kcal_mol)
                .collect();
            mean_and_variance(&total).1.sqrt()
        };
        let (free, rigid) = (noise(2.0, false), noise(2.0, true));
        assert!(rigid < 0.2 && rigid < free / 3.0, "{rigid} against {free}");
    }
}
