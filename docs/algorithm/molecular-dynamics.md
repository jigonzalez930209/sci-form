# Molecular dynamics with UFF

The MD entry points integrate the UFF potential of one molecule with velocity
Verlet, at constant energy or in the canonical ensemble. The sampling is right
for the potential; UFF itself is the limit of any average taken from it.

> **Status.** Implemented on the Rust, Python and WASM surfaces. There is no
> CLI command. UFF is the only force field; NVE and NVT are the only
> ensembles.
>
> **Feature.** Core.

<SvgDiagram src="/svg/molecular-dynamics-flow.svg" alt="MD: velocity Verlet on UFF" />

## NVE propagation

For Cartesian coordinate $x_i$, velocity $v_i$ and mass $m_i$,

$$
x_i(t+\Delta t) = x_i(t) + v_i(t)\Delta t + \frac{1}{2}a_i(t)\Delta t^2,
$$

$$
v_i(t+\Delta t) = v_i(t) + \frac{1}{2}\left[a_i(t)+a_i(t+\Delta t)\right]\Delta t,
\qquad
a_i = -\frac{1}{m_i}\frac{\partial U_{\mathrm{UFF}}}{\partial x_i}.
$$

The first frame records the input geometry and the initial kinetic energy. A
trajectory with `n_steps` therefore contains `n_steps + 1` frames at times
`0, Δt, …, n_steps·Δt`. The reported `energy_drift_percent` compares the total
NVE energy of the first and last frames; it is `null` for thermostatted runs.

<SvgDiagram src="/svg/md-nve-propagation.svg" alt="Velocity-Verlet MD on UFF" />

## Constant temperature

NVT starts from Maxwell-Boltzmann velocities at `target_temp_k`, without
translation or rotation of the molecule. After each step the velocities are
rescaled so that the kinetic energy $K$ follows a random dynamics whose
stationary distribution is the canonical one
([Bussi, Donadio and Parrinello, 2007](https://doi.org/10.1063/1.2408420)):

$$
K' = \left(\sqrt{cK} + R_1\sqrt{(1-c)\tfrac{k_BT_0}{2}}\right)^2
+ (1-c)\,\tfrac{k_BT_0}{2}\sum_{i=2}^{f} R_i^2,
\qquad c = e^{-\Delta t/\tau},
$$

with $f$ degrees of freedom and $R_i$ normal random numbers. The coupling time
`thermostat_tau_fs` sets how fast the temperature is reached, not the averages.

The instantaneous temperature of a molecule fluctuates a lot: its standard
deviation is $T_0\sqrt{2/f}$, 93 K for ethanol at 300 K. Average over many frames.

Up to 3.5 the thermostat was Berendsen's, which suppresses these fluctuations.

## Rigid bonds to hydrogen

`constrain_hydrogens` keeps every bond to hydrogen at its length in the input
geometry with RATTLE. These bonds have the fastest vibrations, which limit
the time step. Noise of the total energy of ethanol at 300 K over 4 ps:

| Δt | Every bond free | Rigid X–H |
|---|---|---|
| 0.5 fs | 0.010 kcal/mol | 0.007 kcal/mol |
| 1 fs | 0.050 kcal/mol | 0.027 kcal/mol |
| 2 fs | 0.38 kcal/mol | 0.088 kcal/mol |

Each rigid bond removes one degree of freedom. If the bonds cannot be
satisfied, the run ends with an error that asks for a smaller `dt_fs`.

## Units and controls

| Quantity | Unit |
|---|---|
| Coordinates | Å |
| Time step / frame time | fs |
| Potential and kinetic energy | kcal/mol |
| Temperature | K |
| Thermostat coupling time | fs |

`n_steps ≥ 1`, `dt_fs` finite `> 0`, coordinates exactly `3N` finite values,
and for NVT `target_temp_k` finite `> 0` and `thermostat_tau_fs` finite `> 0`.
A non-finite coordinate, energy or velocity at any step aborts the run with
`MD diverged at step N`.

## API

```rust
use sci_form::{compute_md_trajectory, compute_md_trajectory_nvt};

let conf = sci_form::embed("CCO", 42);
let nve = compute_md_trajectory("CCO", &conf.coords, 100, 0.25, 7)?;
let nvt = compute_md_trajectory_nvt("CCO", &conf.coords, 500, 0.25, 17, 300.0, 10.0)?;
let rigid = sci_form::compute_md_trajectory_with_options("CCO", &conf.coords,
    &sci_form::dynamics::MdOptions {
        n_steps: 5000,
        dt_fs: 2.0,
        target_temp_and_tau: Some((300.0, 100.0)),
        constrain_hydrogens: true,
        ..Default::default()
    })?;
for frame in &nvt.frames {
    println!("{} fs  T={:.1} K  U={:.3} kcal/mol",
        frame.time_fs, frame.temperature_k, frame.potential_energy_kcal_mol);
}
```

| Surface | Entry point |
|---|---|
| Rust | `compute_md_trajectory`, `compute_md_trajectory_nvt`, `compute_md_trajectory_with_options` |
| Python | `compute_md_trajectory`, `compute_md_trajectory_nvt` (deprecated `md_trajectory*`) |
| WASM | `compute_md_trajectory[_seed64]`, `compute_md_trajectory_nvt[_seed64]` |
| CLI | not exposed |

See the [Python API](/api/python#compute-md-trajectory) and
[TypeScript API](/api/typescript#compute-md-trajectory) for the frame schema.

## Multi-backend MD (WASM)

The WASM surface also exposes `compute_md_trajectory_with_method`. It takes an
explicit `elements` array and a backend:

| Backend | Energy/gradient |
|---|---|
| `uff` | UFF analytic gradient (fast) |
| `pm3` | PM3 gradient, converted eV → kcal/mol |
| `xtb` | GFN2-xTB gradient, converted eV → kcal/mol |

`target_temp_k > 0` enables the same thermostat with a fixed 100 fs
coupling; `0` disables it. Negative/NaN targets are errors. The explicit
elements must match the SMILES atom count and element sequence, coordinates
must be exactly `3N` and finite, `dt_fs` finite and positive, and
`n_steps ≥ 1`. PM3/xTB are much slower because their gradients are numerical.

```typescript
const traj = JSON.parse(compute_md_trajectory_with_method(
  'CCO', coords, elements, 5, 0.25, 42, 300, 'uff',
));
```

## 1D reaction dynamics (WASM)

`compute_reaction_dynamics` embeds one reactant and one product molecule, aligns
the product into the reactant atom order, runs a simplified NEB for the reactive
zone, and adds approach/departure frames with UFF/MMFF94/PM3/xTB/GFN/HF-3c
energies.

<SvgDiagram src="/svg/reaction-dynamics-1d.svg" alt="1D reaction dynamics (WASM)" />

**Scope.** The 1D path accepts exactly **one molecule per side** and requires
the reactant and product to be isomorphic as **element/connectivity/bond-order
labelled graphs**. The mapping enumerates every labelled-graph isomorphism and
keeps the one with the lowest Kabsch RMSD, so symmetry-equivalent atoms follow
the geometry rather than the SMILES atom order. For `CCO → OCC` the measured
activation is `1.1165093760850304 kcal/mol` (previously a spurious
`~1179 kcal/mol`) with finite frames; `CC → CC` returns
`0.21685071115779975 kcal/mol` and `CCO → CCO` returns a near-zero barrier.

Reactions that change connectivity or bond orders — including hydrogen
migration such as the keto–enol pair `CC=O → C=C-O` — have no labelled-graph
isomorphism and are **rejected explicitly** with a `not isomorphic` error
instead of returning a non-physical energy. Multi-fragment reactions and
connectivity-changing paths belong to the Rust-only 3D reaction dynamics, which
keeps a distance-based fallback and records that limitation in its notes. The
1D path is still exploratory: inspect the frame energies before reporting a
barrier.

Config validation: `far_distance` and `reactive_distance` finite and positive,
NEB images ≥ 2, NEB iterations ≥ 1, `step_size` finite positive, `spring_k`
finite non-negative, and energies must be finite. Invalid backend names are
errors. Multi-fragment input, invalid configs and backend failures return an
error object rather than zero-energy frames.

## Validation

| Gate | Observable | Result |
|---|---|---|
| Frame count | `n_steps=100` | 101 frames, last time 25 fs at `dt=0.25` |
| Velocity Verlet | CC NVE, 100 steps | finite coordinates and finite drift |
| Canonical ensemble | three coupled springs, 400 000 steps | mean and variance of the kinetic and potential energies: 1.5 kT and 1.5 (kT)² |
| NVT, bonds free | CCO, 300 K, 200 ps, Δt = 0.5 fs | mean 302.4 K; σ(T) 90.2 K (exact 92.6) |
| NVT, rigid X–H | CCO, 300 K, 200 ps, Δt = 2 fs | mean 305.0 K; σ(T) 110.0 K (exact 109.5) |
| Rigid bonds | CCO, 1000 steps of 2 fs | length kept within 1e-8 Å |
| Invalid controls | dt ≤ 0/NaN/Inf, temp ≤ 0/NaN, τ ≤ 0/NaN | rejected |
| Invalid geometry | non-finite coordinate or wrong length | rejected |
| Divergence | non-finite step | aborts with step index |

## Limitations

- UFF only; no polarizable, reactive or ML potential.
- One molecule in vacuum: no periodic box.
- Only bonds to hydrogen can be rigid.
- No barostat or NPT ensemble.
- No trajectory file writer (XYZ/DCD); callers serialize the JSON frames.
- Fixed `dt`; no adaptive or multiple-time-step integration.
- Energies are UFF kcal/mol, not a quantum potential energy surface.
