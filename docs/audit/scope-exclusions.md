# Scope exclusions

There are **no active quantitative exclusions** for the 3D reaction-dynamics
surface. The previous EXC-001/EXC-002 entries were retired after their tests
and references were added; this page records the boundaries that remain.

## Reaction barrier

`compute_reaction_dynamics_3d` has two ASE NEB parity gates:

| Case | Surface | Rust (kcal/mol) | ASE (kcal/mol) | Difference | Gate |
|---|---|---|---|---|---|
| Butane torsion | UFF | 3.231756647224 | 3.248789188474 | 0.017032541250 | 0.05 |
| `CC=O -> C=C-O` tautomerisation | PM3 | 12.6314 | 12.6695 | 0.0381 | 0.10 |

The first covers a same-topology conformational path; the second covers a
connectivity-changing path with a topology-independent backend. Both use
minimised endpoints and `neb_converged=true`. UFF/MMFF are **rejected** for
connectivity changes because they carry one fixed topology; the error points
the caller to `pm3`, `gfn1`, `gfn2`, `xtb` or `hf3c`.

## Approach and departure frames

Approach and departure frames are geometric scans, not transition-state
barriers. They are quantitatively validated against their documented contract:

- `approach_dynamics_contract` checks frame count and far→contact order,
  separation monotonicity, finite `3N` coordinates/energies, non-overlapping
  final separation, `reaction_energy_kcal_mol = 0`, `neb_* = None`, the exact
  fixture energies/separations in
  `tests/fixtures/reaction_dynamics_3d/approach_contract.json`, and the input
  error matrix.
- `departure_dynamics_separates_products` checks that the product fragments
  (Cl/Br in the SN2 case) move apart, with finite frames and energies.

Do not report the approach/departure frame energies as a reaction barrier or
reaction energy. For a full path with `neb_converged=true`, the NEB barrier is
covered by the ASE gates above; a non-converged path must not be reported as a
quantitative barrier.

The 3D path is Rust-only. Python/WASM expose the 1D `compute_reaction_dynamics`
path, whose scope is documented in
[molecular dynamics](/algorithm/molecular-dynamics#1d-reaction-dynamics-wasm).
