# Open-shell Hartree–Fock (UHF/ROHF)

The `uhf` and `rohf` commands solve the Hartree–Fock equations for systems with
unpaired electrons. Both report energies in Hartree and the HOMO–LUMO gap in eV.

## UHF

Unrestricted HF gives the α and β electrons separate spatial orbitals:

```mermaid
flowchart LR
    A[Geometry + charge + multiplicity] --> B[Guess density]
    B --> C[Fock alpha and beta]
    C --> D[Diagonalise each spin]
    D --> E[New alpha/beta densities]
    E --> F{Converged?}
    F -- no --> C
    F -- yes --> G[Energy, S², Mulliken]
```

The reported energy is the energy of the reported densities:

$$
E_{\mathrm{elec}} = \tfrac12\mathrm{Tr}\!\left[P(H^0+F^\alpha)+P^\beta F^\beta\right].
$$

For a doublet, the exact expectation is `S(S+1) = 0.75`. Spin contamination is
`⟨S²⟩ − 0.75`; the CH₃ example gives 0.7586, so the contamination is 0.0086.

## ROHF

Restricted open-shell HF forces α and β to share spatial orbitals. The
implementation performs a canonical ROHF projection after the UHF loop, using
the average Fock matrix; the projected density is then used to rebuild the
Fock matrices and the energy. Consequently:

- `⟨S²⟩` is exactly 0.75 for a doublet (`spin_contamination ≈ 0`).
- the ROHF energy is variationally above the UHF energy for the same system.

The projected ROHF is not a full separate open-shell SCF loop; it is a
canonical projection of the converged UHF solution.

## Example

```bash
$ sci-form uhf "[6,1,1,1]" "$CH3" --multiplicity 2
{
  "alpha_orbital_energies": [-11.0231, -0.9107, "..."],
  "beta_orbital_energies": [-10.9909, -0.8187, "..."],
  "electronic_energy": -48.6916,
  "nuclear_repulsion": 9.6219,
  "total_energy": -39.0697,
  "homo_energy": -0.3964,
  "lumo_energy": 0.2981,
  "gap_ev": 18.8979,
  "mulliken_charges": [-0.1485, 0.0494, 0.0496, 0.0495],
  "scf_iterations": 33,
  "converged": true,
  "n_alpha": 5,
  "n_beta": 4,
  "s2_expectation": 0.7586,
  "spin_contamination": 0.0086,
  "unit": "Hartree"
}
```

```bash
$ sci-form rohf "[6,1,1,1]" "$CH3" --multiplicity 2
# total_energy = -39.0663, s2_expectation = 0.75, spin_contamination = 0
```

## Input validation

- `multiplicity >= 1`.
- `multiplicity` must be compatible with the electron count
  (`N ± (M−1)` even and `M−1 <= N`).
- coordinates must contain three values per atom.
- unsupported elements return an error with exit code 1.

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form uhf "<elements>" "<coords>" --charge 0 --multiplicity 2` |
| CLI | `sci-form rohf "<elements>" "<coords>" --charge 0 --multiplicity 2` |
| Rust | `compute_uhf`, `compute_rohf` |
| Python | `compute_uhf`, `compute_rohf` |

## Validation

- UHF water (singlet) reproduces the closed-shell HF energy −74.963023 Ha.
- CH₃ UHF: S² 0.7586; ROHF: S² 0.75, energy −39.066274 Ha > UHF −39.069691 Ha.
- ROHF energy equals `electronic_energy + nuclear_repulsion` after projection.
